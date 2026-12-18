"""Controlled single-snapshot four-photon-group ablation in RAPTOR.

Isolates the three geometric ray-tracing contributions relative to the direct
equatorial-plane axion prediction at snapshot 2300, alpha = 0.30, bc = 0.1,
using the exact pinned RAPTOR commit and production experiment.yaml settings:

  - original     : unmodified production RAPTOR (verification states 0, 1, 9
                   against archived m87-axion-v2 stokes.npy[70]).
  - crossing_map : single baseline run (state 0) recording the exact RK4 Kerr
                   geodesic first equatorial crossing (r_c0, t_c0, phi_c0) and
                   crossing count n_cross for every camera pixel.
  - eq_direct    : Group (1) — plasma emission/transfer restricted to a thin
                   equatorial slab (|cos(theta)| <= eq_cos_cut) on the direct
                   half-orbit (p <= p_turn, first equatorial crossing only).
  - eq_all       : Groups (1)+(2) — thin equatorial slab keeping all equatorial
                   crossings (adding strongly lensed higher-order photons).
  - vol_direct   : Groups (1)+(3) — full 3D GRMHD disk thickness restricted to
                   the direct half-orbit (p <= p_turn, excluding strongly lensed
                   higher-order segments n >= 1).

Axion birefringence rotation and GR parallel transport remain unconditionally
active along the full geodesic once polarization is initialized, matching the
production Lie-split integrator. Production source repos and data are read-only;
every build and job runs inside a fresh private --root directory.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

from eht_axion.experiment import DEFAULT_PATH, read_experiment
from eht_axion.physics import omega
from eht_axion.raptor.build import _arguments, _clean_source, _toolchain, _verify_macros
from eht_axion.raptor.jobs import serialize_parameters

REPO_ROOT = Path(__file__).resolve().parents[2]
PIXI_BUILD_BIN = REPO_ROOT / ".pixi/envs/raptor-build/bin"
DEFAULT_RAPTOR_SOURCE = REPO_ROOT.parent / "raptor"
DEFAULT_INPUT_ROOT = Path("/mnt/data/hc620/pi-web-container-data/home/canoziia/GRMHD_DATA/m87-axion-inputs")
DEFAULT_RADIAL_TABLE = Path(
    "/mnt/data/hc620/pi-web-container-data/home/canoziia/GRMHD_DATA/m87-axion-v2/inputs/radial/result_a=0.9375_l1m1.txt"
)

LABEL = 2300
ALPHA = 0.30
NORM = 0.1
RESOLUTION = 100
DEFAULT_EQ_COS_CUT = 0.05
JOB_TIMEOUT = 600

VARIANTS = ("original", "crossing_map", "eq_direct", "eq_all", "vol_direct")

ANCHOR_FUNC = "void radiative_transfer_polarized(double *lightpath, int steps,"
ANCHOR_LOOP = "    // Move backward along constructed lightpath\n    for (path_counter = steps - 1; path_counter > 0; path_counter--) {"
ANCHOR_FLUID = (
    "        int valid_fluid = get_fluid_params(fluid_X, &modvar);\n"
    "        if (valid_fluid && r_current < RT_OUTER_CUTOFF &&"
)

HELPER_CODE = """static double photon_group_theta(const double *X_u) {
#if (metric == MKSBHAC)
    return X_u[2] + 0.5 * hslope * sin(2. * X_u[2]);
#else
    return X_u[2];
#endif
}

"""

SCAN_CODE = """    /* Photon-group ablation: scan geodesic outward from camera (p = 0) to far
     * endpoint (p = steps - 1) to locate equatorial crossings (sign changes of
     * cos(theta)) and the polar turning point p_turn separating the direct
     * half-orbit (n = 0, p <= p_turn) from strongly lensed segments (n >= 1). */
    int pg_c0 = -1, pg_c1 = -1, pg_n_cross = 0;
    double pg_prev_cos = cos(photon_group_theta(&lightpath[0]));
    int pg_prev_sign = (pg_prev_cos > 0.) ? 1 : ((pg_prev_cos < 0.) ? -1 : 0);
    for (int pg_p = 1; pg_p < steps; pg_p++) {
        double pg_cur_cos = cos(photon_group_theta(&lightpath[pg_p * 9]));
        int pg_cur_sign = (pg_cur_cos > 0.) ? 1 : ((pg_cur_cos < 0.) ? -1 : 0);
        if (pg_cur_sign != 0) {
            if (pg_prev_sign != 0 && pg_cur_sign != pg_prev_sign) {
                if (pg_n_cross == 0) pg_c0 = pg_p;
                else if (pg_n_cross == 1) pg_c1 = pg_p;
                pg_n_cross++;
            }
            pg_prev_sign = pg_cur_sign;
        }
    }
    int pg_p_turn = steps - 1;
    if (pg_c0 >= 0 && pg_c1 > pg_c0) {
        double pg_max_abs_cos = -1.0;
        for (int pg_p = pg_c0; pg_p <= pg_c1; pg_p++) {
            double pg_ac = fabs(cos(photon_group_theta(&lightpath[pg_p * 9])));
            if (pg_ac > pg_max_abs_cos) {
                pg_max_abs_cos = pg_ac;
                pg_p_turn = pg_p;
            }
        }
    }
"""

CROSSING_MAP_DUMP = """    {
        double pg_r_c0 = NAN, pg_t_c0 = NAN, pg_phi_c0 = NAN;
        if (pg_c0 >= 1) {
            const double *pg_xp = &lightpath[(pg_c0 - 1) * 9];
            const double *pg_xc = &lightpath[pg_c0 * 9];
            double pg_cp = cos(photon_group_theta(pg_xp));
            double pg_cc = cos(photon_group_theta(pg_xc));
            double pg_den = fabs(pg_cp) + fabs(pg_cc);
            double pg_w = (pg_den > 0.) ? (fabs(pg_cp) / pg_den) : 0.5;
            double pg_x1 = (1. - pg_w) * pg_xp[1] + pg_w * pg_xc[1];
#if (metric == MKSBHAC)
            pg_r_c0 = exp(pg_x1);
#else
            pg_r_c0 = pg_x1;
#endif
            pg_t_c0 = (1. - pg_w) * pg_xp[0] + pg_w * pg_xc[0];
            pg_phi_c0 = (1. - pg_w) * pg_xp[3] + pg_w * pg_xc[3];
        }
        #pragma omp critical(photon_group_csv)
        {
            static FILE *pg_fp = NULL;
            if (!pg_fp) {
                pg_fp = fopen("first_crossing.csv", "w");
                if (!pg_fp) {
                    perror("first_crossing.csv");
                    exit(EXIT_FAILURE);
                }
                fprintf(pg_fp, "block,pixel,n_cross,r_c0,t_c0,phi_c0,p_turn,steps\\n");
            }
            fprintf(pg_fp, "%d,%d,%d,%.17g,%.17g,%.17g,%d,%d\\n",
                    block, pixel, pg_n_cross, pg_r_c0, pg_t_c0, pg_phi_c0, pg_p_turn, steps);
        }
    }
"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value) -> None:
    with path.open("x") as stream:
        stream.write(json.dumps(value, indent=2, sort_keys=True) + "\n")


def check_resources(min_available_gb: float = 3.0) -> dict:
    memory = {
        line.split(":")[0]: int(line.split()[1]) * 1024
        for line in Path("/proc/meminfo").read_text().splitlines()
        if len(line.split()) >= 2 and line.split()[1].isdigit()
    }
    available = memory["MemAvailable"]
    if available <= int(min_available_gb * 1024**3):
        raise RuntimeError(f"Insufficient MemAvailable: {available / 1024**3:.2f} GiB")
    return {
        "mem_available_bytes": available,
        "mem_free_bytes": memory.get("MemFree", 0),
        "time_unix": time.time(),
    }


def _patch_source(source: Path, variant: str, eq_cos_cut: float) -> str:
    text = source.read_text()
    for label, anchor in (("func", ANCHOR_FUNC), ("loop", ANCHOR_LOOP), ("fluid", ANCHOR_FLUID)):
        if text.count(anchor) != 1:
            raise RuntimeError(f"Anchor {label!r} matched {text.count(anchor)} times (expected 1)")
    if "Apply axion rotation once per forward segment, outside the plasma solver." not in text:
        raise RuntimeError("Axion/plasma separation invariant missing in pol_rte_integrator.c")
    if "axion_rotate_polarization(X_u, wave_geometric, A_forward - A_here, f_u)" not in text:
        raise RuntimeError("Expected Lie-split axion rotation call missing")
    if variant == "original":
        return "unmodified"

    patched = text.replace(ANCHOR_FUNC, HELPER_CODE + ANCHOR_FUNC, 1)
    loop_prefix = SCAN_CODE + (CROSSING_MAP_DUMP if variant == "crossing_map" else "")
    patched = patched.replace(ANCHOR_LOOP, loop_prefix + ANCHOR_LOOP, 1)

    if variant == "eq_direct":
        gate = (
            f"        double pg_abs_cos = fabs(cos(photon_group_theta(X_u)));\n"
            f"        int pg_allow_plasma = (pg_c0 >= 0 && path_counter <= pg_p_turn && pg_abs_cos <= {eq_cos_cut:.17g});\n"
        )
        desc = f"direct half-orbit (p <= p_turn) and thin equatorial slab |cos(theta)| <= {eq_cos_cut}"
    elif variant == "eq_all":
        gate = (
            f"        double pg_abs_cos = fabs(cos(photon_group_theta(X_u)));\n"
            f"        int pg_allow_plasma = (pg_abs_cos <= {eq_cos_cut:.17g});\n"
        )
        desc = f"all crossings in thin equatorial slab |cos(theta)| <= {eq_cos_cut}"
    elif variant == "vol_direct":
        gate = "        int pg_allow_plasma = (path_counter <= pg_p_turn);\n"
        desc = "full 3D GRMHD volume on direct half-orbit (p <= p_turn)"
    elif variant == "crossing_map":
        gate = "        int pg_allow_plasma = 1;\n"
        desc = "unmodified transfer + first_crossing.csv dump"
    else:
        raise ValueError(f"Unknown variant: {variant}")

    patched = patched.replace(
        ANCHOR_FLUID,
        gate + "        int valid_fluid = pg_allow_plasma ? get_fluid_params(fluid_X, &modvar) : 0;\n"
        "        if (pg_allow_plasma && valid_fluid && r_current < RT_OUTER_CUTOFF &&",
        1,
    )
    source.write_text(patched)
    return desc


def build_variant(
    root: Path,
    source_root: Path,
    cfg: dict,
    variant: str,
    eq_cos_cut: float,
) -> dict:
    build_dir = root / f"build-{variant}"
    build_dir.mkdir(parents=False, exist_ok=False)
    private_src = build_dir / "source"
    shutil.copytree(
        source_root,
        private_src,
        symlinks=False,
        ignore=shutil.ignore_patterns(".git", "*.o", "RAPTOR"),
    )
    pol_c = private_src / "src/pol_rte_integrator.c"
    if pol_c.is_symlink() or not pol_c.resolve().is_relative_to(build_dir.resolve()):
        raise RuntimeError("Private source tree safety check failed")
    before = sha256(pol_c)
    patch_desc = _patch_source(pol_c, variant, eq_cos_cut)
    after = sha256(pol_c)

    env_path = f"{PIXI_BUILD_BIN}:{os.environ.get('PATH', '')}"
    old_path = os.environ.get("PATH")
    old_h5cc = os.environ.get("HDF5_CC")
    try:
        os.environ["PATH"] = env_path
        os.environ["HDF5_CC"] = str(PIXI_BUILD_BIN / "h5cc")
        env, compiler, toolchain = _toolchain()
    finally:
        if old_path is None:
            os.environ.pop("PATH", None)
        else:
            os.environ["PATH"] = old_path
        if old_h5cc is None:
            os.environ.pop("HDF5_CC", None)
        else:
            os.environ["HDF5_CC"] = old_h5cc

    settings = cfg["raptor"]["build"]
    env["RAPTOR"] = str(private_src)
    env["PWD"] = str(build_dir)
    cmd = [toolchain["tools"]["bash"], str(private_src / "setup.sh"), *_arguments(settings)]
    start = time.time()
    with (build_dir / "compile.log").open("x") as log:
        log.write("COMMAND " + shlex.join(cmd) + "\n")
        log.flush()
        subprocess.run(cmd, cwd=build_dir, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=600, check=True)
    if not (build_dir / "RAPTOR").is_file() or not os.access(build_dir / "RAPTOR", os.X_OK):
        raise RuntimeError(f"RAPTOR executable missing in {build_dir}")

    # Verify effective compile macros match experiment.yaml
    flags = subprocess.run(
        [toolchain["tools"]["make"], "--no-print-directory", "-nB", "all"],
        cwd=build_dir, env=env, capture_output=True, text=True, check=True,
    ).stdout
    compile_args = None
    for line in flags.splitlines():
        parts = shlex.split(line)
        if parts and Path(parts[0]).name == Path(compiler[0]).name and "-c" in parts:
            compile_args = parts[1:]
            break
    if compile_args is None:
        raise RuntimeError("Could not extract compiler flags from makefile")
    preprocess_args = []
    idx = 0
    while idx < len(compile_args):
        opt = compile_args[idx]
        if opt in {"-o", "-MF", "-MT", "-MQ"}:
            idx += 2
            continue
        if opt not in {"-c", "-MMD", "-MD", "-MP"} and not opt.endswith(".c"):
            preprocess_args.append(opt)
        idx += 1
    macros = subprocess.run(
        compiler + preprocess_args + ["-dM", "-E", "-x", "c", "-include", "definitions.h", "-include", "model_definitions.h", "-"],
        cwd=build_dir, env=env, input="", capture_output=True, text=True, check=True,
    ).stdout
    actual_macros = _verify_macros(macros, settings)

    # Write exact BHAC grid_mks.in from experiment.yaml
    grid_cfg = cfg["raptor"]["grid"]
    grid_lines = [
        f"nxlone1 = {grid_cfg['nxlone'][0]}\n",
        f"nxlone2 = {grid_cfg['nxlone'][1]}\n",
        f"nxlone3 = {grid_cfg['nxlone'][2]}\n",
        f"xprobminx1 = {grid_cfg['xprobmin'][0]!r}\n",
        f"xprobminx2 = {grid_cfg['xprobmin'][1]!r}\n",
        f"xprobminx3 = {grid_cfg['xprobmin'][2]!r}\n",
        f"xprobmaxx1 = {grid_cfg['xprobmax'][0]!r}\n",
        f"xprobmaxx2 = {grid_cfg['xprobmax'][1]!r}\n",
        f"xprobmaxx3 = {grid_cfg['xprobmax'][2]!r}\n",
        f"hslope = {grid_cfg['hslope']!r}\n",
    ]
    (build_dir / "grid_mks.in").write_text("".join(grid_lines))

    receipt = {
        "variant": variant,
        "patch_description": patch_desc,
        "eq_cos_cut": eq_cos_cut,
        "seconds": time.time() - start,
        "pol_rte_sha256_before": before,
        "pol_rte_sha256_after": after,
        "axion_c_sha256": sha256(private_src / "src/axion.c"),
        "elf_sha256": sha256(build_dir / "RAPTOR"),
        "actual_macros": actual_macros,
        "command": cmd,
    }
    write_json(build_dir / "ablation-build.json", receipt)
    return receipt


def make_model_in(cfg: dict, state: int, radial_table: Path) -> str:
    shared = cfg["shared"]
    raptor_cfg = cfg["raptor"]
    plasma = raptor_cfg["plasma"]
    ax_omega = float(omega(ALPHA, shared["principal_n"]))
    params = {
        "MBH": float(shared["mass_solar"]),
        "DISTANCE": float(shared["distance_mpc"] * 1000.0),
        "M_UNIT": float(plasma["mass_unit_g"]),
        "R_LOW": float(plasma["r_low"]),
        "R_HIGH": float(plasma["r_high"]),
        "INCLINATION": float(plasma["inclination_degrees"]),
        "IMG_WIDTH": RESOLUTION,
        "IMG_HEIGHT": RESOLUTION,
        "CAM_SIZE_X": float(raptor_cfg["camera_fov_rg"]),
        "CAM_SIZE_Y": float(raptor_cfg["camera_fov_rg"]),
        "FREQS_PER_DEC": 1,
        "FREQ_MIN": float(plasma["frequency_hz"]),
        "STEPSIZE": float(plasma["step_size"]),
        "AXION_ALPHA": 0.0 if state == 0 else ALPHA,
        "AXION_OMEGA": 0.0 if state == 0 else ax_omega,
        "AXION_NORM": 0.0 if state == 0 else NORM,
        "AXION_PHASE": 0 if state == 0 else state - 1,
        "AXION_TABLE": "disabled" if state == 0 else str(radial_table),
        "MAX_LEVEL": 1,
    }
    return serialize_parameters(params)


def run_one(job: dict, threads: int) -> dict:
    mem_before = check_resources()
    workdir = Path(job["workdir"])
    workdir.mkdir(parents=True, exist_ok=False)
    (workdir / "model.in").write_text(job["model_in"])
    shutil.copyfile(Path(job["build"]) / "grid_mks.in", workdir / "grid_mks.in")
    env = dict(
        os.environ,
        OMP_NUM_THREADS=str(threads),
        OMP_DYNAMIC="FALSE",
        OMP_PROC_BIND="close",
        OMP_PLACES="cores",
        OMP_STACKSIZE="20m",
        OPENBLAS_NUM_THREADS="1",
    )
    cmd = [
        "taskset", "-c", job["cpus"],
        str(Path(job["build"]) / "RAPTOR"),
        "model.in",
        job["source_path"],
        str(job["slot"]),
    ]
    start = time.time()
    with (workdir / "stdout.log").open("x") as out, (workdir / "stderr.log").open("x") as err:
        try:
            code = subprocess.run(cmd, cwd=workdir, env=env, stdout=out, stderr=err, timeout=JOB_TIMEOUT).returncode
            timed_out = False
        except subprocess.TimeoutExpired:
            code, timed_out = None, True
    receipt = {
        "name": job["name"],
        "variant": job["variant"],
        "state": job["state"],
        "slot": job["slot"],
        "command": cmd,
        "returncode": code,
        "timed_out": timed_out,
        "seconds": time.time() - start,
        "resources_before": mem_before,
        "model_sha256": sha256(workdir / "model.in"),
    }
    write_json(workdir / "receipt.json", receipt)
    print(json.dumps({"name": job["name"], "returncode": code, "seconds": round(receipt["seconds"], 2)}), flush=True)
    if code != 0:
        raise RuntimeError(f"RAPTOR job failed: {job['name']} (code={code}, timed_out={timed_out})")
    return receipt


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Fresh output directory for builds and jobs.")
    parser.add_argument("--config", type=Path, default=DEFAULT_PATH)
    parser.add_argument("--raptor-source", type=Path, default=DEFAULT_RAPTOR_SOURCE)
    parser.add_argument("--input-root", type=Path, default=DEFAULT_INPUT_ROOT)
    parser.add_argument("--radial-table", type=Path, default=DEFAULT_RADIAL_TABLE)
    parser.add_argument("--eq-cos-cut", type=float, default=DEFAULT_EQ_COS_CUT)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--cpu-offset", type=int, default=0)
    parser.add_argument("--smoke-test", action="store_true", help="Run only states 0 and 1 per variant for quick validation.")
    args = parser.parse_args(argv)

    cfg = read_experiment(args.config)
    source_root = args.raptor_source.resolve(strict=True)
    commit = _clean_source(source_root, cfg["raptor"]["source"])

    snapshot = (args.input_root / f"grmhd/data{LABEL:06d}.dat").resolve(strict=True)
    radial_table = args.radial_table.resolve(strict=True)

    check_resources()
    root = args.root
    root.mkdir(parents=True, exist_ok=False)
    t0 = time.time()

    builds = {}
    for variant in VARIANTS:
        print(f"Building variant: {variant} ...", flush=True)
        builds[variant] = build_variant(root, source_root, cfg, variant, args.eq_cos_cut)
        print(f"  Built {variant} in {builds[variant]['seconds']:.1f}s (elf={builds[variant]['elf_sha256'][:12]})", flush=True)
    # Re-verify pinned checkout remained completely clean.
    _clean_source(source_root, cfg["raptor"]["source"])

    variant_states = {
        "original": [0, 1] if args.smoke_test else [0, 1, 9],
        "crossing_map": [0],
        "eq_direct": [0, 1] if args.smoke_test else list(range(17)),
        "eq_all": [0, 1] if args.smoke_test else list(range(17)),
        "vol_direct": [0, 1] if args.smoke_test else list(range(17)),
    }

    cpu_sets = [
        f"{args.cpu_offset + i * args.threads}-{args.cpu_offset + (i + 1) * args.threads - 1}"
        for i in range(args.workers)
    ]
    plan = []
    for variant in VARIANTS:
        for state in variant_states[variant]:
            plan.append({
                "name": f"{variant}/state{state:02d}",
                "variant": variant,
                "state": state,
                "slot": state,
                "workdir": str(root / "jobs" / variant / f"state{state:02d}"),
                "build": str(root / f"build-{variant}"),
                "source_path": str(snapshot),
                "model_in": make_model_in(cfg, state, radial_table),
            })
    for i, job in enumerate(plan):
        job["cpus"] = cpu_sets[i % args.workers]

    write_json(
        root / "plan.json",
        {
            "label": LABEL,
            "alpha": ALPHA,
            "omega": float(omega(ALPHA, cfg["shared"]["principal_n"])),
            "norm": NORM,
            "resolution": RESOLUTION,
            "eq_cos_cut": args.eq_cos_cut,
            "smoke_test": args.smoke_test,
            "raptor_commit": commit,
            "snapshot_path": str(snapshot),
            "radial_table_path": str(radial_table),
            "radial_table_sha256": sha256(radial_table),
            "workers": args.workers,
            "threads": args.threads,
            "cpu_sets": cpu_sets,
            "builds": builds,
            "jobs": [{k: v for k, v in j.items() if k != "model_in"} for j in plan],
        },
    )

    lanes = [plan[i::args.workers] for i in range(args.workers)]
    t_trace = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = [r for lane in pool.map(lambda lane: [run_one(j, args.threads) for j in lane], lanes) for r in lane]

    write_json(root / "runs.json", results)
    write_json(
        root / "timing.json",
        {
            "total_seconds": time.time() - t0,
            "raytracing_seconds": time.time() - t_trace,
            "job_count": len(results),
        },
    )
    print(f"COMPLETE {root} ({len(results)} jobs in {time.time() - t0:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
