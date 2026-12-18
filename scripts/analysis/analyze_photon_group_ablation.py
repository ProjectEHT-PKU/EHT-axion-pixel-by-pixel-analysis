"""Analyze the controlled single-snapshot four-photon-group ablation in RAPTOR.

Reads the private run produced by run_photon_group_ablation.py together with
the archived production m87-axion-v2 snapshot 2300 (alpha = 0.30, bc = 0.1)
Stokes cube, verifies exact reproduction of the production full-plasma run,
computes the exact RK4-geodesic analytic single-equatorial-crossing benchmark
A^(1)(x, y), and quantifies the incremental effects of:

  (1) Direct equatorial emission (eq_direct) vs exact analytic A^(1),
  (2) Strongly lensed higher-order crossings (eq_all vs eq_direct; full vs vol_direct),
  (3) Finite 3D GRMHD disk thickness (vol_direct vs eq_direct; full vs eq_all),
  (4) Finite 19 uas FWHM Gaussian beam smoothing (processed vs native).

Writes a self-contained JSON record, publication-quality vector PDF figure
(photon_groups.pdf) matching eht_axion.analysis.paper_figures styling, and
optional LaTeX macro definitions (--tex-output) + paper figures copy (--paper-dir).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402

from eht_axion.analysis.expected_signal import (  # noqa: E402
    _evpa,
    _integrate,
    _operator,
    fit_phase_dft,
    preprocess_frame,
)
from eht_axion.analysis.paper_figures import STYLE, grid, sky  # noqa: E402
from eht_axion.experiment import DEFAULT_PATH, analysis_geometry, read_experiment  # noqa: E402
from eht_axion.physics import omega  # noqa: E402

DEFAULT_PROD_DIR = Path(
    "/mnt/data/hc620/pi-web-container-data/home/canoziia/GRMHD_DATA/m87-axion-v2/raptor/images/res-100/alpha-0.30"
)
DEFAULT_RADIAL_TABLE = Path(
    "/mnt/data/hc620/pi-web-container-data/home/canoziia/GRMHD_DATA/m87-axion-v2/inputs/radial/result_a=0.9375_l1m1.txt"
)
DEFAULT_RESULTS_NPZ = Path(
    "/mnt/data/hc620/pi-web-container-data/home/canoziia/GRMHD_DATA/m87-axion-v2/analysis/constraints/results.npz"
)

LABEL = 2300
ALPHA = 0.30
NORM = 0.1
VARIANTS = ("eq_direct", "eq_all", "vol_direct", "full")
VARIANT_LABELS = {
    "eq_direct": "(1) Direct equatorial",
    "eq_all": "(1)+(2) Equatorial + lensed",
    "vol_direct": "(1)+(3) Direct 3D disk",
    "full": "(1)+(2)+(3) Full 3D GRMHD",
}
VARIANT_COLORS = {
    "eq_direct": "#0072B2",
    "eq_all": "#E69F00",
    "vol_direct": "#009E73",
    "full": "#D55E00",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_raptor_h5(job_dir: Path, slot: int, resolution: int = 100) -> np.ndarray:
    image = np.empty((resolution, resolution, 4), dtype=np.float64)
    nb = resolution // 10
    px, py = np.arange(100) // 10, np.arange(100) % 10
    with h5py.File(job_dir / f"output/img_data_{slot}.h5", "r") as src:
        names = [n for n in src if n[0] in "IQUV" and n[1:2].isdigit()]
        if len(names) != 4:
            raise RuntimeError(f"Expected 4 Stokes datasets in {job_dir}, found {names}")
        data = {n[0]: src[n][()] for n in names}
    for block in range(nb * nb):
        ox, oy = 10 * (block // nb), 10 * (block % nb)
        for ch, name in enumerate("IQUV"):
            image[ox + px, oy + py, ch] = data[name][block]
    if not np.isfinite(image).all():
        raise RuntimeError(f"Nonfinite Stokes image in {job_dir}")
    return image


def load_crossing_map(csv_path: Path, resolution: int = 100) -> dict[str, np.ndarray]:
    nb = resolution // 10
    n_cross = np.full((resolution, resolution), -1, dtype=np.int64)
    r_c0 = np.full((resolution, resolution), np.nan, dtype=np.float64)
    t_c0 = np.full((resolution, resolution), np.nan, dtype=np.float64)
    phi_c0 = np.full((resolution, resolution), np.nan, dtype=np.float64)
    seen = np.zeros((resolution, resolution), dtype=bool)
    with csv_path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            b = int(row["block"])
            p = int(row["pixel"])
            ox, oy = 10 * (b // nb), 10 * (b % nb)
            x, y = ox + p // 10, oy + p % 10
            if seen[x, y]:
                raise RuntimeError(f"Duplicate pixel ({x}, {y}) in {csv_path}")
            seen[x, y] = True
            n_cross[x, y] = int(row["n_cross"])
            r_c0[x, y] = float(row["r_c0"])
            t_c0[x, y] = float(row["t_c0"])
            phi_c0[x, y] = float(row["phi_c0"])
    if not seen.all():
        raise RuntimeError(f"Incomplete crossing map: {seen.sum()} / {seen.size} pixels")
    return {"n_cross": n_cross, "r_c0": r_c0, "t_c0": t_c0, "phi_c0": phi_c0}


def load_radial_profile(table_path: Path, alpha: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows = np.loadtxt(table_path, delimiter=",")
    alphas = np.unique(rows[:, 0])
    idx = np.argmin(np.abs(alphas - alpha))
    if abs(alphas[idx] - alpha) > 1e-12:
        raise ValueError(f"Alpha {alpha} not found in {table_path}")
    sel = rows[np.isclose(rows[:, 0], alphas[idx], atol=1e-12)]
    order = np.argsort(sel[:, 1])
    sel = sel[order]
    r = sel[:, 1]
    val = sel[:, 2]
    phase = sel[:, 3] if sel.shape[1] >= 4 else np.zeros_like(val)
    return r, val, phase


def analytic_first_crossing(
    cmap: dict[str, np.ndarray],
    table_path: Path,
    *,
    alpha: float,
    ax_omega: float,
    norm: float,
    spin: float,
) -> dict[str, np.ndarray]:
    """Exact single-equatorial-crossing prediction A^(1)(x, y) matching axion.c."""
    r_grid, val_grid, phase_grid = load_radial_profile(table_path, alpha)
    r = cmap["r_c0"]
    t = cmap["t_c0"]
    phi = cmap["phi_c0"]
    s = math.sqrt((1.0 - spin) * (1.0 + spin))
    rp, rm = 1.0 + s, 1.0 - s
    valid = np.isfinite(r) & (r > rp) & (r >= r_grid[0]) & (r <= r_grid[-1])
    radial = np.full_like(r, np.nan)
    reg_phase = np.full_like(r, np.nan)
    radial[valid] = np.interp(r[valid], r_grid, val_grid)
    reg_phase[valid] = np.interp(r[valid], r_grid, phase_grid)
    window = np.where(valid, np.exp(-np.power(np.where(valid, r, 1.0) / 25.0, 15.0)), np.nan)
    amp = np.where(valid, norm / (2.0 * np.pi) * radial * window, np.nan)
    # Forward delta_chi = A(cam) - A(emit) = -A(emit) = amp * cos(angle + pi)
    angle0 = np.where(
        valid,
        -phi + (1022.0 + t) * ax_omega - 2.0 * ax_omega * np.log(np.where(valid, r - rm, 1.0)) - reg_phase + np.pi,
        np.nan,
    )
    phase = np.where(valid & (amp > 0), (angle0 + np.pi) % (2.0 * np.pi) - np.pi, np.nan)
    return {"amplitude": amp, "phase": phase, "complex": np.where(valid, amp * np.exp(1j * phase), np.nan + 0j)}


def flux90(weight: np.ndarray) -> np.ndarray:
    w = np.asarray(weight, dtype=np.float64).ravel()
    order = np.argsort(-w, kind="stable")
    n = int(np.searchsorted(np.cumsum(w[order]), 0.9 * w.sum())) + 1
    mask = np.zeros(w.size, dtype=bool)
    mask[order[:n]] = True
    return mask.reshape(weight.shape)


def complex_from_fit(fit: np.ndarray) -> np.ndarray:
    amp = fit[..., 0]
    phi = fit[..., 1]
    out = np.full(amp.shape, np.nan + 0j, dtype=np.complex128)
    valid = np.isfinite(amp) & np.isfinite(phi)
    out[valid] = amp[valid] * np.exp(1j * phi[valid])
    zero = np.isfinite(amp) & (amp == 0.0)
    out[zero] = 0.0 + 0.0j
    return out


def compare_pair(num: np.ndarray, den: np.ndarray, weight: np.ndarray, mask: np.ndarray | None = None) -> dict:
    valid = np.isfinite(num) & np.isfinite(den) & np.isfinite(weight) & (weight > 0)
    if mask is not None:
        valid &= mask
    if not np.any(valid):
        return {"pixel_count": 0}
    w = weight[valid]
    zn, zd = num[valid], den[valid]
    an, ad = np.abs(zn), np.abs(zd)
    denom_mean = float(np.sum(w * ad))
    denom_rms = float(np.sqrt(np.sum(w * ad**2)))
    ratio_px = np.divide(an, ad, out=np.full_like(an, np.nan), where=ad > 1e-12)
    fin = np.isfinite(ratio_px)
    return {
        "pixel_count": int(valid.sum()),
        "weighted_mean_num_rad": float(np.sum(w * an) / np.sum(w)),
        "weighted_mean_den_rad": float(denom_mean / np.sum(w)),
        "weighted_amplitude_ratio": float(np.sum(w * an) / denom_mean) if denom_mean > 0 else float("nan"),
        "weighted_complex_rel_diff": float(np.sqrt(np.sum(w * np.abs(zn - zd) ** 2)) / denom_rms)
        if denom_rms > 0
        else float("nan"),
        "weighted_amplitude_rel_diff": float(np.sqrt(np.sum(w * (an - ad) ** 2)) / denom_rms)
        if denom_rms > 0
        else float("nan"),
        "median_pixel_ratio": float(np.nanmedian(ratio_px[fin])) if np.any(fin) else float("nan"),
        "pixel_ratio_quantiles_10_50_90": [float(q) for q in np.quantile(ratio_px[fin], [0.10, 0.50, 0.90])]
        if np.any(fin)
        else [float("nan")] * 3,
    }


def compare_complex_vector(z1: np.ndarray, z2: np.ndarray) -> dict:
    """Compare two complex response vectors on the resolved ring or Slepian modes."""
    ok = np.isfinite(z1) & np.isfinite(z2)
    a, b = z1[ok], z2[ok]
    if a.size == 0:
        return {"count": 0}
    inner = np.vdot(b, a)
    n1, n2 = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    corr = float(np.abs(inner) / (n1 * n2)) if (n1 > 0 and n2 > 0) else float("nan")
    dphi0_deg = float(np.degrees(np.angle(inner))) if (n1 > 0 and n2 > 0) else float("nan")
    mean_a, mean_b = float(np.mean(np.abs(a))), float(np.mean(np.abs(b)))
    return {
        "count": int(a.size),
        "mean_amplitude_ratio": mean_a / mean_b if mean_b > 0 else float("nan"),
        "l2_norm_ratio": n1 / n2 if n2 > 0 else float("nan"),
        "complex_correlation": corr,
        "global_phase_offset_deg": dphi0_deg,
        "complex_rel_diff": float(np.linalg.norm(a - b) / n2) if n2 > 0 else float("nan"),
        "phase_aligned_rel_diff": float(np.linalg.norm(a * np.exp(-1j * np.angle(inner)) - b) / n2)
        if (n1 > 0 and n2 > 0)
        else float("nan"),
    }


def make_figure(
    out_dir: Path,
    *,
    aperture_native: dict[str, np.ndarray],
    aperture_smooth: dict[str, np.ndarray],
    proc_amp: dict[str, np.ndarray],
    mask_proc: np.ndarray,
    mask_518: np.ndarray,
    fov_uas: float,
) -> dict:
    plt.rcParams.update(STYLE)
    fig = plt.figure(figsize=(6.8, 4.95), layout="constrained")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.25], hspace=0.12, wspace=0.08)

    # Top row (spanning all 3 columns): 10-deg aperture amplitude profiles
    ax0 = fig.add_subplot(gs[0, :])
    pa = np.arange(360)
    # Dashed reference: native full 3D GRMHD (before 19 uas beam)
    ax0.plot(
        pa,
        np.degrees(np.abs(aperture_native["full"])),
        color=VARIANT_COLORS["full"],
        linestyle="--",
        linewidth=0.95,
        alpha=0.70,
        label="Full 3D GRMHD (native, unsmoothed)",
    )
    for name in VARIANTS:
        ax0.plot(
            pa,
            np.degrees(np.abs(aperture_smooth[name])),
            color=VARIANT_COLORS[name],
            linestyle="-",
            linewidth=1.35,
            label=VARIANT_LABELS[name] + r" ($19\,\mu{\rm as}$)",
        )
    # Note the localized polarization-cancellation spike of the thin-disk (1)+(2) curve
    eq_all_deg = np.degrees(np.abs(aperture_smooth["eq_all"]))
    peak_pa = int(np.argmax(eq_all_deg))
    peak_val = float(eq_all_deg[peak_pa])
    ylim_top = 0.95
    if peak_val > ylim_top:
        ax0.annotate(
            f"(1)+(2) $|P|$ cancellation\nspike ({peak_val:.1f}° at {peak_pa}°)",
            xy=(peak_pa - 1, ylim_top - 0.02),
            xytext=(210, 0.73),
            fontsize=7.0,
            color="#9A6700",
            arrowprops={"arrowstyle": "->", "color": "#9A6700", "lw": 0.9},
        )
    ax0.set(
        xlabel="Position angle (deg, E of N)",
        ylabel=r"EVPA amplitude $\mathcal{A}$ (deg)",
        xlim=(0, 359),
        ylim=(0.0, ylim_top),
        title=r"(a) $10^\circ$ azimuthal aperture response (snapshot 2300, $\alpha=0.30$, $bc=0.1$)",
    )
    ax0.set_xticks([0, 60, 120, 180, 240, 300, 360])
    grid(ax0)
    ax0.legend(loc="lower center", ncol=3, frameon=True, framealpha=0.92, fontsize=6.4, handlelength=1.4, columnspacing=1.0)

    # Bottom row: three equal-scale 19 uas sky maps showing robustness across the bright ring
    # (b) Lensed photons: full / (1)+(3)
    # (c) Disk thickness (direct half-orbit): (1)+(3) / (1)
    # (d) Combined 3D GRMHD vs direct equatorial: full / (1)
    ratio_lp = np.divide(
        proc_amp["full"],
        proc_amp["vol_direct"],
        out=np.full_like(proc_amp["full"], np.nan),
        where=mask_proc & (proc_amp["vol_direct"] > 1e-12),
    )
    ratio_th = np.divide(
        proc_amp["vol_direct"],
        proc_amp["eq_direct"],
        out=np.full_like(proc_amp["full"], np.nan),
        where=mask_proc & (proc_amp["eq_direct"] > 1e-12),
    )
    ratio_tot = np.divide(
        proc_amp["full"],
        proc_amp["eq_direct"],
        out=np.full_like(proc_amp["full"], np.nan),
        where=mask_proc & (proc_amp["eq_direct"] > 1e-12),
    )
    vals = np.concatenate([
        ratio_lp[np.isfinite(ratio_lp)],
        ratio_th[np.isfinite(ratio_th)],
        ratio_tot[np.isfinite(ratio_tot)],
    ])
    half = 0.50  # clean symmetric scale [0.5, 1.5]
    norm = TwoSlopeNorm(vmin=1.0 - half, vcenter=1.0, vmax=1.0 + half)

    # Pixel centers for contour overlay of the 518-pixel EHT analysis ring
    n_side = mask_518.shape[0]
    pix = fov_uas / n_side
    centers = -fov_uas / 2.0 + (np.arange(n_side) + 0.5) * pix
    xx, yy = np.meshgrid(-centers, centers, indexing="xy")

    panels = [
        (0, ratio_lp, "(b) Lensed photons (group 2)\nfull / (1)+(3)"),
        (1, ratio_th, "(c) Disk thickness (group 3)\n(1)+(3) / (1)"),
        (2, ratio_tot, "(d) Full 3D vs direct equatorial\nfull / (1)"),
    ]
    map_axes = []
    im_last = None
    for col, arr, title in panels:
        ax = fig.add_subplot(gs[1, col])
        im_last = sky(ax, np.ma.masked_where(~mask_proc, arr), fov_uas, cmap="coolwarm", norm=norm)
        ax.contour(xx, yy, mask_518.T.astype(float), levels=[0.5], colors=["k"], linewidths=0.75, linestyles="--")
        ax.set(title=title)
        if col == 0:
            ax.set_ylabel(r"North offset ($\mu$as)")
        else:
            ax.set_ylabel("")
            ax.set_yticklabels([])
        map_axes.append(ax)

    cb = fig.colorbar(
        im_last,
        ax=map_axes,
        orientation="horizontal",
        fraction=0.065,
        pad=0.06,
        aspect=36,
        extend="both",
    )
    cb.set_label(r"$19\,\mu{\rm as}$ EVPA response amplitude ratio", fontsize=8)
    cb.ax.tick_params(labelsize=8)
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
        cb.solids.set_edgecolor("face")

    pdf_path = out_dir / "photon_groups.pdf"
    png_path = out_dir / "photon_groups.png"
    fig.savefig(
        pdf_path,
        metadata={
            "Title": "Controlled four-photon-group ablation (snapshot 2300, alpha=0.30)",
            "Creator": "scripts/analysis/analyze_photon_group_ablation.py",
            "Producer": None,
            "CreationDate": None,
            "ModDate": None,
        },
    )
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return {
        "pdf": str(pdf_path),
        "png": str(png_path),
        "map_colour_limits": [1.0 - half, 1.0 + half],
        "map_clipped_pixel_fraction": float(np.mean(np.abs(vals - 1.0) > half)),
        "thin_disk_cancellation_spike_pa_deg": peak_pa,
        "thin_disk_cancellation_spike_amp_deg": peak_val,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--production-dir", type=Path, default=DEFAULT_PROD_DIR)
    parser.add_argument("--radial-table", type=Path, default=DEFAULT_RADIAL_TABLE)
    parser.add_argument("--results-npz", type=Path, default=DEFAULT_RESULTS_NPZ)
    parser.add_argument("--config", type=Path, default=DEFAULT_PATH)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--paper-dir", type=Path, default=None)
    parser.add_argument("--tex-output", type=Path, default=None)
    args = parser.parse_args(argv)

    cfg = read_experiment(args.config)
    geom = analysis_geometry(cfg)
    out_dir = args.out if args.out is not None else (args.run_root / "analysis")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load production full snapshot 2300 (index verified via generated.json)
    gen = json.loads((args.production_dir / "generated.json").read_text())
    labels = gen["snapshot_labels"]
    if LABEL not in labels:
        raise RuntimeError(f"Snapshot {LABEL} not in {args.production_dir}/generated.json")
    t_idx = labels.index(LABEL)
    stokes_all = np.load(args.production_dir / "stokes.npy", mmap_mode="r")
    full_cube = np.array(stokes_all[t_idx], dtype=np.float64)  # (17, 100, 100, 4)

    # 2. Verify unmodified original rebuild reproduces production cube
    verification = {}
    for s in (0, 1, 9):
        orig_job = args.run_root / f"jobs/original/state{s:02d}"
        if orig_job.exists():
            img = read_raptor_h5(orig_job, s)
            ref = full_cube[s]
            max_rel = float(np.max(np.abs(img - ref)) / np.max(np.abs(ref)))
            verification[f"state{s:02d}_max_rel_diff"] = max_rel
            if max_rel > 1e-10:
                raise RuntimeError(f"Original rebuild mismatch on state {s}: {max_rel}")

    # 3. Load variant 17-state cubes
    cubes: dict[str, np.ndarray] = {"full": full_cube}
    for name in ("eq_direct", "eq_all", "vol_direct"):
        cubes[name] = np.stack([read_raptor_h5(args.run_root / f"jobs/{name}/state{s:02d}", s) for s in range(17)])

    # 4. Load RK4 geodesic first-crossing map & compute exact analytic A^(1)
    cmap = load_crossing_map(args.run_root / "jobs/crossing_map/state00/first_crossing.csv")
    ax_omega = float(omega(ALPHA, cfg["shared"]["principal_n"]))
    analytic = analytic_first_crossing(
        cmap,
        args.radial_table,
        alpha=ALPHA,
        ax_omega=ax_omega,
        norm=NORM,
        spin=float(cfg["raptor"]["fluid_spin"]),
    )

    # 5. Native 100x100 camera-grid responses (no smoothing, no resampling)
    native_cam: dict[str, np.ndarray] = {}
    native_cam_weight: dict[str, np.ndarray] = {}
    for name in VARIANTS:
        fit = fit_phase_dft(_evpa(cubes[name][1:]))
        native_cam[name] = complex_from_fit(fit)
        native_cam_weight[name] = np.hypot(cubes[name][0, :, :, 1], cubes[name][0, :, :, 2])

    mask_cam_full90 = flux90(native_cam_weight["full"])
    mask_cam_eq90 = flux90(native_cam_weight["eq_direct"])
    mask_cam_lp = cmap["n_cross"] >= 2
    mask_cam_direct = cmap["n_cross"] == 1
    mask_cam_r9 = np.isfinite(cmap["r_c0"]) & (cmap["r_c0"] >= 8.0) & (cmap["r_c0"] <= 10.0)

    # 6. Sky-aligned native (sigma=0) and 19 uas beam-smoothed (Group 4) frames on 64x64 120 uas grid
    prep_smooth = dict(geom["image_preprocess"])
    prep_native = dict(prep_smooth, sigma=0.0)
    ap_cfg = geom["aperturefit"]
    ap_op = _operator(
        prep_smooth["final_shape"],
        ap_cfg["fov"],
        ap_cfg["radial_max"],
        ap_cfg["window_degrees"],
        ap_cfg["angular_bins"],
    )

    sky_native: dict[str, np.ndarray] = {}
    sky_smooth: dict[str, np.ndarray] = {}
    ap_native: dict[str, np.ndarray] = {}
    ap_smooth: dict[str, np.ndarray] = {}
    w_sky_native: dict[str, np.ndarray] = {}
    w_sky_smooth: dict[str, np.ndarray] = {}
    no_axion_summary = {}

    for name in VARIANTS:
        frames_nat = np.stack([preprocess_frame(cubes[name][s], **prep_native) for s in range(17)])
        frames_sm = np.stack([preprocess_frame(cubes[name][s], **prep_smooth) for s in range(17)])
        w_sky_native[name] = np.hypot(frames_nat[0, :, :, 1], frames_nat[0, :, :, 2])
        w_sky_smooth[name] = np.hypot(frames_sm[0, :, :, 1], frames_sm[0, :, :, 2])
        sky_native[name] = complex_from_fit(fit_phase_dft(_evpa(frames_nat[1:])))
        sky_smooth[name] = complex_from_fit(fit_phase_dft(_evpa(frames_sm[1:])))
        ap_native[name] = complex_from_fit(fit_phase_dft(_integrate(frames_nat[1:], ap_op)))
        ap_smooth[name] = complex_from_fit(fit_phase_dft(_integrate(frames_sm[1:], ap_op)))
        i_tot = float(np.sum(cubes[name][0, :, :, 0]))
        p_tot = float(np.sum(native_cam_weight[name]))
        no_axion_summary[name] = {
            "total_I_relative_to_full": float(i_tot / np.sum(cubes["full"][0, :, :, 0])),
            "total_P_relative_to_full": float(p_tot / np.sum(native_cam_weight["full"])),
            "mean_linear_pol_fraction": float(p_tot / i_tot) if i_tot > 0 else float("nan"),
        }

    mask_sky_nat90 = flux90(w_sky_native["full"])
    mask_sky_sm90 = flux90(w_sky_smooth["full"])
    ap_w_ones = np.ones(360, dtype=np.float64)

    # 6b. Exact 518 resolved bright-ring pixels and 11 Slepian bandlimited modes
    res_npz = np.load(args.results_npz)
    sel_518 = res_npz["observations/slepian_h3/selected_indices"]
    slepian_basis = res_npz["observations/slepian_h3/basis"]  # (518, 11)
    mask_518 = np.zeros((64, 64), dtype=bool)
    mask_518.ravel()[sel_518] = True
    ring_518 = {v: sky_smooth[v].ravel()[sel_518] for v in VARIANTS}
    slepian_11 = {v: slepian_basis.T @ ring_518[v] for v in VARIANTS}

    # 7. Structured quantitative comparisons
    comparisons = {
        "native_camera_100x100": {
            "eq_direct_vs_analytic_on_eq90": compare_pair(
                native_cam["eq_direct"], analytic["complex"], native_cam_weight["eq_direct"], mask_cam_eq90
            ),
            "eq_direct_vs_analytic_on_full90": compare_pair(
                native_cam["eq_direct"], analytic["complex"], native_cam_weight["full"], mask_cam_full90
            ),
            "lensed_photons_thin_disk_all_full90": compare_pair(
                native_cam["eq_all"], native_cam["eq_direct"], native_cam_weight["full"], mask_cam_full90
            ),
            "lensed_photons_thin_disk_on_photon_ring_ncross_ge2": compare_pair(
                native_cam["eq_all"], native_cam["eq_direct"], native_cam_weight["full"], mask_cam_full90 & mask_cam_lp
            ),
            "lensed_photons_thin_disk_on_direct_only_ncross_eq1": compare_pair(
                native_cam["eq_all"], native_cam["eq_direct"], native_cam_weight["full"], mask_cam_full90 & mask_cam_direct
            ),
            "lensed_photons_full3d_all_full90": compare_pair(
                native_cam["full"], native_cam["vol_direct"], native_cam_weight["full"], mask_cam_full90
            ),
            "lensed_photons_full3d_on_photon_ring_ncross_ge2": compare_pair(
                native_cam["full"], native_cam["vol_direct"], native_cam_weight["full"], mask_cam_full90 & mask_cam_lp
            ),
            "lensed_photons_full3d_on_direct_only_ncross_eq1": compare_pair(
                native_cam["full"], native_cam["vol_direct"], native_cam_weight["full"], mask_cam_full90 & mask_cam_direct
            ),
            "disk_thickness_no_lp_full90": compare_pair(
                native_cam["vol_direct"], native_cam["eq_direct"], native_cam_weight["full"], mask_cam_full90
            ),
            "disk_thickness_with_lp_full90": compare_pair(
                native_cam["full"], native_cam["eq_all"], native_cam_weight["full"], mask_cam_full90
            ),
            "full_vs_eq_direct_full90": compare_pair(
                native_cam["full"], native_cam["eq_direct"], native_cam_weight["full"], mask_cam_full90
            ),
            "full_vs_analytic_full90": compare_pair(
                native_cam["full"], analytic["complex"], native_cam_weight["full"], mask_cam_full90
            ),
            "full_vs_analytic_on_r9_ring": compare_pair(
                native_cam["full"], analytic["complex"], native_cam_weight["full"], mask_cam_r9
            ),
            "eq_direct_vs_analytic_on_r9_ring": compare_pair(
                native_cam["eq_direct"], analytic["complex"], native_cam_weight["eq_direct"], mask_cam_r9
            ),
        },
        "processed_19uas_64x64": {
            "lensed_photons_thin_disk": compare_pair(
                sky_smooth["eq_all"], sky_smooth["eq_direct"], w_sky_smooth["full"], mask_sky_sm90
            ),
            "lensed_photons_full3d": compare_pair(
                sky_smooth["full"], sky_smooth["vol_direct"], w_sky_smooth["full"], mask_sky_sm90
            ),
            "disk_thickness_no_lp": compare_pair(
                sky_smooth["vol_direct"], sky_smooth["eq_direct"], w_sky_smooth["full"], mask_sky_sm90
            ),
            "disk_thickness_with_lp": compare_pair(
                sky_smooth["full"], sky_smooth["eq_all"], w_sky_smooth["full"], mask_sky_sm90
            ),
            "full_vs_eq_direct": compare_pair(
                sky_smooth["full"], sky_smooth["eq_direct"], w_sky_smooth["full"], mask_sky_sm90
            ),
        },
        "beam_smoothing_19uas_vs_native_sky64": {
            name: compare_pair(sky_smooth[name], sky_native[name], w_sky_smooth["full"], mask_sky_sm90)
            for name in VARIANTS
        },
        "aperture_10deg_native": {
            "lensed_photons_thin_disk": compare_pair(ap_native["eq_all"], ap_native["eq_direct"], ap_w_ones),
            "lensed_photons_full3d": compare_pair(ap_native["full"], ap_native["vol_direct"], ap_w_ones),
            "disk_thickness_no_lp": compare_pair(ap_native["vol_direct"], ap_native["eq_direct"], ap_w_ones),
            "disk_thickness_with_lp": compare_pair(ap_native["full"], ap_native["eq_all"], ap_w_ones),
            "full_vs_eq_direct": compare_pair(ap_native["full"], ap_native["eq_direct"], ap_w_ones),
        },
        "aperture_10deg_19uas": {
            "lensed_photons_thin_disk": compare_pair(ap_smooth["eq_all"], ap_smooth["eq_direct"], ap_w_ones),
            "lensed_photons_full3d": compare_pair(ap_smooth["full"], ap_smooth["vol_direct"], ap_w_ones),
            "disk_thickness_no_lp": compare_pair(ap_smooth["vol_direct"], ap_smooth["eq_direct"], ap_w_ones),
            "disk_thickness_with_lp": compare_pair(ap_smooth["full"], ap_smooth["eq_all"], ap_w_ones),
            "full_vs_eq_direct": compare_pair(ap_smooth["full"], ap_smooth["eq_direct"], ap_w_ones),
            "beam_smoothing_on_full": compare_pair(ap_smooth["full"], ap_native["full"], ap_w_ones),
            "beam_smoothing_on_eq_direct": compare_pair(ap_smooth["eq_direct"], ap_native["eq_direct"], ap_w_ones),
            "full_19uas_vs_eq_direct_native": compare_pair(ap_smooth["full"], ap_native["eq_direct"], ap_w_ones),
        },
        "resolved_ring_518_pixels_19uas": {
            "lensed_photons_full3d": compare_complex_vector(ring_518["full"], ring_518["vol_direct"]),
            "disk_thickness_no_lp": compare_complex_vector(ring_518["vol_direct"], ring_518["eq_direct"]),
            "disk_thickness_with_lp": compare_complex_vector(ring_518["full"], ring_518["eq_all"]),
            "full_vs_eq_direct": compare_complex_vector(ring_518["full"], ring_518["eq_direct"]),
        },
        "slepian_11_modes_19uas": {
            "lensed_photons_full3d": compare_complex_vector(slepian_11["full"], slepian_11["vol_direct"]),
            "disk_thickness_no_lp": compare_complex_vector(slepian_11["vol_direct"], slepian_11["eq_direct"]),
            "disk_thickness_with_lp": compare_complex_vector(slepian_11["full"], slepian_11["eq_all"]),
            "full_vs_eq_direct": compare_complex_vector(slepian_11["full"], slepian_11["eq_direct"]),
        },
    }

    fig_meta = make_figure(
        out_dir,
        aperture_native=ap_native,
        aperture_smooth=ap_smooth,
        proc_amp={k: np.abs(v) for k, v in sky_smooth.items()},
        mask_proc=mask_sky_sm90,
        mask_518=mask_518,
        fov_uas=float(geom["metadata"]["final_fov_uas"]),
    )

    plan_path = args.run_root / "plan.json"
    plan = json.loads(plan_path.read_text()) if plan_path.exists() else {}
    result = {
        "label": LABEL,
        "alpha": ALPHA,
        "omega": ax_omega,
        "norm": NORM,
        "eq_cos_cut": plan.get("eq_cos_cut"),
        "raptor_commit": plan.get("raptor_commit"),
        "verification": verification,
        "crossing_counts_100x100": {
            "n_cross_0": int(np.sum(cmap["n_cross"] == 0)),
            "n_cross_1": int(np.sum(cmap["n_cross"] == 1)),
            "n_cross_ge2": int(np.sum(cmap["n_cross"] >= 2)),
            "full90_total_pixels": int(mask_cam_full90.sum()),
            "full90_ncross_ge2_pixels": int((mask_cam_full90 & mask_cam_lp).sum()),
            "full90_ncross_eq1_pixels": int((mask_cam_full90 & mask_cam_direct).sum()),
            "full90_ncross_ge2_pol_flux_fraction": float(
                native_cam_weight["full"][mask_cam_full90 & mask_cam_lp].sum()
                / native_cam_weight["full"][mask_cam_full90].sum()
            ),
        },
        "no_axion_summary": no_axion_summary,
        "comparisons": comparisons,
        "aperture_profiles": {
            "position_angle_deg": list(range(360)),
            **{
                name: {
                    "native_amplitude_rad": [float(v) for v in np.abs(ap_native[name])],
                    "smooth_amplitude_rad": [float(v) for v in np.abs(ap_smooth[name])],
                }
                for name in VARIANTS
            },
        },
        "figure": fig_meta,
    }

    json_path = out_dir / "photon_groups.json"
    json_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

    if args.paper_dir is not None:
        (args.paper_dir / "data").mkdir(parents=True, exist_ok=True)
        for src, dst in (
            (out_dir / "photon_groups.pdf", args.paper_dir / "photon_groups.pdf"),
            (json_path, args.paper_dir / "data/photon_groups.json"),
        ):
            dst.write_bytes(src.read_bytes())

    if args.tex_output is not None:
        c_cam = comparisons["native_camera_100x100"]
        c_518 = comparisons["resolved_ring_518_pixels_19uas"]
        c_slp = comparisons["slepian_11_modes_19uas"]
        c_ap = comparisons["aperture_10deg_19uas"]
        macros = [
            "% Auto-generated by scripts/analysis/analyze_photon_group_ablation.py",
            f"\\newcommand{{\\PgEqVsAnalyticRatio}}{{{c_cam['eq_direct_vs_analytic_on_eq90']['weighted_amplitude_ratio']:.3f}}}",
            f"\\newcommand{{\\PgEqVsAnalyticRelPct}}{{{100.0 * c_cam['eq_direct_vs_analytic_on_eq90']['weighted_complex_rel_diff']:.1f}}}",
            f"\\newcommand{{\\PgLpNativeRingRelPct}}{{{100.0 * c_cam['lensed_photons_full3d_on_photon_ring_ncross_ge2']['weighted_complex_rel_diff']:.1f}}}",
            f"\\newcommand{{\\PgRingLpAmpRatio}}{{{c_518['lensed_photons_full3d']['mean_amplitude_ratio']:.3f}}}",
            f"\\newcommand{{\\PgRingLpCorrPct}}{{{100.0 * c_518['lensed_photons_full3d']['complex_correlation']:.1f}}}",
            f"\\newcommand{{\\PgRingThickAmpRatio}}{{{c_518['disk_thickness_no_lp']['mean_amplitude_ratio']:.3f}}}",
            f"\\newcommand{{\\PgRingThickCorrPct}}{{{100.0 * c_518['disk_thickness_no_lp']['complex_correlation']:.1f}}}",
            f"\\newcommand{{\\PgRingFullVsEqAmpRatio}}{{{c_518['full_vs_eq_direct']['mean_amplitude_ratio']:.3f}}}",
            f"\\newcommand{{\\PgRingFullVsEqCorrPct}}{{{100.0 * c_518['full_vs_eq_direct']['complex_correlation']:.1f}}}",
            f"\\newcommand{{\\PgSlepianLpCorrPct}}{{{100.0 * c_slp['lensed_photons_full3d']['complex_correlation']:.1f}}}",
            f"\\newcommand{{\\PgSlepianFullVsEqCorrPct}}{{{100.0 * c_slp['full_vs_eq_direct']['complex_correlation']:.1f}}}",
            f"\\newcommand{{\\PgApFullVsEqRatio}}{{{c_ap['full_vs_eq_direct']['weighted_amplitude_ratio']:.3f}}}",
        ]
        args.tex_output.parent.mkdir(parents=True, exist_ok=True)
        args.tex_output.write_text("\n".join(macros) + "\n")

    print(
        json.dumps(
            {
                "verification": verification,
                "crossing_counts": result["crossing_counts_100x100"],
                "no_axion_summary": no_axion_summary,
                "native_camera": {
                    k: {
                        "ratio": round(v["weighted_amplitude_ratio"], 4),
                        "rel_diff": round(v["weighted_complex_rel_diff"], 4),
                        "n": v["pixel_count"],
                    }
                    for k, v in comparisons["native_camera_100x100"].items()
                },
                "processed_19uas": {
                    k: {
                        "ratio": round(v["weighted_amplitude_ratio"], 4),
                        "rel_diff": round(v["weighted_complex_rel_diff"], 4),
                    }
                    for k, v in comparisons["processed_19uas_64x64"].items()
                },
                "aperture_19uas": {
                    k: {
                        "ratio": round(v["weighted_amplitude_ratio"], 4),
                        "rel_diff": round(v["weighted_complex_rel_diff"], 4),
                    }
                    for k, v in comparisons["aperture_10deg_19uas"].items()
                },
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
