#!/usr/bin/env python3
"""Independent robustness study: evolving GRMHD response mixture on Slepian H3.

Evaluates the Evolving (124-window, exact piecewise-linear exposure integration)
complex response mixture across all configured alpha values under the exact
production Slepian H3 + Matern-5/2 covariance and data. Also compares
mean-template averaging conventions (production lifted phase, standard circular
phase, and complex response mean), computes effective sample size N_eff(c_95),
and runs disjoint first-half / second-half time-stability splits. Optionally
writes LaTeX \\Mix... macros (--tex-output). Does not modify production stages.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import numpy as np

from eht_axion.analysis.expected_signal import _operator, alpha_responses
from eht_axion.analysis.model import cloud_amplitude_scaling
from eht_axion.analysis.response_mixture import (
    build_modal_complex_templates,
    evaluate_response_mixture,
)
from eht_axion.analysis.response_sampling import response_days, valid_window_starts
from eht_axion.environment import add_data_root_option, fill_defaults
from eht_axion.experiment import DEFAULT_PATH, analysis_geometry, physical_scale, read_experiment
from eht_axion.physics import omega
from eht_axion.raptor.layout import image_cube


def _single_template_daily(modal_coeff_1d, epoch_hours, omega_rad_per_hr, exposure_hours):
    """Build (1, 4, M) daily complex envelope for a single fixed modal template."""
    epochs = np.asarray(epoch_hours, dtype=float)
    factor = np.exp(1j * omega_rad_per_hr * epochs) * np.sinc(
        omega_rad_per_hr * exposure_hours / (2.0 * np.pi)
    )
    return modal_coeff_1d[None, None, :] * factor[None, :, None]


def _write_summary_figure(out_pdf: Path, rows: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    alphas = np.array([r["alpha"] for r in rows], dtype=float)
    e_pct = np.array([r["evolving_shift_pct"] for r in rows], dtype=float)
    c_pct = np.array([r["complex_mean_shift_pct"] for r in rows], dtype=float)
    p_pct = np.array([r["paper_circular_shift_pct"] for r in rows], dtype=float)
    e_ess = np.array([r["evolving_ess_fraction"] for r in rows], dtype=float)
    e_h1 = np.array([r["evolving_half1_shift_pct"] for r in rows], dtype=float)
    e_h2 = np.array([r["evolving_half2_shift_pct"] for r in rows], dtype=float)

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2), layout="constrained")

    ax = axes[0]
    ax.axhline(0.0, color=".5", lw=0.8)
    ax.plot(alphas, e_pct, "s-", color="#0072B2", label="Evolving mixture (124 windows)")
    ax.plot(alphas, c_pct, "^--", color="#009E73", label="Complex response mean")
    ax.plot(alphas, p_pct, "o:", color="#D55E00", label="Circular phase mean")
    ax.set(
        xlabel=r"$\alpha$",
        ylabel=r"$\Delta c_{95} / c_{95}^{\rm mean}$ (%)",
        title="(a) Shift vs. mean template",
    )
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1]
    ax.plot(alphas, e_ess * 100.0, "s-", color="#0072B2", label="Evolving (124 windows)")
    ax.set(
        xlabel=r"$\alpha$",
        ylabel=r"$N_{\rm eff}(c_{95}) / N_{\rm win}$ (%)",
        ylim=(0, 105),
        title=r"(b) Effective state fraction at $c_{95}$",
    )
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[2]
    ax.axhline(0.0, color=".5", lw=0.8)
    ax.plot(alphas, e_pct, "s-", color="#0072B2", label="Evolving (full, 124 windows)")
    ax.plot(alphas, e_h1, "o--", color="#CC79A7", label="First half (53 windows)")
    ax.plot(alphas, e_h2, "v:", color="#E69F00", label="Second half (54 windows)")
    ax.set(
        xlabel=r"$\alpha$",
        ylabel=r"$\Delta c_{95} / c_{95}^{\rm mean}$ (%)",
        title="(c) Disjoint half-series stability",
    )
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)


def format_tex_macros(summary: dict) -> str:
    """Format evolving-mixture diagnostics as LaTeX \\newcommand{\\Mix...} macros."""
    rows = summary["rows"]
    low_rows = [r for r in rows if r["alpha"] <= 0.35 + 1e-9]
    r30 = summary["by_alpha"]["0.30"]
    r40 = summary["by_alpha"]["0.40"]
    r44 = summary["by_alpha"]["0.44"]
    low_ev_min = min(r["evolving_shift_pct"] for r in low_rows)
    low_ev_max = max(r["evolving_shift_pct"] for r in low_rows)
    low_avg_max = max(
        max(abs(r["paper_circular_shift_pct"]), abs(r["complex_mean_shift_pct"])) for r in low_rows
    )
    low_ess_min = min(r["evolving_ess_at_c95"] for r in low_rows)
    low_ess_max = max(r["evolving_ess_at_c95"] for r in low_rows)
    macros = [
        ("MixEvolvingWindows", f"{r30['evolving_states']}"),
        ("MixEvolvingHalfOneWindows", f"{r30['evolving_half1_windows']}"),
        ("MixEvolvingHalfTwoWindows", f"{r30['evolving_half2_windows']}"),
        ("MixEvolvingLowShiftMinPct", f"{low_ev_min:+.1f}"),
        ("MixEvolvingLowShiftMaxPct", f"{low_ev_max:+.1f}"),
        ("MixEvolvingLowEssMin", f"{round(low_ess_min)}"),
        ("MixEvolvingLowEssMax", f"{round(low_ess_max)}"),
        ("MixEvolvingAlphaThirty", f"{r30['c95_evolving']:.2f}"),
        ("MixEvolvingAlphaThirtyShiftPct", f"{r30['evolving_shift_pct']:+.1f}"),
        ("MixEvolvingAlphaForty", f"{r40['c95_evolving']:.3f}"),
        ("MixEvolvingAlphaFortyShiftPct", f"{r40['evolving_shift_pct']:+.1f}"),
        ("MixEvolvingAlphaFortyEss", f"{round(r40['evolving_ess_at_c95'])}"),
        ("MixEvolvingAlphaFortyFour", f"{r44['c95_evolving']:.3f}"),
        ("MixEvolvingAlphaFortyFourShiftPct", f"{r44['evolving_shift_pct']:+.1f}"),
        ("MixEvolvingAlphaFortyFourEss", f"{round(r44['evolving_ess_at_c95'])}"),
        ("MixAvgLowMaxPct", f"{low_avg_max:.1f}"),
        ("MixCircAlphaFortyShiftPct", f"{r40['paper_circular_shift_pct']:+.1f}"),
        ("MixCircAlphaFortyFourShiftPct", f"{r44['paper_circular_shift_pct']:+.1f}"),
        ("MixCompAlphaFortyShiftPct", f"{r40['complex_mean_shift_pct']:+.1f}"),
        ("MixCompAlphaFortyFourShiftPct", f"{r44['complex_mean_shift_pct']:+.1f}"),
    ]
    lines = ["% Auto-generated by scripts/analysis/response_mixture.py from response_mixture.json"]
    lines.extend(f"\\newcommand{{\\{name}}}{{{val}}}" for name, val in macros)
    return "\n".join(lines) + "\n"


def run_study(
    config_path: Path, data_root: Path, output_dir: Path, *, tex_output: Path | None = None
) -> dict:
    cfg = read_experiment(config_path)
    geom = analysis_geometry(cfg)
    preprocess, aperture = geom["image_preprocess"], geom["aperturefit"]
    operator = _operator(
        preprocess["final_shape"],
        aperture["fov"],
        aperture["radial_max"],
        aperture["window_degrees"],
        aperture["angular_bins"],
    )
    scale = physical_scale(cfg)
    inf_cfg = cfg["analysis"]["inference"]
    cloud_cfg = cfg["analysis"]["cloud"]
    modal_cfg = cfg["analysis"]["modal"]
    res_n = int(cfg["raptor"]["response"]["resolution"])
    ref_norm = float(cfg["raptor"]["response"]["reference_norm"])
    n_principal = int(cfg["shared"]["principal_n"])
    epoch_hours = np.asarray(modal_cfg["epoch_hours"], dtype=float)
    exposure_hours = float(inf_cfg["exposure_hours"])
    phase_count = int(inf_cfg["phase_count"])
    credibility = float(inf_cfg["credibility"])
    prior = str(inf_cfg["prior"])

    npz = np.load(data_root / "analysis/constraints/results.npz", allow_pickle=False)
    basis = np.asarray(npz["observations/slepian_h3/basis"], dtype=float)
    contrast = np.asarray(npz["observations/slepian_h3/contrast"], dtype=float)
    ret_idx = np.asarray(npz["observations/slepian_h3/selected_indices"], dtype=int)
    d_vec = np.asarray(npz["observations/slepian_h3/data_vector"], dtype=float)
    c_obs = np.asarray(npz["observations/slepian_h3/obs_covariance"], dtype=float)
    c_bg = np.asarray(npz["background/slepian_h3/covariance"], dtype=float)
    c_tot = c_obs + c_bg
    c_grid = np.asarray(npz["cases/observed-slepian_h3/couplings"], dtype=float)
    stored_alphas = np.asarray(npz["cases/observed-slepian_h3/alphas"], dtype=float)
    stored_c95 = np.asarray(npz["cases/observed-slepian_h3/c95"], dtype=float)

    images_root = data_root / "raptor/images"
    rows = []
    details = {}

    for idx, alpha in enumerate(stored_alphas):
        alpha_f = float(alpha)
        cube_path = image_cube(images_root, alpha_f, res_n)
        gen = json.loads((cube_path.parent / "generated.json").read_text())
        times_hr = np.asarray(gen["times_tg"], dtype=float) * scale.tg_hours
        cube = np.load(cube_path, mmap_mode="r", allow_pickle=False)
        pix_resp, _ = alpha_responses(cube, preprocess, operator)
        flat_resp = pix_resp.reshape(len(pix_resp), -1, 3)[:, ret_idx, :]
        amps = flat_resp[:, :, 0]
        phis = flat_resp[:, :, 1]
        if not (np.isfinite(amps).all() and np.isfinite(phis).all()):
            raise ValueError(f"Nonfinite pixel responses at alpha={alpha_f:.2f}")

        b_alpha = float(cloud_amplitude_scaling(alpha_f, **cloud_cfg))
        pref = b_alpha / ref_norm
        w_rad_per_hr = float(omega(alpha_f, n_principal)) / scale.tg_hours

        # Pixel-level complex responses -> Slepian modal coefficients (141, 11)
        z_pix = pref * amps * np.exp(1j * phis)
        z_modal = z_pix @ basis

        # 1. Mean-template averaging conventions
        amp_mean = np.mean(amps, axis=0)
        phasor = np.mean(np.exp(1j * phis), axis=0)
        phi_circ = np.angle(phasor)
        delta_phi = np.angle(np.exp(1j * (phis - phi_circ[None, :])))
        phi_lifted = np.angle(np.exp(1j * (phi_circ + np.mean(delta_phi, axis=0))))

        z_prod_modal = (pref * amp_mean * np.exp(1j * phi_lifted)) @ basis
        z_circ_modal = (pref * amp_mean * np.exp(1j * phi_circ)) @ basis
        z_comp_modal = np.mean(z_modal, axis=0)

        t_prod = build_modal_complex_templates(
            _single_template_daily(z_prod_modal, epoch_hours, w_rad_per_hr, exposure_hours),
            contrast,
        )
        t_circ = build_modal_complex_templates(
            _single_template_daily(z_circ_modal, epoch_hours, w_rad_per_hr, exposure_hours),
            contrast,
        )
        t_comp = build_modal_complex_templates(
            _single_template_daily(z_comp_modal, epoch_hours, w_rad_per_hr, exposure_hours),
            contrast,
        )

        # 2. Evolving (124-window) full series
        starts_full = valid_window_starts(times_hr, epoch_hours, exposure_hours)
        _, evolving_daily = response_days(
            times_hr, z_modal, starts_full, epoch_hours, w_rad_per_hr, exposure_hours
        )
        t_evolving = build_modal_complex_templates(evolving_daily, contrast)

        # 3. Disjoint half-series time stability (zero shared snapshots)
        mid = len(times_hr) // 2
        starts_h1 = valid_window_starts(times_hr[:mid], epoch_hours, exposure_hours)
        starts_h2 = valid_window_starts(times_hr[mid:], epoch_hours, exposure_hours)
        _, ev_h1 = response_days(
            times_hr[:mid], z_modal[:mid], starts_h1, epoch_hours, w_rad_per_hr, exposure_hours
        )
        _, ev_h2 = response_days(
            times_hr[mid:], z_modal[mid:], starts_h2, epoch_hours, w_rad_per_hr, exposure_hours
        )

        common_kw = dict(phase_count=phase_count, credibility=credibility, prior=prior)
        res_prod = evaluate_response_mixture(d_vec, c_tot, t_prod, c_grid, **common_kw)
        res_circ = evaluate_response_mixture(d_vec, c_tot, t_circ, c_grid, **common_kw)
        res_comp = evaluate_response_mixture(d_vec, c_tot, t_comp, c_grid, **common_kw)
        res_evolving = evaluate_response_mixture(d_vec, c_tot, t_evolving, c_grid, **common_kw)
        res_ev_h1 = evaluate_response_mixture(
            d_vec, c_tot, build_modal_complex_templates(ev_h1, contrast), c_grid, **common_kw
        )
        res_ev_h2 = evaluate_response_mixture(
            d_vec, c_tot, build_modal_complex_templates(ev_h2, contrast), c_grid, **common_kw
        )

        c_mean = float(stored_c95[idx])
        repro_rel = abs(res_prod["c95"] - c_mean) / c_mean
        if repro_rel > 1e-6:
            raise RuntimeError(
                f"Production mean mismatch at alpha={alpha_f:.2f}: "
                f"{res_prod['c95']} vs stored {c_mean}"
            )

        def pct(val: float) -> float:
            return (val - c_mean) / c_mean * 100.0

        row = {
            "alpha": alpha_f,
            "c95_mean": c_mean,
            "c95_paper_circular": res_circ["c95"],
            "paper_circular_shift_pct": pct(res_circ["c95"]),
            "c95_complex_mean": res_comp["c95"],
            "complex_mean_shift_pct": pct(res_comp["c95"]),
            "c95_evolving": res_evolving["c95"],
            "evolving_shift_pct": pct(res_evolving["c95"]),
            "evolving_states": res_evolving["state_count"],
            "evolving_ess_at_c95": res_evolving["ess_at_c95"],
            "evolving_ess_fraction": res_evolving["ess_fraction_at_c95"],
            "evolving_top1_weight": res_evolving["top1_weight_at_c95"],
            "evolving_top5_weight": res_evolving["top5_weight_at_c95"],
            "c95_evolving_half1": res_ev_h1["c95"],
            "evolving_half1_shift_pct": pct(res_ev_h1["c95"]),
            "evolving_half1_windows": res_ev_h1["state_count"],
            "c95_evolving_half2": res_ev_h2["c95"],
            "evolving_half2_shift_pct": pct(res_ev_h2["c95"]),
            "evolving_half2_windows": res_ev_h2["state_count"],
        }
        rows.append(row)
        details[f"{alpha_f:.2f}"] = row
        e_ess, e_n = res_evolving["ess_at_c95"], res_evolving["state_count"]
        print(
            f"alpha={alpha_f:.2f} | mean={c_mean:.4g} | circ={pct(res_circ['c95']):+.2f}% "
            f"| comp={pct(res_comp['c95']):+.2f}% | evolving={res_evolving['c95']:.4g} "
            f"({pct(res_evolving['c95']):+.1f}%, ESS={e_ess:.1f}/{e_n})",
            flush=True,
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "schema": "slepian-h3-evolving-response-mixture-study",
        "track": "slepian_h3",
        "data_root": str(data_root),
        "null_chi2": float(d_vec @ np.linalg.solve(c_tot, d_vec)),
        "null_chi2_dof": float(d_vec @ np.linalg.solve(c_tot, d_vec)) / d_vec.size,
        "ess_note": "N_eff(c_95) measures state weight concentration, not independent GRMHD samples.",
        "rows": rows,
        "by_alpha": details,
    }
    (output_dir / "response_mixture.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (output_dir / "response_mixture.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    _write_summary_figure(output_dir / "response_mixture_summary.pdf", rows)
    if tex_output is not None:
        tex_output.parent.mkdir(parents=True, exist_ok=True)
        tex_output.write_text(format_tex_macros(summary))
    return summary


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, default=DEFAULT_PATH)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--tex-output", type=Path, default=None)
    add_data_root_option(p)
    args = p.parse_args(argv)
    fill_defaults(p, args, {})
    run_study(args.config, Path(args.data_root), args.output_dir, tex_output=args.tex_output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
