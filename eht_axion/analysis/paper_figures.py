"""Figures of the paper (vector PDF): style and one function per figure.

Every function receives arrays that scripts/analysis/paper.py has already read and checked,
writes one PDF and returns the numbers it derived for the figure. Sky maps are stored
as template arrays [x, y] with x = -East and y = North; they are shown transposed with
East to the left and North up, without any further rotation.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LogNorm, TwoSlopeNorm  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
import numpy as np  # noqa: E402

COLORS = ("#0072B2", "#D55E00", "#009E73")
PAIRS = ("Apr 6 − 5", "Apr 11 − 10")
MODES = ("std", "cor", "cor_fixed_background")
MODE_LABELS = ("uncorrelated leakage", "correlated leakage", "correlated leakage + GRMHD variability")
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
    "lines.linewidth": 1.3,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
    "axes.spines.top": False,
    "axes.spines.right": False,
}
FIGURES = (
    "radial_function",
    "two_photon",
    "signal_maps",
    "observed_evpa",
    "constraints_main",
    "peak_rotation",
    "sector_template",
    "background",
    "observational_uncertainty",
    "data_vs_model",
    "limits",
)


def save(fig, out, name):
    """Deterministic vector PDF (no creation dates)."""
    fig.savefig(
        Path(out) / f"{name}.pdf",
        metadata={"Creator": "scripts/analysis/paper.py", "Producer": None, "CreationDate": None,
                  "ModDate": None},
    )
    plt.close(fig)


def grid(ax):
    ax.grid(alpha=0.18, linewidth=0.5)


def sky(ax, image, fov, crop_uas=None, **kwargs):
    """Stored [x=-East, y=North] map as vector cells, East to the left; no data rotation."""
    edges = np.linspace(-fov / 2, fov / 2, image.shape[0] + 1)
    artist = ax.pcolormesh(
        -edges,
        edges,
        image.T,
        shading="flat",
        rasterized=False,
        edgecolors="face",
        linewidth=0.35,
        antialiased=False,
        **kwargs,
    )
    half = fov / 2 if crop_uas is None else crop_uas
    ticks = [-30, 0, 30] if crop_uas is not None else [-40, 0, 40]
    ax.set(xlim=(half, -half), ylim=(-half, half), xlabel="East (μas)", aspect="equal")
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    return artist


def colorbar(fig, ax, artist, label):
    cb = fig.colorbar(artist, ax=ax, orientation="horizontal", pad=0.18, fraction=0.07, aspect=22)
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
        cb.solids.set_edgecolor("face")
    cb.set_label(label, fontsize=8)
    cb.ax.tick_params(labelsize=8)
    return cb


def _normalized_table_curves(table, sample_radii):
    """Return (alphas, normalized_R_at_sample_radii) for a dense (alpha, r, |R|, ...) radial table."""
    arr = np.asarray(table, dtype=float)
    alphas = np.unique(arr[:, 0])
    radii = np.unique(arr[:, 1])
    values = arr[:, 2].reshape(len(alphas), len(radii))
    peak = np.max(values, axis=1, keepdims=True)
    normed = np.divide(values, peak, out=np.zeros_like(values), where=peak > 0)
    curves = np.column_stack([np.interp(sample_radii, radii, row) for row in normed]).T
    return alphas, curves


_SERIF_STYLE = {
    "font.family": "Times New Roman",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic",
    "mathtext.bf": "Times New Roman:bold",
    "axes.spines.top": True,
    "axes.spines.right": True,
    "axes.linewidth": 0.9,
}


def radial_function(out, profiles, window, horizon_rg, switch_alpha, sample_radii, *, dense_tables=None):
    """Original two-panel Times New Roman Fig. 1: R_{211}(r) and R_{211}(alpha)."""
    from itertools import cycle, islice

    del window  # W(r) is documented in Appendix B.
    serif_style = _SERIF_STYLE
    base_colors = plt.get_cmap("Set2").colors
    colors_left = list(islice(cycle(base_colors), len(profiles)))
    colors_right = list(islice(cycle(base_colors), len(sample_radii)))
    low_spin = next((spin for _, spin, high, _, _ in profiles if not high), profiles[0][1])
    r_ps = 2.0 * (1.0 + np.cos(2.0 / 3.0 * np.arccos(low_spin)))
    r_max_plot = float(max(sample_radii))
    profile_alphas = np.asarray([p[0] for p in profiles], dtype=float)
    low_profile_alphas = [alpha for alpha, _s, is_high, _r, _v in profiles if not is_high]
    alpha_switch = float(max(low_profile_alphas)) if low_profile_alphas else (
        float(switch_alpha) if switch_alpha is not None else float(profile_alphas.max())
    )
    alpha_min = float(profile_alphas.min())

    with plt.rc_context(serif_style):
        fig, (ax_r, ax_a) = plt.subplots(1, 2, figsize=(11.2, 4.35), constrained_layout=True)

        # Panel (a): R_{211}(r) / R_max for each alpha, masked outside the horizon (no zero-padding kinks).
        samples = []
        for (alpha, _spin, _high, r, response), color in zip(profiles, colors_left):
            r_arr = np.asarray(r, dtype=float)
            val_arr = np.asarray(response, dtype=float)
            keep = (r_arr >= horizon_rg) & (r_arr <= r_max_plot)
            ax_r.plot(r_arr[keep], val_arr[keep], color=color, lw=2.3, label=rf"$\alpha = {alpha:.2f}$")
            samples.append(np.interp(sample_radii, r_arr, val_arr))
        ax_r.axvspan(0.0, horizon_rg, color="gray", alpha=0.3, zorder=0)
        ax_r.text(
            horizon_rg * 0.58,
            0.5,
            "black hole",
            color="dimgray",
            fontsize=13,
            ha="center",
            va="center",
            rotation=90,
            alpha=0.75,
        )
        ax_r.axvline(r_ps, color="darkgreen", linestyle="--", linewidth=1.6)
        ax_r.text(
            r_ps - 0.15,
            0.70,
            "photon sphere",
            rotation=90,
            va="top",
            ha="right",
            fontsize=14,
            color="darkgreen",
        )
        ax_r.set(
            xlim=(0.0, r_max_plot),
            ylim=(0.0, 1.0),
            xlabel=r"$r/r_g$",
            ylabel=r"$R_{211}/R_{\rm max}$",
            title=r"Axion Radial Function $R_{211}(r)$",
        )
        ax_r.set_xticks([0, 5, 10, 15, 20], ["0", "5", "10", "15", "20"])
        ax_r.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
        ax_r.legend(loc="lower right", frameon=True, ncol=2, fontsize=11.5)

        # Panel (b): smooth R_{211}(alpha) / R_max at fixed radii.
        samples = np.asarray(samples)
        if dense_tables is not None:
            low_table, high_table = dense_tables
            a_low, c_low = _normalized_table_curves(low_table, sample_radii)
            a_high, c_high = _normalized_table_curves(high_table, sample_radii)
            low_keep = a_low <= alpha_switch + 1e-6
            high_keep = a_high >= alpha_switch - 1e-6
            for idx, (radius, color) in enumerate(zip(sample_radii, colors_right)):
                ax_a.plot(
                    a_low[low_keep], c_low[low_keep, idx], color=color, lw=2.3,
                    label=rf"$r={radius:g}\,r_g$",
                )
                ax_a.plot(a_high[high_keep], c_high[high_keep, idx], color=color, lw=2.3)
            alpha_max = float(max(profile_alphas.max(), a_low[low_keep].max(), a_high[high_keep].max()))
        else:
            for idx, (radius, color) in enumerate(zip(sample_radii, colors_right)):
                ax_a.plot(profile_alphas, samples[:, idx], color=color, lw=2.3, label=rf"$r={radius:g}\,r_g$")
            alpha_max = float(profile_alphas.max())

        ax_a.set(
            xlim=(alpha_min, alpha_max),
            ylim=(0.0, 1.0),
            xlabel=r"$\alpha$",
            ylabel=r"$R_{211}/R_{\rm max}$",
            title=r"Axion Radial Function $R_{211}(\alpha)$",
        )
        ax_a.set_xticks([0.1, 0.2, 0.3, 0.4], ["0.1", "0.2", "0.3", "0.4"])
        ax_a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
        ax_a.legend(loc="lower right", frameon=True, fontsize=11.5)

        for ax in (ax_r, ax_a):
            ax.xaxis.label.set_size(16)
            ax.yaxis.label.set_size(16)
            ax.title.set_size(17)
            ax.title.set_y(1.02)
            ax.tick_params(axis="both", which="major", labelsize=13)

        save(fig, out, "radial_function")
    return samples


def kappa(ratio, chi12, phi12):
    """Two-emitter combination factor; ratio=|P2/P1|, chi12 and phi12 in radians."""
    p1, p2 = 1.0, ratio * np.exp(2j * chi12)
    net = np.abs(p1 + p2) ** 2
    contrast = np.where(net > 1e-12, (1 - ratio**2) / np.where(net > 1e-12, net, 1.0), np.nan)
    return np.sqrt(np.cos(phi12 / 2) ** 2 + np.sin(phi12 / 2) ** 2 * contrast**2)


def kappa_direct(ratio, chi12, phi12, amplitude, phases):
    """First Fourier component of arg(P1 e^{2i dchi1} + P2 e^{2i dchi2})/2 at a small amplitude."""
    psi = 2 * np.pi * np.arange(phases) / phases
    p1, p2 = 1.0, ratio * np.exp(2j * chi12)
    total = p1 * np.exp(2j * amplitude * np.cos(psi)) + p2 * np.exp(2j * amplitude * np.cos(psi + phi12))
    base = 0.5 * np.angle(p1 + p2)
    delta = 0.5 * np.angle(total * np.exp(-2j * base))
    return 2 * np.abs(np.mean(delta * np.exp(-1j * psi))) / amplitude


def two_photon(out, left_ratio, right_phi_degrees, *, ratio_range=None, log10_limit=None):
    """Original two-panel Times New Roman Fig. 2: log10(kappa) density maps with shared colorbar."""
    r_lo, r_hi = (0.5, 2.0) if ratio_range is None else ratio_range
    vmax = 1.5 if log10_limit is None else float(log10_limit)
    chi = np.linspace(0.0, np.pi / 2.0, 401)
    phi = np.linspace(0.0, np.pi, 401)
    ratio = np.linspace(float(r_lo), float(r_hi), 401)
    c_grid, f_grid = np.meshgrid(chi, phi)
    r_grid, c2_grid = np.meshgrid(ratio, chi)

    def _log10_kappa(k):
        with np.errstate(divide="ignore", invalid="ignore"):
            val = np.log10(np.where(np.isfinite(k) & (k > 0), k, np.nan))
        return np.clip(np.where(np.isfinite(val), val, vmax), -vmax, vmax)

    z_left = _log10_kappa(kappa(left_ratio, c_grid, f_grid))
    z_right = _log10_kappa(kappa(r_grid, c2_grid, np.deg2rad(right_phi_degrees)))

    with plt.rc_context(_SERIF_STYLE):
        fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(9.4, 4.35), constrained_layout=True)
        mesh = ax_l.pcolormesh(
            np.degrees(c_grid), np.degrees(f_grid), z_left,
            cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto", rasterized=True,
        )
        ax_r.pcolormesh(
            r_grid, np.degrees(c2_grid), z_right,
            cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto", rasterized=True,
        )

        ax_l.set(
            xlim=(0.0, 90.0), ylim=(0.0, 180.0),
            xlabel=r"$\chi_{12}$", ylabel=r"$\phi_{12}$",
            title=rf"$|P_1/P_2|={left_ratio:g}$",
        )
        ax_l.set_xticks([0, 22.5, 45, 67.5, 90], [r"$0^\circ$", r"$22.5^\circ$", r"$45^\circ$", r"$67.5^\circ$", r"$90^\circ$"])
        ax_l.set_yticks([0, 45, 90, 135, 180], [r"$0^\circ$", r"$45^\circ$", r"$90^\circ$", r"$135^\circ$", r"$180^\circ$"])

        ax_r.set(
            xlim=(float(r_lo), float(r_hi)), ylim=(0.0, 90.0),
            xlabel=r"$|P_1/P_2|$", ylabel=r"$\chi_{12}$",
            title=rf"$\phi_{{12}}={right_phi_degrees:g}^\circ$",
        )
        ax_r.set_xticks([0.5, 1.0, 1.5, 2.0], ["0.5", "1.0", "1.5", "2.0"])
        ax_r.set_yticks([0, 22.5, 45, 67.5, 90], [r"$0^\circ$", r"$22.5^\circ$", r"$45^\circ$", r"$67.5^\circ$", r"$90^\circ$"])

        for ax in (ax_l, ax_r):
            ax.xaxis.label.set_size(15)
            ax.yaxis.label.set_size(15)
            ax.title.set_size(17)
            ax.title.set_y(1.02)
            ax.tick_params(axis="both", which="major", labelsize=12.5)

        cbar = fig.colorbar(mesh, ax=(ax_l, ax_r), fraction=0.042, pad=0.025)
        cbar.set_ticks([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
        cbar.ax.tick_params(labelsize=12.5)
        cbar.ax.set_title(r"$\log_{10}\kappa$", fontsize=14.5, pad=8)
        save(fig, out, "two_photon")


def signal_maps(out, frame, amplitude_deg, phase, fraction, fov, tick, mask_xy=None):
    """2x2 GRMHD response overview: I+EVPA, amplitude, phase, and 141-snapshot scatter."""
    i, q, u = (frame[..., k] for k in range(3))
    p = np.hypot(q, u)
    chi = 0.5 * np.arctan2(u, q)
    crop = 45.0
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 6.9), layout="constrained")
    ax_i, ax_a, ax_p, ax_s = axes.ravel()
    intensity = sky(ax_i, i / i.max(), fov, crop_uas=crop, cmap="afmhot", vmin=0, vmax=1)
    tick_grid = np.zeros(i.shape, bool)
    tick_grid[:: tick["stride"], :: tick["stride"]] = True
    keep = (
        tick_grid
        & (i > tick["intensity_fraction"] * i.max())
        & (p > tick["polarization_fraction"] * p.max())
    )
    n = i.shape[0]
    coords = (np.arange(n) - (n - 1) / 2) * fov / n
    east, north = np.meshgrid(-coords, coords, indexing="ij")
    length = tick["length_uas"] * p[keep] / p.max()
    dx, dy = 0.5 * length * np.sin(chi[keep]), 0.5 * length * np.cos(chi[keep])
    segments = np.stack(
        (
            np.column_stack((east[keep] - dx, north[keep] - dy)),
            np.column_stack((east[keep] + dx, north[keep] + dy)),
        ),
        axis=1,
    )
    ax_i.add_collection(LineCollection(segments, colors="#000000", linewidths=1.7, alpha=0.85))
    ax_i.add_collection(LineCollection(segments, colors="#FFFFFF", linewidths=0.85, alpha=0.95))
    a_plot = sky(ax_a, amplitude_deg, fov, crop_uas=crop, cmap="viridis", vmin=0)
    phi_plot = sky(ax_p, phase, fov, crop_uas=crop, cmap="twilight", vmin=-np.pi, vmax=np.pi)
    s_plot = sky(
        ax_s,
        fraction,
        fov,
        crop_uas=crop,
        cmap="magma",
        norm=LogNorm(vmin=fraction.min(), vmax=fraction.max()),
    )
    if mask_xy is not None:
        mask_ne = np.asarray(mask_xy, dtype=float).T
        for ax in axes.ravel():
            ax.contour(-coords, coords, mask_ne, levels=[0.5], colors="#36e5fa", linewidths=1.25)
    for ax in (ax_i, ax_p):
        ax.set_ylabel("North (μas)")
    for ax in (ax_a, ax_s):
        ax.tick_params(labelleft=False)
    for ax in axes.ravel():
        for side in ("top", "right"):
            ax.spines[side].set_visible(True)
        ax.tick_params(direction="in", top=True, right=True, length=3)
    for ax, title in zip(
        axes.ravel(),
        (
            "(a) Simulated intensity + EVPA",
            "(b) Single-snapshot amplitude",
            "(c) Single-snapshot phase",
            "(d) Fractional time scatter",
        ),
    ):
        ax.set_title(title)
    colorbar(fig, ax_i, intensity, r"$I/I_{\max}$")
    colorbar(fig, ax_a, a_plot, r"$\mathcal{R}$ (deg per unit $c$)")
    cb_p = colorbar(fig, ax_p, phi_plot, r"$\phi$ (rad)")
    cb_p.set_ticks([-np.pi, 0, np.pi], labels=[r"$-\pi$", "0", r"$\pi$"])
    cb_s = colorbar(fig, ax_s, s_plot, r"$\sigma_{\mathcal{R}}/\langle\mathcal{R}\rangle$ (log scale)")
    ticks = [t for t in (0.1, 0.3, 1, 3) if fraction.min() <= t <= fraction.max()]
    cb_s.set_ticks(ticks, labels=[f"{t:g}" for t in ticks])
    cb_s.ax.minorticks_off()
    save(fig, out, "signal_maps")
    return int(keep.sum())


def observed_evpa(out, mean_intensity, delta_proj_deg, mask_ne, east_uas, north_uas, fov, beam_fwhm_uas):
    """Real 2017 EHT mean intensity with bright-ring mask and 3 projected EVPA difference maps."""
    half = fov / 2
    extent = (half, -half, -half, half)
    vmax = float(np.nanmax(np.abs(delta_proj_deg)))
    vmax_round = max(14.0, float(np.ceil(vmax / 2.0) * 2.0))
    fig, axs = plt.subplots(1, 4, figsize=(11.4, 3.55))
    fig.subplots_adjust(left=0.055, right=0.99, top=0.88, bottom=0.245, wspace=0.10)
    titles = ("(a) M87* · April 2017", "(b) April 6 − 5", "(c) April 10 − 6", "(d) April 11 − 10")
    img = plot = None
    for j, ax in enumerate(axs):
        for side in ("top", "right"):
            ax.spines[side].set_visible(True)
        if j == 0:
            img = ax.imshow(mean_intensity, extent=extent, origin="lower", cmap="afmhot", vmin=0, vmax=1)
            ax.contour(
                east_uas, north_uas, mask_ne.astype(float), levels=[0.5], colors="#36e5fa", linewidths=1.3
            )
            ax.add_patch(
                Circle((31.0, -31.0), beam_fwhm_uas / 2.0, lw=1.0, ec="white", fc="none", ls="--")
            )
            ax.set_ylabel("North (μas)")
        else:
            plot = ax.imshow(
                delta_proj_deg[j - 1],
                origin="lower",
                extent=extent,
                cmap="RdBu_r",
                vmin=-vmax_round,
                vmax=vmax_round,
                interpolation="nearest",
            )
            ax.contour(
                east_uas, north_uas, mean_intensity, levels=[0.25, 0.55, 0.85],
                colors="k", alpha=0.38, linewidths=0.65,
            )
            ax.tick_params(labelleft=False)
        ax.set_title(titles[j], fontsize=10, pad=8)
        ax.set(xlim=(45, -45), ylim=(-45, 45), xticks=[30, 0, -30], yticks=[-30, 0, 30])
        ax.tick_params(direction="in", top=True, right=True, length=3)
        ax.set_xlabel("East (μas)", labelpad=2)
    half_v = vmax_round / 2.0
    cb_specs = (
        (axs[0], img, [0, 0.5, 1], r"$\bar{I}/\bar{I}_{\max}$", 1.0),
        (
            axs[2], plot, [-vmax_round, -half_v, 0, half_v, vmax_round],
            r"Projected $\delta\chi$ (deg)", 2.45,
        ),
    )
    for ax, artist, ticks, lab, scale_w in cb_specs:
        pos = ax.get_position()
        width = pos.width * scale_w
        cax = fig.add_axes([pos.x0 + (pos.width - width) / 2.0, 0.088, width, 0.032])
        cb = fig.colorbar(artist, cax=cax, orientation="horizontal", ticks=ticks)
        cb.ax.tick_params(labelsize=8.5, length=2, pad=2)
        cb.ax.text(1.04, 0.5, lab, ha="left", va="center", transform=cb.ax.transAxes, fontsize=9)
    save(fig, out, "observed_evpa")


def constraint_figures(out, alphas, mass_per_alpha_ev, main_obs, sector_obs, b_alpha):
    """The two observed limits, in coupling units (main text) and rotation units (appendix)."""
    main_obs = np.asarray(main_obs, dtype=float)
    sector_obs = np.asarray(sector_obs, dtype=float)
    conv = np.asarray(b_alpha, dtype=float) / (2.0 * np.pi)
    mass_scale = mass_per_alpha_ev / 1e-21  # 10^-21 eV per unit alpha

    for name, scale, ylabel in (
        ("constraints_main", 1.0, r"$c_{95}$ (dimensionless)"),
        ("peak_rotation", conv, r"$g_{a\gamma\gamma} a_{\max}$ (rad)"),
    ):
        fig, ax = plt.subplots(figsize=(5.4, 3.45), layout="constrained")
        ax.plot(
            alphas, main_obs * scale, color=COLORS[0], marker="o",
            markersize=4.5, linewidth=2.0, label="Main analysis (2D Slepian)", zorder=4,
        )
        ax.plot(
            alphas, sector_obs * scale, color=COLORS[1], linestyle=":", marker="s",
            markersize=3.6, linewidth=1.6, label="Azimuthal-sector reanalysis", zorder=3,
        )
        ax.set(yscale="log", xlabel=r"$\alpha$", ylabel=ylabel, xlim=(0.088, 0.452))
        ax.set_xticks(alphas)
        grid(ax)
        secax = ax.secondary_xaxis(
            "top", functions=(lambda a: a * mass_scale, lambda m: m / mass_scale)
        )
        secax.set_xlabel(r"Axion mass $m_a$ ($10^{-21}\,$eV)")
        secax.set_xticks([2, 4, 6, 8, 9])
        ax.legend(loc="upper right", frameon=False)
        save(fig, out, name)


def sector_template(out, curve_deg, spread_deg, selected_angles=None):
    """Appendix C: 1D azimuthal-sector response template and +-1 sigma snapshot scatter."""
    fig, ax = plt.subplots(figsize=(5.0, 3.0), layout="constrained")
    theta = np.arange(len(curve_deg)) * 360.0 / len(curve_deg)
    ax.plot(theta, curve_deg, color=COLORS[0], linewidth=1.4, label="Full 360° profile (141-snapshot mean)")
    ax.fill_between(
        theta,
        curve_deg - spread_deg,
        curve_deg + spread_deg,
        color=COLORS[0],
        alpha=0.25,
        label=r"$\pm 1\sigma$ over snapshots",
    )
    if selected_angles is not None:
        sel = np.asarray(selected_angles, dtype=int)
        ax.scatter(
            theta[sel],
            curve_deg[sel],
            s=22,
            color=COLORS[1],
            edgecolors="white",
            linewidths=0.5,
            zorder=4,
            label=f"Selected sectors ({len(sel)})",
        )
    ax.set(
        xlabel="Position angle (deg E of N)",
        ylabel=r"$\langle\mathcal{R}\rangle$ (deg per unit $c$)",
        title=r"$10^\circ$ azimuthal-sector template ($\alpha = 0.30$)",
        xlim=(0, 360),
        ylim=(0, None),
    )
    ax.set_xticks([0, 90, 180, 270, 360])
    ax.legend(frameon=False, loc="lower right", fontsize=7.5)
    grid(ax)
    save(fig, out, "sector_template")


def background(out, selected, unmasked):
    """selected/unmasked: {'1d': differences in degrees}; selected also carries mean and sigma."""
    fig, ax = plt.subplots(figsize=(4.8, 3.0), layout="constrained")
    data, mu, sigma = selected["1d"]
    everything = unmasked["1d"]
    edges = np.linspace(everything.min(), everything.max(), 101)
    counts, _ = np.histogram(everything, edges)
    ax.stairs(
        counts / (everything.size * np.diff(edges)), edges, color=".5", linewidth=1, label="All sectors"
    )
    ax.hist(
        data.ravel(),
        bins=40,
        density=True,
        color=COLORS[0],
        alpha=0.28,
        edgecolor=COLORS[0],
        linewidth=0.6,
        label="Selected sectors",
    )
    x = np.linspace(min(-12, data.min()), max(12, data.max()), 500)
    ax.plot(
        x,
        np.exp(-0.5 * ((x - mu) / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma),
        color=COLORS[1],
        label="Gaussian, selected pooled σ",
    )
    ax.set(
        xlabel="No-axion ΔEVPA (deg)",
        ylabel="Probability density (deg$^{-1}$)",
        title=f"Azimuthal sectors: selected σ = {sigma:.3f}°",
    )
    ax.set_xlim(min(-10, data.min() - 0.5), max(10, data.max() + 0.5))
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    grid(ax)
    save(fig, out, "background")


def observational_uncertainty(out, entries):
    """entries['1d']: dict(x, sigma_deg [2, n], correlation [2, n, n], separation [n, n])."""
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.05), layout="constrained")
    entry = entries["1d"]
    for pair, label, color in zip(range(2), PAIRS, COLORS):
        axes[0].plot(entry["x"], entry["sigma_deg"][pair], "o-", markersize=3.0, color=color, label=label)
    axes[0].set(
        xlabel="Position angle (deg E of N)",
        ylabel="D-term pair σ (deg)",
        title="(a) Selected azimuthal sectors",
    )
    axes[0].legend(frameon=False)
    grid(axes[0])
    iu = np.triu_indices(len(entry["x"]), 1)
    for pair, label, color in zip(range(2), PAIRS, COLORS):
        axes[1].scatter(
            entry["separation"][iu],
            np.abs(entry["correlation"][pair][iu]),
            s=10,
            facecolors="none",
            edgecolors=color,
            linewidths=0.65,
            alpha=0.65,
            label=label,
            rasterized=False,
        )
    axes[1].set(
        xlabel="Angular separation ΔΦ (deg)",
        ylabel=r"$|\rho_{ij}|$",
        ylim=(-0.025, 1.025),
        title="(b) Sector pair correlations",
    )
    axes[1].legend(frameon=False, loc="upper right")
    grid(axes[1])
    save(fig, out, "observational_uncertainty")


def data_vs_model(out, entries, alpha, sector_spacing):
    """entries['1d']: dict(x, data_deg [2, n], sigma_deg [2, n], prediction_deg [2, n])."""
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.0), layout="constrained", sharey=True)
    fit_label = f"Best fit, α = {alpha:.2f}"
    entry = entries["1d"]
    x, n = entry["x"], len(entry["x"])
    gaps = np.flatnonzero(np.diff(x) > sector_spacing) + 1
    for pair, label, ax in zip(range(2), PAIRS, axes):
        ax.axhline(0, color=".5", linewidth=0.8)
        ax.errorbar(
            x,
            entry["data_deg"][pair],
            yerr=entry["sigma_deg"][pair],
            fmt="o",
            markersize=3,
            capsize=1.8,
            linewidth=0.8,
            color=COLORS[0],
            label="Observed ± marginal σ",
        )
        # Do not bridge gaps between non-adjacent selected sectors.
        for k, indices in enumerate(np.split(np.arange(n), gaps)):
            ax.plot(
                x[indices],
                entry["prediction_deg"][pair, indices],
                "s-",
                markersize=2.5,
                color=COLORS[1],
                label=fit_label if k == 0 else None,
            )
        ax.set_title(f"{label} ({n} sectors)")
        ax.set_xlabel("Position angle (deg E of N)")
        grid(ax)
    axes[0].set_ylabel("ΔEVPA (deg)")
    axes[0].legend(frameon=False, fontsize=8)
    save(fig, out, "data_vs_model")


def limits(out, sector_results, features):
    """Observed sector limits under the three error models."""
    fig, ax = plt.subplots(figsize=(5.0, 3.3), layout="constrained")
    for mode, color, label in zip(MODES, COLORS, MODE_LABELS):
        result = sector_results[mode]
        ax.plot(result["alphas"], result["c95"], color=color, marker="o", markersize=3.2, label=label)
    ax.set(
        yscale="log",
        xlabel=r"$\alpha$",
        ylabel="$c_{95}$ (dimensionless)",
        title=f"Azimuthal sectors ({features['1d']} selected)",
    )
    ax.set_xticks([0.1, 0.2, 0.3, 0.4])
    grid(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    save(fig, out, "limits")


def modal_validation(
    out, alphas, beam_ratio, trunc_ratios, slepian_spectrum, mode_count, demeaned_shannon, u_max_glambda
):
    """Appendix B method validation: Slepian spectrum, restoring-beam basis ratio, and r=7,11,13 check."""
    alphas = np.asarray(alphas, dtype=float)
    fig, axes = plt.subplots(1, 3, figsize=(9.8, 3.2), layout="constrained")

    # Panel (a): 2D Slepian in-band energy spectrum
    ax = axes[0]
    ev = np.asarray(slepian_spectrum, dtype=float)
    k_max = min(30, ev.size)
    ks = np.arange(1, k_max + 1)
    ax.axvspan(0.5, 7.5, color=COLORS[2], alpha=0.09)
    ax.axvspan(7.5, 15.5, color=COLORS[1], alpha=0.10)
    if k_max > 15:
        ax.axvspan(15.5, k_max + 0.5, color="#cc3311", alpha=0.07)
    ax.plot(ks, ev[:k_max], "o-", color=COLORS[0], markersize=3.2, linewidth=1.3)
    ax.axvline(
        float(demeaned_shannon), color=".2", linestyle=":", linewidth=1.1,
        label=rf"$N_S^{{(0)}}={demeaned_shannon:.2f}$",
    )
    ax.axvline(
        float(mode_count), color=COLORS[0], linestyle="--", linewidth=1.2, label=f"$r={mode_count}$"
    )
    ax.set(
        xlim=(0.5, k_max + 0.5),
        ylim=(-0.03, 1.05),
        xlabel="Slepian eigenmode $k$",
        ylabel=rf"In-band energy $\lambda_k$ ($|u| \leq {u_max_glambda:.1f}\,\mathrm{{G}}\lambda$)",
        title="(a) 2D Slepian spectrum",
    )
    grid(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=7.5)

    # Panel (b): Restoring-beam basis ratio vs main Slepian r=9
    ax = axes[1]
    ax.axhspan(0.90, 1.10, color=COLORS[0], alpha=0.09, label=r"$\pm 10\%$ band")
    ax.axhline(1.0, color=COLORS[0], linewidth=1.0, alpha=0.75)
    ax.plot(
        alphas, np.asarray(beam_ratio, dtype=float),
        color=COLORS[2], linestyle="--", marker="^", markersize=4.0,
        label=f"Restoring-beam ($r={mode_count}$)",
    )
    ax.set(
        ylim=(0.74, 1.16),
        xlabel=r"$\alpha$",
        ylabel=rf"$c_{{95}}^{{\rm beam}} / c_{{95}}^{{\rm main}}$ ($r={mode_count}$)",
        title="(b) Restoring-beam basis check",
    )
    ax.set_xticks([0.1, 0.2, 0.3, 0.4])
    grid(ax)
    ax.legend(loc="lower right", frameon=False, fontsize=7.5)

    # Panel (c): Truncation stability r=7, 11, 13 relative to primary r=9
    ax = axes[2]
    ax.axhline(1.0, color=COLORS[0], linewidth=1.0, alpha=0.75, label=f"$r={mode_count}$ (main)")
    trunc_specs = (
        ("r=7", COLORS[1], "--", "s"),
        ("r=11", COLORS[2], "-.", "^"),
        ("r=13", "#7E57C2", ":", "d"),
    )
    for label_r, color, ls, mk in trunc_specs:
        if label_r in trunc_ratios:
            ax.plot(
                alphas, np.asarray(trunc_ratios[label_r], dtype=float),
                color=color, linestyle=ls, marker=mk, markersize=3.5, linewidth=1.3, label=f"${label_r}$",
            )
    ax.set(
        ylim=(0.72, 1.66),
        xlabel=r"$\alpha$",
        ylabel=rf"$c_{{95}}(r) / c_{{95}}({mode_count})$",
        title="(c) Truncation-rank stability",
    )
    ax.set_xticks([0.1, 0.2, 0.3, 0.4])
    grid(ax)
    ax.legend(loc="upper center", ncol=2, frameon=False, fontsize=7.5)
    save(fig, out, "modal_validation")
