#!/usr/bin/env python3
"""Analysis: everything the paper uses from the pipeline, in one directory (stage analysis:paper).

Reads finished products only (constraints, the expected signal, the EHT ensemble,
the RAPTOR image cubes, the RAPTOR plan), the radial tables of the plan
and src/axion.c of the pinned RAPTOR checkout (raptor.source), and writes:

  figures/*.pdf      vector figures
  numbers.tex        one \\newcommand per number quoted in the paper, with its source
  numbers.json       the same values, unrounded numbers and sources
  table-limits.tex   complete tabular environment of the observed limits
  table-chi2.tex     complete tabular environment of the chi^2 values at PAPER_ALPHA

Nothing is refitted: limits, fits and covariances are copied from the saved products.
The constants below are presentation choices of the paper (which alpha and snapshot are
shown, where radial profiles are sampled); they are recorded in the manifest.
"""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import argparse
import json
import os
import re

import numpy as np

from eht_axion.environment import (INPUT_LAYOUT, add_data_root_option, add_input_root_option, fill_defaults,
                                   input_path, input_root, raptor_source_root, resolve_environment)
from eht_axion import provenance
from eht_axion.analysis.likelihood import MODES
from eht_axion.analysis.model import cloud_amplitude_scaling
from eht_axion.analysis.results import read_results
from eht_axion.analysis.expected_signal import _integrate, _operator, preprocess_frame, snapshot_response
from eht_axion.eht.ensemble import global_diagnostics
from eht_axion.experiment import DEFAULT_PATH, EHT_DAYS, analysis_geometry, physical_scale, read_experiment
from eht_axion.physics import HBAR_EV_S, omega
from eht_axion.raptor.build import _clean_source
from eht_axion.raptor.layout import image_cube

PAPER_ALPHA = 0.30  # alpha of the response maps, expected-signal figure, chi^2 table and fit figure
PAPER_SNAPSHOT_LABEL = 2300  # GRMHD label of the response-map figure
TICKS = dict(stride=4, intensity_fraction=0.1, polarization_fraction=0.2, length_uas=9.0)  # EVPA ticks
RADIAL_SAMPLE_RG = (5.0, 10.0, 20.0)  # radii of the radial-amplitude panel
WINDOW_SAMPLE_RG = 20.0  # radius at which W(r) is quoted
ORBIT_RADIUS_RG = 5.0  # radius of the quoted Newtonian orbital period
CLOSE_SEPARATION_UAS = 15.0  # pixel pairs closer than this: quoted median |correlation|
GROWTH_RATE_DENOMINATOR = 24.0  # omega_i = a alpha^9 / (24 t_g), leading order (Detweiler 1980)
TWO_EMITTER = dict(
    left_ratio=0.7,
    right_phi_degrees=45.0,
    check_amplitude=1e-5,
    check_phases=256,
    check_points=((0.7, 1.2, 0.8), (0.9, 1.5, 0.785), (0.4, 0.3, 2.0)),
)
DIMENSIONS = {"1d": "Sectors", "2d": "Pixels"}
MODE_WORDS = {"std": "Std", "cor": "Cor", "cor_fixed_background": "CorBg"}
DATA_WORDS = {"observed": "Obs", "zero-data": "Zero"}
YEAR_HOURS = 365.25 * 24
_ONES = (
    "",
    "One",
    "Two",
    "Three",
    "Four",
    "Five",
    "Six",
    "Seven",
    "Eight",
    "Nine",
    "Ten",
    "Eleven",
    "Twelve",
    "Thirteen",
    "Fourteen",
    "Fifteen",
    "Sixteen",
    "Seventeen",
    "Eighteen",
    "Nineteen",
)
_TENS = ("", "", "Twenty", "Thirty", "Forty", "Fifty", "Sixty", "Seventy", "Eighty", "Ninety")
AXION_SOURCE = "src/axion.c of the RAPTOR commit raptor.source (configs/experiment.yaml)"
_WINDOW = re.compile(r"window\s*=\s*exp\(\s*-\s*pow\(\s*r\s*/\s*([0-9.]+)\s*,\s*([0-9.]+)\s*\)\s*\)\s*;")


# ----------------------------------------------------------------------------- formatting
def word(number):
    """1..99 as a CamelCase English word (LaTeX macro names cannot contain digits)."""
    if not 0 < number < 100:
        raise ValueError("word() covers 1..99")
    return _ONES[number] if number < 20 else _TENS[number // 10] + _ONES[number % 10]


def alpha_word(alpha):
    return "Alpha" + word(int(round(alpha * 100)))


def sig(value, digits):
    """Significant digits, keeping trailing zeros; integers above the digits are rounded."""
    value = float(value)
    if value == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(value))))
    places = digits - 1 - exponent
    rounded = round(value, places)
    if rounded != 0:
        new_exponent = int(np.floor(np.log10(abs(rounded))))
        if new_exponent > exponent:
            places = digits - 1 - new_exponent
    if places < 0:
        return f"{round(value, places):.0f}"
    return f"{rounded:.{places}f}"


def approx(value):
    """Two significant digits, but never rounding the integer part of values >= 100."""
    return f"{value:.0f}" if abs(value) >= 100 else sig(value, 2)


def sci(value, digits):
    """LaTeX math 'm\\times10^{e}' with the mantissa to the given significant digits."""
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = round(value / 10**exponent, digits - 1)
    if abs(mantissa) >= 10:
        exponent += 1
        mantissa /= 10
    return rf"{mantissa:.{digits - 1}f}\times10^{{{exponent}}}"


def order(value):
    return rf"10^{{{int(round(np.log10(value)))}}}"


def percent_change(dex):
    return 100 * (10 ** abs(dex) - 1)


def angle_runs(angles, spacing):
    """'$74^\\circ$--$104^\\circ$ and $144^\\circ$--$334^\\circ$' for runs of equally spaced angles."""
    angles = sorted(int(a) for a in angles)
    runs, start = [], angles[0]
    for previous, current in zip(angles, angles[1:] + [None]):
        if current is None or current - previous != spacing:
            runs.append(rf"${start}^\circ$" if start == previous else rf"${start}^\circ$--${previous}^\circ$")
            start = current
    return runs[0] if len(runs) == 1 else ", ".join(runs[:-1]) + " and " + runs[-1]


class Numbers:
    """Named numbers: TeX text, unrounded value and source of each."""

    def __init__(self):
        self.items = {}

    def add(self, name, tex, value, source, description):
        if not re.fullmatch(r"Num[A-Z][A-Za-z]*", name) or name in self.items:
            raise ValueError(f"Invalid or duplicate macro name: {name}")
        if isinstance(value, np.generic):
            value = value.item()
        self.items[name] = dict(tex=tex, value=value, source=source, description=description)

    def tex(self):
        lines = [
            "% Numbers quoted in the paper, written by scripts/analysis/paper.py.",
            "% Each macro: description; source (file in the data root and field).",
            "% Values containing \\times or ^ are for math mode.",
            "",
        ]
        for name, item in self.items.items():
            lines.append(f"% {item['description']}; source: {item['source']}")
            lines.append(f"\\newcommand{{\\{name}}}{{{item['tex']}}}")
        return "\n".join(lines) + "\n"

    def json(self):
        return dict(schema="analysis-paper-numbers", numbers=self.items)


# ----------------------------------------------------------------------------- inputs
class Inputs:
    """Access to the files of completed stages; records every consumed file."""

    def __init__(self):
        self.consumed = []

    def stage(self, directory, stage, files):
        directory = Path(directory).resolve()
        record = provenance.verify_stage(directory)
        if record["stage"] != stage:
            raise ValueError(f"{directory}: expected stage {stage}, found {record['stage']}")
        paths = [directory / f for f in files]
        provenance.require_declared_outputs(directory, paths)
        self.consumed += [provenance.manifest_path(directory)] + paths
        return paths

    def file(self, path):
        path = Path(path).resolve()
        self.consumed.append(path)
        return path


def npz(path):
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def read_json(path):
    return json.loads(Path(path).read_text())


def radial_tables(args, plan, inputs, environment):
    """Radial-table paths: --radial-* > input root (INPUT_LAYOUT) > raptor/plan.json.

    The SHA-256 of each table must equal the one recorded in the plan.
    """
    root = input_root(args, environment)
    tables = {}
    for key, option in (("low", args.radial_low), ("high", args.radial_high)):
        record = plan["radial_tables"][key]
        if option is not None:
            path = option
        elif root is not None:
            path = input_path(root, f"radial.{key}")
        else:
            path = Path(record["path"])
        if provenance.sha256(path) != record["sha256"]:
            raise ValueError(f"Radial table {path} differs from the one recorded in the RAPTOR plan")
        tables[key] = (np.loadtxt(inputs.file(path), delimiter=","), record["spin"])
    return tables


def raptor_axion_source(args, config, environment):
    """src/axion.c of the RAPTOR checkout: clean, HEAD = raptor.source.commit, remote = repository.

    The pinned commit identifies the file (code, not a data input), so it is not recorded
    as a stage input.
    """
    root = raptor_source_root(args, environment)
    if root is None:
        raise ValueError("Provide --raptor-source-root or $EHT_RAPTOR_SOURCE_ROOT (pinned RAPTOR checkout)")
    root = Path(root).resolve(strict=True)
    _clean_source(root, config["raptor"]["source"])
    return root / "src" / "axion.c"


def window_constants(axion_source):
    """W(r) = exp(-(r/r_w)^n) of the pinned RAPTOR core: (r_w, n)."""
    matches = _WINDOW.findall(Path(axion_source).read_text())
    if len(matches) != 1:
        raise ValueError("RAPTOR field window not found exactly once in axion.c")
    return float(matches[0][0]), float(matches[0][1])


# ----------------------------------------------------------------------------- numbers
def add_scales(numbers, config, times_tg, lag_hours, pairs):
    scale = physical_scale(config)
    tg, rg = scale.tg_hours, scale.angular_rg_uas
    numbers.add("NumTgHours", sig(tg, 3), tg, "experiment.yaml shared (physical_scale)", "t_g in hours")
    numbers.add(
        "NumRgMicroarcsec",
        sig(rg, 3),
        rg,
        "experiment.yaml shared (physical_scale)",
        "angular size of r_g in microarcseconds",
    )
    camera = config["raptor"]["camera_fov_rg"] * rg
    numbers.add(
        "NumCameraFovMicroarcsec",
        sig(camera, 3),
        camera,
        "experiment.yaml raptor.camera_fov_rg",
        "RAPTOR camera width in microarcseconds",
    )
    labels = config["raptor"]["snapshots"]
    count = len(times_tg)
    if count != (labels["stop"] - labels["start"]) // labels["step"] + 1:
        raise ValueError("Delivered snapshot count differs from raptor.snapshots")
    numbers.add(
        "NumSnapshots", str(count), count, "raptor/images generated.json times_tg", "GRMHD snapshots"
    )
    span = times_tg[-1] - times_tg[0]
    numbers.add(
        "NumSpanTg",
        f"{span:g}",
        span,
        "raptor/images generated.json times_tg",
        "time spanned by the snapshots in t_g",
    )
    numbers.add(
        "NumSpanDays",
        sig(span * tg / 24, 2),
        span * tg / 24,
        "generated.json times_tg; t_g",
        "time spanned by the snapshots in days",
    )
    numbers.add(
        "NumSimTimeStartTg",
        f"{times_tg[0]:g}",
        times_tg[0],
        "generated.json times_tg[0]",
        "simulation time of the first snapshot (t_g)",
    )
    numbers.add(
        "NumSimTimeEndTg",
        f"{times_tg[-1]:g}",
        times_tg[-1],
        "generated.json times_tg[-1]",
        "simulation time of the last snapshot (t_g)",
    )
    numbers.add(
        "NumLagHours",
        sig(lag_hours, 3),
        lag_hours,
        "analysis/constraints report.json background 1d lag_hours",
        "background lag in hours",
    )
    numbers.add(
        "NumBackgroundPairs",
        str(pairs),
        pairs,
        "analysis/constraints results.npz background/1d/differences",
        "lagged snapshot pairs of the background",
    )
    period = 2 * np.pi * ORBIT_RADIUS_RG**1.5 * tg / 24
    numbers.add(
        "NumOrbitalPeriod" + word(int(ORBIT_RADIUS_RG)) + "RgDays",
        sig(period, 2),
        period,
        "2 pi r^{3/2} t_g",
        f"Newtonian orbital period at {ORBIT_RADIUS_RG:g} r_g in days",
    )
    gap = config["analysis"]["inference"]["day_gap_hours"]
    n = config["shared"]["principal_n"]
    alphas = config["shared"]["alphas"]
    for alpha in (alphas[0], alphas[-1]):
        frequency = omega(alpha, n) / tg  # rad per hour
        mass = alpha * HBAR_EV_S / scale.tg_seconds
        numbers.add(
            f"NumAxionMass{alpha_word(alpha)}EV",
            sci(mass, 2),
            mass,
            "alpha hbar / t_g",
            f"axion mass at alpha={alpha:.2f} in eV (math mode)",
        )
        days = 2 * np.pi / frequency / 24
        numbers.add(
            f"NumPeriodDays{alpha_word(alpha)}",
            sig(days, 2),
            days,
            "2 pi / omega(alpha)",
            f"oscillation period at alpha={alpha:.2f} in days",
        )
        factor = 2 * np.sin(frequency * gap / 2)
        numbers.add(
            f"NumDayDiffFactor{alpha_word(alpha)}",
            sig(factor, 2),
            factor,
            "2 sin(omega day_gap_hours / 2)",
            f"one-day difference factor at alpha={alpha:.2f}",
        )
    alpha, spin = alphas[0], config["raptor"]["fluid_spin"]
    growth = GROWTH_RATE_DENOMINATOR * tg / (spin * alpha**9) / YEAR_HOURS
    numbers.add(
        f"NumGrowthTimeYears{alpha_word(alpha)}",
        sci(growth, 1),
        growth,
        "24 t_g / (a alpha^9), a = raptor.fluid_spin",
        f"field e-folding time at alpha={alpha:.2f} in years",
    )
    cloud = config["analysis"]["cloud"]
    for alpha in (alphas[0], PAPER_ALPHA, alphas[-1]):
        b = cloud_amplitude_scaling(
            alpha,
            coefficient=cloud["coefficient"],
            pivot_alpha=cloud["pivot_alpha"],
            exponent=cloud["exponent"],
        )
        numbers.add(
            f"NumCloudB{alpha_word(alpha)}",
            f"{b:.2f}",
            b,
            "experiment.yaml analysis.cloud",
            f"cloud amplitude b at alpha={alpha:.2f}",
        )
    numbers.add(
        "NumPaperAlpha",
        f"{PAPER_ALPHA:.2f}",
        PAPER_ALPHA,
        "scripts/analysis/paper.py PAPER_ALPHA",
        "alpha of the response maps, chi^2 table and fit figure",
    )
    numbers.add(
        "NumPaperSnapshot",
        str(PAPER_SNAPSHOT_LABEL),
        PAPER_SNAPSHOT_LABEL,
        "scripts/analysis/paper.py PAPER_SNAPSHOT_LABEL",
        "GRMHD label of the response maps",
    )


def radial_profiles(config, tables):
    """[(alpha, spin, high table?, r, R/Rmax)] exactly as assigned by raptor.alpha_table."""
    profiles = []
    for alpha in config["shared"]["alphas"]:
        key = config["raptor"]["alpha_table"][f"{alpha:.2f}"]
        table, spin = tables[key]
        curve = table[np.isclose(table[:, 0], alpha, atol=1e-8, rtol=0)]
        if len(curve) < 2:
            raise ValueError(f"No radial profile for alpha={alpha}")
        curve = curve[np.argsort(curve[:, 1])]
        profiles.append((alpha, spin, key == "high", curve[:, 1], curve[:, 2]))
    return profiles


def add_radial(numbers, profiles, window):
    for alpha, _spin, _high, r, response in profiles:
        peak = r[np.argmax(response)]
        numbers.add(
            f"NumRadialPeakRg{alpha_word(alpha)}",
            f"{peak:.0f}",
            peak,
            "radial table of raptor.alpha_table (raptor/plan.json)",
            f"radius of the maximum of R_211 at alpha={alpha:.2f} (r_g)",
        )
    radius, exponent = window
    numbers.add(
        "NumWindowRadiusRg",
        f"{radius:g}",
        radius,
        AXION_SOURCE,
        "field window radius r_w of W(r)=exp[-(r/r_w)^n] (r_g)",
    )
    numbers.add(
        "NumWindowExponent",
        f"{exponent:g}",
        exponent,
        AXION_SOURCE,
        "field window exponent n",
    )
    value = np.exp(-((WINDOW_SAMPLE_RG / radius) ** exponent))
    numbers.add(
        "NumWindowAt" + word(int(WINDOW_SAMPLE_RG)) + "Rg",
        f"{value:.2f}",
        value,
        "W(r) of axion.c",
        f"W at {WINDOW_SAMPLE_RG:g} r_g",
    )


def add_signal(numbers, amplitude_deg, sector_mean_deg, sector_fraction):
    numbers.add(
        "NumResponseMinDeg",
        sig(amplitude_deg.min(), 2),
        amplitude_deg.min(),
        "raptor/images res-100/alpha-* snapshot PAPER_SNAPSHOT_LABEL, pixel response amplitude",
        "minimum response amplitude per unit c of the paper snapshot (deg)",
    )
    numbers.add(
        "NumResponseMaxDeg",
        sig(amplitude_deg.max(), 2),
        amplitude_deg.max(),
        "raptor/images res-100/alpha-* snapshot PAPER_SNAPSHOT_LABEL, pixel response amplitude",
        "maximum response amplitude per unit c of the paper snapshot (deg)",
    )
    for label, f in (("Min", np.min), ("Max", np.max)):
        value = f(sector_mean_deg)
        numbers.add(
            f"NumSectorTemplate{label}Deg",
            sig(value, 2),
            value,
            "analysis/expected-signal expected.npz 1d/amplitude_mean",
            f"{label.lower()} sector template amplitude per unit c (deg)",
        )
    for label, f in (("Min", np.min), ("Median", np.median), ("Max", np.max)):
        value = 100 * f(sector_fraction)
        numbers.add(
            f"NumSectorTemplateScatter{label}Percent",
            f"{value:.0f}",
            value,
            "expected.npz 1d/amplitude_std / 1d/amplitude_mean",
            f"{label.lower()} fractional snapshot scatter of the sector template (percent)",
        )


def add_model_vs_reconstruction(numbers, flux, recon_flux, model_m, model_beta, recon_m, recon_beta):
    for label, value in (("", flux.mean()), ("Min", flux.min()), ("Max", flux.max())):
        numbers.add(
            f"NumModelFlux{label}Jy",
            f"{value:.2f}",
            value,
            "raptor/images res-400 background stokes (sum I dOmega, state 0)",
            f"{'mean' if not label else label.lower()} 230 GHz flux of the simulated images (Jy)",
        )
    numbers.add(
        "NumReconFluxJy",
        f"{recon_flux:.2f}",
        recon_flux,
        "eht/ensemble global.npz total_I",
        "mean total flux of the reconstructions (Jy)",
    )
    excess = 100 * (flux.mean() / recon_flux - 1)
    numbers.add(
        "NumModelFluxExcessPercent",
        f"{excess:.0f}",
        excess,
        "model flux / reconstruction flux",
        "excess of the mean simulated flux over the reconstructions (percent)",
    )
    low, high = np.percentile(model_m, [5, 95])
    for name, value, text in (
        ("NumModelPolPercent", model_m.mean(), "mean"),
        ("NumModelPolLowPercent", low, "5th percentile"),
        ("NumModelPolHighPercent", high, "95th percentile"),
    ):
        numbers.add(
            name,
            f"{100 * value:.1f}",
            100 * value,
            "analysis/expected-signal background.npy",
            f"{text} resolved linear polarization fraction of the simulated images (percent)",
        )
    numbers.add(
        "NumModelPolApproxPercent",
        f"{100 * model_m.mean():.0f}",
        100 * model_m.mean(),
        "analysis/expected-signal background.npy",
        "mean simulated polarization fraction, rounded",
    )
    for name, value in (("NumReconPolMinPercent", min(recon_m)), ("NumReconPolMaxPercent", max(recon_m))):
        numbers.add(
            name,
            f"{100 * value:.1f}",
            100 * value,
            "eht/ensemble global.npz m_resolved",
            "per-day mean resolved polarization fraction of the reconstructions, extreme day (percent)",
        )
    ratio = model_m.mean() / np.mean(recon_m)
    numbers.add(
        "NumModelToReconPolRatio",
        f"{ratio:.0f}",
        ratio,
        "model / mean of the four days",
        "ratio of simulated to reconstructed polarization fraction, rounded",
    )
    numbers.add(
        "NumModelBetaTwo",
        sig(model_beta.mean(), 2),
        model_beta.mean(),
        "analysis/expected-signal background.npy (global_diagnostics)",
        "mean |beta_2| of the simulated images",
    )
    for name, value in (("NumReconBetaTwoMin", min(recon_beta)), ("NumReconBetaTwoMax", max(recon_beta))):
        numbers.add(
            name,
            sig(value, 2),
            value,
            "eht/ensemble global.npz beta2_real, beta2_imag",
            "per-day mean |beta_2| of the reconstructions, extreme day",
        )


def dterm_statistics(observations):
    covariance = observations["pair_covariances"]
    sigma = np.sqrt(np.diagonal(covariance, axis1=-2, axis2=-1))
    correlation = covariance / (sigma[:, :, None] * sigma[:, None, :])
    return sigma, correlation


def add_observations(numbers, obs, info, background, config, branch_minimum):
    spacing = config["analysis"]["features"]["sector_spacing_degrees"]
    for dim, word_dim in DIMENSIONS.items():
        n = len(obs[dim]["selected_indices"])
        numbers.add(
            f"Num{word_dim}",
            str(n),
            n,
            f"analysis/constraints results.npz observations/{dim}/selected_indices",
            f"selected {word_dim.lower()}",
        )
        numbers.add(
            f"Num{word_dim[:-1]}Components",
            str(2 * n),
            2 * n,
            f"results.npz observations/{dim}",
            f"length of the {dim} data vector (two pairs)",
        )
        sigma, correlation = dterm_statistics(obs[dim])
        degrees = np.rad2deg(sigma)
        for label, value in (("Min", degrees.min()), ("Median", np.median(degrees)), ("Max", degrees.max())):
            numbers.add(
                f"NumDtermSigma{word_dim}{label}Deg",
                f"{value:.1f}",
                value,
                f"results.npz observations/{dim}/pair_covariances",
                f"{label.lower()} marginal D-term sigma of the {dim} day differences (deg)",
            )
        iu = np.triu_indices(n, 1)
        medians = [np.median(np.abs(c[iu])) for c in correlation]
        for label, value in (("Min", min(medians)), ("Max", max(medians))):
            numbers.add(
                f"NumDtermCorr{word_dim}{label}",
                f"{value:.2f}",
                value,
                f"results.npz observations/{dim}/pair_covariances",
                f"median |correlation| between {dim} features, {label.lower()} over the two pairs",
            )
        if dim == "2d":
            coordinates = obs[dim]["coordinates"]
            separation = np.linalg.norm(coordinates[:, None] - coordinates[None], axis=-1)[iu]
            if not np.any(separation < CLOSE_SEPARATION_UAS):
                raise ValueError(f"No selected pixel pair closer than {CLOSE_SEPARATION_UAS:g} uas")
            close = [np.median(np.abs(c[iu])[separation < CLOSE_SEPARATION_UAS]) for c in correlation]
            for label, value in (("Min", min(close)), ("Max", max(close))):
                numbers.add(
                    f"NumDtermCorrClosePixels{label}",
                    f"{value:.1f}",
                    value,
                    "results.npz observations/2d/pair_covariances, coordinates",
                    f"median |correlation| of pixels closer than {CLOSE_SEPARATION_UAS:g} uas, "
                    f"{label.lower()} over pairs",
                )
        conditions = np.asarray(info[dim]["pair_condition_numbers"], dtype=float)
        if dim == "1d":
            for k, value in enumerate(conditions):
                numbers.add(
                    f"NumConditionSectorsPair{word(k + 1)}",
                    sci(value, 2),
                    value,
                    "results.npz observations/1d/pair_condition_numbers",
                    f"condition number of the sector pair-{k + 1} covariance (math mode)",
                )
        else:
            value = float(np.exp(np.mean(np.log(conditions))))
            numbers.add(
                "NumConditionPixelsOrder",
                order(value),
                value,
                "results.npz observations/2d/pair_condition_numbers",
                "order of magnitude of the pixel pair condition numbers (math mode)",
            )
        largest = np.rad2deg(np.abs(obs[dim]["pair_differences"]).max())
        numbers.add(
            f"NumMaxAbsDiff{word_dim}Deg",
            f"{largest:.0f}",
            largest,
            f"results.npz observations/{dim}/pair_differences",
            f"largest absolute observed {dim} day difference (deg)",
        )
        sigma_bg, mean_bg = (float(np.rad2deg(background[dim][k])) for k in ("sigma_radians", "mean_radians"))
        numbers.add(
            f"NumSigmaBg{word_dim}Deg",
            f"{sigma_bg:.2f}",
            sigma_bg,
            f"report.json background {dim} sigma_radians",
            f"GRMHD background sigma, {dim} (deg)",
        )
        numbers.add(
            f"NumMeanBg{word_dim}Deg",
            f"{mean_bg:.2f}",
            mean_bg,
            f"report.json background {dim} mean_radians",
            f"GRMHD background mean, {dim} (deg)",
        )
    numbers.add(
        "NumSectorAngles",
        angle_runs(obs["1d"]["selected_indices"], spacing),
        [int(a) for a in obs["1d"]["selected_indices"]],
        "results.npz observations/1d/selected_indices",
        "position angles of the selected sectors (text with inline math)",
    )
    numbers.add(
        "NumMinBranchDistanceSigma",
        f"{branch_minimum:.1f}",
        branch_minimum,
        "report.json cases observed-* branch_risk distance_to_seam_in_sigma",
        "smallest distance of an observed difference from the +-90 deg branch cut (marginal sigma)",
    )


def add_limits(numbers, results):
    alphas = results["observed-std-1d"]["alphas"]
    for data, data_word in DATA_WORDS.items():
        for dim, dim_word in DIMENSIONS.items():
            for mode, mode_word in MODE_WORDS.items():
                c95 = results[f"{data}-{mode}-{dim}"]["c95"]
                for alpha, value in zip(alphas, c95):
                    numbers.add(
                        f"NumLimit{data_word}{dim_word}{mode_word}{alpha_word(alpha)}",
                        sig(value, 3),
                        value,
                        f"analysis/constraints report.json results {data}-{mode}-{dim}",
                        f"c95, {data}, {mode}, {dim}, alpha={alpha:.2f}",
                    )
    for alpha in (alphas[0], alphas[-1]):
        index = alphas.index(alpha)
        values = []
        for dim, dim_word in DIMENSIONS.items():
            value = results[f"observed-cor_fixed_background-{dim}"]["c95"][index]
            values.append(value)
            numbers.add(
                f"NumBaselineApprox{dim_word}{alpha_word(alpha)}",
                approx(value),
                value,
                f"report.json results observed-cor_fixed_background-{dim}",
                f"baseline c95 at alpha={alpha:.2f}, {dim}, rounded",
            )
        for label, value in (("Min", min(values)), ("Max", max(values))):
            numbers.add(
                f"NumBaselineApprox{alpha_word(alpha)}{label}",
                approx(value),
                value,
                "report.json results observed-cor_fixed_background-*",
                f"{label.lower()} baseline c95 over 1D and 2D at alpha={alpha:.2f}, rounded",
            )
    observed = [results[f"observed-{mode}-{dim}"]["c95"][0] for dim in DIMENSIONS for mode in MODES]
    for label, value in (("Min", min(observed)), ("Max", max(observed))):
        numbers.add(
            f"NumLimitRange{alpha_word(alphas[0])}{label}",
            sig(value, 2),
            value,
            "report.json results observed-*",
            f"{label.lower()} observed c95 over all cases at the smallest alpha",
        )
    for dim, dim_word in DIMENSIONS.items():
        for mode in ("cor_fixed_background", "cor"):
            ratio = np.asarray(results[f"observed-{mode}-{dim}"]["c95"]) / np.asarray(
                results[f"zero-data-{mode}-{dim}"]["c95"]
            )
            for label, value in (("Min", ratio.min()), ("Max", ratio.max())):
                numbers.add(
                    f"NumRatio{MODE_WORDS[mode]}{dim_word}{label}",
                    sig(value, 2),
                    value,
                    f"report.json results observed/zero-data-{mode}-{dim}",
                    f"{label.lower()} over alpha of c95(observed)/c95(zero data), {mode}, {dim}",
                )


def chi2_rows(cases):
    """Saved joint-grid fits at PAPER_ALPHA: {(dim, mode): (components, chi2 at c=0, best chi2)}."""
    rows = {}
    for dim in DIMENSIONS:
        for mode in MODES:
            saved = cases[f"observed-{mode}-{dim}"]
            index = int(np.flatnonzero(np.isclose(saved["alphas"], PAPER_ALPHA))[0])
            fit = saved["fits"][index]
            rows[(dim, mode)] = (
                2 * len(saved["selected_indices"]),
                float(fit["data_quadratic"]),
                float(fit["joint_grid_chi2"]),
            )
    return rows


def add_chi2(numbers, rows):
    gains = {}
    for (dim, mode), (_n, zero, best) in rows.items():
        name = f"{DIMENSIONS[dim]}{MODE_WORDS[mode]}"
        source = (
            f"analysis/constraints report.json cases observed-{mode}-{dim} fits at alpha={PAPER_ALPHA:.2f}"
        )
        numbers.add(
            f"NumChiZero{name}",
            f"{zero:.1f}",
            zero,
            source + " data_quadratic",
            f"chi^2 at c=0, {mode}, {dim}",
        )
        numbers.add(
            f"NumChiBest{name}",
            f"{best:.1f}",
            best,
            source + " joint_grid_chi2",
            f"chi^2 at the best grid point, {mode}, {dim}",
        )
        numbers.add(
            f"NumChiGain{name}",
            f"{zero - best:.1f}",
            zero - best,
            source,
            f"chi^2 improvement, {mode}, {dim}",
        )
        gains[(dim, mode)] = zero - best
    case = max(gains, key=gains.get)
    numbers.add(
        "NumChiGainMax",
        f"{gains[case]:.1f}",
        dict(value=gains[case], dimension=case[0], mode=case[1]),
        "largest NumChiGain*",
        f"largest chi^2 improvement (case {case[1]}, {case[0]})",
    )


def add_two_emitter(numbers, figures):
    p = TWO_EMITTER
    errors = []
    for ratio, chi12, phi12 in p["check_points"]:
        k = figures.kappa(ratio, chi12, phi12)
        direct = figures.kappa_direct(ratio, chi12, phi12, p["check_amplitude"], p["check_phases"])
        errors.append(abs(k - direct) / k)
    largest = max(errors)
    bound = 10.0 ** np.ceil(np.log10(largest))
    numbers.add(
        "NumTwoEmitterCheckAmplitude",
        order(p["check_amplitude"]),
        p["check_amplitude"],
        "scripts/analysis/paper.py TWO_EMITTER",
        "amplitude of the direct two-emitter check (math mode)",
    )
    numbers.add(
        "NumTwoEmitterCheckBound",
        order(bound),
        dict(bound=bound, largest_relative_error=largest),
        "kappa formula vs direct evaluation",
        "bound on the relative error of the two-emitter formula (math mode)",
    )


def add_modal_summary(numbers, info, background, cases, results):
    """Export dense calibration-free H3 diagnostics and limits (primary slepian_h3, beam_h3, mode9_h3)."""
    if "slepian_h3" in info and "observed-slepian_h3" in cases:
        s_obs = info["slepian_h3"]
        s_case = cases["observed-slepian_h3"]
        s_bg = background.get("slepian_h3", {})
        numbers.add(
            "NumSlepianPixels",
            str(int(s_obs["pixel_count"])),
            int(s_obs["pixel_count"]),
            "report.json observations/slepian_h3/pixel_count",
            "dense bright-ring pixels projected onto the 2D Slepian bandlimited basis",
        )
        numbers.add(
            "NumSlepianModes",
            str(int(s_obs["mode_count"])),
            int(s_obs["mode_count"]),
            "report.json observations/slepian_h3/mode_count",
            "number of retained zero-mean 2D Slepian eigenmodes",
        )
        numbers.add(
            "NumSlepianComponents",
            str(int(s_obs["dimension"])),
            int(s_obs["dimension"]),
            "report.json observations/slepian_h3/dimension",
            "length of the Slepian H3 data vector (3 adjacent differences x mode_count)",
        )
        if "demeaned_shannon_number" in s_obs:
            numbers.add(
                "NumSlepianShannon",
                f"{float(s_obs['demeaned_shannon_number']):.2f}",
                float(s_obs["demeaned_shannon_number"]),
                "report.json observations/slepian_h3/demeaned_shannon_number",
                "zero-mean 2D Slepian Shannon number inside the EHT baseline disk",
            )
        numbers.add(
            "NumSlepianNullChiSq",
            f"{float(s_case['null_chi2']):.2f}",
            float(s_case["null_chi2"]),
            "report.json cases/observed-slepian_h3/null_chi2",
            "null hypothesis chi^2 of the primary Slepian H3 + Matern-5/2 fit",
        )
        numbers.add(
            "NumSlepianNullChiSqDof",
            f"{float(s_case['null_chi2_dof']):.3f}",
            float(s_case["null_chi2_dof"]),
            "report.json cases/observed-slepian_h3/null_chi2_dof",
            "reduced null hypothesis chi^2/N of the primary Slepian H3 + Matern-5/2 fit",
        )
        lag_params = s_bg.get("lag_parameters", {})
        if lag_params:
            lag_keys = sorted(lag_params, key=int)
            short_p = lag_params[lag_keys[0]]
            numbers.add(
                "NumMaternSigmaShortDeg",
                f"{float(short_p['sigma_degrees']):.2f}",
                float(short_p["sigma_degrees"]),
                f"report.json background/slepian_h3/lag_parameters/{lag_keys[0]}/sigma_degrees",
                "Matern-5/2 single-pixel std (deg) on the short (24h) GRMHD lag",
            )
            numbers.add(
                "NumMaternEllShortUas",
                f"{float(short_p['ell_uas']):.2f}",
                float(short_p["ell_uas"]),
                f"report.json background/slepian_h3/lag_parameters/{lag_keys[0]}/ell_uas",
                "Matern-5/2 correlation length (uas) on the short (24h) GRMHD lag",
            )
            if len(lag_keys) > 1:
                long_p = lag_params[lag_keys[-1]]
                numbers.add(
                    "NumMaternSigmaLongDeg",
                    f"{float(long_p['sigma_degrees']):.2f}",
                    float(long_p["sigma_degrees"]),
                    f"report.json background/slepian_h3/lag_parameters/{lag_keys[-1]}/sigma_degrees",
                    "Matern-5/2 single-pixel std (deg) on the long (96h) GRMHD lag",
                )
                numbers.add(
                    "NumMaternEllLongUas",
                    f"{float(long_p['ell_uas']):.2f}",
                    float(long_p["ell_uas"]),
                    f"report.json background/slepian_h3/lag_parameters/{lag_keys[-1]}/ell_uas",
                    "Matern-5/2 correlation length (uas) on the long (96h) GRMHD lag",
                )
        s_res = results["observed-slepian_h3"]
        for idx, alpha in enumerate(s_res["alphas"]):
            aw = alpha_word(alpha)
            c_val = float(s_res["c95"][idx])
            ga_max = float(s_res["ga_max_rad"][idx])
            numbers.add(
                f"NumLimitSlepian{aw}",
                sig(c_val, 3),
                c_val,
                "report.json results observed-slepian_h3",
                f"Slepian H3 + Matern-5/2 log-uniform 95% upper limit on c at alpha={alpha:.2f}",
            )
            numbers.add(
                f"NumLimitSlepianGaMax{aw}",
                sci(ga_max, 2),
                ga_max,
                "report.json results observed-slepian_h3 ga_max_rad",
                f"Slepian H3 model-independent g_agamma*a_max (rad) at alpha={alpha:.2f} (math mode)",
            )

    if "beam_h3" in info and "observed-beam_h3" in cases:
        b_case = cases["observed-beam_h3"]
        numbers.add(
            "NumBeamNullChiSqDof",
            f"{float(b_case['null_chi2_dof']):.3f}",
            float(b_case["null_chi2_dof"]),
            "report.json cases/observed-beam_h3/null_chi2_dof",
            "reduced null hypothesis chi^2/N of the Beam H3 + Matern-5/2 control fit",
        )
        b_res = results["observed-beam_h3"]
        for idx, alpha in enumerate(b_res["alphas"]):
            aw = alpha_word(alpha)
            c_val = float(b_res["c95"][idx])
            numbers.add(
                f"NumLimitBeam{aw}",
                sig(c_val, 3),
                c_val,
                "report.json results observed-beam_h3",
                f"Beam H3 + Matern-5/2 log-uniform 95% upper limit on c at alpha={alpha:.2f}",
            )

    if "mode9_h3" in info and "observed-mode9_h3" in cases:
        m_obs = info["mode9_h3"]
        m_case = cases["observed-mode9_h3"]
        numbers.add(
            "NumModeNinePixels",
            str(int(m_obs["pixel_count"])),
            int(m_obs["pixel_count"]),
            "report.json observations/mode9_h3/pixel_count",
            "dense bright-ring pixels projected onto the 9-mode calibration-free basis",
        )
        numbers.add(
            "NumModeNineComponents",
            str(int(m_obs["dimension"])),
            int(m_obs["dimension"]),
            "report.json observations/mode9_h3/dimension",
            "length of the 9-mode H3 data vector (3 adjacent differences x 9 modes)",
        )
        numbers.add(
            "NumModeNineNullChiSq",
            f"{float(m_case['null_chi2']):.2f}",
            float(m_case["null_chi2"]),
            "report.json cases/observed-mode9_h3/null_chi2",
            "null hypothesis chi^2 of the 9-mode H3 fit",
        )
        numbers.add(
            "NumModeNineNullChiSqDof",
            f"{float(m_case['null_chi2_dof']):.3f}",
            float(m_case["null_chi2_dof"]),
            "report.json cases/observed-mode9_h3/null_chi2_dof",
            "reduced null hypothesis chi^2/N of the 9-mode H3 fit",
        )
        m_res = results["observed-mode9_h3"]
        leg_2d = results.get("observed-cor_fixed_background-2d", {})
        for idx, alpha in enumerate(m_res["alphas"]):
            aw = alpha_word(alpha)
            c_val = float(m_res["c95"][idx])
            ga_max = float(m_res["ga_max_rad"][idx])
            numbers.add(
                f"NumLimitModeNine{aw}",
                sig(c_val, 3),
                c_val,
                "report.json results observed-mode9_h3",
                f"9-mode H3 log-uniform 95% upper limit on c at alpha={alpha:.2f}",
            )
            numbers.add(
                f"NumLimitModeNineGaMax{aw}",
                sci(ga_max, 2),
                ga_max,
                "report.json results observed-mode9_h3 ga_max_rad",
                f"9-mode H3 model-independent g_agamma*a_max (rad) at alpha={alpha:.2f} (math mode)",
            )
            if "ga_max_rad" in leg_2d:
                ga_2d = float(leg_2d["ga_max_rad"][idx])
                numbers.add(
                    f"NumLimitTwoDCorBgGaMax{aw}",
                    sci(ga_2d, 2),
                    ga_2d,
                    "report.json results observed-cor_fixed_background-2d ga_max_rad",
                    f"2D cor+bg model-independent g_agamma*a_max (rad) at alpha={alpha:.2f} (math mode)",
                )


def table_modal_limits(results):
    if "observed-slepian_h3" in results:
        s_obs = results["observed-slepian_h3"]
        b_obs = results.get("observed-beam_h3")
        m_obs = results.get("observed-mode9_h3")
        leg_2d = results.get("observed-cor_fixed_background-2d", {})
        lines = [
            r"\begin{tabular}{c cc c c c}",
            r"\hline",
            r" & \multicolumn{2}{c}{Slepian H3 (M52, primary)} & Beam H3 (M52) & 9-mode H3 & 2D (cor+bg) \\",
            r"$\alpha$ & $c_{95}$ & $g_{a\gamma\gamma} a_{\max}$ [rad] & $c_{95}$ & $c_{95}$ & $c_{95}$ \\",
            r"\hline",
        ]
        for idx, alpha in enumerate(s_obs["alphas"]):
            row = [
                f"{alpha:.2f}",
                sig(s_obs["c95"][idx], 3),
                f"${sci(s_obs['ga_max_rad'][idx], 2)}$",
                sig(b_obs["c95"][idx], 3) if b_obs is not None else "--",
                sig(m_obs["c95"][idx], 3) if m_obs is not None else "--",
                sig(leg_2d["c95"][idx], 3) if "c95" in leg_2d else "--",
            ]
            lines.append(" & ".join(row) + r" \\")
        lines += [r"\hline", r"\end{tabular}"]
        return "\n".join(lines) + "\n"

    m_obs = results["observed-mode9_h3"]
    m_zero = results.get("zero-data-mode9_h3")
    leg_2d = results.get("observed-cor_fixed_background-2d", {})
    has_2d_ga = "ga_max_rad" in leg_2d
    if has_2d_ga:
        lines = [
            r"\begin{tabular}{c cc cc}",
            r"\hline",
            r" & \multicolumn{2}{c}{2D pixels (cor+bg)} & \multicolumn{2}{c}{9-mode H3 (cal-free)} \\",
            r"$\alpha$ & $c_{95}$ & $g_{a\gamma\gamma} a_{\max}$ [rad] & "
            r"$c_{95}$ & $g_{a\gamma\gamma} a_{\max}$ [rad] \\",
            r"\hline",
        ]
        for idx, alpha in enumerate(m_obs["alphas"]):
            row = [
                f"{alpha:.2f}",
                sig(leg_2d["c95"][idx], 3),
                f"${sci(leg_2d['ga_max_rad'][idx], 2)}$",
                sig(m_obs["c95"][idx], 3),
                f"${sci(m_obs['ga_max_rad'][idx], 2)}$",
            ]
            lines.append(" & ".join(row) + r" \\")
    else:
        lines = [
            r"\begin{tabular}{c ccc}",
            r"\hline",
            r"$\alpha$ & $c_{95}$ (obs) & $c_{95}$ (zero-data) & "
            r"$g_{a\gamma\gamma} a_{\max}$ [rad] \\",
            r"\hline",
        ]
        for idx, alpha in enumerate(m_obs["alphas"]):
            z_val = sig(m_zero["c95"][idx], 3) if m_zero is not None else "--"
            row = [
                f"{alpha:.2f}",
                sig(m_obs["c95"][idx], 3),
                z_val,
                f"${sci(m_obs['ga_max_rad'][idx], 2)}$",
            ]
            lines.append(" & ".join(row) + r" \\")
    lines += [r"\hline", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------------- tables
def table_limits(results, features):
    alphas = results["observed-std-1d"]["alphas"]
    lines = [
        r"\begin{tabular}{c ccc ccc}",
        r"\hline",
        rf" & \multicolumn{{3}}{{c}}{{{features['1d']} sectors}}"
        rf" & \multicolumn{{3}}{{c}}{{{features['2d']} pixels}} \\",
        r"$\alpha$ & std & cor & cor+bg & std & cor & cor+bg \\",
        r"\hline",
    ]
    for index, alpha in enumerate(alphas):
        values = [
            sig(results[f"observed-{mode}-{dim}"]["c95"][index], 3) for dim in DIMENSIONS for mode in MODES
        ]
        lines.append(f"{alpha:.2f} & " + " & ".join(values) + r" \\")
    lines += [r"\hline", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def table_chi2(rows):
    lines = [
        r"\begin{tabular}{l c ccc ccc}",
        r"\hline",
        r" & & \multicolumn{3}{c}{zero signal} & \multicolumn{3}{c}{best fit} \\",
        r"Observable & $N$ & std & cor & cor+bg & std & cor & cor+bg \\",
        r"\hline",
    ]
    for dim, label in DIMENSIONS.items():
        n = rows[(dim, MODES[0])][0]
        zero = [f"{rows[(dim, m)][1]:.1f}" for m in MODES]
        best = [f"{rows[(dim, m)][2]:.1f}" for m in MODES]
        lines.append(f"{label} & {n} & " + " & ".join(zero + best) + r" \\")
    lines += [r"\hline", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------------- run
def background_evpa(frames, dimension, operator):
    """EVPA of every feature of every axion-off frame [t, feature]; 1D uses the aperture operator."""
    values = []
    for frame in frames:
        frame = np.asarray(frame[0])
        if dimension == "1d":
            values.append(_integrate(frame, operator))
        else:
            q, u = frame[..., 1].ravel(), frame[..., 2].ravel()
            theta = 0.5 * np.arctan2(u, q)
            theta[(q == 0) & (u == 0)] = np.nan
            values.append(theta)
    return np.asarray(values)


def paper_snapshot(cube_path, config):
    """Axion-off image and pixel response (amplitude, phase) of snapshot PAPER_SNAPSHOT_LABEL on the sky
    grid, computed from the RAPTOR image cube exactly as scripts/analysis/expected_signal.py does."""
    labels = read_json(cube_path.parent / "generated.json")["snapshot_labels"]
    index = labels.index(PAPER_SNAPSHOT_LABEL)
    geometry = analysis_geometry(config)
    preprocess, aperture = geometry["image_preprocess"], geometry["aperturefit"]
    cube = np.load(cube_path, mmap_mode="r", allow_pickle=False)
    images = [preprocess_frame(cube[index, s], **preprocess) for s in range(17)]
    operator = _operator(preprocess["final_shape"], aperture["fov"], aperture["radial_max"],
                         aperture["window_degrees"], aperture["angular_bins"])
    pixel, _ = snapshot_response(np.stack(images[1:]), operator)
    return images[0], dict(amplitude=pixel[..., 0], phase=pixel[..., 1])


def run(args):
    from eht_axion.analysis import paper_figures as figures
    from scripts.analysis.constraints import theory_aperture_operator
    from eht_axion.evpa import circular_difference

    provenance.reject_directory_symlinks(args.output_root.absolute())
    destination = args.output_root.resolve()
    if destination.exists():
        raise FileExistsError(f"New output root required: {destination}")
    config = json.loads(json.dumps(read_experiment(args.config)))
    inputs, numbers = Inputs(), Numbers()
    constraints = args.constraints.resolve()
    environment = resolve_environment(args)
    axion_source = raptor_axion_source(args, config, environment)
    inputs.stage(constraints, "analysis:constraints", ["report.json", "results.npz"])
    report, records = read_results(constraints, ("observations", "background", "cases"))
    if report["scientific_profile"] != config:
        raise ValueError("The constraints were produced from a different experiment.yaml")
    expected = args.expected_signal.resolve()
    inputs.stage(expected, "analysis:expected-signal", ["expected.npz", "background.npy"])
    paper_cube = image_cube(
        args.raptor_images.resolve(), PAPER_ALPHA, config["raptor"]["response"]["resolution"]
    )
    inputs.stage(paper_cube.parent, "raptor:images", [paper_cube.name, "generated.json"])
    ensemble = args.ensemble.resolve()
    inputs.stage(
        ensemble,
        "eht:ensemble",
        ["report.json", "axes.npz", "global.npz"],
    )
    background_cube = image_cube(
        args.raptor_images.resolve(), None, config["raptor"]["background"]["resolution"]
    )
    inputs.stage(background_cube.parent, "raptor:images", [background_cube.name, "generated.json"])
    plan = read_json(inputs.file(args.raptor_plan))
    tables = radial_tables(args, plan, inputs, environment)

    obs = info = records["observations"]
    background = records["background"]
    background_info = background["1d"]
    observed = {(m, d): records["cases"][f"observed-{m}-{d}"] for d in DIMENSIONS for m in MODES}
    features = {d: len(obs[d]["selected_indices"]) for d in DIMENSIONS}
    rows = chi2_rows(records["cases"])

    scale = physical_scale(config)
    rg_radians = np.deg2rad(scale.angular_rg_uas / 3.6e9)
    n400 = config["raptor"]["background"]["resolution"]
    solid_angle = (config["raptor"]["camera_fov_rg"] / n400 * rg_radians) ** 2
    times = read_json(background_cube.parent / "generated.json")["times_tg"]
    cube = np.load(background_cube, mmap_mode="r", allow_pickle=False)
    flux = np.asarray(cube[:, 0, ..., 0]).sum(axis=(1, 2)) * solid_angle

    add_scales(numbers, config, times, background_info["lag_hours"], len(background["1d"]["differences"]))
    profiles = radial_profiles(config, tables)
    window = window_constants(axion_source)
    add_radial(numbers, profiles, window)

    cloud = config["analysis"]["cloud"]
    b = cloud_amplitude_scaling(
        PAPER_ALPHA,
        coefficient=cloud["coefficient"],
        pivot_alpha=cloud["pivot_alpha"],
        exponent=cloud["exponent"],
    )
    per_c = b / config["raptor"]["response"]["reference_norm"]
    frame, response = paper_snapshot(paper_cube, config)
    amplitude_deg = np.rad2deg(response["amplitude"] * per_c)
    expected_arrays = npz(expected / "expected.npz")
    j = {d: int(np.flatnonzero(np.isclose(expected_arrays[f"{d}/alphas"], PAPER_ALPHA))[0])
         for d in DIMENSIONS}
    sector_mean = np.rad2deg(expected_arrays["1d/amplitude_mean"][j["1d"]] * per_c)
    sector_fraction = (
        expected_arrays["1d/amplitude_std"][j["1d"]] / expected_arrays["1d/amplitude_mean"][j["1d"]]
    )
    add_signal(numbers, amplitude_deg, sector_mean, sector_fraction)

    axes = npz(ensemble / "axes.npz")
    ensemble_report = read_json(ensemble / "report.json")
    if ensemble_report["bunit"].upper() != "JY/PIXEL":
        raise ValueError("Reconstruction flux requires images in Jy/pixel")
    background_frames = np.load(expected / "background.npy", mmap_mode="r", allow_pickle=False)
    model_m, model_beta = [], []
    for item in background_frames:
        values = global_diagnostics(
            np.asarray(item[0]).transpose(1, 0, 2), axes["east_uas"], axes["north_uas"]
        )
        model_m.append(values[2])
        model_beta.append(abs(complex(values[4], values[5])))
    recon = npz(ensemble / "global.npz")
    if [int(d) for d in recon["days"]] != list(EHT_DAYS):
        raise ValueError("EHT ensemble days differ from the experiment")
    column = list(recon["columns"])
    recon_m = [values[:, column.index("m_resolved")].mean() for values in recon["values"]]
    recon_beta = [
        np.abs(values[:, column.index("beta2_real")] + 1j * values[:, column.index("beta2_imag")]).mean()
        for values in recon["values"]
    ]
    recon_flux = np.mean([values[:, column.index("total_I")].mean() for values in recon["values"]])
    add_model_vs_reconstruction(
        numbers, flux, recon_flux, np.asarray(model_m), np.asarray(model_beta), recon_m, recon_beta
    )
    frequency = ensemble_report["frequency_hz"] / 1e9
    numbers.add(
        "NumObsFrequencyGHz",
        f"{frequency:.2f}",
        frequency,
        "eht/ensemble report.json frequency_hz",
        "reference frequency of the EHT data (GHz)",
    )

    branch = min(
        min(entry["distance_to_seam_in_sigma"])
        for saved in observed.values()
        for entry in saved["branch_risk"]
    )
    add_observations(numbers, obs, info, background, config, branch)
    add_limits(numbers, report["results"])
    add_chi2(numbers, rows)
    add_two_emitter(numbers, figures)
    has_slepian = "slepian_h3" in info and "observed-slepian_h3" in records["cases"]
    has_modal = has_slepian or ("mode9_h3" in info and "observed-mode9_h3" in records["cases"])
    if has_modal:
        add_modal_summary(numbers, info, background, records["cases"], report["results"])

    # Unmasked background: every sector / pixel with a defined EVPA in all frames.
    operator = theory_aperture_operator(config)
    lag = config["analysis"]["background"]["lag_frames"]
    unmasked = {}
    for dim in DIMENSIONS:
        theta = background_evpa(background_frames, dim, operator)
        theta = theta[:, np.isfinite(theta).all(axis=0)]
        unmasked[dim] = np.rad2deg(circular_difference(theta[lag:], theta[:-lag])).ravel()

    consumed = sorted(set(inputs.consumed))
    identity = dict(
        schema="analysis-paper",
        sources=dict(
            constraints=str(constraints),
            expected_signal=str(expected),
            ensemble=str(ensemble),
            raptor_images=str(args.raptor_images.resolve()),
            raptor_plan=str(Path(args.raptor_plan).resolve()),
        ),
        presentation=dict(
            paper_alpha=PAPER_ALPHA,
            paper_snapshot_label=PAPER_SNAPSHOT_LABEL,
            ticks=TICKS,
            radial_sample_rg=RADIAL_SAMPLE_RG,
            window_sample_rg=WINDOW_SAMPLE_RG,
            orbit_radius_rg=ORBIT_RADIUS_RG,
            close_separation_uas=CLOSE_SEPARATION_UAS,
            growth_rate_denominator=GROWTH_RATE_DENOMINATOR,
            two_emitter={k: v for k, v in TWO_EMITTER.items()},
        ),
        refitted=False,
    )
    with provenance.stage_directory(
        destination, "analysis:paper", identity, consumed
    ) as out:
        figure_dir = out / "figures"
        figure_dir.mkdir()
        import matplotlib.pyplot as plt

        with plt.rc_context(figures.STYLE):
            high = [alpha for alpha, _s, is_high, _r, _v in profiles if is_high]
            low = [alpha for alpha, _s, is_high, _r, _v in profiles if not is_high]
            switch = (max(low) + min(high)) / 2 if high and low else None
            horizon = 1 + np.sqrt(1 - config["raptor"]["fluid_spin"] ** 2)
            figures.radial_function(figure_dir, profiles, window, horizon, switch, RADIAL_SAMPLE_RG)
            figures.two_photon(figure_dir, TWO_EMITTER["left_ratio"], TWO_EMITTER["right_phi_degrees"])
            fov = config["shared"]["image"]["fov_uas"]
            figures.signal_maps(figure_dir, frame, amplitude_deg, response["phase"], fov, TICKS)
            mean = expected_arrays["2d/amplitude_mean"][j["2d"]]
            fraction = expected_arrays["2d/amplitude_std"][j["2d"]] / mean
            spread = np.rad2deg(expected_arrays["1d/amplitude_std"][j["1d"]] * per_c)
            figures.template_maps(
                figure_dir, np.rad2deg(mean * per_c), fraction, sector_mean, spread, fov
            )
            selected = {
                d: (
                    np.rad2deg(background[d]["differences"]),
                    float(np.rad2deg(background[d]["mean_radians"])),
                    float(np.rad2deg(background[d]["sigma_radians"])),
                )
                for d in DIMENSIONS
            }
            figures.background(figure_dir, selected, unmasked)
            entries = {}
            for d in DIMENSIONS:
                sigma, correlation = dterm_statistics(obs[d])
                coordinates = obs[d]["coordinates"]
                entries[d] = dict(
                    x=coordinates[:, 0] if d == "1d" else np.arange(1, features[d] + 1),
                    sigma_deg=np.rad2deg(sigma),
                    correlation=correlation,
                    separation=np.linalg.norm(coordinates[:, None] - coordinates[None], axis=-1),
                )
            figures.observational_uncertainty(figure_dir, entries)
            fits = {}
            for d in DIMENSIONS:
                saved = observed[("cor_fixed_background", d)]
                k = int(np.flatnonzero(np.isclose(saved["alphas"], PAPER_ALPHA))[0])
                covariance = np.asarray(saved["effective_pair_covariances"])
                fits[d] = dict(
                    x=entries[d]["x"],
                    data_deg=np.rad2deg(obs[d]["pair_differences"]),
                    sigma_deg=np.rad2deg(np.sqrt(np.diagonal(covariance, axis1=-2, axis2=-1))),
                    prediction_deg=np.rad2deg(np.asarray(saved["fits"][k]["prediction_radians"])),
                )
            figures.data_vs_model(
                figure_dir, fits, PAPER_ALPHA, config["analysis"]["features"]["sector_spacing_degrees"]
            )
            curves = {
                (data, mode, d): (
                    report["results"][f"{data}-{mode}-{d}"]["alphas"],
                    report["results"][f"{data}-{mode}-{d}"]["c95"],
                )
                for data in DATA_WORDS
                for mode in MODES
                for d in DIMENSIONS
            }
            figures.limits(figure_dir, curves, features)
            if has_slepian:
                modal_curves = {}
                for track in ("slepian_h3", "beam_h3", "mode9_h3"):
                    for data in DATA_WORDS:
                        key = f"{data}-{track}"
                        if key in report["results"]:
                            modal_curves[(data, track)] = (
                                report["results"][key]["alphas"],
                                report["results"][key]["c95"],
                            )
                s_obs = info["slepian_h3"]
                figures.bandlimited_closure(
                    figure_dir,
                    modal_curves,
                    s_obs["eigenvalues"],
                    int(s_obs["mode_count"]),
                    float(s_obs["demeaned_shannon_number"]),
                    float(s_obs["u_max_glambda"]),
                )
        (out / "numbers.tex").write_text(numbers.tex())
        (out / "numbers.json").write_text(json.dumps(numbers.json(), indent=2, allow_nan=False) + "\n")
        (out / "table-limits.tex").write_text(table_limits(report["results"], features))
        (out / "table-chi2.tex").write_text(table_chi2(rows))
        if has_modal:
            (out / "table-modal-limits.tex").write_text(table_modal_limits(report["results"]))
    print(f"PAPER OUTPUT {destination}: {len(numbers.items)} numbers, {len(figures.FIGURES)} figures")
    return destination


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", type=Path, default=DEFAULT_PATH, help="default: configs/experiment.yaml")
    for name, default in (
        ("constraints", "analysis/constraints"),
        ("expected-signal", "analysis/expected-signal"),
        ("ensemble", "eht/ensemble"),
        ("raptor-images", "raptor/images"),
        ("raptor-plan", "raptor/plan.json"),
        ("output-root", "analysis/paper"),
    ):
        p.add_argument("--" + name, type=Path, help=f"default: {default}")
    p.add_argument(
        "--raptor-source-root",
        dest="source_root",
        type=Path,
        help="RAPTOR checkout at raptor.source (src/axion.c); overrides $EHT_RAPTOR_SOURCE_ROOT",
    )
    for key in ("low", "high"):
        p.add_argument(
            f"--radial-{key}",
            type=Path,
            help=f"default: {INPUT_LAYOUT['radial.' + key]} below --input-root, else the RAPTOR plan path",
        )
    add_input_root_option(p)
    add_data_root_option(p)
    args = p.parse_args(argv)
    fill_defaults(
        p,
        args,
        {
            "constraints": ("analysis.constraints", {}),
            "expected_signal": ("analysis.expected_signal", {}),
            "ensemble": ("eht.ensemble", {}),
            "raptor_images": ("raptor.images", {}),
            "raptor_plan": ("raptor.plan", {}),
            "output_root": ("analysis.paper", {}),
        },
    )
    os.environ.setdefault("MPLBACKEND", "Agg")
    run(args)


if __name__ == "__main__":
    main()
