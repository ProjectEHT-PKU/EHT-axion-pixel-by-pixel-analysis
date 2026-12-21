"""Analysis: constraints on c from the EHT ensembles, with the zero-data control.

Inputs: the expected signal of scripts/analysis/expected_signal.py and the fixed-D EHT ensemble
summary of scripts/eht/summarize.py. Feature selection, cloud model, background and the
inference grid/prior come from experiment.yaml (section analysis). The EHT images
are used as reconstructed (the Paper VII Sec. 5.2 alignment is a zero shift here).
D-draw image scatter is a working covariance, not calibrated noise. Both day
pairs share one phase nuisance parameter, marginalized after multiplying likelihoods.
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import argparse
import csv
import json

from eht_axion.environment import add_data_root_option, fill_defaults
import numpy as np

from eht_axion.analysis.likelihood import MODES, LimitOptions, calculate_observed
from eht_axion.analysis.modal import (
    beam_basis_with_spectrum,
    calibration_free_basis,
    diagonal_modal_background,
    evaluate_evolving_modal_constraints,
    evaluate_modal_constraints,
    matern52_modal_background,
    project_modal_observations,
    slepian_basis_with_spectrum,
    temporal_contrast_matrix,
)
from eht_axion.analysis.model import cloud_amplitude_scaling
from eht_axion.analysis.observations import (
    DAYS, branch_risk, build_observations, covariance_diagnostics, moments,
)
from eht_axion.analysis.posterior import model_independent_coupling_limit
from eht_axion.analysis.results import write_results
from eht_axion.analysis.expected_signal import load_expected_signal
from eht_axion.eht.ensemble import align_ensemble_stokes_i, map_evpa
from eht_axion.experiment import (
    ANGULAR_BINS, DEFAULT_PATH, analysis_geometry, physical_scale, read_experiment,
)
from eht_axion.provenance import (
    describe_inputs, manifest_path, reject_directory_symlinks, require_declared_outputs,
    stage_directory, verify_stage,
)
from eht_axion.raptor.images import input_cadence_hours


# Inter-epoch alignment to Apr 11 via Stokes I 2D normalized cross-correlation (EHT Paper VII Sec. 5.3).
CENTERING = 'stokes-I 2D cross-correlation to Apr 11 (EHT Paper VII Sec. 5.3)'


def options_from_config(config, background_sigma_radians):
    """Bind all physical/prior settings; background must come from verified stage."""
    sigma = background_sigma_radians
    if (isinstance(sigma, (bool, np.bool_)) or not np.isscalar(sigma)
            or not np.isreal(sigma) or not np.isfinite(sigma) or sigma < 0):
        raise ValueError('Background sigma must be finite nonnegative radians')
    settings, cloud = config['analysis']['inference'], config['analysis']['cloud']
    return LimitOptions(
        phase_count=settings['phase_count'], credibility=settings['credibility'],
        coupling_points=settings['coupling_points'], coupling_min=settings['coupling_min'],
        coupling_max=settings['coupling_max'], prior=settings['prior'],
        time_conversion=1 / physical_scale(config).tg_hours,
        exposure_hours=settings['exposure_hours'], day_gap_hours=settings['day_gap_hours'],
        pair_separation_hours=settings['pair_separation_hours'],
        n_principal=config['shared']['principal_n'],
        # Template amplitudes are per unit of the RAPTOR axion normalisation.
        reference_norm=config['raptor']['response']['reference_norm'], cloud_coefficient=cloud['coefficient'],
        cloud_pivot_alpha=cloud['pivot_alpha'], cloud_exponent=cloud['exponent'],
        grmhd_sigma_degrees=float(np.rad2deg(sigma)))


def validate_expected_signal(root, config):
    """Verify analysis:expected-signal: made from the RAPTOR images of this experiment with its geometry."""
    from scripts.analysis.expected_signal import image_inputs, stage_config

    record = verify_stage(root)
    if record['stage'] != 'analysis:expected-signal':
        raise ValueError('Unexpected expected-signal stage')
    cubes = [Path(p) for p in record['inputs'] if Path(p).name == 'stokes.npy']
    if not cubes:
        raise ValueError('Expected-signal stage declares no RAPTOR image cube')
    _, inputs, labels = image_inputs(config, cubes[0].parents[2])
    if record['inputs'] != describe_inputs(inputs):
        raise ValueError('Expected signal was not made from the RAPTOR images of this experiment')
    if record['config'] != json.loads(json.dumps(stage_config(config, labels))):
        raise ValueError('Expected signal differs from the selected geometry')
    path = root / 'expected.npz'
    require_declared_outputs(root, [path])
    products = {}
    for dim in ('1d', '2d'):
        values = load_expected_signal(path, dim)
        if not np.array_equal(values[0], config['shared']['alphas']):
            raise ValueError('Expected-signal alpha grid differs from configuration')
        shape = (ANGULAR_BINS,) if dim == '1d' else (config['shared']['image']['shape'],) * 2
        if values[3].shape != shape:
            raise ValueError('Expected-signal spatial grid differs from configuration')
        products[dim] = values
    return products, [manifest_path(root), path]


def _legacy_extra_limits(alphas, c95_primary, config):
    """Add cloud amplitude scaling b(alpha) and model-independent g_{a gamma gamma}*a_max (rad)."""
    cloud = config['analysis']['cloud']
    b_vals = [float(cloud_amplitude_scaling(float(x), **cloud)) for x in alphas]
    ga_max = [model_independent_coupling_limit(float(c), b)['ga_max_rad']
              for c, b in zip(c95_primary, b_vals)]
    return dict(b_alpha=b_vals, ga_max_rad=ga_max)


def _load_modal_background_evpa(selected, config, source):
    """Load no-axion GRMHD background EVPA cube on the selected dense bright-ring pixels."""
    maps = np.load(source['stokes'], mmap_mode='r', allow_pickle=False)
    n = config['shared']['image']['shape']
    if maps.ndim != 5 or maps.shape[1:] != (1, n, n, 4):
        raise ValueError('Background requires processed (time,1,N,N,4) no-axion data')
    bg_evpa = np.empty((len(maps), len(selected)), dtype=float)
    for t_idx, frame in enumerate(maps):
        pixels = frame[0].reshape(-1, 4)[selected]
        if np.any((pixels[:, 1] == 0) & (pixels[:, 2] == 0)):
            raise ValueError('Undefined selected modal background EVPA')
        theta = 0.5 * np.arctan2(pixels[:, 2], pixels[:, 1])
        if not np.isfinite(theta).all():
            raise ValueError('Nonfinite selected modal background EVPA')
        bg_evpa[t_idx] = theta
    return bg_evpa


def selected_modal_background(
    selected, basis, contrast, config, source, *, coords=None, background_model='diagonal',
    bg_evpa=None,
):
    """GRMHD background covariance on dense ring pixels ('matern52' or 'diagonal')."""
    if bg_evpa is None:
        bg_evpa = _load_modal_background_evpa(selected, config, source)
    modal = config['analysis']['modal']
    if background_model == 'matern52':
        if coords is None:
            raise ValueError('coords are required for matern52 modal background')
        coords_arr = np.asarray(coords, dtype=float)
        bg = matern52_modal_background(
            bg_evpa, coords_arr[:, 0], coords_arr[:, 1], basis, contrast,
            offsets_frames=modal['background_offsets_frames'],
        )
    elif background_model == 'diagonal':
        bg = diagonal_modal_background(
            bg_evpa, basis, contrast,
            offsets_frames=modal['background_offsets_frames'],
        )
    else:
        raise ValueError(f'Unsupported modal background_model: {background_model}')
    record = dict(source, **bg, background_model=background_model, selected_indices=np.asarray(selected))
    return bg['covariance'], record


def _load_modal_snapshot_responses(expected_root, config, selected_indices):
    """Load per-snapshot pixel responses (times_hr, amps, phis) for all alphas from RAPTOR cubes."""
    from eht_axion.analysis.expected_signal import _operator, alpha_responses
    from eht_axion.raptor.layout import image_cube

    record = verify_stage(expected_root)
    cubes = [Path(p) for p in record['inputs'] if Path(p).name == 'stokes.npy']
    images_root = cubes[0].parents[2]
    geometry = analysis_geometry(config)
    preprocess, aperture = geometry['image_preprocess'], geometry['aperturefit']
    operator = _operator(
        preprocess['final_shape'], aperture['fov'], aperture['radial_max'],
        aperture['window_degrees'], aperture['angular_bins'],
    )
    res_n = int(config['raptor']['response']['resolution'])
    tg_hours = physical_scale(config).tg_hours
    sel = np.asarray(selected_indices, dtype=int)
    out = {}
    for alpha in config['shared']['alphas']:
        alpha_f = float(alpha)
        cube_path = image_cube(images_root, alpha_f, res_n)
        gen = json.loads((cube_path.parent / 'generated.json').read_text())
        times_hr = np.asarray(gen['times_tg'], dtype=float) * tg_hours
        cube = np.load(cube_path, mmap_mode='r', allow_pickle=False)
        pix_resp, _ = alpha_responses(cube, preprocess, operator)
        flat = pix_resp.reshape(len(pix_resp), -1, 3)[:, sel, :]
        amps, phis = flat[:, :, 0], flat[:, :, 1]
        if not (np.isfinite(amps).all() and np.isfinite(phis).all()):
            raise ValueError(f'Nonfinite snapshot pixel responses at alpha={alpha_f:.2f}')
        out[alpha_f] = (times_hr, amps, phis)
    return out


def save_results(out, products, prepared, config, sigmas, identity, *, expected_root=None,
                 snapshot_responses=None):
    """Run legacy 1D sector cases plus dense calibration-free H3 tracks, each with zero-data controls."""
    results, table = {}, []
    sections = dict(observations={}, background={}, cases={})
    for dim in ('1d',):
        alpha, amp, phase, _ = products[dim]
        selected, samples, coordinates, selection = prepared[dim]
        observed, zero_data, diagnostics = build_observations(
            samples, selected, resultant_min=identity['resultant_min'])
        positions = diagnostics['retained_initial_positions']
        sections['observations'][dim] = dict(
            diagnostics, selection=selection, selected_indices=observed.selected_indices,
            coordinates=np.asarray(coordinates)[positions], means=np.asarray(observed.means),
            standard_deviations=np.asarray(observed.standard_deviations),
            covariances=np.asarray(observed.covariances),
            pair_differences=observed.pair_differences,
            pair_covariances=np.asarray(observed.pair_covariances),
            zero_data_pair_differences=zero_data.pair_differences,
            evpa_samples_radians=np.stack(samples)[:, :, positions])
        sigmas[dim], sections['background'][dim] = selected_background(
            dim, observed.selected_indices, config, sigmas[dim])
        options = options_from_config(config, sigmas[dim])
        for mode in MODES:
            for label, data in (('observed', observed), ('zero-data', zero_data)):
                a, cuts, diagnostic = calculate_observed(
                    data, amp, phase, alphas=alpha, dimension=dim, mode=mode, options=options)
                effective_covariances = diagnostic.get('effective_pair_covariances')
                if effective_covariances is not None:
                    effective_covariances = np.asarray(effective_covariances)
                    diagnostic['working_covariance_diagnostics'] = covariance_diagnostics(
                        effective_covariances)
                    diagnostic['branch_risk'] = branch_risk(data.pair_differences, effective_covariances)
                diagnostic['observed_mean_definition'] = diagnostics['mean_definition']
                key = f'{label}-{mode}-{dim}'
                sections['cases'][key] = dict(diagnostic, log10_c95=cuts)
                c95_vals = (10**cuts).tolist()
                extra = _legacy_extra_limits(a, c95_vals, config)
                results[key] = dict(alphas=a.tolist(), c95=c95_vals,
                                    log10_c95=cuts.tolist(), features=len(observed.selected_indices),
                                    **extra)
                table.extend(dict(data=label, mode=mode, dimension=dim, alpha=float(x),
                                  log10_c95=float(y), c95=float(10**y)) for x, y in zip(a, cuts))
                print(key, cuts, flush=True)
    with (out / 'constraints.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            'data', 'mode', 'dimension', 'alpha', 'log10_c95', 'c95'])
        writer.writeheader()
        writer.writerows(table)

    modal_table = []
    modal_tracks_run = []
    if 'mode9_h3' in prepared:
        alpha, amp, phase, _ = products['2d']
        dense_sel, dense_samples, dense_fid, dense_coords, dense_selection = prepared['mode9_h3']
        daily_moments = [moments(v) for v in dense_samples]
        good = np.logical_and.reduce([m[2] >= identity['resultant_min'] for m in daily_moments])
        modal_cfg = config['analysis']['modal']
        mode_count = int(modal_cfg['mode_count'])
        min_required = max(9, mode_count)
        if int(good.sum()) <= min_required:
            raise ValueError(
                f'Not enough concentrated dense ring pixels (>{min_required} required) for modal tracks'
            )
        retained_indices = np.asarray(dense_sel)[good]
        retained_coords = np.asarray(dense_coords)[good]
        retained_samples = [np.asarray(v, dtype=float)[:, good] for v in dense_samples]
        retained_fid = np.asarray(dense_fid, dtype=float)[:, good]
        contrast = temporal_contrast_matrix(modal_cfg['temporal_scheme'])
        img_cfg = config['shared']['image']
        pixel_size_uas = float(img_cfg['fov_uas']) / float(img_cfg['shape'])
        blur_fwhm_uas = float(config['shared']['image']['blur_fwhm_uas'])
        u_max_glambda = float(modal_cfg['u_max_glambda'])
        bg_source = sigmas['mode9_h3']
        bg_evpa = _load_modal_background_evpa(retained_indices, config, bg_source)
        modal_options = options_from_config(config, 0.0)
        if snapshot_responses is None and expected_root is not None:
            snapshot_responses = _load_modal_snapshot_responses(expected_root, config, retained_indices)

        slepian_info = slepian_basis_with_spectrum(
            retained_coords[:, 0], retained_coords[:, 1],
            mode_count=mode_count, pixel_size_uas=pixel_size_uas, u_max_glambda=u_max_glambda,
        )
        beam_info = beam_basis_with_spectrum(
            retained_coords[:, 0], retained_coords[:, 1],
            mode_count=mode_count, beam_fwhm_uas=blur_fwhm_uas,
        )
        mode9_basis = calibration_free_basis(
            retained_coords[:, 0], retained_coords[:, 1], basis='mode9_cal_free',
        )

        track_specs = [
            (
                'slepian_h3',
                slepian_info['basis'],
                modal_cfg['background_model'],
                dict(
                    basis_name='slepian_cal_free',
                    eigenvalues=slepian_info['eigenvalues'],
                    shannon_number=slepian_info['shannon_number'],
                    demeaned_shannon_number=slepian_info['demeaned_shannon_number'],
                    cutoff_eigenvalue=slepian_info['cutoff_eigenvalue'],
                    u_max_glambda=u_max_glambda,
                    pixel_size_uas=pixel_size_uas,
                ),
            ),
            (
                'beam_h3',
                beam_info['basis'],
                modal_cfg['background_model'],
                dict(
                    basis_name='beam_cal_free',
                    eigenvalues=beam_info['eigenvalues'],
                    beam_fwhm_uas=blur_fwhm_uas,
                    beam_sigma_uas=beam_info['beam_sigma_uas'],
                    cutoff_eigenvalue=beam_info['cutoff_eigenvalue'],
                ),
            ),
            (
                'mode9_h3',
                mode9_basis,
                'diagonal',
                dict(basis_name='mode9_cal_free'),
            ),
        ]

        for track_name, basis, bg_model, extra_obs in track_specs:
            modal_obs = project_modal_observations(retained_samples, retained_fid, basis, contrast)
            bg_cov, bg_record = selected_modal_background(
                retained_indices, basis, contrast, config, bg_source,
                coords=retained_coords, background_model=bg_model, bg_evpa=bg_evpa,
            )
            sections['observations'][track_name] = dict(
                modal_obs, **extra_obs, selection=dense_selection, selected_indices=retained_indices,
                coordinates=retained_coords, basis=basis, contrast=contrast,
                resultant_min=float(identity['resultant_min']),
            )
            sections['background'][track_name] = bg_record
            for label, d_vec in (
                ('observed', modal_obs['data_vector']),
                ('zero-data', np.zeros_like(modal_obs['data_vector'])),
            ):
                if snapshot_responses is not None:
                    m_res = evaluate_evolving_modal_constraints(
                        d_vec, modal_obs['obs_covariance'], bg_cov, snapshot_responses,
                        basis, contrast, alpha, options=modal_options, modal_config=modal_cfg,
                    )
                else:
                    m_res = evaluate_modal_constraints(
                        d_vec, modal_obs['obs_covariance'], bg_cov, amp, phase,
                        retained_indices, basis, contrast, alpha,
                        options=modal_options, modal_config=modal_cfg,
                    )
                key = f'{label}-{track_name}'
                sections['cases'][key] = m_res
                c_arr = np.asarray(m_res['c95'], dtype=float)
                b_arr = np.asarray(m_res['b_alpha'], dtype=float)
                ga_arr = np.asarray(m_res['ga_max_rad'], dtype=float)
                results[key] = dict(
                    alphas=m_res['alphas'].tolist(),
                    c95=c_arr.tolist(),
                    log10_c95=m_res['log10_c95'].tolist(),
                    b_alpha=b_arr.tolist(),
                    ga_max_rad=ga_arr.tolist(),
                    features=int(modal_obs['dimension']),
                    pixels=int(modal_obs['pixel_count']),
                )
                print(key, m_res['log10_c95'], flush=True)
                for x, b_v, c_v, gm, dc2 in zip(
                    m_res['alphas'], b_arr, c_arr, ga_arr, m_res['delta_chi2_max']
                ):
                    modal_table.append(dict(
                        track=track_name, data=label, alpha=float(x), b_alpha=float(b_v),
                        c95=float(c_v), log10_c95=float(np.log10(c_v)),
                        ga_max_rad=float(gm), delta_chi2_max=float(dc2),
                    ))
            modal_tracks_run.append(track_name)

        with (out / 'constraints_modal.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=[
                'track', 'data', 'alpha', 'b_alpha', 'c95', 'log10_c95',
                'ga_max_rad', 'delta_chi2_max',
            ])
            writer.writeheader()
            writer.writerows(modal_table)

    supported = [f'{mode}-1d' for mode in MODES]
    supported.extend(modal_tracks_run)
    primary_modal = 'slepian_h3' if 'slepian_h3' in modal_tracks_run else None
    report = dict(identity, results=results,
                  supported_cases=supported,
                  primary_modal_track=primary_modal,
                  background_sigma_radians={k: v for k, v in sigmas.items() if k == '1d'},
                  credibility=config['analysis']['inference']['credibility'],
                  response_model_variance_included=False,
                  warnings=['D-draw scatter is working covariance, not calibrated measurement noise.',
                            'Independent days assumed; common generating D does not identify cross-day C.',
                            'Local EVPA Gaussian branch; no daily EVPA alignment or offset removal.',
                            'Finite prior/grid conditional credible bounds, not certified exclusions.',
                            'cor_fixed_background adds a fixed scalar GRMHD background variance, '
                            'not a response-model variance.'])
    write_results(out, report, sections)
    return report


def selected_background(dimension, selected, config, source):
    """Pool lagged no-axion differences on the selected 1D azimuthal sectors.

    Integrates the unchanged theory aperture before selecting angular bins.
    No sqrt(2) correction: this sigma describes a day-pair difference directly.
    """
    from eht_axion.evpa import circular_difference
    from eht_axion.analysis.expected_signal import _integrate

    if dimension != '1d':
        raise ValueError("selected_background supports dimension='1d' only")
    maps = np.load(source['stokes'], mmap_mode='r', allow_pickle=False)
    n = config['shared']['image']['shape']
    if maps.ndim != 5 or maps.shape[1:] != (1, n, n, 4):
        raise ValueError('Background requires processed (time,1,N,N,4) no-axion data')
    lag = config['analysis']['background']['lag_frames']
    if lag >= len(maps):
        raise ValueError('Background lag exceeds the number of axion-off frames')
    operator = theory_aperture_operator(config)
    values = []
    for frame in maps:
        theta = _integrate(frame[0], operator)[selected]
        if not np.isfinite(theta).all():
            raise ValueError('No finite-only omission of selected background features allowed')
        values.append(theta)
    values = np.asarray(values)
    differences = circular_difference(values[lag:], values[:-lag])
    center = float(differences.mean())
    sigma = float(np.sqrt(np.mean((differences - center)**2)))
    record = dict(source, dimension=dimension, lag=lag, sigma_radians=sigma, mean_radians=center,
                  lag_hours=lag * source['cadence_hours'], selected_indices=np.asarray(selected),
                  method='pooled centered population MLE; fixed scalar pair-difference variance',
                  cross_feature_covariance_used=False, sqrt2_correction=False,
                  differences=differences, spatial_covariance=np.cov(differences, rowvar=False, ddof=0))
    return sigma, record


def theory_aperture_operator(config):
    """Exactly the RAPTOR fit/background bilinear CSR quadrature in Rg units."""
    from eht_axion.analysis.expected_signal import _operator

    settings = analysis_geometry(config)['aperturefit']
    return _operator(config['shared']['image']['shape'], settings['fov'],
                     settings['radial_max'], settings['window_degrees'], settings['angular_bins'])


def matched_aperture_samples(native_maps, operator):
    """Sector statistics of every EHT draw with exactly the operator used for the expected signal.

    The native maps [draw, y, x] are transposed to the template order [x, y] (axis 0
    west, axis 1 north); sky bin k is centred k degrees east of north. Returns, each of
    shape (draws, ANGULAR_BINS): the sector EVPA (the 1D observable), the sector
    intensity and the I-weighted mean polarized brightness (selection statistics).
    """
    from eht_axion.analysis.expected_signal import _brightness, _integrate

    evpa = np.empty((len(native_maps), ANGULAR_BINS))
    intensity, polarized = np.empty_like(evpa), np.empty_like(evpa)
    for k, frame in enumerate(native_maps):
        frame = frame.transpose(1, 0, 2)
        evpa[k] = _integrate(frame, operator)
        intensity[k], polarized[k] = _brightness(frame, operator)
    return evpa, intensity, polarized


def prepare_constraint_inputs(ensemble, expected, config, products):
    """Read the EHT ensemble (scripts/eht/summarize.py) and select the likelihood features.

    Native[y,x] -> template[x,y], physical (-E,N). Sector EVPAs and sector selection
    statistics use the same quadrature operator as the expected signal. The ensemble holds the
    blurred EHT images (shared.image.blur_fwhm_uas, the same blur as the simulated images).
    """
    features = config['analysis']['features']
    record = verify_stage(ensemble)
    if record['stage'] != 'eht:ensemble':
        raise ValueError('Unexpected EHT ensemble stage')
    report_path = ensemble / 'report.json'
    require_declared_outputs(ensemble, [report_path])
    report = json.loads(report_path.read_text())
    draws = config['eht_imaging']['uncertainty_draws']
    if (report.get('schema') != 'eht-ensemble'
            or report.get('days') != [str(d) for d in DAYS] or report.get('draws_per_day') != draws
            or record['config'].get('draw_count') != draws * len(DAYS)
            or report.get('angle_convention') != 'EVPA radians modulo pi, east of north'
            or report.get('map_order') !=
            'day,draw,y,x,IQUV; native FITS E decreases along x, N increases along y'):
        raise ValueError('Complete audited fixed-D ensemble contract required')
    axes_path = ensemble / 'axes.npz'
    require_declared_outputs(ensemble, [axes_path])
    with np.load(axes_path, allow_pickle=False) as z:
        east_axis, north_axis = z['east_uas'], z['north_uas']
    geometry = analysis_geometry(config)
    # Native maps are [y, x] with E decreasing along x; the expected signal is [x, y] on (-E, N).
    n = config['shared']['image']['shape']
    if east_axis.shape != (n,) or north_axis.shape != (n,):
        raise ValueError('Ensemble grid size differs from shared.image.shape')
    east = np.broadcast_to(np.asarray(east_axis, dtype=float)[:, None], (n, n))
    north = np.broadcast_to(np.asarray(north_axis, dtype=float)[None, :], (n, n))
    if not (np.isfinite(east).all() and np.isfinite(north).all()):
        raise ValueError('Finite physical template-grid east/north coordinates required')
    grid = (np.arange(n) - (n - 1) / 2) * config['shared']['image']['fov_uas'] / n
    if (not np.allclose(east, -np.broadcast_to(grid[:, None], (n, n)), atol=1e-12, rtol=0)
            or not np.allclose(north, np.broadcast_to(grid[None, :], (n, n)), atol=1e-12, rtol=0)):
        raise ValueError('Ensemble sky axes differ from the shared sky grid (-E,N)')
    stokes_path = ensemble / 'stokes.npy'
    require_declared_outputs(ensemble, [stokes_path])
    inputs = [manifest_path(ensemble), report_path, axes_path, stokes_path]
    ensemble_maps = np.load(stokes_path, mmap_mode='r', allow_pickle=False)
    if ensemble_maps.shape != (len(DAYS), draws, n, n, 4):
        raise ValueError('Ensemble Stokes sample shape mismatch')
    pixel_uas = float(config['shared']['image']['fov_uas']) / n
    aligned_maps, alignment_info = align_ensemble_stokes_i(
        ensemble_maps, pixel_uas=pixel_uas, ref_day_index=-1
    )
    data, masks, angular_masks = [], [], []
    operator = theory_aperture_operator(config)
    for maps in aligned_maps:
        aperture, sector_intensity, sector_polarized = matched_aperture_samples(maps, operator)
        # Draw-mean sector statistics; both thresholds always apply
        # (polarization_fraction 0 selects by brightness only).
        intensity_1d, polarized_1d = sector_intensity.mean(axis=0), sector_polarized.mean(axis=0)
        if not (np.isfinite(intensity_1d).all() and np.isfinite(polarized_1d).all()):
            raise ValueError('Nonfinite sector brightness (a sector without positive intensity)')
        angular_masks.append((intensity_1d >= features['intensity_fraction'] * intensity_1d.max())
                             & (polarized_1d >= features['polarization_fraction'] * polarized_1d.max()))
        evpa_maps = map_evpa(np.asarray(maps))
        mean = np.mean(maps, axis=0).transpose(1, 0, 2)
        if not np.isfinite(mean).all():
            raise ValueError('Nonfinite ensemble mean Stokes')
        intensity, polarized = mean[..., 0], np.hypot(mean[..., 1], mean[..., 2])
        if intensity.max() <= 0 or polarized.max() <= 0:
            raise ValueError('Positive intensity and polarization required')
        mask = ((intensity >= features['intensity_fraction'] * intensity.max())
                & (polarized >= features['polarization_fraction'] * polarized.max()))
        mask &= np.isfinite(evpa_maps).all(axis=0).T
        masks.append(mask)
        data.append((evpa_maps, aperture))
    radius = np.hypot(east, north)
    physical_mask = ((radius >= features['min_radius_rg'] * physical_scale(config).angular_rg_uas)
        & (radius <= geometry['metadata']['radial_max_uas']))
    common = np.logical_and.reduce(masks) & physical_mask
    prepared = {}
    finite = np.logical_and.reduce([np.isfinite(v).all(axis=0) for _, v in data])
    sector = (np.arange(ANGULAR_BINS) % features['sector_spacing_degrees']
              == features['sector_offset_degrees'])
    selected = np.flatnonzero(products['1d'][3] & finite
        & np.logical_and.reduce(angular_masks) & sector)
    if not len(selected):
        raise ValueError('No initial 1d features')
    values = [np.asarray(aperture[:, selected], dtype=float) for _, aperture in data]
    coords = selected[:, None].astype(float)
    prepared['1d'] = (selected, values, coords, dict(
        intensity_fraction=features['intensity_fraction'],
        polarization_fraction=features['polarization_fraction'],
        min_radius_rg=features['min_radius_rg'],
        angular_spacing=features['sector_spacing_degrees'],
        angular_offset=features['sector_offset_degrees'],
        coordinates='1d template bin degrees',
        no_evpa_alignment=True, adapter=dict(centering=CENTERING, resolution='blurred',
            spatial='native[y,x] -> template[x,y]', template_axes='(-E,N)',
            angular='sky bin k centred k degrees east of north',
            sector_definition='aperture_operator quadrature on transposed per-draw Stokes, as for the '
                              'expected signal: EVPA 0.5 arg sum W I (Q+iU); selection by draw means of '
                              'sum W I and sum W I |P| / sum W I',
            quadrature=geometry['aperturefit'], qu_rotation='none')))
    # Dense 2D bright-ring pixels for the calibration-free H3 modal tracks.
    dense_valid = products['2d'][3] & common
    dense_selected = np.flatnonzero(dense_valid)
    if len(dense_selected) > 9:
        dr, dc = np.unravel_index(dense_selected, (n, n))
        dn_r, dn_c = dc, dr
        dense_values = [np.asarray(evpa_maps[:, dn_r, dn_c], dtype=float) for evpa_maps, _ in data]
        dense_fid = np.stack([0.5 * np.angle(np.mean(np.exp(2j * arr), axis=0)) for arr in dense_values])
        dense_coords = np.column_stack((east.ravel()[dense_selected], north.ravel()[dense_selected]))
        prepared['mode9_h3'] = (dense_selected, dense_values, dense_fid, dense_coords, dict(
            intensity_fraction=features['intensity_fraction'],
            polarization_fraction=features['polarization_fraction'],
            min_radius_rg=features['min_radius_rg'],
            basis=config['analysis']['modal']['basis'],
            temporal_scheme=config['analysis']['modal']['temporal_scheme'],
            coordinates='east/north uas (all valid bright-ring pixels)',
            no_evpa_alignment=True,
        ))
    stokes_path = expected / 'background.npy'
    require_declared_outputs(expected, [stokes_path])
    # Frame spacing from the GRMHD snapshot times recorded with the background image cube.
    (cube,) = [Path(p) for p in verify_stage(expected)['inputs']
               if Path(p).name == 'stokes.npy' and Path(p).parent.name == 'background']
    cadence = input_cadence_hours(cube, config)
    background_inputs = [stokes_path, cube.parent / 'generated.json']
    sigmas = {dim: dict(stokes=str(stokes_path), cadence_hours=cadence)
              for dim in ('1d', 'mode9_h3')}
    return prepared, inputs, dict(stage=record['stage'], centering=CENTERING,
        alignment=alignment_info,
        background_selection='pooled scalar on 1D sectors; stationary Matern-5/2 distance kernel on '
                             'slepian_h3/beam_h3; empirical diagonal on mode9_h3'), \
        sigmas, background_inputs


def run(args):
    config = read_experiment(args.config)
    features = config['analysis']['features']
    reject_directory_symlinks(args.output_root.absolute())
    if args.output_root.exists():
        raise FileExistsError('New output root required')
    products, inputs = validate_expected_signal(args.expected_signal.resolve(), config)
    prepared, source_inputs, source_identity, sigmas, background_inputs = prepare_constraint_inputs(
        args.ensemble.resolve(), args.expected_signal.resolve(), config, products)
    identity = dict(schema='analysis-constraints',
                    scientific_profile=config,
                    resultant_min=features['resultant_min'], centering=CENTERING,
                    ensemble=source_identity,
                    covariance='D-draw population scatter (independent days); analytical independent-day '
                               'H3 contrast covariance + stationary Matern-5/2 GRMHD distance kernel '
                               'on slepian_h3/beam_h3 (and diagonal reference on mode9_h3)',
                    scope='Bayesian log-uniform credible constraints; 1D azimuthal sectors (H2) + dense '
                          'calibration-free H3 evolving-mixture tracks (primary slepian_h3, control beam_h3, '
                          'ref mode9_h3)')
    inputs += source_inputs + background_inputs
    with stage_directory(args.output_root.resolve(), 'analysis:constraints',
                         identity, inputs) as out:
        if out is not None:
            return save_results(
                out, products, prepared, config, sigmas, identity,
                expected_root=args.expected_signal.resolve(),
            )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, default=DEFAULT_PATH, help='default: configs/experiment.yaml')
    p.add_argument('--ensemble', type=Path, help='scripts/eht/summarize.py stage (default: eht/ensemble)')
    p.add_argument('--expected-signal', type=Path,
                   help='scripts/analysis/expected_signal.py stage (default: analysis/expected-signal)')
    p.add_argument('--output-root', type=Path, help='new directory (default: analysis/constraints)')
    add_data_root_option(p)
    args = p.parse_args(argv)
    fill_defaults(p, args, {'ensemble': ('eht.ensemble', {}),
                            'expected_signal': ('analysis.expected_signal', {}),
                            'output_root': ('analysis.constraints', {})})
    run(args)


if __name__ == '__main__':
    main()
