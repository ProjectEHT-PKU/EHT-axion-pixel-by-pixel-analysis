#!/usr/bin/env python3
"""EHT imaging: Paper IV/VII polarimetric imaging (stages I and fiducial), one day per root.

The fiducial D terms are refined by scripts/eht/refine.py; the D-term Monte Carlo ensemble
is made by scripts/eht/sample.py from the I and refine stages.

Scientific parameters: experiment.yaml (eht_imaging + shared.image); the uvfits file of
each day is verified against its SHA-256 in eht_imaging.inputs. Machine-local locations
(uvfits directory, official script) come from --uvfits-dir and --official-script, else
from the eht/ entries of the input root
(--input-root / EHT_INPUT_ROOT). Not a bitwise reproduction of the published images.

--plan only checks inputs; no optional imaging import or output writes.
Each invocation publishes exactly one transactional stage/day to a new root.
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import argparse
from importlib import metadata
import json
import runpy
from unittest.mock import patch

from eht_axion import experiment
from eht_axion import provenance
from eht_axion.environment import (add_data_root_option, add_input_root_option, fill_defaults,
                                   fill_input_defaults)

I_PRODUCTS = ('final-fixedI.fits', 'clean-gaincal-pol.uvfits')
EHT_STAGES = {'I': 'eht:i', 'fiducial': 'eht:fiducial'}  # --stage -> recorded stage name


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, default=experiment.DEFAULT_PATH,
                   help='default: configs/experiment.yaml')
    p.add_argument('--stage', choices=('I', 'fiducial'), required=True)
    p.add_argument('--day', type=int, choices=experiment.EHT_DAYS, required=True)
    p.add_argument('--uvfits-dir', '--eht-input-root', dest='uvfits_dir', type=Path,
                   help='directory of the eht_imaging.inputs uvfits files (default: eht below --input-root)')
    p.add_argument('--official-script', type=Path,
                   help='official EHT imaging script (default: eht/eht-imaging_pipeline.py below '
                        '--input-root)')
    p.add_argument('--i-root', type=Path,
                   help='completed I stage for the SAME day (fiducial; default: eht/intensity/day-<day>)')
    p.add_argument('--output-root', type=Path,
                   help='new directory for this stage/day (default: eht/intensity/day-<day> or '
                        'eht/fiducial/day-<day>)')
    p.add_argument('--plan', action='store_true')
    add_input_root_option(p)
    add_data_root_option(p)
    return p


def parse(argv=None):
    p = parser()
    args = p.parse_args(argv)
    day = dict(day=args.day)
    defaults = {'output_root': ('eht.intensity' if args.stage == 'I' else 'eht.fiducial', day)}
    if args.stage == 'fiducial':
        defaults['i_root'] = ('eht.intensity', day)
    fill_defaults(p, args, defaults)
    fill_input_defaults(p, args, {option: key for option, key in LOCATION_OPTIONS.values()})
    return args


# experiment.EHT_LOCATIONS -> (option attribute, INPUT_LAYOUT key below the input root)
LOCATION_OPTIONS = dict(input_root=('uvfits_dir', 'eht.uvfits'),
                        official_script=('official_script', 'eht.official_script'))


def locations(args):
    """Explicit options, else the input root (filled in by parse); relative paths use the cwd."""
    result = {}
    for name in experiment.EHT_LOCATIONS:
        option = LOCATION_OPTIONS[name][0]
        value = getattr(args, option, None)
        if value is None:
            flag = '--' + option.replace('_', '-')
            raise ValueError(f'{name}: provide {flag}, or --input-root / EHT_INPUT_ROOT')
        result[name] = Path(value).resolve()
    return result


def adapt_official(text, fov_uas, zbl_jy):
    """Only these three unique exact source substitutions are permitted."""
    for old, new in (("ttype     = 'nfft'", "ttype     = 'direct'"),
                     ('fov       = 128*eh.RADPERUAS', f'fov       = {fov_uas:g}*eh.RADPERUAS'),
                     ('zbl        = 0.60', f'zbl        = {float(zbl_jy)!r}')):
        if text.count(old) != 1:
            raise ValueError(f'Official adaptation anchor differs: {old}')
        text = text.replace(old, new, 1)
    return text


def stage_inputs(root, stage, day=None, products=()):
    """A completed stage of the expected kind and day; each consumed file must be declared."""
    m = provenance.verify_stage(root)
    if m['stage'] != EHT_STAGES[stage] or (day is not None and m['config']['day'] != day):
        raise ValueError(f'Expected official {stage} stage for day {day}: {root}')
    paths = [root / name for name in products]
    provenance.require_declared_outputs(root, paths)
    return m, [provenance.manifest_path(root), *paths]


def build_plan(args):
    config = experiment.read_experiment(args.config)
    c = experiment.eht_imaging_parameters(config, locations(args))
    if (args.stage == 'I' and args.i_root) or (args.stage != 'I' and args.i_root is None):
        raise ValueError('--i-root required exactly for the fiducial stage')
    rawroot = Path(c['input_root'])
    name, expected = c['inputs'][args.day]
    raw = (rawroot / name).resolve(strict=True)
    if provenance.sha256(raw) != expected:
        raise ValueError(f'raw HOPS input checksum differs from experiment.yaml eht_imaging.inputs: {raw}')
    adapt_official(Path(c['official_script']).read_text(), c['fov_uas'], c['zbl_jy'])
    inputs = [raw, Path(c['official_script'])]
    if args.i_root:
        m, files = stage_inputs(args.i_root, 'I', args.day, I_PRODUCTS)
        upstream = m['config']['parameters']
        for key in ('npix', 'fov_uas', 'zbl_jy'):
            if upstream.get(key) != c[key]:
                raise ValueError(f'I-stage domain differs: {key}')
        inputs.extend(files)
    # ehtim is pinned by pixi.lock (in git); only its version is recorded and checked.
    ehtim_version = metadata.version('ehtim')
    if ehtim_version != '1.3.2':
        raise ValueError('requires ehtim==1.3.2')
    inputs = sorted(set(p.resolve(strict=True) for p in inputs))
    destination = args.output_root.absolute()
    provenance.reject_directory_symlinks(destination)
    if destination.exists():
        raise FileExistsError(f'new stage/day output root required: {destination}')
    for path in provenance.source_closure(inputs):
        if path == destination or path.is_relative_to(destination) or destination.is_relative_to(path):
            raise ValueError(f'output/source overlap: {path}')
    return dict(day=args.day, stage=args.stage, parameters=c, raw=str(raw),
                output_root=str(destination), inputs=provenance.describe_inputs(inputs),
                ehtim_version=ehtim_version,
                cli={k: [str(p) for p in v] if isinstance(v, list) else str(v) if isinstance(v, Path) else v
                     for k, v in vars(args).items()},
                scope='Paper IV/VII method implementation; not a bitwise reproduction',
                blur=f"additional {c['blur_fwhm_uas']:g}uas I/Q/U kernel, NOT an effective PSF",
                scientifically_converged=False)


def run_i(plan, core, eh, out):
    """Preserve native circular BEFORE the official Stokes-only I workflow."""
    import numpy as np

    c = plan['parameters']
    native, native_meta = core.load_native(plan['raw'], c['feed_rotation'], scan_average=True,
                                           fixed_sites=c['fixed_sites'], solve_sites=c['solve_sites'])
    text = Path(c['official_script']).read_text()
    executable = out / 'official-I-120-direct.py'
    executable.write_text(adapt_official(text, c['fov_uas'], c['zbl_jy']))
    with patch.object(sys, 'argv', [str(executable), '-i', plan['raw'], '-o', str(out / I_PRODUCTS[0])]):
        ns = runpy.run_path(str(executable), run_name='__main__')
    fixed = ns['im_out']  # restored 5uas image, NOT the pre-restoration imgr checkpoint
    validate_fixed(fixed, c, eh)
    if not np.isclose(fixed.rf, native.rf, rtol=0, atol=1.):
        raise ValueError('final fixed I frequency differs from the native observation')
    # The official script excludes PV in its last self-calibration. This additional solve is
    # explicit, on untapered scan-averaged data, against the SAME restored fixed I.
    # Exclude extended-flux zero baselines BEFORE solving compact-model gains;
    # the unchanged official I workflow above may still use its zero baselines.
    native = native.flag_uvdist(uv_min=c['uv_min'])
    fitcopy = native.switch_polrep('stokes')
    stations = sorted(set(native.data['t1']) | set(native.data['t2']))
    cal = eh.selfcal(fitcopy, fixed, pol='I', sites=stations, method='both',
                     ttype='direct', gain_tol=c['gain_tol'], caltable=True, processes=-1)
    for station in stations:
        gains = cal.data[station]
        if not len(gains) or not np.isfinite(gains['rscale']).all():
            raise ValueError(f'missing/nonfinite shared gains for {station}')
        np.testing.assert_array_equal(gains['rscale'], gains['lscale'])
    clean = native.copy()
    lookup = {str(s): n for n, s in enumerate(clean.tarr['site'])}
    clean.tarr = clean.tarr[[lookup[str(s)] for s in cal.tarr['site']]].copy()
    clean.tkey = {s: n for n, s in enumerate(clean.tarr['site'])}
    clean = cal.applycal(clean, interp='nearest', extrapolate=True)
    if clean.polrep != 'circ':
        raise ValueError('gain application lost native circular representation')
    clean.save_uvfits(str(out / I_PRODUCTS[1]))
    np.savez(out / 'shared-gains.npz', **{str(s): cal.data[s] for s in stations})
    dump(out / 'polarization-input.json', dict(native_load=native_meta, stations=stations,
         shared_R_equals_L=True, uv_min=float(c['uv_min']),
         zero_baselines_excluded_before_shared_gain_solve=True,
         official_I_zero_baseline_workflow_unchanged=True,
         source='pre-I native circular, scan averaged; preserved unequal RL/LR errors',
         gain_model=f"final 5uas-restored {c['fov_uas']:g}uas fixed I; all stations including PV",
         no_I_noise_inflation=True, no_reverse_taper=True, rf_hz=float(native.rf),
         fov_uas=float(fixed.fovx() / eh.RADPERUAS), zbl_jy=float(c['zbl_jy']),
         fixed_I_total_flux_jy=float(fixed.total_flux()),
         note=('the compact flux (zbl) is adapted from eht_imaging.zbl_jy in experiment.yaml; '
               'no image renormalization')))


def load_gaincal_base(path, c, eh):
    """Only consume our verified I-stage product; never scan-average it twice.

    UVFITS does not preserve all calibration flags/feed coefficients. Restore the
    explicit I-stage contract, not the loader defaults or raw release filename.
    """
    obs = eh.obsdata.load_uvfits(str(path), polrep='circ', remove_nan=False)
    for row in obs.tarr:
        for key, value in zip(('fr_par', 'fr_elev', 'fr_off'), c['feed_rotation'][str(row['site'])]):
            row[key] = value
    obs.tarr['dr'] = obs.tarr['dl'] = 0j
    obs.ampcal = obs.phasecal = obs.frcal = True
    obs.dcal = False
    obs.official_metadata = dict(fsys_applied=False, source='verified I-stage clean-gaincal-pol.uvfits',
                                 scan_average=False, reason='already scan averaged in I stage')
    return obs


def validate_fixed(image, c, eh):
    import numpy as np

    if ((image.xdim, image.ydim) != (c['npix'], c['npix'])
            or not np.isclose(image.fovx() / eh.RADPERUAS, c['fov_uas'], rtol=0, atol=1e-8)
            or not np.isfinite(image.imvec).all() or np.any(image.imvec <= 0)):
        raise ValueError('fixed I must already be positive finite on the shared sky grid; '
                         'no regrid or renormalization')
    flux = float(image.total_flux())
    zbl = float(c['zbl_jy'])
    if abs(flux - zbl) > 0.02 * zbl:
        raise ValueError(f'fixed I total flux {flux:.6g} Jy deviates from zbl_jy={zbl:.6g} Jy by >2%')


def initial_image(fixed, c):
    import numpy as np

    image = fixed.copy()
    p = c['initial_m'] * fixed.imvec * np.exp(2j * np.deg2rad(c['initial_evpa_deg']))
    image.add_qu(p.real.reshape(fixed.ydim, fixed.xdim), p.imag.reshape(fixed.ydim, fixed.xdim))
    image.add_pol_image(np.zeros((fixed.ydim, fixed.xdim)), 'V')
    return image


def restart(image, fixed, c, eh):
    """Blur fractional complex P, I-weighted: |P/I|<1 stays inside convex disk.

    K*(I p)/(K*I) is an I-weighted local complex fraction; multiply by the
    ORIGINAL I. This is NOT literal Q/U-only convolution with I restored:
    it reweights P to retain the physical domain at initialization only.
    It changes neither the objective nor the fitted output; it is not a clip.
    """
    import numpy as np

    blurred = image.blur_circ(c['restart_blur_uas'] * eh.RADPERUAS,
                              c['restart_blur_uas'] * eh.RADPERUAS)
    p = (blurred.qvec + 1j * blurred.uvec) / blurred.imvec
    if not np.isfinite(p).all() or np.any(np.abs(p) >= 1):
        raise ValueError('restart outside physical fractional polarization domain')
    init = fixed.copy()
    p *= (1 - c['restart_domain_epsilon']) * fixed.imvec
    init.add_qu(p.real.reshape(fixed.ydim, fixed.xdim), p.imag.reshape(fixed.ydim, fixed.xdim))
    init.add_pol_image(np.zeros((fixed.ydim, fixed.xdim)), 'V')
    return init


def image_p(obs, fixed, init, c, eh):
    import numpy as np
    import scipy.optimize as opt

    class ShiftedImager(eh.imager.Imager):
        def objfunc(self, x):
            return super().objfunc(x) + sum(c['p_data'].values()) + c['p_reg']['hw'] * np.log(2.)

    records, original = [], opt.minimize

    def capture(fun, x0, *args, **kwargs):
        first = float(fun(x0))
        jac = kwargs.get('jac')
        if not np.isfinite(first) or (callable(jac) and not np.isfinite(jac(x0)).all()):
            raise ValueError('nonfinite initial P objective/gradient; optimization not started')
        result = original(fun, x0, *args, **kwargs)
        if not np.isfinite(result.fun) or not np.isfinite(result.jac).all():
            raise ValueError('nonfinite P optimizer result')
        records.append(dict(initial_objective=first, objective=float(result.fun), nit=int(result.nit),
                            success=bool(result.success), status=int(result.status),
                            message=str(result.message),
                            transformed_gradient_inf=float(np.max(np.abs(result.jac)))))
        return result

    imager = ShiftedImager if c['shift_objective_constant'] else eh.imager.Imager
    imgr = imager(obs, init, prior_im=init, flux=float(fixed.total_flux()), pol='P', transform=['mcv'],
                  data_term=c['p_data'], reg_term=c['p_reg'], norm_reg=c['norm_reg'], norm_init=False,
                  maxit=c['maxit'], stop=c['stop'], ttype='direct')
    with patch.object(opt, 'minimize', capture):
        image = imgr.make_image_P(show_updates=False)
    np.testing.assert_array_equal(image.imvec, fixed.imvec)
    if np.any(image.vvec != 0):
        raise ValueError('P-only solve changed V=0')
    return image, records


def d_dictionary(dterms):
    """JSON boundary: station -> [DR,DL], each represented [real,imag]."""
    import numpy as np

    result = {}
    for station, pair in dterms.items():
        a = np.asarray(pair)
        if a.shape == (2, 2) and not np.iscomplexobj(a):
            a = a[:, 0] + 1j * a[:, 1]
        if a.shape != (2,) or not np.isfinite(a).all():
            raise ValueError(f'invalid D terms for {station}')
        result[str(station)] = [[float(z.real), float(z.imag)] for z in a]
    return result


def blur(image, c, eh):
    b = c['blur_fwhm_uas'] * eh.RADPERUAS
    return image.blur_circ(b, b)


def save_image(image, prefix, c, eh):
    image.save_fits(str(prefix) + '-raw-IQU.fits')
    blurred = blur(image, c, eh)
    blurred.save_fits(str(prefix) + '-blurred-IQU.fits')
    return blurred


class Rounds:
    """The Q/U images (raw and blurred) and D terms of every round, written once as rounds.npz.

    I is the fixed I of every round and V is zero, so neither is repeated. Images are in the
    row order of the FITS products (ehtim save_fits: y flipped); D terms are
    [round, site, hand (R, L), (real, imag)] for the sites in ``sites``.
    """

    def __init__(self, sites):
        self.sites, self.raw, self.blurred, self.dterms = list(sites), [], [], []

    @staticmethod
    def _qu(image):
        import numpy as np

        shape = (image.ydim, image.xdim)
        return np.stack([np.reshape(image.qvec, shape)[::-1, :], np.reshape(image.uvec, shape)[::-1, :]])

    def add(self, image, dterms, c, eh):
        self.raw.append(self._qu(image))
        self.blurred.append(self._qu(blur(image, c, eh)))
        dterms = d_dictionary(dterms)
        self.dterms.append([dterms[s] for s in self.sites])

    def save(self, path):
        import numpy as np

        np.savez(path, sites=np.array(self.sites), raw_qu=np.array(self.raw, dtype=np.float64),
                 blurred_qu=np.array(self.blurred, dtype=np.float64),
                 dterms=np.array(self.dterms, dtype=np.float64))


def run_fiducial(base, fixed, c, core, eh, out):
    image, dterms, steps = initial_image(fixed, c), {}, []
    rounds = Rounds(c['solve_sites'])
    for r in range(1, c['rounds'] + 1):
        init = restart(image, fixed, c, eh) if r in c['restart_rounds'] else image.copy()
        noisy_base = core.add_fsys(base.copy(), c['fsys'])
        corrected = core.apply_fixed_d(noisy_base.copy(), dterms) if dterms else noisy_base.copy()
        image, optimizers = image_p(core.make_imaging_obs(corrected), fixed, init, c, eh)
        # Fit TOTAL D against the same uncorrected noisy base, fixed errors.
        solved = core.fit_forward_d(noisy_base.copy(), image, sites=c['solve_sites'], optimizer_options=None)
        dterms = d_dictionary({str(row['site']): [row['dr'], row['dl']]
                              for row in solved.tarr if str(row['site']) in c['solve_sites']})
        rounds.add(image, dterms, c, eh)
        steps.append(dict(round=r, blur_restart=r in c['restart_rounds'], optimizers=optimizers))
    # Align the delivered P image with the last solved D, with no further D fit.
    image, optimizers = image_p(core.make_imaging_obs(
        core.apply_fixed_d(core.add_fsys(base.copy(), c['fsys']), dterms)), fixed, image, c, eh)
    save_image(image, out / 'final', c, eh)
    dump(out / 'final-dterms.json', dterms)
    rounds.save(out / 'rounds.npz')
    dump(out / 'steps.json', steps + [dict(stage='final-P-only', optimizers=optimizers)])
    dump(out / 'termination.json', dict(rounds=c['rounds'], reason='fixed round budget',
         scientifically_converged=False,
         maxit=c['maxit'], maxit_scope='numerical per-call cap, not a uniquely mandated Table6 value',
         note='stop is numerical ftol/gtol, not a paper-mandated science threshold'))


def main(argv=None):
    args = parse(argv)
    plan = build_plan(args)
    if args.plan:
        print(json.dumps(plan, indent=2))
        return plan
    import ehtim as eh
    from astropy.utils import iers
    from eht_axion.eht import calibration as core

    iers.conf.auto_download = False
    c = plan['parameters']
    if metadata.version('ehtim') != plan['ehtim_version']:
        raise ValueError('loaded ehtim differs from the version recorded in the plan')
    with provenance.stage_directory(args.output_root, EHT_STAGES[args.stage], plan,
                                [Path(p) for p in plan['inputs']]) as out:
        if out is None:
            raise FileExistsError('new stage/day root required')
        if args.stage == 'I':
            run_i(plan, core, eh, out)
        else:
            fixed = eh.image.load_fits(str(args.i_root / I_PRODUCTS[0]))
            validate_fixed(fixed, c, eh)
            base = load_gaincal_base(args.i_root / I_PRODUCTS[1], c, eh)
            base = base.flag_uvdist(uv_min=c['uv_min'])
            run_fiducial(base, fixed, c, core, eh, out)
    return plan


if __name__ == '__main__':
    main()
