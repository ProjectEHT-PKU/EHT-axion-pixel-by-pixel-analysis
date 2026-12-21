"""EHT images: native-sky FITS reader and per-day summaries of the D-term Monte Carlo images.

I,Q,U,V are never flipped or sign-converted; EVPA is east of north (radians,
modulo pi). No RAPTOR mapping, beam deconvolution or re-centring (the Paper VII
Sec. 5.2 alignment is a zero shift here).

scripts/eht/summarize.py writes the per-draw Stokes maps of the four days and the whole-field
image-averaged quantities of Paper VII Sec. 5.3 (m_net, <|m|>, EVPA, beta_2) for comparison
with the paper. Per-pixel EVPA maps (map_evpa), sector apertures, means, covariances and day
differences are computed by the analysis.
"""
from __future__ import annotations

import numpy as np

from ..evpa import finite_evpa
from ..experiment import EHT_DAYS


def _image(image):
    a = np.asarray(image, dtype=np.float64)
    if a.ndim != 3 or a.shape[-1] != 4 or 0 in a.shape or not np.isfinite(a).all():
        raise ValueError("image must be finite nonempty [ny,nx,4] I,Q,U,V")
    return a


def load_stokes_fits(path):
    """Read exactly four 2-D I,Q,U,V HDUs with optional Astropy (memmap=False).

    Return dict: stokes [ny,nx,4], header (primary copy), east_uas [nx],
    north_uas [ny], pixel_uas (dy,dx positive), frequency_hz, bunit.
    Primary WCS is required; absent extension WCS inherits it. Present extension
    geometry/units/frequency must agree. CRVAL is retained, not added to offsets.
    Only unrotated native RA---SIN/DEC--SIN axes in degrees are supported.
    """
    from astropy.io import fits

    with fits.open(path, memmap=False) as hdus:
        if len(hdus) != 4:
            raise ValueError("expected exactly four I,Q,U,V HDUs")
        h = hdus[0].header.copy()
        # Official eht-imaging FITS writer stores the absolute source position
        # in OBSRA/OBSDEC rather than CRVAL. Relative offsets need only CRPIX.
        geometry = ("CDELT1", "CDELT2", "CRPIX1", "CRPIX2")
        if any(k not in h or not np.isfinite(h[k]) for k in geometry):
            raise ValueError("missing/nonfinite primary WCS geometry")
        if h["CDELT1"] == 0 or h["CDELT2"] == 0:
            raise ValueError("pixel scales must be nonzero")
        if (h.get("CTYPE1"), h.get("CTYPE2")) != ("RA---SIN", "DEC--SIN"):
            raise ValueError("expected native RA---SIN/DEC--SIN axes")
        frequency_keys = ("FREQ", "RESTFRQ", "RESTFREQ")
        frequencies = [float(h[k]) for k in frequency_keys if k in h]
        if not frequencies or not np.isfinite(frequencies).all() or min(frequencies) <= 0:
            raise ValueError("positive finite FREQ/RESTFRQ/RESTFREQ required (Hz)")
        frequency = frequencies[0]
        if not np.allclose(frequencies, frequency, rtol=1e-12, atol=0):
            raise ValueError("inconsistent frequency metadata")
        bunit = str(h.get("BUNIT", "")).strip()
        if not bunit:
            raise ValueError("BUNIT required; no brightness-unit conversion is performed")
        planes = []
        for channel, hdu in zip('IQUV', hdus):
            p, hdr = np.asarray(hdu.data), hdu.header
            if 'STOKES' in hdr and str(hdr['STOKES']).strip().upper() != channel:
                raise ValueError('HDU Stokes order must be I,Q,U,V')
            if (p.ndim != 2 or 0 in p.shape or hdr.get("NAXIS") != 2
                    or (hdr.get("NAXIS2"), hdr.get("NAXIS1")) != p.shape
                    or (planes and p.shape != planes[0].shape)):
                raise ValueError("HDU shapes/NAXIS must agree and be 2-D")
            for k in geometry + ("CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2", "OBSRA", "OBSDEC"):
                if k in hdr and (k not in h or hdr[k] != h[k]):
                    raise ValueError(f"inconsistent HDU {k}")
            for axis in (1, 2):
                if str(hdr.get(f"CUNIT{axis}", "deg")).lower() != "deg":
                    raise ValueError("spatial units must be deg")
                if hdr.get(f"CROTA{axis}", 0) != 0:
                    raise ValueError("rotated axes unsupported")
                for other in (1, 2):
                    if (f"CD{axis}_{other}" in hdr
                            or hdr.get(f"PC{axis}_{other}", int(axis == other)) != int(axis == other)):
                        raise ValueError("CD/rotated PC axes unsupported")
            if str(hdr.get("BUNIT", bunit)).strip() != bunit:
                raise ValueError("inconsistent HDU BUNIT")
            for k in frequency_keys:
                if k in hdr and not np.isclose(hdr[k], frequency, rtol=1e-12, atol=0):
                    raise ValueError("inconsistent HDU frequency")
            planes.append(np.array(p, dtype=np.float64, copy=True))
    image = _image(np.stack(planes, axis=-1))
    east = (np.arange(image.shape[1]) + 1 - h["CRPIX1"]) * h["CDELT1"] * 3.6e9
    north = (np.arange(image.shape[0]) + 1 - h["CRPIX2"]) * h["CDELT2"] * 3.6e9
    return dict(stokes=image, header=h, east_uas=east, north_uas=north,
                pixel_uas=np.abs([h["CDELT2"], h["CDELT1"]]) * 3.6e9,
                frequency_hz=frequency, bunit=bunit)


def evpa(q, u):
    """Finite nonzero Q+iU only, radians in [0,pi); invalid pairs give NaN."""
    return np.mod(finite_evpa(q, u), np.pi)


DAYS = tuple(str(day) for day in EHT_DAYS)  # day keys of the Monte Carlo batch
GLOBAL_COLUMNS = ('total_I', 'm_net', 'm_resolved', 'evpa_rad', 'beta2_real', 'beta2_imag')


def global_diagnostics(image, east, north):
    """Image-averaged quantities of EHT Paper VII Sec. 5.3, as pixel sums over the whole field.

    m_net = |sum P| / sum I (eq. 12); m_resolved = sum |P| / sum I (<|m|>, eq. 13);
    EVPA of sum P; beta_2 = sum P exp(-2i phi) / sum I (eq. 14 with rho_min = 0 and
    rho_max covering the full field of view, so I_ring is the total I, as in the paper).
    P = Q + iU; phi is the position angle east of north about the grid centre. The
    paper centres each image by cross-correlation with the Paper IV consensus image;
    here the centre is the grid centre (zero shift). The images are the blurred ones
    (shared.image.blur_fwhm_uas = 19 uas, the eht-imaging kernel of Paper VII Sec. 5.1).
    """
    i, q, u = (image[..., k] for k in range(3))
    p, total = q + 1j*u, i.sum()
    ee, nn = np.meshgrid(east, north)
    phi = np.arctan2(ee, nn)
    net = p.sum()
    if total <= 0:
        return [np.nan] * 6
    beta = np.sum(p * np.exp(-2j*phi)) / total
    return [total, abs(net)/total, np.abs(p).sum()/total,
            float(evpa(net.real, net.imag)), beta.real, beta.imag]


def map_evpa(samples):
    """Per-pixel EVPA (radians in [0, pi)) of (..., y, x, IQUV) images; NaN where I <= 0 or P = 0."""
    chi = evpa(samples[..., 1], samples[..., 2])
    chi[samples[..., 0] <= 0] = np.nan
    return chi


def global_values(samples, east, north):
    """GLOBAL_COLUMNS of every image of a (draws, y, x, IQUV) day ensemble."""
    return np.array([global_diagnostics(image, east, north) for image in samples], dtype=np.float64)


def fft_shift_stokes(maps, dy: float, dx: float) -> np.ndarray:
    """Apply sub-pixel Fourier shift (dy along y/North, dx along x/-East) to (..., ny, nx, 4) Stokes."""
    arr = np.asarray(maps, dtype=np.float64)
    if dy == 0.0 and dx == 0.0:
        return arr.copy()
    ny, nx = arr.shape[-3], arr.shape[-2]
    ky = np.fft.fftfreq(ny)[:, None]
    kx = np.fft.fftfreq(nx)[None, :]
    phase = np.exp(-2j * np.pi * (ky * float(dy) + kx * float(dx)))
    # Shift along axes (-3, -2) for all draws and Stokes channels simultaneously.
    shifted = np.fft.ifft2(
        np.fft.fft2(arr, axes=(-3, -2)) * phase[..., None], axes=(-3, -2)
    ).real
    return shifted


def _nxcorr2d(a: np.ndarray, b: np.ndarray) -> float:
    """Zero-mean 2D normalized cross-correlation."""
    a0 = a - a.mean()
    b0 = b - b.mean()
    denom = float(np.linalg.norm(a0) * np.linalg.norm(b0))
    if denom <= 0.0:
        return 0.0
    return float(np.sum(a0 * b0) / denom)


_ALIGNMENT_MAX_SHIFT_PIXELS = 4.0
_ALIGNMENT_COARSE_STEP = 0.25


def align_ensemble_stokes_i(
    ensemble_maps,
    *,
    pixel_uas: float,
    ref_day_index: int | None = None,
):
    """Align multi-day EHT Stokes ensembles to a reference day by Stokes I 2D cross-correlation.

    Following EHT Paper VII Sec. 5.3, each day's mean Stokes I image is aligned to the
    reference day (default: last day, Apr 11) by maximizing the zero-mean 2D normalized
    cross-correlation over sub-pixel Fourier shifts, and the identical shift is applied to
    all four Stokes channels (I, Q, U, V) of every D-term draw on that day.
    """
    from scipy.optimize import minimize

    n_days = len(ensemble_maps)
    ref_idx = (n_days - 1) if ref_day_index is None else (ref_day_index % n_days)
    i_means = [np.asarray(ensemble_maps[d][..., 0].mean(axis=0), dtype=np.float64) for d in range(n_days)]
    i_ref = i_means[ref_idx]
    ref_norm = float(np.linalg.norm(i_ref - i_ref.mean()))
    grid = np.arange(
        -_ALIGNMENT_MAX_SHIFT_PIXELS,
        _ALIGNMENT_MAX_SHIFT_PIXELS + 0.5 * _ALIGNMENT_COARSE_STEP,
        _ALIGNMENT_COARSE_STEP,
    )
    ny, nx = i_ref.shape
    ky = np.fft.fftfreq(ny)[:, None]
    kx = np.fft.fftfreq(nx)[None, :]

    def shift_2d(img_fft, dy, dx):
        return np.fft.ifft2(img_fft * np.exp(-2j * np.pi * (ky * dy + kx * dx))).real

    aligned = []
    shifts_pix = []
    shifts_uas = []
    corr_before = []
    corr_after = []
    for d in range(n_days):
        i_d = i_means[d]
        c0 = _nxcorr2d(i_d, i_ref)
        corr_before.append(c0)
        if d == ref_idx or ref_norm <= 0.0 or np.allclose(i_d, i_ref, atol=1e-12, rtol=0.0):
            dy, dx, c1 = 0.0, 0.0, c0
        else:
            img_fft = np.fft.fft2(i_d)
            best_val, best_xy = c0, (0.0, 0.0)
            for g_dy in grid:
                for g_dx in grid:
                    val = _nxcorr2d(shift_2d(img_fft, g_dy, g_dx), i_ref)
                    if val > best_val:
                        best_val, best_xy = val, (float(g_dy), float(g_dx))
            res = minimize(
                lambda p: -_nxcorr2d(shift_2d(img_fft, float(p[0]), float(p[1])), i_ref),
                best_xy,
                method="Powell",
                options={"xtol": 1e-4, "ftol": 1e-8},
            )
            dy, dx = float(res.x[0]), float(res.x[1])
            c1 = -float(res.fun)
            if c1 < best_val:
                dy, dx, c1 = best_xy[0], best_xy[1], best_val
        corr_after.append(c1)
        shifts_pix.append([dy, dx])
        # Native axis y is North (+dy -> +North), axis x is -East (+dx -> -East).
        shifts_uas.append([-dx * float(pixel_uas), dy * float(pixel_uas)])
        aligned.append(fft_shift_stokes(ensemble_maps[d], dy, dx))

    info = dict(
        method="stokes_i_2d_nxcorr_fft_shift",
        reference_day_index=int(ref_idx),
        reference_day=DAYS[ref_idx] if ref_idx < len(DAYS) else str(ref_idx),
        shifts_dy_dx_pixels=shifts_pix,
        shifts_deast_dnorth_uas=shifts_uas,
        nxcorr_before=corr_before,
        nxcorr_after=corr_after,
    )
    return aligned, info
