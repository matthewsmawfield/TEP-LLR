"""Hardware-era noise calibration with partitions fixed independently of eta."""
import numpy as np
from astropy.time import Time

# Same historical boundaries as Step 030; no search over boundaries or eta.
ERA_BOUNDARIES = {'Grasse': (1986.5, 1994.0, 2009.0, 2015.0), 'APO': (2010.0,)}


def hardware_noise_scales(y, X, station_ids, julian_dates, minimum_count=30):
    """MAD scales after a common full-design pilot fit, with station fallback.

    These are estimated nuisance scales, not supplied measurement errors.
    Uncertainty conditional on these scales must be distinguished from
    station/time-cluster robustness checks.
    """
    y = np.asarray(y, dtype=float)
    station_ids = np.asarray(station_ids)
    years = Time(julian_dates, format='jd', scale='utc').decimalyear
    residual = y - np.einsum('ij,j->i', X, np.linalg.lstsq(X, y, rcond=None)[0])
    sigma = np.empty(len(y))
    groups = np.empty(len(y), dtype=object)
    calibration = {}
    def mad(v):
        return max(float(1.4826 * np.median(np.abs(v - np.median(v)))), 0.001)
    for station in np.unique(station_ids):
        sm = station_ids == station
        fallback = mad(residual[sm])
        era = np.searchsorted(ERA_BOUNDARIES.get(str(station), ()), years, side='right')
        for e in np.unique(era[sm]):
            mask = sm & (era == e)
            key = f'{station}:era{e}'
            scale = mad(residual[mask]) if mask.sum() >= minimum_count else fallback
            sigma[mask] = scale
            groups[mask] = key
            calibration[key] = {'n': int(mask.sum()), 'sigma_m': scale,
                'station_fallback': bool(mask.sum() < minimum_count)}
    if not np.all(np.isfinite(sigma)) or np.any(sigma <= 0):
        raise ValueError('Invalid hardware noise calibration')
    return sigma, groups, calibration
