"""Centered, biased normalized autocorrelation of stored phase errors."""
import numpy as np


def autocorrelation(errors):
    """Return lags 0..n-1, sum(y[j]*y[j+k])/sum(y*y).

    y = errors - mean(errors). No n/(n-k) overlap correction is used.
    Exactly constant sequences use [1, 0, ..., 0] as a sentinel, flagged
    separately; their centered normalized correlation is mathematically undefined.
    """
    x = np.asarray(errors, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all():
        raise ValueError('expected a nonempty finite vector')
    constant = bool(np.all(x == x[0]))
    y = x - np.mean(x)
    energy = float(y @ y)
    if constant or energy == 0:
        r = np.zeros(x.size); r[0] = 1.
        return r, True
    r = np.correlate(y, y, mode='full')[x.size-1:] / energy
    r[0] = 1.
    return r, False
