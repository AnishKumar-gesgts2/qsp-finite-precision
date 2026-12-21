"""Revised Stage 4 (Prof. Hen, Dec 13 2026), items 4.1-4.3: grids, certified maxima, palindrome flag.

Implementation choices (ours, not his):
- 'standard' grid: max(10*(d+1), 1025) Chebyshev-Lobatto points (4.1 asks for >= 10(d+1)).
  The 1025 floor matches the first-pass grid so small-degree cases keep at least as many points.
- 'fit' grid: max(33*(d+1), 1025) points, for numbers that may later enter a Stage 5 fit (4.2).
- 'old' grid: the first-pass Stage 3/4 grid max(10*d+1, 1025), kept only for reproduction.
- Sign targets add the exact stored gap edges +-gap to every grid (as in the first pass).

Certified bound (4.2): with x = cos(theta), every metric is the norm (or modulus / real part)
of a trigonometric polynomial in theta of degree m = d (the polynomial degree; d+1 phases).
Lobatto points with n points have N = n-1 intervals of width pi/N in theta, so every theta lies
within delta = pi/(2N) of a sample. Bernstein's inequality |T'| <= m max|T| then gives
max|T| <= sampled_max / (1 - m*pi/(2N)). Inserted gap edges only shrink spacing, so N from the
Lobatto part is conservative. The bound is for exact arithmetic on the stored phases; binary64
evaluation error (~1e-14 here) is a separate layer.

For an application sub-domain the plain quotient is not rigorous (the derivative bound uses the
global maximum). We report the rigorous application bound
    s_app + m*delta * global_certified,
which is never smaller than s_app/(1 - m*delta). Both sub-domain endpoints are samples.
"""
import numpy as np

GRID_MODES = ('old', 'standard', 'fit')
FLOOR = 1025


def lobatto_count(d, mode):
    d = int(d)
    if d < 0:
        raise ValueError('degree must be nonnegative')
    if mode == 'old':
        return max(10 * d + 1, FLOOR)
    if mode == 'standard':
        return max(10 * (d + 1), FLOOR)
    if mode == 'fit':
        return max(33 * (d + 1), FLOOR)
    raise ValueError(f'unknown grid mode {mode!r}')


def lobatto(n):
    return np.cos(np.linspace(0, np.pi, int(n)))


def grid(d, mode, gap=None):
    """Return (x, application_mask, n_lobatto). Same construction as the first pass for mode='old'."""
    n = lobatto_count(d, mode)
    base = lobatto(n)
    if gap is None:
        return base, np.ones(len(base), dtype=bool), n
    x = np.unique(np.r_[base, -gap, gap])
    return x, np.abs(x) >= gap, n


def certified_factor(m, n_points):
    """1/(1 - m*pi/(2N)) with N = n_points - 1 intervals; m = polynomial degree."""
    N = int(n_points) - 1
    if N < 1:
        raise ValueError('need at least two points')
    t = m * np.pi / (2 * N)
    if t >= 1:
        raise ValueError(f'grid too coarse for a certificate: m*pi/(2N) = {t:.3f} >= 1')
    return 1.0 / (1.0 - t)


def certified_bounds(sampled_global, sampled_application, m, n_points):
    """Return (global_certified, application_certified) as documented in the module docstring."""
    f = certified_factor(m, n_points)
    g = sampled_global * f
    delta_term = m * np.pi / (2 * (int(n_points) - 1))
    return g, sampled_application + delta_term * g


def palindrome_info(words):
    """Return (is_palindrome, mismatch_fraction) of a rounded word list.

    mismatch_fraction = fraction of positions j with words[j] != words[d-j] (counts both j and d-j).
    """
    w = np.asarray(words)
    if w.ndim != 1 or not w.size:
        raise ValueError('words must be a nonempty vector')
    mism = w != w[::-1]
    return bool(not mism.any()), float(mism.mean())


def baseline_asymmetry(phases):
    p = np.asarray(phases, dtype=float)
    return float(np.max(np.abs(p - p[::-1])))
