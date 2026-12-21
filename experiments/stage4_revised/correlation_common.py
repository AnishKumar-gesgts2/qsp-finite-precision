"""Revised Stage 4 item 4.5: correlation structure of the scale-free errors r_j = eps_j / h.

Prof. Hen's 4.5 asks for: the lag autocorrelation over half the list (j <= d/2); the mirror correlation
between r_j and r_(d-j) (exactly 1 under nearest rounding of a palindrome); the ensemble covariance Sigma
and the ratio of g^H Sigma g to its diagonal-only value (manuscript: 1.8-2.2); and the fraction of phases
with |phi_j| < h/2, with correlations reported with and without those phases.

Conventions (ours, stated so they can be checked):
- Lag correlation: centered, biased normalization, sum_j y_j y_(j+k) / sum_j y_j^2 with y = r - mean(r),
  exactly as src/qsp_finite_precision/stage4_correlations.py (no n/(n-k) overlap correction).
  "Half list" = r_0 .. r_floor(d/2) (indices j <= d/2), so a mirrored pair is never counted twice.
- Masked lag correlation ("without near-zero phases"): the mean and energy use kept entries only, and a
  lag-k product is counted only when both j and j+k are kept. With every entry kept it equals the
  unmasked value (tested).
- Mirror correlation: Pearson correlation over the pairs (r_j, r_(d-j)) with j < d-j (the middle phase of
  an even-degree list pairs with itself and is excluded). Undefined (NaN) when either side is constant.
- Near-zero phase: |phi~_j| < h/2, where phi~_j is phi_j reduced to (-pi, pi] (the manuscript's wording).
  On the exact binary grid these round to word 0 with error exactly -phi~_j. On a non-binary draw a small
  NEGATIVE phase wraps to 2pi - |phi|, and because 2pi is not a multiple of h its error is not -phi~
  (see quantize_step in ensemble_common.py). We count both signs and report the negative ones separately.
- Sensitivity g_j(x) = dP(x)/dphi_j, P = U[0,0], via prefix/suffix products (same formula as
  experiments/stage4/sensitivity_precision.py: L_j diag(i,-i) D_j R_j). First-order error
  delta P = h * sum_j g_j r_j, so the ensemble variance of delta P / h is g^H Sigma g with Sigma = Cov(r).
  Diagonal-only value: sum_j |g_j|^2 Sigma_jj.  For the real readout we use the real/imaginary part of g.
"""
import numpy as np

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from qsp_finite_precision.stage4_correlations import autocorrelation  # noqa: E402


def signed_phase(phases):
    """Reduce phases to (-pi, pi]."""
    w = np.remainder(np.asarray(phases, dtype=float), 2 * np.pi)
    return np.where(w > np.pi, w - 2 * np.pi, w)


def near_zero_mask(phases, h):
    return np.abs(signed_phase(phases)) < h / 2


def half_list(r):
    r = np.asarray(r, dtype=float)
    d = r.size - 1
    return r[: d // 2 + 1]


def masked_lag_correlation(r, keep, max_lag):
    """Lags 0..max_lag of the masked centered biased autocorrelation. NaN if undefined."""
    r = np.asarray(r, dtype=float)
    keep = np.asarray(keep, dtype=bool)
    out = np.full(max_lag + 1, np.nan)
    if keep.sum() < 2:
        return out
    y = np.where(keep, r - r[keep].mean(), 0.0)
    energy = float(y @ y)
    if energy == 0:
        return out
    out[0] = 1.0
    for k in range(1, max_lag + 1):
        if k >= r.size:
            break
        both = keep[:-k] & keep[k:]
        out[k] = float(np.sum(y[:-k][both] * y[k:][both]) / energy)
    return out


def lag_summary(r, keep=None, max_lag=10):
    """Return dict(lag1, lag2, sum_1_10) for a sequence (masked when keep is given)."""
    r = np.asarray(r, dtype=float)
    if keep is None:
        a, constant = autocorrelation(r)
        if constant:
            a = np.full(r.size, np.nan)
        a = np.concatenate([a, np.full(max(0, max_lag + 1 - a.size), np.nan)])
    else:
        a = masked_lag_correlation(r, keep, max_lag)
    s = a[1: max_lag + 1]
    return dict(lag1=float(a[1]) if a.size > 1 else np.nan, lag2=float(a[2]) if a.size > 2 else np.nan,
                sum_1_10=float(np.sum(s)) if np.all(np.isfinite(s)) and s.size == max_lag else np.nan)


def mirror_pairs(n):
    d = n - 1
    j = np.arange(0, (d + 1) // 2)  # j < d - j
    return j, d - j


def pearson(x, y):
    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
    if x.size < 2:
        return np.nan
    xc = x - x.mean(); yc = y - y.mean()
    sxx = float(xc @ xc); syy = float(yc @ yc)
    if sxx == 0 or syy == 0:
        return np.nan
    # For identical x and y, sxy == sxx and sqrt(sxx*sxx) == sxx in binary64, so this returns exactly 1.0.
    return float(xc @ yc) / np.sqrt(sxx * syy)


def mirror_correlation(r, keep=None):
    r = np.asarray(r, dtype=float)
    a, b = mirror_pairs(r.size)
    if keep is not None:
        keep = np.asarray(keep, dtype=bool)
        both = keep[a] & keep[b]
        a, b = a[both], b[both]
    return pearson(r[a], r[b])


def mirror_equal_fraction(r):
    r = np.asarray(r, dtype=float)
    a, b = mirror_pairs(r.size)
    return float(np.mean(r[a] == r[b])) if a.size else np.nan


def sensitivities(phases, x):
    """g[i, j] = dP(x_i)/dphi_j for U = D(phi_0) W D(phi_1) ... W D(phi_d), P = U[0,0]. Shape (len(x), d+1)."""
    p = np.asarray(phases, dtype=float)
    x = np.asarray(x, dtype=float)
    n, m = x.size, p.size
    s = np.sqrt(np.clip(1 - x * x, 0, None))
    e = np.exp(1j * p)

    def w_times_vec(v):  # W(x) @ v for v shape (n, 2)
        return np.stack([x * v[:, 0] + 1j * s * v[:, 1], 1j * s * v[:, 0] + x * v[:, 1]], axis=1)

    def vec_times_w(v):  # v @ W(x) for row vectors
        return np.stack([v[:, 0] * x + v[:, 1] * 1j * s, v[:, 0] * 1j * s + v[:, 1] * x], axis=1)

    # suffix columns c_j = R_j e_0, R_d = I, R_j = W D_(j+1) R_(j+1)
    cols = np.empty((m, n, 2), dtype=complex)
    c = np.zeros((n, 2), dtype=complex); c[:, 0] = 1
    cols[m - 1] = c
    for j in range(m - 2, -1, -1):
        c = c * np.array([e[j + 1], np.conj(e[j + 1])])
        c = w_times_vec(c)
        cols[j] = c
    g = np.empty((n, m), dtype=complex)
    row = np.zeros((n, 2), dtype=complex); row[:, 0] = 1  # e_0^T L_0, L_0 = I
    for j in range(m):
        dz = np.array([1j * e[j], -1j * np.conj(e[j])])  # diag(i,-i) D(phi_j)
        g[:, j] = np.sum(row * dz * cols[j], axis=1)
        if j < m - 1:
            row = vec_times_w(row * np.array([e[j], np.conj(e[j])]))
    return g


def variance_ratio_terms(G, sigma, keep=None):
    """Return (full, diagonal, mirror_only) quadratic forms for each row g of G (complex or real).

    full = g^H Sigma g; diagonal = sum |g_j|^2 Sigma_jj; mirror_only adds only the (j, d-j) off-diagonals.
    keep restricts all three to the kept phase indices.
    """
    sig = np.array(sigma, dtype=float, copy=True)
    Gm = np.array(G, copy=True)
    if keep is not None:
        drop = ~np.asarray(keep, dtype=bool)
        sig[drop, :] = 0; sig[:, drop] = 0
        Gm[:, drop] = 0
    if np.iscomplexobj(Gm):
        parts = [Gm.real, Gm.imag]
    else:
        parts = [Gm]
    diag = np.diag(sig)
    m = sig.shape[0]
    a, b = mirror_pairs(m)
    full = np.zeros(Gm.shape[0]); dg = np.zeros(Gm.shape[0]); mir = np.zeros(Gm.shape[0])
    for P in parts:
        full += np.einsum('ij,ij->i', P @ sig, P)
        dg += (P * P) @ diag
        mir += 2 * (P[:, a] * P[:, b]) @ sig[a, b]
    return full, dg, dg + mir
