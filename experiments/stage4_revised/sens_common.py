"""Revised Stage 4 item 4.6: total variation of the sensitivities g_j(x) = dP/dphi_j and the first-order error model.

Definitions (ours, stated so they can be checked; Prof. Hen's text is the source of the item, not of these formulas):
- P(x) = U(x)[0,0]. g_j(x) = dP/dphi_j, computed by correlation_common.sensitivities (prefix/suffix products; the
  same formula was verified against central finite differences in experiments/stage4 and tests/stage4_revised).
- TV[g](x) = sum_{j=0}^{d-1} |g_{j+1}(x) - g_j(x)| (complex modulus), TV[Re g] and TV[Im g] the same for the real and
  imaginary parts. 'Readout' TV is the part the solver reads out: Im for pyqsp, Re for Python QSPPACK.
- Ceiling. U(x) is unitary and diag(i,-i)D(phi) has norm 1, so |g_j(x)| = |e_0^T L_j diag(i,-i) D_j R_j e_0| <= 1.
  Hence each term |g_{j+1}-g_j| <= 2 and TV <= 2d. The same holds for TV[Re g], TV[Im g] (their entries lie in [-1,1]).
  'ceiling ratio' = max_x TV / (2d).
- First-order model. With per-phase storage errors eps_j (stored minus wrapped original, radians):
      P(rounded) - P(original) = sum_j g_j eps_j + O(eps^2).
  m2_first_order = max_x |sum_j g_j eps_j|; readout_first_order uses the real/imaginary part of that sum.
- Abel (summation by parts) bound, our derivation. With S_k = sum_{j<=k} eps_j,
      sum_j g_j eps_j = sum_{k<d} S_k (g_k - g_{k+1}) + S_d g_d,
  so |first-order error(x)| <= max_{k<d}|S_k| * TV[g](x) + |S_d| |g_d(x)|. We report the maximum over x of the
  right-hand side and its ratio to the actual error; it is a bound on the first-order term only.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from correlation_common import sensitivities  # noqa: E402

# list-level sensitivity statistics are computed for the original (unrounded) phases
COV_SUBSET = [('cosine_d0500', 'pyqsp'), ('cosine_d0160', 'python_qsppack'),
              ('sine_d0499', 'pyqsp'), ('sine_d0161', 'python_qsppack'),
              ('sign_d0499', 'pyqsp'), ('sign_d0161', 'python_qsppack')]


def tv_along_phases(G):
    """Total variation along the phase index of each row of G (shape (n_x, d+1)); real or complex."""
    return np.sum(np.abs(np.diff(G, axis=1)), axis=1)


def list_level_tv(G, readout):
    """Dict of TV curves (arrays over x) for g, Re g, Im g and the readout part."""
    tv_g = tv_along_phases(G)
    tv_re = tv_along_phases(G.real)
    tv_im = tv_along_phases(G.imag)
    return dict(tv_g=tv_g, tv_re=tv_re, tv_im=tv_im, tv_readout=tv_re if readout == 'real' else tv_im)


def abel_bound_curve(G_part, tv_part, eps):
    """Pointwise Abel bound on |sum_j G_part[:, j] eps_j| (G_part real or complex modulus-compatible).

    G_part: array (n_x, d+1); tv_part: TV curve of G_part along j; eps: per-phase errors (any consistent unit).
    """
    S = np.cumsum(eps)
    s_max = float(np.max(np.abs(S[:-1]))) if S.size > 1 else 0.0
    return s_max * tv_part + abs(S[-1]) * np.abs(G_part[:, -1])


def first_order(G, eps):
    """sum_j g_j eps_j for every x (complex vector)."""
    return G @ np.asarray(eps, dtype=float)


def running_sum_stats(eps, h):
    S = np.cumsum(np.asarray(eps, dtype=float)) / h
    return dict(s_max_over_h=float(np.max(np.abs(S))), s_interior_max_over_h=float(np.max(np.abs(S[:-1]))) if S.size > 1 else 0.0,
                s_total_over_h=float(abs(S[-1])))


def ceiling_summary(G, x, d, readout):
    """Ceiling check numbers for one list. All TV maxima over the grid x."""
    c = list_level_tv(G, readout)
    out = dict(max_abs_g=float(np.max(np.abs(G))), ceiling=2 * d)
    for name in ('tv_g', 'tv_re', 'tv_im', 'tv_readout'):
        v = c[name]
        i = int(np.argmax(v))
        out[f'{name}_max'] = float(v[i])
        out[f'{name}_max_over_ceiling'] = float(v[i] / (2 * d))
        out[f'{name}_x_at_max'] = float(x[i])
        out[f'{name}_median_over_ceiling'] = float(np.median(v) / (2 * d))
        out[f'{name}_p90_over_ceiling'] = float(np.quantile(v, 0.9) / (2 * d))
        out[f'{name}_frac_x_above_0p9_ceiling'] = float(np.mean(v >= 0.9 * 2 * d))
    return out, c
