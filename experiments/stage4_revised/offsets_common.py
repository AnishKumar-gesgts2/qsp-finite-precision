"""Revised Stage 4 item 4.10: shared math for the offset-representation sweep.

Everything here is deterministic and has no side effects on import. Conventions (ours; see README_offsets.md):

Library convention ("Wx"): U(x) = D(p_0) W D(p_1) ... W D(p_d), D(p) = diag(e^{ip}, e^{-ip}),
W(x) = [[x, i s], [i s, x]], s = sqrt(1-x^2), x = cos(theta). All lists are d+1 phases in radians.

Representations round the NATIVE phases of a convention: q_hat = round_h(q + c) - c  (grid step h, constant offset c),
then the circuit is rebuilt from q_hat. The error metric M1 is the operator-norm distance between the rounded and the
unrounded circuit's full 2x2 unitary, maximised over the Chebyshev-Lobatto 'fit' grid (33(d+1) points) and multiplied by
the certified factor of item 4.2 in a second column.

Conventions and their (exact) phase maps from the library list p (verified in tests/stage4_revised/test_offsets.py):
  wx    native = p.
  wz    signal diag(e^{i th}, e^{-i th}), phase gates e^{i p X}, U_wz = H U_wx H with the SAME phases; the library
        polynomial is the <+|U_wz|+> amplitude. Same phases => same rounding => M1 identical to wx (not re-run).
  refl  GSLW reflection signal R(x) = [[x, s], [s, -x]], phase gates e^{i q Z}. U_refl(q) = (-i)^d U_wx(q + sh),
        sh = (pi/4, pi/2, ..., pi/2, pi/4)  =>  native q = p - sh. Interior native phases sit near -pi/2.
  gqsp  U_G = R_0 A R_1 A ... A R_d with A = diag(z, 1), z = e^{2 i th},
        R_j = [[e^{i(l+g_j)} cos t_j, e^{i g_j} sin t_j], [e^{i l} sin t_j, -cos t_j]] (l = 0 except l = lam on the last).
        U_wx(x) = e^{-i d th} H e^{i beta} U_G H. Native angles: t_j = atan2(|sin p_j|, |cos p_j|) in [0, pi/2],
        g_j in {0, pi}, lam = alpha - beta from the gauge recursion in wx_to_gqsp (a gauge-fixed choice: GQSP angles are
        not unique; a GQSP solver's own output would differ).
        gqsp_theta rounds t_j only (g, lam stored exactly as flags); gqsp_full rounds t, g and lam.
"""
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
from revised_common import grid, certified_factor  # noqa: E402

GENERIC_C = float(np.e / 10)  # 0.2718... rad, chosen once, not tuned
NAMED_OFFSETS = (('0', 0.0), ('pi/8', float(np.pi / 8)), ('pi/4', float(np.pi / 4)), ('pi/3', float(np.pi / 3)),
                 ('generic', GENERIC_C))
N_SEEDS = 16  # "at least 10 seeded phase offsets"
SEED_MASTER = 2026121502
INTERIOR = 0.99


def seed_fractions(n=N_SEEDS):
    """u_s in [0,1): seeded offsets are c_s = u_s * h (one full grid cell), same u_s for every list and grid."""
    return np.random.default_rng(np.random.SeedSequence(SEED_MASTER)).uniform(size=n)


def all_offsets(h, n_seeds=N_SEEDS):
    """[(kind, name, c)] : the five named offsets, then n_seeds seeded fractions of the cell h."""
    out = [('named', name, c) for name, c in NAMED_OFFSETS]
    out += [('seed', f'seed{i:02d}', float(u * h)) for i, u in enumerate(seed_fractions(n_seeds))]
    return out


def round_grid(v, h, c):
    """round_h(v + c) - c with nearest rounding, ties toward +inf (same rule as stage3.nearest_index)."""
    v = np.asarray(v, dtype=float)
    return np.floor((v + c) / h + 0.5) * h - c


# ---------------------------------------------------------------- evaluators
def su2_eval(phases, x, s=None):
    """First column (a, b) of the SU(2) matrix U = [[a, -conj b], [b, conj a]] of the library circuit.

    Equivalent to evaluate_qsp but ~10x faster; for SU(2) matrices ||U - V||_2 = sqrt(|da|^2 + |db|^2).
    """
    p = np.asarray(phases, dtype=float)
    x = np.asarray(x, dtype=float)
    s = np.sqrt(1 - x * x) if s is None else np.asarray(s, dtype=float)
    xs = 1j * s
    a = np.full(x.shape, np.exp(1j * p[0]), dtype=complex)
    b = np.zeros(x.shape, dtype=complex)
    for ph in p[1:]:
        e = np.exp(1j * ph)
        a, b = (x * a - xs * np.conj(b)) * e, (x * b + xs * np.conj(a)) * e
    return a, b


def su2_matrix(a, b):
    m = np.empty(a.shape + (2, 2), dtype=complex)
    m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1] = a, -np.conj(b), b, np.conj(a)
    return m


def m1_su2(a, b, a0, b0):
    return np.sqrt(np.abs(a - a0) ** 2 + np.abs(b - b0) ** 2)


def _rot_entries(t, g, l):
    return (np.exp(1j * (l + g)) * np.cos(t), np.exp(1j * g) * np.sin(t), np.exp(1j * l) * np.sin(t), -np.cos(t))


def gqsp_eval(theta, phig, lam, z):
    """U_G(z) for the gauge-fixed GQSP form; returns (u00, u01, u10, u11) arrays over z."""
    t = np.asarray(theta, dtype=float)
    g = np.asarray(phig, dtype=float)
    n = len(t)
    r = _rot_entries(t[0], g[0], lam if n == 1 else 0.0)
    shape = np.shape(z)
    u00, u01, u10, u11 = (np.full(shape, v, dtype=complex) for v in r)
    for j in range(1, n):
        r00, r01, r10, r11 = _rot_entries(t[j], g[j], lam if j == n - 1 else 0.0)
        u00 = u00 * z
        u10 = u10 * z
        u00, u01, u10, u11 = (u00 * r00 + u01 * r10, u00 * r01 + u01 * r11,
                              u10 * r00 + u11 * r10, u10 * r01 + u11 * r11)
    return u00, u01, u10, u11


def opnorm2x2(d00, d01, d10, d11):
    """Spectral norm of 2x2 complex matrices given as four arrays (larger singular value)."""
    f2 = np.abs(d00) ** 2 + np.abs(d01) ** 2 + np.abs(d10) ** 2 + np.abs(d11) ** 2
    det2 = np.abs(d00 * d11 - d01 * d10) ** 2
    disc = np.sqrt(np.maximum(f2 * f2 - 4 * det2, 0.0))
    return np.sqrt(np.maximum((f2 + disc) / 2, 0.0))


# ---------------------------------------------------------------- conventions
def refl_shift(n):
    """sh = (pi/4, pi/2, ..., pi/2, pi/4) for n = d+1 >= 2 phases."""
    if n < 2:
        raise ValueError('need at least two phases')
    sh = np.full(n, np.pi / 2)
    sh[0] = sh[-1] = np.pi / 4
    return sh


def wx_to_refl(p):
    p = np.asarray(p, dtype=float)
    return p - refl_shift(len(p))


def refl_to_wx(q):
    q = np.asarray(q, dtype=float)
    return q + refl_shift(len(q))


def refl_unitary(q, x, s=None):
    """Direct evaluation of e^{i q0 Z} R e^{i q1 Z} ... R e^{i qd Z}, R = [[x, s], [s, -x]]. Returns (N, 2, 2)."""
    q = np.asarray(q, dtype=float)
    x = np.asarray(x, dtype=float)
    s = np.sqrt(1 - x * x) if s is None else np.asarray(s, dtype=float)
    R = np.empty((x.size, 2, 2), dtype=complex)
    R[:, 0, 0] = x
    R[:, 0, 1] = R[:, 1, 0] = s
    R[:, 1, 1] = -x
    U = np.broadcast_to(np.diag(np.exp(1j * np.array([q[0], -q[0]]))), R.shape).copy()
    for v in q[1:]:
        U = U @ R @ np.diag(np.exp(1j * np.array([v, -v])))
    return U


def wz_unitary(p, x, s=None):
    """H U_wx H: signal diag(e^{i th}, e^{-i th}), phase gates e^{i p X}. Returns (N, 2, 2)."""
    p = np.asarray(p, dtype=float)
    x = np.asarray(x, dtype=float)
    s = np.sqrt(1 - x * x) if s is None else np.asarray(s, dtype=float)
    A = np.zeros((x.size, 2, 2), dtype=complex)
    A[:, 0, 0] = x + 1j * s
    A[:, 1, 1] = x - 1j * s
    def ex(v):
        return np.array([[np.cos(v), 1j * np.sin(v)], [1j * np.sin(v), np.cos(v)]])
    U = np.broadcast_to(ex(p[0]), A.shape).copy()
    for v in p[1:]:
        U = U @ A @ ex(v)
    return U


def wx_to_gqsp(p):
    """Gauge-fixed GQSP angles from library phases.

    Returns dict(theta, phig, lam, beta): theta, phig length d+1; U_wx(x) = e^{-i d th_x} H e^{i beta} U_G(z) H.
    Derivation: in the X basis D(p) = E(p) = [[c, i s], [i s, c]], W = e^{-i th} A. E_j = Gam_j^dagger R_j Gam_{j+1}
    with diagonal gauges Gam_j = diag(e^{i alpha_j}, e^{i beta_j}), Gam_0 = 1:
        gamma_{j+1} = arg c_j - arg s_j - pi/2 (gamma = alpha - beta, arg of a real number in {0, pi}),
        g_j = pi + gamma_j - gamma_{j+1},  alpha_{j+1} = alpha_j + arg c_j - g_j,  beta_{j+1} = beta_j + arg c_j - pi,
    and the right gauge Gam_{d+1} is absorbed into the last rotation as lam = alpha - beta (global phase e^{i beta}).
    """
    p = np.asarray(p, dtype=float)
    n = len(p)
    c, s = np.cos(p), np.sin(p)
    theta = np.arctan2(np.abs(s), np.abs(c))
    argc = np.where(c >= 0, 0.0, np.pi)
    args = np.where(s >= 0, 0.0, np.pi)
    gamma = np.zeros(n + 1)
    gamma[1:] = argc - args - np.pi / 2
    phig = np.pi + gamma[:-1] - gamma[1:]
    alpha = np.concatenate([[0.0], np.cumsum(argc - phig)])
    k_beta = int(np.count_nonzero(argc == np.pi)) - n  # beta_{d+1} = pi * k_beta exactly (argc is 0 or pi)
    sign = np.where(argc == args, 1.0, -1.0)  # d theta / d p
    # g_j and lam are exact multiples of pi/2; store the principal value in (-pi, pi]
    principal = np.array([0.0, np.pi / 2, np.pi, -np.pi / 2])
    phig = principal[np.mod(np.rint(phig / (np.pi / 2)).astype(int), 4)]
    lam = float(principal[int(np.mod(np.rint((alpha[-1] - np.pi * k_beta) / (np.pi / 2)), 4))])
    return dict(theta=theta, phig=phig, lam=lam, beta_sign=float((-1) ** (k_beta % 2)), sign=sign)


def gqsp_to_wx_unitary(g, N):
    """Rebuild the library unitary from the GQSP form on theta_j = pi j / N, j = 0..N (conversion checks).

    z_j and e^{-i d theta_j} are formed from integer-reduced angles, so the check is limited by round-off in the circuit
    itself and not by d*theta cancellation. Returns (N+1, 2, 2).
    """
    d = len(g['theta']) - 1
    j = np.arange(N + 1)
    z = np.exp(1j * np.pi * (np.mod(2 * j, 2 * N)) / N)
    u00, u01, u10, u11 = gqsp_eval(g['theta'], g['phig'], g['lam'], z)
    m = np.empty((N + 1, 2, 2), dtype=complex)
    m[:, 0, 0], m[:, 0, 1], m[:, 1, 0], m[:, 1, 1] = u00, u01, u10, u11
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    ph = np.exp(-1j * np.pi * (np.mod(d * j, 2 * N)) / N) * g['beta_sign']
    return ph[:, None, None] * (H @ m @ H)

# ---------------------------------------------------------------- grids / representations
def grid_specs():
    """Base sweep grids: (rep, param, h)."""
    specs = [('dec_rad', k, 10.0 ** -k) for k in range(1, 7)]
    specs += [('dec_pi', k, float(np.pi) * 10.0 ** -k) for k in range(1, 7)]
    specs += [('fix_rad', b, 2.0 ** -b) for b in range(8, 33)]
    return specs


TURN_BITS = (8, 10, 12, 14, 16, 20, 24, 32)
CONV_SPECS = (('dec_rad', 3), ('dec_rad', 4), ('fix_rad', 10), ('fix_rad', 14), ('turn', 10), ('turn', 14))


def spec_h(rep, param):
    if rep == 'dec_rad':
        return 10.0 ** -param
    if rep == 'dec_pi':
        return float(np.pi) * 10.0 ** -param
    if rep == 'fix_rad':
        return 2.0 ** -param
    if rep == 'turn':
        return float(2 * np.pi / 2 ** param)
    raise ValueError(rep)


def worst_case(d, h):
    return (d + 1) * h / 2


def independent_estimate(d, h):
    return h * np.sqrt((d + 1) / 12)
