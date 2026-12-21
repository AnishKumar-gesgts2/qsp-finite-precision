"""Revised Stage 4 item 4.7: three new rounding schemes (ours: implementation choices, not Prof. Hen's code).

All work in units of the grid step h on the wrapped phase: scaled_j = (phi_j mod 2pi)/h, k_j an integer
word index, stored phase k_j*h, per-phase error e_j = (k_j - scaled_j)*h. Words are NOT reduced mod 2^b for a
non-binary h (same convention as ensemble_common.quantize_step). With a modulus (exact binary design point),
words are reduced mod 2^b exactly as stage3.quantize does. Round-half-up (floor(x + 1/2)) everywhere.

Schemes and their allowed bounds (L = d+1 words, all in units of h; "running" = |cumulative sum of errors|):
  sym_corrected   Nearest rounding, then S = sum(scaled - k_nearest) is corrected by c = round(S/2) added to BOTH the
                  first and the last word. Total error is -S + 2c, so |total| <= 1 (the original last-word
                  correction reaches <= 1/2; the cost of an even split is the odd unit). Interior |e| <= 1/2;
                  the two end words have |e| <= 1/2 + |c|. Palindromic whenever nearest is (both ends get c).
  sym_sigma_delta First-order sigma-delta over the first m = ceil(L/2) entries (the centre entry included when L is
                  odd), then mirrored. The half list obeys the usual bounds: |e| < 1 per phase and |running sum| <= 1/2
                  on the half. After mirroring: total |sum e| <= 1 and every prefix sum <= 3/2 (total plus a mirrored
                  half-prefix). Palindromic by construction. Requires a palindromic input list.
  dither          Non-subtractive rectangular dither: k = round(scaled + u), u ~ U[-1/2, 1/2) i.i.d. per phase from
                  default_rng(dither_seed). |e| <= 1 per phase (1/2 for the rounding + 1/2 for u), the error is
                  zero-mean for every phase, and nothing is palindromic. 60 realizations per design in the runner.
The bounds are tested in tests/stage4_revised/test_new_schemes.py on all 42 library lists.
"""
import numpy as np

NEW_SCHEMES = ('sym_corrected', 'sym_sigma_delta', 'dither')
N_DITHER = 60
PALINDROME_TOL = 1e-12


def _nearest(x):
    return np.floor(np.asarray(x, dtype=float) + 0.5).astype(np.int64)


def dither_seed(master, list_index, bits, draw, design):
    """Seed of the dither noise of one realization. design: 1 = h-ensemble draw, 2 = exact binary grid."""
    ss = np.random.SeedSequence(master, spawn_key=(int(list_index), int(bits), int(draw), int(design)))
    return int(ss.generate_state(1, dtype=np.uint64)[0])


def dither_noise(seed, n):
    return np.random.default_rng(int(seed)).uniform(-0.5, 0.5, size=n)


def quantize_new(phases, h, scheme, modulus=None, dither_seed_value=None):
    """Return (k_or_words, rounded_phases, errors) like ensemble_common.quantize_step. See module docstring."""
    p = np.asarray(phases, dtype=float)
    if p.ndim != 1 or p.size < 2 or not np.isfinite(p).all():
        raise ValueError('phases must be a finite vector with at least two entries')
    if scheme not in NEW_SCHEMES:
        raise ValueError('unsupported scheme')
    step = 2 * np.pi / modulus if modulus is not None else float(h)  # same expression as stage3.quantize
    if not step > 0:
        raise ValueError('step must be positive')
    scaled = np.remainder(p, 2 * np.pi) / step
    L = p.size
    if scheme == 'sym_corrected':
        k = _nearest(scaled)
        c = int(_nearest(np.array([np.sum(scaled - k) / 2.0]))[0])
        k[0] += c
        k[-1] += c
    elif scheme == 'sym_sigma_delta':
        if float(np.max(np.abs(p - p[::-1]))) > PALINDROME_TOL:
            raise ValueError('symmetric sigma-delta needs a palindromic phase list')
        m = (L + 1) // 2
        half = np.empty(m, dtype=np.int64)
        carry = 0.0
        for j in range(m):
            half[j] = int(_nearest(np.array([scaled[j] + carry]))[0])
            carry += scaled[j] - half[j]
        k = np.concatenate([half, half[: L - m][::-1]])
    else:  # dither
        if dither_seed_value is None:
            raise ValueError('dither needs a seed')
        k = _nearest(scaled + dither_noise(dither_seed_value, L))
    errors = (k - scaled) * step
    if modulus is not None:
        words = np.mod(k, modulus)
        return words, words.astype(float) * step, errors
    return k, k.astype(float) * step, errors


def error_stats(errors, h):
    """Per-phase and cumulative error statistics in units of h (for bound checks and the CSV)."""
    e = np.asarray(errors, dtype=float) / h
    cs = np.cumsum(e)
    return dict(max_abs_error=float(np.max(np.abs(e))), max_abs_running=float(np.max(np.abs(cs))),
                abs_total=float(abs(cs[-1])))
