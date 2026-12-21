"""Revised Stage 4 item 4.4: seeded, deterministic grid-step ensembles.

Prof. Hen's 4.4 asks for 40 draws of the grid step h, log-uniform over the octave
[2pi/2^(b+1), 2pi/2^b], per list and bit depth, with the 6 exact binary grids kept as fixed design
points, and median plus 10-90% band reported.

Implementation choices (ours):
- One seed per draw: seed = SeedSequence(MASTER_SEED, spawn_key=(list_index, bits, draw)).generate_state(1)[0].
  list_index is the position of (case_id, solver) in the sorted Stage 2 manifest order (cases in manifest
  order, solver order pyqsp then python_qsppack). h = exp(U(log lo, log hi)) from default_rng(seed).
  The same h is used for all three schemes (paired design, so later scheme comparisons are paired).
- quantize_step() is the Stage 3 quantizer with a general step h. With h = 2pi/2^b exactly it executes
  the same floating-point operations as stage3.quantize and reproduces its words bit for bit (tested).
  For a non-binary h, 2pi is not a multiple of h, so word indices are NOT reduced mod 2^b; the stored
  phase is k*h with k = round(wrap(phi)/h) in [0, ceil(2pi/h)]. Wrapping matters only at phi ~ 2pi,
  where k*h may differ from phi's representative by up to h/2 as usual.
"""
import numpy as np

MASTER_SEED = 2026121404
N_DRAWS = 40
BITS = (12, 16, 20, 24, 28, 32)
SCHEMES = ('nearest', 'corrected', 'sigma_delta')


def octave(bits):
    return 2 * np.pi / 2 ** (bits + 1), 2 * np.pi / 2 ** bits


def draw_seed(list_index, bits, draw, master=MASTER_SEED):
    ss = np.random.SeedSequence(master, spawn_key=(int(list_index), int(bits), int(draw)))
    return int(ss.generate_state(1, dtype=np.uint64)[0])


def draw_step(seed, bits):
    lo, hi = octave(bits)
    u = np.random.default_rng(seed).uniform(np.log(lo), np.log(hi))
    h = float(np.exp(u))
    # guard the closed octave against exp/log roundoff at the ends
    return min(max(h, lo), hi)


def ensemble_steps(list_index, bits, n_draws=N_DRAWS, master=MASTER_SEED):
    """Return [(draw, seed, h)] for one list and bit depth. Deterministic."""
    out = []
    for k in range(n_draws):
        s = draw_seed(list_index, bits, k, master)
        out.append((k, s, draw_step(s, bits)))
    return out


def _nearest_index(x):
    return np.floor(x + 0.5).astype(np.int64)


def quantize_step(phases, h, scheme, modulus=None):
    """Stage 3 quantizer with general step h (radians). Returns (k, rounded_phases, errors).

    modulus: if given (2^b for an exact binary grid), word indices are reduced mod it exactly like
    stage3.quantize; otherwise k is returned unreduced and rounded = k*h.
    """
    p = np.asarray(phases, dtype=float)
    if p.ndim != 1 or not p.size or not np.isfinite(p).all():
        raise ValueError('phases must be a nonempty finite vector')
    if scheme not in SCHEMES:
        raise ValueError('unsupported scheme')
    if modulus is not None:
        step = 2 * np.pi / modulus  # identical expression to stage3.quantize
    else:
        step = float(h)
    if not step > 0:
        raise ValueError('step must be positive')
    wrapped = np.remainder(p, 2 * np.pi)
    scaled = wrapped / step
    k = _nearest_index(scaled)
    if scheme == 'corrected':
        k[-1] += int(_nearest_index(np.array([np.sum(scaled - k)]))[0])
    elif scheme == 'sigma_delta':
        carry = 0.0
        for j, value in enumerate(scaled):
            k[j] = int(_nearest_index(np.array([value + carry]))[0])
            carry += value - k[j]
    errors = (k - scaled) * step
    if modulus is not None:
        words = np.mod(k, modulus)
        return words, words.astype(float) * step, errors
    return k, k.astype(float) * step, errors


def band(values):
    v = np.asarray(values, dtype=float)
    return dict(median=float(np.median(v)), p10=float(np.quantile(v, 0.10)), p90=float(np.quantile(v, 0.90)),
                min=float(v.min()), max=float(v.max()), n=int(v.size))
