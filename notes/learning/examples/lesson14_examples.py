"""Teaching fixtures only; no phase-library access or Stage 4 experiments.

Run from the repository with NumPy and mpmath installed:
python notes/learning/examples/lesson14_examples.py
"""
import json
import numpy as np
import mpmath as mp


def D(p):
    return np.diag(np.exp(1j * p * np.array([1, -1])))


def W(x):
    return np.array([[x, 1j*np.sqrt(1-x*x)], [1j*np.sqrt(1-x*x), x]])


def circuit(p, x):
    u = D(p[0])
    for phase in p[1:]:
        u = u @ W(x) @ D(phase)
    return u


def main():
    delta = 0.1
    diff = D(delta)-D(0)
    metrics = [np.linalg.norm(diff, 2), abs(diff[0, 0]), abs(diff[0, 0].real)]
    assert np.allclose(metrics, [2*np.sin(delta/2), 2*np.sin(delta/2), 1-np.cos(delta)])
    errors = np.array([1., 2., 1., 2.])
    centered = errors-errors.mean()
    denominator = centered @ centered
    numerators = [centered[:len(errors)-k] @ centered[k:] for k in range(len(errors))]
    rho = np.array(numerators)/denominator
    assert np.allclose(rho, [1, -.75, .5, -.25])
    assert np.allclose((errors+3)-(errors+3).mean(), centered)
    x = .5
    phases = np.zeros(3)
    assert np.allclose(W(x), [[.5, 1j*np.sqrt(3)/2], [1j*np.sqrt(3)/2, .5]])
    assert np.allclose(W(x)@W(x), [[-.5, 1j*np.sqrt(3)/2], [1j*np.sqrt(3)/2, -.5]])
    z = np.diag([1, -1])
    # L=[I,D0 W,D0 W D1 W]; R=[W D1 W D2,W D2,I].
    left = [np.eye(2), D(0)@W(x), D(0)@W(x)@D(0)@W(x)]
    right = [W(x)@D(0)@W(x)@D(0), W(x)@D(0), np.eye(2)]
    g = np.array([(left[j]@(1j*z@D(phases[j]))@right[j])[0, 0] for j in range(3)])
    assert np.allclose(circuit(phases, x)[0, 0], -.5)
    assert np.allclose(g, [-.5j, 1j, -.5j])
    step = 1e-6
    fd = []
    for j in range(3):
        perturb = np.zeros(3); perturb[j] = step
        fd.append((circuit(phases+perturb, x)[0, 0]-circuit(phases-perturb, x)[0, 0])/(2*step))
    assert np.max(np.abs(g-fd)) < 1e-9
    tv = lambda a: float(np.abs(np.diff(a)).sum())
    assert np.isclose(tv([1, 1.1, 1.2]), .2)
    assert tv([1, 4, 1]) == 6
    assert np.isclose(tv(g), 3)
    grid = np.cos(np.arange(21)*np.pi/20)
    assert len(grid) == 10*2+1 and np.isclose(grid[0], 1) and np.isclose(grid[-1], -1)
    mp.mp.dps = 50
    tiny = mp.mpf('1e-20')
    high = abs(mp.cos(tiny)-1)
    assert high > 0 and np.cos(1e-20)-1 == 0
    print(json.dumps({
        'endpoint_delta_0.1_metrics': metrics,
        'autocorrelation': {'errors': errors.tolist(), 'mean': float(errors.mean()),
            'sum': float(errors.sum()), 'centered': centered.tolist(),
            'denominator': float(denominator), 'numerators': list(map(float, numerators)),
            'rho': rho.tolist(), 'shifted_mean': float((errors+3).mean()),
            'shifted_sum': float((errors+3).sum())},
        'degree2': {'P': float(circuit(phases, x)[0, 0].real), 'g_imag': g.imag.tolist(),
            'finite_difference_max_discrepancy': float(np.max(np.abs(g-fd))), 'tv': tv(g)},
        'tv_examples': [tv([1, 1.1, 1.2]), tv([1, 4, 1])],
        'degree2_grid_points': len(grid),
        'tiny_cosine': {'binary64': float(abs(np.cos(1e-20)-1)), 'mpmath_50_digits': mp.nstr(high, 12)},
        'status': 'all teaching assertions passed'}, indent=2))


if __name__ == '__main__':
    main()
