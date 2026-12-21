# Revised Stage 4 figures

Made by `experiments/stage4_revised/make_figures.py` from saved results only (no new runs). Not yet reviewed by Prof. Hen.

| Figure | Item | What it shows | Source |
|---|---|---|---|
| `fig1_error_bars_vs_bits.png` | 4.4 | Median M1 and 10-90% band over 40 grid-step draws vs bits (nearest, pyqsp, d≈500); x = old single binary grid | `experiments/stage4_revised/ensembles.csv` |
| `fig2_error_vs_degree.png` | 4.4 | Median M1 with bands vs degree at 16 bits, with slope-1/2 and slope-1 guides | `experiments/stage4_revised/ensembles.csv` |
| `fig3_mirror_variance_ratio.png` | 4.5 | M2 variance ratio (g†Σg / diagonal) at the error argmax vs bits; paper range 1.8-2.2 shaded | `experiments/stage4_revised/covariance_ratios.csv` |
| `fig4_pi4_offset.png` | 4.10 | M1 / worst case vs decimal digits for offsets 0, π/8, π/4, π/3, both solvers | `results/stage4_revised/pi4_offset.csv` |
| `fig5_new_schemes_vs_nearest.png` | 4.7 | M1(scheme) / M1(nearest) on the same h for the three symmetric schemes | `experiments/stage4_revised/ensembles_new_schemes.csv` |
| `fig6_exponent_vs_grid_step.png` | 4.10 | Fitted exponent of M1 in d vs grid step h (wx convention, seeded offsets), library / padded / low-amplitude lists | `results/stage4_revised/offsets_fits.csv` |
| `fig7_certified_over_sampled.png` | 4.8 | python-flint certified upper bound / sampled max, d ≥ 320 | `results/stage4_revised/flint_enclosures.csv` |

Regenerate: `.venv\Scripts\python experiments/stage4_revised/make_figures.py`
