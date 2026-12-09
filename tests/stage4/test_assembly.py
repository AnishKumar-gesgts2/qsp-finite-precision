import csv
import importlib.util
import json
from pathlib import Path
import unittest
import numpy as np
from qsp_finite_precision.stage4_correlations import autocorrelation

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("stage4_assemble", ROOT / "experiments/stage4/assemble.py")
assembly = importlib.util.module_from_spec(spec)
spec.loader.exec_module(assembly)


class AssemblySummaries(unittest.TestCase):
    def test_removed_all_lag_identity(self):
        # Centering forces the full positive-lag sum to -1/2: it carries no information.
        rng = np.random.default_rng(20261130)
        for n in (2, 3, 11, 32, 501):
            for _ in range(8):
                r, constant = autocorrelation(rng.normal(size=n))
                self.assertFalse(constant)
                self.assertAlmostEqual(float(r[1:].sum()), -0.5, places=13)

    def test_new_summaries(self):
        for errors in ([1., 2., 3.], list(range(20))):
            r, constant = autocorrelation(errors)
            values = assembly.correlation_summaries(r, constant, errors)
            self.assertEqual(values['r_sum_1_10'], float(r[1:min(11,len(r))].sum()))
            self.assertAlmostEqual(values['error_sum_ratio'], abs(np.sum(errors))/np.linalg.norm(errors))
        for errors, expected in (([0.,0.,0.],0.), ([2.,2.,2.],np.sqrt(3)), ([1.,-1.],0.), ([1e-300]*3,np.sqrt(3))):
            r, constant = autocorrelation(errors)
            values = assembly.correlation_summaries(r, constant, errors)
            self.assertTrue(np.isfinite(values['error_sum_ratio']))
            self.assertAlmostEqual(values['error_sum_ratio'], expected)
            if constant:
                self.assertEqual(values['r_sum_1_10'], 'undefined_constant')
        for errors in ([], [np.nan], [np.inf]):
            with self.assertRaises(ValueError):
                assembly.correlation_summaries([1.], True, errors)

    def test_all_saved_rows(self):
        with (ROOT/'results/stage4/measurements.csv').open(encoding='utf8',newline='') as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),756)
        self.assertNotIn('positive_lag_correlation_sum',rows[0])
        with np.load(ROOT/'results/stage4/autocorrelations.npz') as correlations:
            for row in rows:
                rid=row['configuration_id']
                errors=np.array(json.loads((ROOT/f'data/quantized/stage3/{rid}.json').read_text(encoding='utf8'))['phase_errors'])
                constant=row['constant_flag']=='True'
                expected=assembly.correlation_summaries(correlations[rid],constant,errors)
                self.assertEqual(row['r_sum_1_10'],str(expected['r_sum_1_10']))
                self.assertAlmostEqual(float(row['error_sum_ratio']),abs(errors.sum())/np.linalg.norm(errors) if np.any(errors) else 0.,places=12)
                self.assertLessEqual(float(row['error_sum_ratio']),np.sqrt(len(errors))+1e-12)
        for name in ('r_sum_1_10','error_sum_ratio'):
            self.assertGreater(len({r[name] for r in rows}),1)


if __name__=='__main__': unittest.main()
