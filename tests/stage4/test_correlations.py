import unittest
import hashlib
import json
from pathlib import Path
import numpy as np
from qsp_finite_precision.stage4_correlations import autocorrelation


class Correlations(unittest.TestCase):
    def test_hand_calculation(self):
        r,constant=autocorrelation([1.,2.,3.])
        np.testing.assert_allclose(r,[1.,0.,-.5])
        self.assertFalse(constant)

    def test_offset_scale_and_alternation(self):
        r,_=autocorrelation([1.,-1.,1.,-1.])
        np.testing.assert_allclose(r,[1.,-.75,.5,-.25])
        shifted,_=autocorrelation([12.,8.,12.,8.])
        np.testing.assert_allclose(r,shifted)

    def test_constant_policy(self):
        for x in ([0.,0.,0.],[.1,.1,.1],[2.]):
            r,constant=autocorrelation(x)
            np.testing.assert_array_equal(r,[1.]+[0.]*(len(x)-1))
            self.assertTrue(constant)

    def test_invalid(self):
        for x in ([],[np.nan],[[1,2]]):
            with self.assertRaises(ValueError): autocorrelation(x)

    def test_saved_artifacts(self):
        root=Path(__file__).resolve().parents[2]
        report=json.loads((root/'results/stage4/metrics_audit.json').read_text(encoding='utf8'))
        self.assertEqual(report['configurations'],756)
        self.assertEqual(report['repairs'],[])
        self.assertTrue(all(r['passed'] for r in report['independent_checks']))
        for name,digest in report['source_hashes'].items():
            self.assertEqual(hashlib.sha256((root/name).read_bytes()).hexdigest(),digest,name)
        with np.load(root/'results/stage4/autocorrelations.npz') as z:
            self.assertEqual(set(z.files),{r['id'] for r in report['rows']})
            for row in report['rows']:
                q=json.loads((root/f"data/quantized/stage3/{row['id']}.json").read_text(encoding='utf8'))
                x=np.array(q['phase_errors']); expected,constant=autocorrelation(x)
                np.testing.assert_array_equal(z[row['id']],expected)
                self.assertEqual(len(expected),row['phase_count'])
                self.assertEqual(expected[0],1.)
                self.assertEqual(constant,row['constant_sentinel'])
                self.assertEqual(float(x.mean()),row['mean'])
                self.assertEqual(float(x.sum()),row['sum'])


if __name__=='__main__': unittest.main()
