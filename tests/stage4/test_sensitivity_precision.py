import csv, importlib.util, json, unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('sp',ROOT/'experiments/stage4/sensitivity_precision.py')
sp=importlib.util.module_from_spec(spec); spec.loader.exec_module(sp)

class SensitivityPrecisionTests(unittest.TestCase):
    def test_every_phase_small_interior(self):
        rng=np.random.default_rng(231)
        for d in range(1,7):
            p=rng.normal(size=d+1)
            for x in (-.83,.17,.71):
                g=sp.profile(p,x)
                for j in range(d+1):
                    a=p.copy(); b=p.copy(); a[j]+=1e-5; b[j]-=1e-5
                    fd=(sp.evaluate_qsp(a,[x])[1][0]-sp.evaluate_qsp(b,[x])[1][0])/2e-5
                    self.assertLess(abs(fd-g[j]),2e-9)

    def test_saved_profiles_and_precision(self):
        out=ROOT/'results/stage4'; m=json.loads((out/'sensitivity_precision_metadata.json').read_text())
        for path,h in m['input_code_sha256'].items(): self.assertEqual(sp.sha(ROOT/path),h)
        for path,h in m['output_sha256'].items(): self.assertEqual(sp.sha(out/path),h)
        with np.load(out/'sensitivity_profiles.npz') as z:
            for r in m['selection']:
                if r['purpose']!='sensitivity': continue
                for state in ('original','rounded'):
                    key=r['id']+'_'+state; g=z[key+'_g']
                    self.assertEqual(g.shape,(5,int(r['id'].split('_d')[1].split('_')[0])+1))
                    np.testing.assert_allclose(z[key+'_tv'],abs(np.diff(g,axis=1)).sum(axis=1),atol=0,rtol=0)
                    read=g.imag if '_pyqsp_' in key else g.real
                    np.testing.assert_allclose(z[key+'_readout_tv'],abs(np.diff(read,axis=1)).sum(axis=1),atol=0,rtol=0)
        with (out/'high_precision_checks.csv').open(encoding='utf8') as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),m['precision_rows'])
        self.assertTrue(all(r['stability_pass']=='True' and r['within_absolute_tolerance']=='True' for r in rows))
        self.assertEqual({r['bits'] for r in rows},{'28','32'})
        self.assertEqual({r['scheme'] for r in rows},{'nearest','corrected','sigma_delta'})
        # All previously audited inputs (including Stage 3) still match.
        audit=json.loads((out/'metrics_audit.json').read_text())
        for path,h in audit['source_hashes'].items(): self.assertEqual(sp.sha(ROOT/path),h)

if __name__=='__main__': unittest.main()
