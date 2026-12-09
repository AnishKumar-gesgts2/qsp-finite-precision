"""Audit saved Stage 3 measurements and generate every phase autocorrelation.

Run from repository root: .venv/Scripts/python.exe experiments/stage4/audit_metrics.py
Never modifies Stage 3. Corrected rows, if necessary, go in Stage 4 only.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from qsp_finite_precision.stage1.forward import evaluate_qsp
from qsp_finite_precision.stage3 import quantize
from qsp_finite_precision.stage4_correlations import autocorrelation

BITS = (12,16,20,24,28,32)
SCHEMES = ('nearest','corrected','sigma_delta')
METRICS = ('unitary','matrix_element','readout')
ATOL, RTOL = 2e-12, 2e-9


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_metrics(p, q, x, readout):
    u, a = evaluate_qsp(p, x); v, b = evaluate_qsp(q, x)
    return [np.linalg.norm(v-u, ord=2, axis=(-2,-1)), np.abs(b-a),
            np.abs(getattr(b, readout)-getattr(a, readout))]


def main():
    out = ROOT/'results/stage4'; out.mkdir(exist_ok=True)
    table = ROOT/'results/stage3/measurements.csv'
    rows = list(csv.DictReader(table.open(encoding='utf8')))
    manifest_path = ROOT/'results/stage2/summary.json'
    manifest = json.loads(manifest_path.read_text(encoding='utf8'))
    expected = {(e['case_id'],s,str(b),m) for e in manifest['cases']
                for s in ('pyqsp','python_qsppack') for b in BITS for m in SCHEMES}
    key = lambda r: (r['case_id'],r['solver'],str(r['bits']),r['scheme'])
    assert len(rows) == len(expected) == 756 and {key(r) for r in rows} == expected
    assert {p.stem for p in (ROOT/'data/quantized/stage3').glob('*.json')} == {'_'.join(k) for k in expected}
    sources = {}; hashes = {str(table.relative_to(ROOT)): sha(table), str(manifest_path.relative_to(ROOT)):sha(manifest_path)}
    for e in manifest['cases']:
        path = ROOT/e['file']; assert sha(path) == e['sha256']
        hashes[e['file']] = sha(path)
        sources[e['case_id']] = (e, json.loads(path.read_text(encoding='utf8')))
    # Seed declared before inspecting numerical differences. Random sample plus
    # each solver's highest-degree case, every scheme, lowest/highest bits.
    rng = np.random.default_rng(20261130)
    sample = set(rng.choice(len(rows), 24, replace=False).tolist())
    maxd = max(int(r['degree']) for r in rows)
    sample.update(i for i,r in enumerate(rows) if int(r['degree']) == maxd and int(r['bits']) in (12,32))
    arrays = {}; records = []; sampled = []; repairs = []; cache = {}
    for idx,row in enumerate(rows):
        caseid,solver,bits,scheme = key(row); e,case = sources[caseid]
        d = case['target']['degree']; assert int(row['degree']) == d
        assert row['family'] == case['target']['family']
        readout = 'imag' if solver == 'pyqsp' else 'real'; assert row['readout'] == readout
        p = np.array(case['full_phases'] if solver=='pyqsp' else case['python_qsppack']['phases'])
        assert len(p) == d+1
        path = ROOT/f'data/quantized/stage3/{"_".join(key(row))}.json'
        q = json.loads(path.read_text(encoding='utf8')); hashes[str(path.relative_to(ROOT))] = sha(path)
        assert key(q) == key(row) and q['source'] == e['file'] and q['source_sha256'] == e['sha256']
        words,rounded,err = quantize(p,int(bits),scheme)
        np.testing.assert_array_equal(words,q['words'])
        np.testing.assert_array_equal(rounded,q['rounded_phases'])
        np.testing.assert_array_equal(err,q['phase_errors'])
        assert float(row['phase_error_sum']) == float(err.sum())
        assert float(row['phase_error_max']) == float(np.max(abs(err)))
        group = (caseid,solver)
        if group not in cache:
            curvepath = ROOT/f'results/stage3/{caseid}_{solver}_curves.npz'
            hashes[str(curvepath.relative_to(ROOT))] = sha(curvepath)
            with np.load(curvepath) as z: cache[group] = {k:z[k] for k in z.files}
        curve = cache[group]; x = curve['x']; mask = curve['application_mask']
        lobatto = np.cos(np.linspace(0,np.pi,max(10*d+1,1025)))
        target = case['target']; gap = target['parameters']['gap'] if target['family']=='sign' else None
        expected_x = np.unique(np.r_[lobatto,-gap,gap]) if gap is not None else lobatto
        np.testing.assert_array_equal(x,expected_x)
        expected_mask = np.abs(x)>=gap if gap is not None else np.ones(len(x),dtype=bool)
        np.testing.assert_array_equal(mask,expected_mask)
        assert len(x)==int(row['points']) and len(x)>=10*d+1 and min(x)==-1 and max(x)==1
        ci = BITS.index(int(bits))*3 + SCHEMES.index(scheme)
        vals = [curve[k][ci] for k in ('unitary_error','matrix_element_error','readout_error')]
        failures = []
        for name,v in zip(METRICS,vals):
            assert np.isfinite(v).all() and np.all(v>=0)
            for suffix,selection in (('_max',slice(None)),('_application_max',mask)):
                if float(row[name+suffix]) != float(np.max(v[selection])): failures.append(name+suffix)
        discrepancy = None
        if idx in sample or failures:
            actual = independent_metrics(p,rounded,x,readout)
            discrepancy = max(float(np.max(abs(a-b))) for a,b in zip(actual,vals))
            if not all(np.allclose(a,b,atol=ATOL,rtol=RTOL) for a,b in zip(actual,vals)):
                failures.append('independent_curve_mismatch')
            sampled.append(dict(id='_'.join(key(row)),points=len(x),max_curve_absolute_difference=discrepancy,passed=not failures))
            if failures:
                old = dict(row)
                for name,v in zip(METRICS,actual):
                    row[name+'_max']=float(max(v)); row[name+'_application_max']=float(max(v[mask]))
                repairs.append(dict(id='_'.join(key(row)),reasons=failures,original=old,replacement=dict(row)))
        r,constant = autocorrelation(err); rid = '_'.join(key(row)); arrays[rid] = r
        records.append(dict(id=rid,phase_count=len(err),mean=float(err.mean()),sum=float(err.sum()),
                            centered_energy=float((err-err.mean())@(err-err.mean())),constant_sentinel=constant,
                            domain='[-1,-gap] union [gap,1]' if gap is not None else '[-1,1]',gap=gap,
                            points=len(x),baseline_sha256=e['sha256'],quantized_sha256=sha(path)))
    np.savez_compressed(out/'autocorrelations.npz',**arrays)
    with (out/'audited_measurements.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
    for path in (Path(__file__),ROOT/'src/qsp_finite_precision/stage4_correlations.py',ROOT/'src/qsp_finite_precision/stage1/forward.py',ROOT/'src/qsp_finite_precision/stage3.py'):
        hashes[str(path.relative_to(ROOT))]=sha(path)
    report=dict(schema_version=1,configurations=len(rows),baseline_cases=len(sources),all_rows_grid_domain_hash_checked=True,
        numpy=np.__version__,sample_seed=20261130,random_sample_size=24,independent_checks=sampled,
        tolerance=dict(absolute=ATOL,relative=RTOL),repairs=repairs,source_hashes=hashes,rows=records,
        comparison='rounded minus own unrounded solver baseline; storage error only, not target/solver approximation error',
        unitary_norm='spectral/operator 2-norm; saved SU(2) first-row norm independently checked against full matrix SVD',
        grid='max(10*d+1,1025) Chebyshev-Lobatto including endpoints; sign adds exact stored gap edges',
        autocorrelation=dict(lags='0..phase_count-1',centering='subtract arithmetic mean',
            normalization='sum(y[j]*y[j+k])/sum(y*y); biased, no overlap-count correction; r[0]=1',
            constant_policy='exactly constant or zero centered energy: undefined correlation represented by [1,0,...,0] and constant_sentinel=true; mean and sum retained'),
        limitations=['Sampled maxima are not continuous-domain guarantees.','Binary64 evaluation uncertainty is separate; representative high precision checks are a separate task.','MATLAB and supervisor-review limitations remain open.'])
    (out/'metrics_audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')
    print(json.dumps(dict(rows=len(rows),independent_rows=len(sampled),repairs=len(repairs),max_difference=max(s['max_curve_absolute_difference'] for s in sampled))))


if __name__=='__main__': main()
