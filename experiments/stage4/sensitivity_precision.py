"""Reproduce Stage 4 sensitivity and SAME-binary64-input precision spot checks."""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
import mpmath as mp
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from qsp_finite_precision.stage1.forward import evaluate_qsp

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def profile(p,x):
    """L_j D'_j R_j, with L_j before D_j and R_j after D_j."""
    w=np.array([[x,1j*np.sqrt(1-x*x)],[1j*np.sqrt(1-x*x),x]])
    ds=[np.diag(np.exp(1j*np.array([v,-v]))) for v in p]
    left=[np.eye(2,dtype=complex)]
    for d in ds[:-1]: left.append(left[-1]@d@w)
    right=[None]*len(p); right[-1]=np.eye(2,dtype=complex)
    for j in range(len(p)-2,-1,-1): right[j]=w@ds[j+1]@right[j+1]
    return np.array([(left[j]@np.diag([1j,-1j])@ds[j]@right[j])[0,0] for j in range(len(p))])

def exact_float(v):
    n,d=float(v).as_integer_ratio(); return mp.mpf(n)/d
def mp_u(p,x):
    x=exact_float(x); s=mp.sqrt(1-x*x); w=mp.matrix([[x,mp.j*s],[mp.j*s,x]])
    u=mp.eye(2)
    for j,v in enumerate(p):
        if j: u=u*w
        a=mp.exp(mp.j*exact_float(v)); u=u*mp.matrix([[a,0],[0,mp.conj(a)]])
    return u
def mp_metrics(p,q,x,part,dps):
    with mp.workdps(dps):
        a=mp_u(p,x); b=mp_u(q,x); z=b-a
        # Largest eigenvalue of z^*z, independent of SU(2) shortcut.
        h=z.H*z; tr=mp.re(h[0,0]+h[1,1]); disc=mp.sqrt((mp.re(h[0,0]-h[1,1]))**2+4*abs(h[0,1])**2)
        vals=[mp.sqrt((tr+disc)/2),abs(z[0,0]),abs(mp.im(z[0,0]) if part=='imag' else mp.re(z[0,0]))]
        return [mp.nstr(v, dps) for v in vals]

def main():
    out=ROOT/'results/stage4'; rows=list(csv.DictReader((out/'audited_measurements.csv').open()))
    manifest=json.loads((ROOT/'results/stage2/summary.json').read_text()); cases={e['case_id']:e for e in manifest['cases']}
    hashes={}; selections=[]; arrays={}; checks=[]; hp=[]
    def load(r):
        e=cases[r['case_id']]; path=ROOT/e['file']; assert sha(path)==e['sha256']; hashes[e['file']]=sha(path)
        c=json.loads(path.read_text()); p=np.array(c['full_phases'] if r['solver']=='pyqsp' else c['python_qsppack']['phases'])
        rid='_'.join(r[k] for k in ('case_id','solver','bits','scheme')); qp=ROOT/f'data/quantized/stage3/{rid}.json'; hashes[str(qp.relative_to(ROOT))]=sha(qp)
        q=np.array(json.loads(qp.read_text())['rounded_phases'])
        return rid,p,q
    degrees={f:sorted({int(r['degree']) for r in rows if r['family']==f}) for f in {r['family'] for r in rows}}
    subset={f:{ds[0],ds[len(ds)//2],ds[-1]} for f,ds in degrees.items()}
    # Selection is fixed before numerical checks; 32 bits emphasize smallest perturbations.
    selected=[r for r in rows if int(r['degree']) in subset[r['family']] and r['bits']=='32']
    for r in selected:
        rid,p,q=load(r); xs=np.array([-1.,-.5,0.,.5,1.]); selections.append(dict(id=rid,purpose='sensitivity',reason='family low/middle/high degree; both solvers; all schemes; 32-bit small perturbations',x=xs.tolist()))
        for label,ph in [('original',p),('rounded',q)]:
            g=np.array([profile(ph,x) for x in xs]); read=getattr(g,r['readout'])
            arrays[rid+'_'+label+'_g']=g; arrays[rid+'_'+label+'_tv']=np.sum(abs(np.diff(g,axis=1)),axis=1)
            arrays[rid+'_'+label+'_readout_tv']=np.sum(abs(np.diff(read,axis=1)),axis=1)
            for j in sorted({0,len(p)//2,len(p)-1}):
                h=1e-5; plus=ph.copy(); minus=ph.copy(); plus[j]+=h; minus[j]-=h
                fd=(evaluate_qsp(plus,xs)[1]-evaluate_qsp(minus,xs)[1])/(2*h)
                err=float(max(abs(fd-g[:,j]))); passed=bool(np.allclose(fd,g[:,j],atol=2e-8,rtol=2e-7))
                checks.append(dict(id=rid,state=label,j=j,max_absolute_error=err,passed=passed)); assert passed
    arrays['x']=np.array([-1.,-.5,0.,.5,1.])
    # Independent hand formulas for d=0,1,2,3 at x=0 and both endpoints.
    hand=[]
    for d in range(4):
        p=np.arange(1,d+2)*.17
        for x in (-1.,0.,1.):
            if x==0 and d%2: expected=np.zeros(d+1,dtype=complex)
            elif x==0:
                signs=(-1.)**np.arange(d+1); a=(1j)**d*np.exp(1j*(signs@p)); expected=1j*signs*a
            else: expected=np.full(d+1,1j*x**d*np.exp(1j*sum(p)))
            err=float(max(abs(profile(p,x)-expected))); assert err<2e-14
            hand.append(dict(degree=d,x=x,error=err))
    np.savez_compressed(out/'sensitivity_profiles.npz',**arrays)
    high=[r for r in rows if int(r['degree'])>=499 and r['bits'] in ('28','32')]
    for r in high:
        rid,p,q=load(r)
        with np.load(ROOT/f"results/stage3/{r['case_id']}_{r['solver']}_curves.npz") as z:
            xs=z['x']; ci=(12,16,20,24,28,32).index(int(r['bits']))*3+('nearest','corrected','sigma_delta').index(r['scheme'])
            indices={0,len(xs)-1,int(np.argmin(abs(xs-.5)))}
            for metric in ('unitary_error','matrix_element_error','readout_error'): indices.add(int(np.argmax(z[metric][ci])))
            points=xs[sorted(indices)]
        selections.append(dict(id=rid,purpose='precision',reason='degree 499/500, 28/32-bit; endpoints, nearest stored x to 0.5 and each saved metric maximum',x=points.tolist()))
        u,a=evaluate_qsp(p,points); v,b=evaluate_qsp(q,points)
        doubles=[np.linalg.norm(v-u,ord=2,axis=(-2,-1)),abs(b-a),abs(getattr(b,r['readout'])-getattr(a,r['readout']))]
        for i,x in enumerate(points):
            lo=mp_metrics(p,q,x,r['readout'],40); hi=mp_metrics(p,q,x,r['readout'],70)
            for k,name in enumerate(('unitary','matrix_element','readout')):
                with mp.workdps(80):
                    ref=mp.mpf(hi[k]); stability=abs(mp.mpf(lo[k])-ref); err=abs(exact_float(doubles[k][i])-ref)
                    passed=stability<mp.mpf('1e-35'); assert passed
                    hp.append(dict(id=rid,family=r['family'],degree=r['degree'],solver=r['solver'],scheme=r['scheme'],bits=r['bits'],x=float(x),metric=name,double=float(doubles[k][i]),mp40=lo[k],mp70=hi[k],absolute_discrepancy=float(err),relative_discrepancy=float(err/ref) if ref else '',precision_stability_absolute=float(stability),stability_pass=passed,near_double_floor=bool(ref<mp.mpf('1e-12')),within_absolute_tolerance=bool(err<mp.mpf('2e-12'))))
    with (out/'high_precision_checks.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=hp[0]); w.writeheader(); w.writerows(hp)
    hashes[str(Path(__file__).relative_to(ROOT))]=sha(Path(__file__))
    report=dict(mpmath=mp.__version__,numpy=np.__version__,selection=selections,input_code_sha256=hashes,finite_difference_checks=checks,hand_checks=hand,finite_difference_tolerance=dict(atol=2e-8,rtol=2e-7,h=1e-5),precision_digits=[40,70],stability_atol=1e-35,double_absolute_tolerance=2e-12,precision_rows=len(hp),precision_configurations=len(high),sensitivity_configurations=len(selected),max_absolute_discrepancy=max(r['absolute_discrepancy'] for r in hp),double_tolerance_failures=[r for r in hp if not r['within_absolute_tolerance']],max_stability_absolute=max(r['precision_stability_absolute'] for r in hp),floor_rows=sum(r['near_double_floor'] for r in hp),limitations=['Spot checks only; not full high-precision grids or continuous bounds.','Stored binary64 phase and x inputs are converted exactly via integer ratios; this does not recover pre-storage solver phases.','MATLAB execution and supervisor approval remain open.'])
    for name in ('sensitivity_profiles.npz','high_precision_checks.csv'): report.setdefault('output_sha256',{})[name]=sha(out/name)
    (out/'sensitivity_precision_metadata.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps({k:report[k] for k in ('sensitivity_configurations','precision_configurations','precision_rows','max_absolute_discrepancy','max_stability_absolute','floor_rows')}))
if __name__=='__main__': main()
