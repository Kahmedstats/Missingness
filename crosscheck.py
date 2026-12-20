"""Independent Python/SciPy cross-check of representative point estimates and SEs.

Requires Python with NumPy and SciPy and Node.js. Generates synthetic samples via
the JS RNG; independently fits nuisance models and obtains sandwich influence
values by finite-differencing the full stacked estimating equations.
"""
import json
import subprocess
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.optimize import root

base = Path(__file__).resolve().parent
code = """
const L=require('./engine.js');
const cfg={n:500,missing:.3,mechanism:process.argv[1],strength:1.2,reps:1,seed:2026,propensity:process.argv[2],outcome:process.argv[3]};
const s=L.setup(cfg);L.step(s,1);console.log(JSON.stringify({rows:s.sample,est:s.records[0]}));
"""
for mech, pm, om in [('MAR','linear','linear'),('MAR','linear','constant'),('MAR','constant','linear'),('MNAR','linear','linear'),('MCAR','constant','constant')]:
    data=json.loads(subprocess.check_output(['node','-e',code,mech,pm,om],cwd=base,text=True))
    x=np.array([o['x'] for o in data['rows']])
    r=np.array([o['r'] for o in data['rows']],dtype=float)
    y=np.array([o['y'] if o['r'] else 0. for o in data['rows']])
    n=len(r)
    z=np.column_stack([np.ones(n),x]) if pm=='linear' else np.ones((n,1))
    w=np.column_stack([np.ones(n),x]) if om=='linear' else np.ones((n,1))
    fit=root(lambda b:z.T@(r-expit(z@b)),np.zeros(z.shape[1]))
    assert fit.success, fit.message
    beta=fit.x; gamma=np.linalg.lstsq(w[r==1],y[r==1],rcond=None)[0]
    p=expit(z@beta); m=w@gamma; weights=r/p
    expected={'reg':np.mean(r*y+(1-r)*m), 'ipw':np.mean(weights*y),
              'hajek':np.sum(weights*y)/np.sum(weights),
              'aipw':np.mean(m+weights*(y-m))}
    for key,t in expected.items():
        use_beta=key!='reg';use_gamma=key in ('reg','aipw')
        params=np.r_[t,beta if use_beta else [],gamma if use_gamma else []]
        def moments(par):
            theta=par[0]; j=1; extras=[]
            pp=expit(z@par[j:j+z.shape[1]]) if use_beta else p
            if use_beta: j+=z.shape[1];extras.append(z*(r-pp)[:,None])
            mm=w@par[j:j+w.shape[1]] if use_gamma else m
            if use_gamma: extras.append(w*(r*(y-mm))[:,None])
            wt=r/pp
            if key=='reg': score=r*y+(1-r)*mm-theta
            elif key=='ipw': score=wt*y-theta
            elif key=='hajek': score=wt*(y-theta)
            else: score=mm+wt*(y-mm)-theta
            return np.column_stack([score,*extras])
        eye=np.eye(len(params));h=1e-5
        jac=np.column_stack([(moments(params+h*v).mean(axis=0)-moments(params-h*v).mean(axis=0))/(2*h) for v in eye])
        influence=np.linalg.solve(-jac,moments(params).T)[0]
        se=np.std(influence,ddof=1)/np.sqrt(n)
        js=data['est'][key]
        np.testing.assert_allclose([t,se],[js['theta'],js['se']],rtol=2e-7,atol=2e-8)
    np.testing.assert_allclose([weights.sum()**2/(weights@weights),weights.max(),p.min()],
                               [data['est']['weightDiag'][k] for k in ('ess','maxWeight','minP')],rtol=2e-7,atol=2e-8)
    print('PASS: independent point/stacked SE/ESS cross-check',mech,pm,om)
