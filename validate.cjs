const assert=require('node:assert/strict'),L=require('./engine.js');
const base={n:500,missing:.3,mechanism:'MAR',strength:1.2,reps:1000,seed:2026,propensity:'linear',outcome:'linear'};
function run(c){let s=L.setup({...base,...c});L.step(s,s.config.reps);return s;}
const r=run({}),a=L.summarize(r),re=run({});assert.deepEqual(r.records,re.records);assert.deepEqual(r.sample,re.sample);
for(const o of r.records){assert.equal(o.cc.theta,o.mi.theta);assert(o.mi.se<=o.cc.se);}
for(let k of L.METHODS){let q=a.methods[k];assert(q.n===1000);assert(q.coverage>=0&&q.coverage<=1);assert(q.rmse>=Math.abs(q.bias));assert(Math.abs(q.rmse**2-q.bias**2-(q.n-1)/q.n*q.empSD**2)<1e-10);}
assert(Math.abs(a.missing-.3)<.008);assert(Math.abs(a.methods.aipw.bias)<.03);assert(Math.abs(a.methods.ipw.bias)<.06);assert(a.methods.cc.bias>.2);
let no=run({missing:0,reps:20});for(let o of no.records){assert.equal(o.missing,0);for(let k of L.METHODS)assert.equal(o[k].theta,o.cc.theta);}
let mc=L.summarize(run({mechanism:'MCAR'}));assert(Math.abs(mc.methods.cc.bias)<.02);assert(mc.methods.mi.coverage<mc.methods.cc.coverage);
let mn=L.summarize(run({mechanism:'MNAR'}));assert(mn.methods.aipw.bias>.1);
for(const prop of ['linear','constant'])for(const out of ['linear','constant']){let q=L.summarize(run({propensity:prop,outcome:out}));console.log(prop,out,'AIPW bias',q.methods.aipw.bias.toFixed(4));if(prop==='linear'||out==='linear')assert(Math.abs(q.methods.aipw.bias)<.06);else assert(q.methods.aipw.bias>.2);}
for(let c of [{n:50,missing:.8,strength:2.5,reps:100},{n:2000,missing:.05,strength:.5,reps:100}]){let q=L.summarize(run(c));assert(q.methods.cc.n>0);assert(q.methods.aipw.n>0);}
for(let [name,q] of [['MAR',a],['MCAR',mc],['MNAR',mn]])console.log(name,JSON.stringify(Object.fromEntries(L.METHODS.map(k=>[k,{bias:q.methods[k].bias,rmse:q.methods[k].rmse,coverage:q.methods[k].coverage,n:q.methods[k].n}]))));
console.log('PASS: reproducibility, benchmark identities, bias/RMSE arithmetic, coverage bounds, no missingness, calibration, MCAR/MAR/MNAR, nuisance misspecification, control boundaries.');

// Audit that estimators never access the simulation-only outcomes of missing cases.
const clean=r.sample, masked=clean.map(o=>({...o,y:o.r?o.y:NaN}));
assert.deepEqual(L.estimates(clean,base),L.estimates(masked,base));
const identical=run({missing:0,reps:10});for(const o of identical.records){assert.equal(o.cc.se,o.ipw.se);assert.equal(o.cc.se,o.aipw.se);assert(Math.abs(o.cc.se-o.mi.se)<1e-14);}
// Reproducibility does not depend on batching.
let batched=L.setup(base);while(batched.records.length<base.reps)L.step(batched,17);assert.deepEqual(batched.records,r.records);
for(const wrong of [{n:0},{missing:1},{seed:-1},{mechanism:'UNKNOWN'},{reps:0}])assert.throws(()=>L.setup({...base,...wrong}),RangeError);
// Check missingness calibration via independent deterministic integration.
for(const missing of [.05,.3,.8])for(const k of [0,.5,2.5]){
 let a=L.intercept(1-missing,k),p=0;
 for(let i=0;i<4000;i++){let x=-10+(i+.5)*.005;p+=L.expit(a+k*x)*Math.exp(-x*x/2)*.005/Math.sqrt(2*Math.PI);}
 assert(Math.abs(p-(1-missing))<1e-10);
}
assert(a.methods.aipw.mcseRMSE>0);
console.log('PASS: masked-outcome invariance, batch invariance, input validation, independent quadrature, RMSE MCSE.');

// Wilson intervals are nondegenerate at the empirical boundary.
assert(L.wilson(0,100)[1]>0);assert(L.wilson(1,100)[0]<1);
assert(Math.abs(L.wilson(.95,1000)[0]-.93468)<.001);
const paired=L.paired(r,L.METHODS,'cc');
assert.equal(paired.n,1000);assert.equal(paired.methods.cc.deltaMSE,0);assert.equal(paired.methods.mi.deltaMSE,0);
assert(Math.abs(paired.methods.aipw.deltaMSE-(a.methods.aipw.rmse**2-a.methods.cc.rmse**2))<1e-10);
const failed={...r,records:r.records.map((o,i)=>i===0?{...o,aipw:null}:o)};
assert.equal(L.paired(failed,L.METHODS,'cc').n,999);
assert.equal(L.ccLimit({...base,mechanism:'MCAR'},0),2);assert.equal(L.ccLimit({...base,missing:0},Infinity),2);
assert(Math.abs(L.ccLimit(base,r.a)-2-a.methods.cc.bias)<.02);
const cfg= {...base,reps:10}, s1=run(cfg), s2=run({...cfg,propensity:'constant',outcome:'constant'});
assert.deepEqual(s1.sample,s2.sample);assert.deepEqual(s1.records.map(o=>o.cc),s2.records.map(o=>o.cc));
console.log('PASS: Wilson boundaries, paired squared-error identity, common-success denominator, population CC benchmark, matched nuisance scenarios.');

// New estimators and diagnostics.
assert(Math.abs(a.methods.reg.bias)<.03);
assert(Math.abs(a.methods.hajek.bias)<.06);
for(const rec of r.records){
 const d=rec.weightDiag;assert(d.ess>0&&d.ess<=d.observed+1e-9);
 assert(d.essFraction>0&&d.essFraction<=1+1e-9);
 assert(d.maxWeight>=1&&d.minP>0&&d.minP<=1);
}
const interceptOnly=run({propensity:'constant',outcome:'constant',reps:100});
for(const rec of interceptOnly.records){
 for(const key of ['reg','ipw','hajek','aipw'])assert(Math.abs(rec[key].theta-rec.cc.theta)<1e-10);
 assert(Math.abs(rec.weightDiag.ess-rec.weightDiag.observed)<1e-8);
}
assert(L.diagnostics(r).n===1000);assert(L.diagnostics(r).essFractionMedian<=1);
const oracle=run({missing:0,reps:10});for(const o of oracle.records){assert.equal(o.weightDiag.ess,base.n);assert.equal(o.weightDiag.essFraction,1);}
console.log('PASS: regression imputation and Hajek benchmarks, constant-model identities, effective sample size bounds, no-missing weight diagnostics.');
