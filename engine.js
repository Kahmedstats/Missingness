/* Missingness Lab: deterministic Monte Carlo engine, no external services. */
(function(root){
'use strict';
const METHODS=['cc','mi','reg','ipw','hajek','aipw'], truth=2, Z=1.959963984540054;
function rng(seed){let a=seed>>>0;return ()=>{a=(a+0x6D2B79F5)>>>0;let t=a;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296;}}
function normal(u){return Math.sqrt(-2*Math.log(Math.max(u(),1e-15)))*Math.cos(2*Math.PI*u());}
function expit(x){return x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x));}
function mean(v){return v.reduce((s,x)=>s+x,0)/v.length;}
function variance(v){const m=mean(v);return v.reduce((s,x)=>s+(x-m)**2,0)/(v.length-1);}
function intercept(q,k){if(q===1)return Infinity;if(!k)return Math.log(q/(1-q));let l=-30,h=30;for(let iter=0;iter<60;iter++){let a=(l+h)/2,s=0;for(let j=-160;j<=160;j++){let x=j*.05;s+=expit(a+k*x)*Math.exp(-x*x/2)*.05/Math.sqrt(2*Math.PI);} if(s<q)l=a;else h=a;}return(l+h)/2;}
function generate(c,u,a){const rows=[];for(let i=0;i<c.n;i++){let x=normal(u),y=truth+1.5*x+normal(u);let z=c.mechanism==='MAR'?x:c.mechanism==='MNAR'?(y-truth)/Math.sqrt(3.25):0;let p=expit(a+(c.mechanism==='MCAR'?0:c.strength)*z),r=+(u()<p);rows.push({x,y,r,p});}return rows;}
function inv(a,b,d){let det=a*d-b*b;return det>1e-12?[d/det,-b/det,a/det]:null;}
function lin(rows,linear){let a=0,b=0,d=0,s=0,t=0;for(let o of rows){if(!o.r)continue;const x=linear?o.x:0;a++;b+=x;d+=x*x;s+=o.y;t+=x*o.y;}if(a<2)return null;let M=linear?inv(a,b,d):[1/a,0,0];if(!M)return null;return {v:[M[0]*s+M[1]*t,M[1]*s+M[2]*t],M:M.map(v=>v*rows.length)};}
function logistic(rows,linear){let n=rows.length,q=mean(rows.map(o=>o.r));if(q===0||q===1)return null;let a=Math.log(q/(1-q)),b=0,M;for(let k=0;k<60;k++){let h0=0,h1=0,h2=0,g0=0,g1=0;for(let o of rows){let x=linear?o.x:0,p=expit(a+b*x),w=p*(1-p);h0+=w;h1+=w*x;h2+=w*x*x;g0+=o.r-p;g1+=(o.r-p)*x;}M=linear?inv(h0,h1,h2):h0>1e-12?[1/h0,0,0]:null;if(!M)return null;let da=M[0]*g0+M[1]*g1,db=M[1]*g0+M[2]*g1;if(Math.max(Math.abs(da),Math.abs(db))<1e-8)return {v:[a,b],M:M.map(v=>v*n)};let scale=Math.max(1,Math.abs(da)/3,Math.abs(db)/3);a+=da/scale;b+=db/scale;if(Math.abs(a)>40||Math.abs(b)>40)return null;}return null;}
function result(theta,se){return Number.isFinite(theta)&&Number.isFinite(se)&&se>=0?{theta,se,lo:theta-Z*se,hi:theta+Z*se}:null;}
function estimates(rows,c){
 const n=rows.length,obs=rows.filter(o=>o.r),m=obs.length,out={cc:null,mi:null,reg:null,ipw:null,hajek:null,aipw:null,minP:null,weightDiag:null};
 if(m<2)return out;
 const ys=obs.map(o=>o.y),cc=mean(ys),s2=variance(ys);
 out.cc=result(cc,Math.sqrt(s2/m));out.mi=result(cc,Math.sqrt(s2*(m-1)/(n-1)/n));
 if(m===n){out.reg=out.ipw=out.hajek=out.aipw=out.cc;out.minP=1;out.weightDiag={ess:n,essFraction:1,maxWeight:1,minP:1,observed:m};return out;}
 const lp=c.propensity==='linear',lm=c.outcome==='linear',mfit=lin(rows,lm),pfit=logistic(rows,lp);
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
 // Regression imputation is feasible even if propensity fitting fails.
 let preds=[],errors=[],ms=[],gReg=[0,0],reg=[];
 if(mfit){for(const o of rows){
  const x=lm?o.x:0,mu=mfit.v[0]+mfit.v[1]*x,err=o.r?o.y-mu:0,sc=o.r*err;
  preds.push(mu);errors.push(err);reg.push(o.r?o.y:mu);
  ms.push([mfit.M[0]*sc+mfit.M[1]*sc*x,mfit.M[1]*sc+mfit.M[2]*sc*x]);
  gReg[0]+=(1-o.r)/n;gReg[1]+=(1-o.r)*x/n;
 }out.reg=result(mean(reg),Math.sqrt(variance(reg.map((v,i)=>v+dot(gReg,ms[i])))/n));}
 if(!pfit)return out;
 let gp=[0,0],ga=[0,0],gm=[0,0],ip=[],ap=[],ps=[],weights=[],probs=[],minP=1;
 for(let i=0;i<n;i++){
  const o=rows[i],xp=lp?o.x:0,xm=lm?o.x:0,p=expit(pfit.v[0]+pfit.v[1]*xp);
  if(!Number.isFinite(p)||p<1e-12||p>1)return out;
  minP=Math.min(minP,p);probs.push(p);
  const w=o.r/p,v=o.r?o.y/p:0;weights.push(w);ip.push(v);
  const dp=-v*(1-p);gp[0]+=dp/n;gp[1]+=dp*xp/n;
  const sc=o.r-p;ps.push([pfit.M[0]*sc+pfit.M[1]*sc*xp,pfit.M[1]*sc+pfit.M[2]*sc*xp]);
  if(mfit){
   const err=errors[i],aug=preds[i]+w*err,d=-w*err*(1-p),g=1-w;
   ap.push(aug);ga[0]+=d/n;ga[1]+=d*xp/n;gm[0]+=g/n;gm[1]+=g*xm/n;
  }
 }
 const wsum=weights.reduce((a,b)=>a+b,0),wsq=weights.reduce((a,b)=>a+b*b,0),ess=wsum*wsum/wsq;
 out.minP=minP;out.weightDiag={ess,essFraction:ess/m,maxWeight:weights.reduce((a,b)=>Math.max(a,b),0),minP,observed:m};
 const it=mean(ip);out.ipw=result(it,Math.sqrt(variance(ip.map((v,i)=>v+dot(gp,ps[i])))/n));
 // Hájek: differentiate the numerator-minus-theta-denominator equation.
 const h=it/(wsum/n),gh=[0,0],hscore=ip.map((v,i)=>v-h*weights[i]);
 for(let i=0;i<n;i++){const x=lp?rows[i].x:0,d=-hscore[i]*(1-probs[i]);gh[0]+=d/n;gh[1]+=d*x/n;}
 out.hajek=result(h,Math.sqrt(variance(hscore.map((v,i)=>(v+dot(gh,ps[i]))/(wsum/n)))/n));
 if(mfit){const at=mean(ap);out.aipw=result(at,Math.sqrt(variance(ap.map((v,i)=>v+dot(ga,ps[i])+dot(gm,ms[i])))/n));}
 return out;
}
function validateConfig(c){
  if(!c||!Number.isInteger(c.n)||c.n<2||c.n>100000)throw new RangeError('n must be an integer from 2 to 100000');
  if(!Number.isFinite(c.missing)||c.missing<0||c.missing>=1)throw new RangeError('missing must be in [0,1)');
  if(!['MCAR','MAR','MNAR'].includes(c.mechanism))throw new RangeError('Unknown mechanism');
  if(!Number.isFinite(c.strength)||c.strength<0||c.strength>2.5)throw new RangeError('strength must be in [0,2.5]');
  if(!Number.isInteger(c.reps)||c.reps<1||c.reps>100000)throw new RangeError('Invalid replication count');
  if(!Number.isInteger(c.seed)||c.seed<0||c.seed>4294967295)throw new RangeError('seed must be an unsigned 32-bit integer');
  if(!['linear','constant'].includes(c.propensity)||!['linear','constant'].includes(c.outcome))throw new RangeError('Unknown nuisance model');
}
function setup(c){validateConfig(c);return {config:{...c},a:intercept(1-c.missing,c.mechanism==='MCAR'?0:c.strength),u:rng(c.seed),records:[],sample:null};}
function step(state,count){if(!Number.isInteger(count)||count<1)throw new RangeError('count must be a positive integer');let c=state.config;for(let j=0;j<count&&state.records.length<c.reps;j++){let rows=generate(c,state.u,state.a),est=estimates(rows,c);if(!state.sample)state.sample=rows;state.records.push({missing:1-mean(rows.map(o=>o.r)),...est});}return state;}
function wilson(p,n){if(!n)return null;let d=1+Z*Z/n,c=(p+Z*Z/(2*n))/d,h=Z*Math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/d;return [Math.max(0,c-h),Math.min(1,c+h)];}
function paired(state,keys,ref){
  const a=state.records.filter(r=>keys.every(k=>r[k]));
  const n=a.length,methods={};
  for(const k of keys){if(!n){methods[k]={n:0};continue;}
    const e=a.map(r=>r[k].theta-truth),sq=e.map(x=>x*x),delta=a.map((r,i)=>sq[i]-(r[ref].theta-truth)**2);
    const d=mean(delta),se=n>1?Math.sqrt(variance(delta)/n):null;
    methods[k]={n,rmse:Math.sqrt(mean(sq)),bias:mean(e),deltaMSE:d,mcseDelta:se,lo:se===null?null:d-Z*se,hi:se===null?null:d+Z*se};
  }
  return {n,methods};
}
function ccLimit(c,a){
  if(c.missing===0||c.mechanism==='MCAR'||c.strength===0)return truth;
  let w=0,v=0;const slope=c.mechanism==='MAR'?1.5:Math.sqrt(3.25);
  for(let j=-200;j<=200;j++){let x=j*.04,p=expit(a+c.strength*x),f=Math.exp(-x*x/2)*.04/Math.sqrt(2*Math.PI);w+=p*f;v+=(truth+slope*x)*p*f;}
  return v/w;
}
function quantile(v,q){if(!v.length)return null;let a=v.slice().sort((x,y)=>x-y),t=(a.length-1)*q,j=Math.floor(t);return a[j]+(a[Math.min(j+1,a.length-1)]-a[j])*(t-j);}
function diagnostics(state){const valid=state.records.map(r=>r.weightDiag).filter(Boolean);return {n:valid.length,essMedian:quantile(valid.map(d=>d.ess),.5),essFractionMedian:quantile(valid.map(d=>d.essFraction),.5),minP05:quantile(valid.map(d=>d.minP),.05),maxWeight95:quantile(valid.map(d=>d.maxWeight),.95)};}
function summarize(state){let records=state.records,ret={};for(let k of METHODS){let a=records.map(r=>r[k]).filter(Boolean),N=a.length;if(!N){ret[k]={n:0};continue;}let vals=a.map(r=>r.theta),bias=mean(vals)-truth,sq=vals.map(v=>(v-truth)**2),rmse=Math.sqrt(mean(sq)),coverage=mean(a.map(r=>+(r.lo<=truth&&truth<=r.hi)));ret[k]={n:N,bias,rmse,coverage,coverageWilson:wilson(coverage,N),mcseRMSE:N>1&&rmse>0?Math.sqrt(variance(sq)/N)/(2*rmse):null,avgSE:mean(a.map(r=>r.se)),empSD:N>1?Math.sqrt(variance(vals)):null,mcseBias:N>1?Math.sqrt(variance(vals)/N):null,mcseCoverage:Math.sqrt(coverage*(1-coverage)/N),vals};}return {methods:ret,missing:mean(records.map(r=>r.missing)),weak:records.filter(r=>r.minP!==null&&r.minP<.02).length};}
const api={METHODS,truth,validateConfig,wilson,paired,ccLimit,diagnostics,rng,normal,expit,intercept,generate,estimates,setup,step,summarize};if(typeof module!=='undefined')module.exports=api;else root.Lab=api;
})(globalThis);
