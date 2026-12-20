'use strict';
function intervalPct(a){return a?pct(a[0])+' – '+pct(a[1]):'—';}
function intervalNum(a,b){return a==null||b==null?'—':fmt(a,4)+' to '+fmt(b,4);}
function researchRender(){
  if(!current)return;
  let m=summary.methods,c=current.config,ref=$('pairRef').value;
  $('pairRef').innerHTML=selected.map(k=>'<option value="'+k+'">'+names[k]+'</option>').join('');
  $('pairRef').value=selected.includes(ref)?ref:selected[0];
  $('precisionTable').innerHTML=selected.map(k=>{let q=m[k];return '<tr><td>'+names[k]+'</td><td>'+fmt(q.mcseBias,4)+'</td><td>'+fmt(q.mcseRMSE,4)+'</td><td>'+pct(q.mcseCoverage)+'</td><td>'+(c.reps-q.n)+'</td></tr>';}).join('');
  const lim=Lab.ccLimit(c,current.a);$('ccLimit').textContent=fmt(lim);$('ccBias').textContent='Limiting bias '+fmt(lim-Lab.truth);$('oracleRMSE').textContent=fmt(Math.sqrt(3.25/c.n));
  drawPaired();
  const d=Lab.diagnostics(current);
  $('diagEss').textContent=fmt(d.essMedian,1);
  $('diagFraction').textContent=pct(d.essFractionMedian);
  $('diagMin').textContent=fmt(d.minP05,3);
  $('diagMax').textContent=fmt(d.maxWeight95,1);
  $('diagMeta').textContent=d.n+' / '+c.reps+' replications with weight diagnostics';
}
function drawPaired(){
  if(!current)return;
  let ref=$('pairRef').value||selected[0],p=Lab.paired(current,selected,ref);
  $('pairMeta').textContent=p.n+' / '+current.records.length+' common successful replications · Reference: '+names[ref];
  $('pairTable').innerHTML=selected.map(k=>{let q=p.methods[k];return '<tr><td><span class="dot '+k+'"></span>'+names[k]+'</td><td>'+fmt(q.rmse,4)+'</td><td>'+fmt(q.deltaMSE,4)+'</td><td>'+fmt(q.mcseDelta,4)+'</td><td>'+intervalNum(q.lo,q.hi)+'</td></tr>';}).join('');
}
$('pairRef').addEventListener('change',drawPaired);
let scenarioResult=null,scenarioBusy=false;
$('scenarioRun').onclick=()=>{
  if(scenarioBusy||!$('form').reportValidity())return;
  const c=config(),design=$('scenarioDesign').value,keys=selected.slice(),specs=design==='mechanism'?['MCAR','MAR','MNAR'].map(mechanism=>({label:mechanism,config:{...c,mechanism}})):design==='rate'?[.1,.3,.5,.7].map(missing=>({label:Math.round(100*missing)+'% missing',config:{...c,missing}})):[
    ['Linear π · linear m','linear','linear'],['Linear π · constant m','linear','constant'],['Constant π · linear m','constant','linear'],['Constant π · constant m','constant','constant']
  ].map(([label,propensity,outcome])=>({label,config:{...c,mechanism:'MAR',propensity,outcome}}));
  const total=c.reps*specs.length;
  let done=0,index=0,state=Lab.setup(specs[0].config),results=[];
  scenarioBusy=true;$('scenarioRun').disabled=true;$('scenarioExport').disabled=true;$('scenarioTable').hidden=true;$('scenarioChart').innerHTML='';
  function runBatch(){
    const start=performance.now();
    do{
      Lab.step(state,1);done++;
      if(state.records.length===c.reps){
        results.push({label:specs[index].label,config:state.config,summary:Lab.summarize(state)});
        index++;
        if(index<specs.length)state=Lab.setup(specs[index].config);
      }
    }while(index<specs.length&&performance.now()-start<20);
    $('scenarioStatus').textContent='Running '+done.toLocaleString()+' / '+total.toLocaleString()+' replications';
    if(index<specs.length){requestAnimationFrame(runBatch);return;}
    scenarioResult={results,keys,design};
    scenarioBusy=false;$('scenarioRun').disabled=false;$('scenarioExport').disabled=false;$('scenarioTable').hidden=false;
    $('scenarioStatus').textContent=(design==='mechanism'?'Mechanism comparison':design==='rate'?'Missingness-rate comparison':'MAR nuisance-model comparison')+' · n = '+c.n+(design==='rate'?' · target rates 10%, 30%, 50%, 70%':' · target '+Math.round(c.missing*100)+'% missing')+' · κ = '+c.strength+' · B = '+c.reps+' each · seed '+c.seed+'. '+((c.strength===0||(c.missing===0&&design!=='rate'))?'Selection has no dependence on the predictor, or no missing outcomes.':'');
    drawScenarios();
  }
  requestAnimationFrame(runBatch);
};
function drawScenarios(){
  if(!scenarioResult||scenarioBusy)return;
  let {results,keys}=scenarioResult,metric=$('scenarioMetric').value,values=results.flatMap(r=>keys.map(k=>r.summary.methods[k][metric])).filter(Number.isFinite),span=Math.max(.001,...values.map(Math.abs))*1.12,lo=metric==='bias'?-span:0,hi=metric==='coverage'?1:span,pos=v=>100*(v-lo)/(hi-lo);
  $('scenarioChart').innerHTML=results.map(r=>'<div class="scenarioGroup"><h4>'+r.label+' <span class="note">· actual missing '+pct(r.summary.missing)+'</span></h4>'+keys.map(k=>{let v=r.summary.methods[k][metric],base=pos(0),end=Number.isFinite(v)?pos(v):base;return '<div class="barrow"><span>'+short[k]+'</span><div class="track"><div class="bar" style="background:'+colors[k]+';width:'+Math.abs(end-base)+'%;left:'+Math.min(end,base)+'%"></div>'+((metric==='coverage'||metric==='bias')?'<div class="refline" style="left:'+pos(metric==='coverage'?.95:0)+'%"></div>':'')+'</div><span class="val">'+(metric==='coverage'?pct(v):fmt(v))+'</span></div>';}).join('')+'</div>').join('')+'<div class="axislabels"><span>'+(metric==='coverage'?'0%':fmt(lo))+'</span><span>'+(metric==='bias'?'0':'')+'</span><span>'+(metric==='coverage'?'100%':fmt(hi))+'</span></div>';
  $('scenarioBody').innerHTML=results.flatMap(r=>keys.map(k=>{let q=r.summary.methods[k];return '<tr><td>'+r.label+'</td><td><span class="dot '+k+'"></span>'+short[k]+'</td><td>'+fmt(q.bias)+' ('+fmt(q.mcseBias,4)+')</td><td>'+fmt(q.rmse)+' ('+fmt(q.mcseRMSE,4)+')</td><td>'+pct(q.coverage)+' ['+intervalPct(q.coverageWilson)+']</td><td>'+q.n+' / '+r.config.reps+'</td></tr>';})).join('');
}
$('scenarioMetric').onchange=drawScenarios;
$('scenarioExport').onclick=()=>{
  if(!scenarioResult||scenarioBusy)return;
  const {results,keys}=scenarioResult,configKeys=Object.keys(results[0].config);
  const rows=results.flatMap(r=>keys.map(k=>{let q=r.summary.methods[k];return [r.label,...configKeys.map(key=>r.config[key]),r.summary.missing,k,q.n,q.bias,q.mcseBias,q.rmse,q.mcseRMSE,q.coverage,...(q.coverageWilson||['','']),q.mcseCoverage,q.empSD,q.avgSE].join(',');}));
  download('missingness_scenario_comparison.csv',['scenario',...configKeys,'actual_missing','method','valid','bias','mcse_bias','rmse','mcse_rmse','coverage','coverage_wilson_lower','coverage_wilson_upper','mcse_coverage','empirical_sd','mean_se'].join(',')+'\n'+rows.join('\n'));
};

// Publication-ready numerical table (standard LaTeX, no packages required).
$('latexExport').onclick=()=>{
 if(!current||busy)return;
 const c=current.config,m=summary.methods,bs=String.fromCharCode(92),nl=String.fromCharCode(10),line=bs+bs;
 const texNames={cc:'Complete case',mi:'Mean imputation',reg:'Regression imputation',ipw:'HT IPW',hajek:'H'+bs+"'{a}jek IPW",aipw:'AIPW'};
 const rows=selected.map(k=>{let q=m[k],cv=q.coverageWilson;
  return [texNames[k],fmt(q.bias,4),fmt(q.rmse,4),q.coverage==null?'--':(100*q.coverage).toFixed(1),cv?'['+(100*cv[0]).toFixed(1)+', '+(100*cv[1]).toFixed(1)+']':'--',fmt(q.empSD,4),fmt(q.avgSE,4),q.n+'/'+c.reps].join(' & ')+' '+line;
 });
 const out=[bs+'begin{table}[htbp]',bs+'centering',bs+'small',
 bs+'caption{Monte Carlo performance under '+c.mechanism+' (sample size '+c.n+', target missingness '+Math.round(c.missing*100)+bs+'%, '+c.reps+' replications, seed '+c.seed+').}',
 bs+'label{tab:missingness-simulation}',bs+'begin{tabular}{lrrrrrrr}',bs+'hline',
 'Method & Bias & RMSE & Coverage ('+bs+'%) & MC interval ('+bs+'%) & Emp. SD & Mean SE & Valid '+line,bs+'hline',
 ...rows,bs+'hline',bs+'end{tabular}',bs+'par'+bs+'smallskip',bs+'footnotesize{Coverage: nominal 95'+bs+'% Wald intervals; MC interval: 95'+bs+'% Wilson interval for empirical coverage. Metrics condition on successful replications.}',bs+'end{table}'].join(nl)+nl;
 download('missingness_summary_'+c.seed+'.tex',out,'text/plain;charset=utf-8');
};
