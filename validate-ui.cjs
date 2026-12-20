// DOM-contract smoke test: executes page scripts in an isolated Node VM with
// minimal stub elements. It verifies wiring and outputs, not visual browser QA.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('index.html','utf8'),ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
const elements=new Map(ids.map(id=>[id,{
 id,value:'',textContent:'',innerHTML:'',disabled:false,hidden:false,clientWidth:600,clientHeight:260,
 listeners:{},addEventListener(name,fn){this.listeners[name]=fn;},
 getContext(){return new Proxy({},{get(_,k){return ()=>{};},set(){return true;}});},
 reportValidity(){return true;}
}]));
const values={n:500,missing:30,strength:1.2,reps:100,seed:2026,propensity:'linear',outcome:'linear',metric:'rmse',scenarioDesign:'nuisance',scenarioMetric:'bias'};
for(const [id,value] of Object.entries(values))elements.get(id).value=String(value);
let mechanism='MAR',queue=[],downloaded=[];
const document={getElementById:id=>{assert(elements.has(id),'Unknown HTML element '+id);return elements.get(id);},querySelector:()=>({value:mechanism}),createElement:()=>({click(){downloaded.push(this.download);}})};
const sandbox={document,window:{devicePixelRatio:1,addEventListener(){}},requestAnimationFrame:fn=>queue.push(fn),performance:{now:()=>0},URL:{createObjectURL:()=> 'blob:test',revokeObjectURL(){}},Blob:class{},setTimeout:fn=>fn(),console};
vm.createContext(sandbox);
for(const p of ['engine.js','app.js','research.js'])vm.runInContext(fs.readFileSync(p,'utf8'),sandbox,{filename:p});
function flush(){let i=0;while(queue.length){queue.shift()();assert(++i<10000);}}
flush();
const get=id=>elements.get(id);
assert.equal(get('completed').textContent,'100');
assert(get('table').innerHTML.includes('AIPW'));
assert(get('pairMeta').textContent.includes('100 / 100'));
assert(get('precisionTable').innerHTML.includes('AIPW'));
assert(get('ccLimit').textContent!=='—');
get('pairRef').value='aipw';get('pairRef').listeners.change();
assert(get('pairMeta').textContent.includes('Reference: AIPW'));
get('scenarioRun').onclick();flush();
assert(get('scenarioStatus').textContent.includes('MAR nuisance-model comparison'));
assert.equal((get('scenarioBody').innerHTML.match(/<tr>/g)||[]).length,24);
assert(get('scenarioChart').innerHTML.includes('Constant π · constant m'));
get('scenarioExport').onclick();assert(downloaded.includes('missingness_scenario_comparison.csv'));
get('scenarioDesign').value='mechanism';get('scenarioRun').onclick();flush();
assert(get('scenarioStatus').textContent.includes('Mechanism comparison'));
assert.equal((get('scenarioBody').innerHTML.match(/<tr>/g)||[]).length,18);
get('scenarioMetric').value='coverage';get('scenarioMetric').onchange();
assert(get('scenarioChart').innerHTML.includes('left:95%'));assert(get('scenarioChart').innerHTML.includes('100%'));
mechanism='MNAR';get('form').listeners.submit({preventDefault(){}});flush();
assert(get('alert').textContent.includes('MNAR diagnostic'));assert(get('runmeta').textContent.includes('MNAR'));
console.log('PASS: DOM-contract rerun, research table, paired-reference selector, nuisance and mechanism comparisons, metric selector, export action, MNAR warning.');
assert(get('table').innerHTML.includes('Regression imputation'));
assert(get('table').innerHTML.includes('Hájek IPW'));
assert(get('diagEss').textContent!=='—');
get('latexExport').onclick();assert(downloaded.includes('missingness_summary_2026.tex'));
get('scenarioDesign').value='rate';get('scenarioRun').onclick();flush();
assert(get('scenarioStatus').textContent.includes('Missingness-rate comparison'));
assert.equal((get('scenarioBody').innerHTML.match(/<tr>/g)||[]).length,24);
console.log('PASS: six estimator rows, weighting diagnostics, LaTeX export, missingness-rate grid.');
