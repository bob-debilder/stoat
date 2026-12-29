import {defaults,runSimulation} from './sampling-core.mjs';
const root=document.getElementById('stoat-simulator');
if(root){
  const get=id=>root.querySelector('#'+id);
  const keys=['mean1','sd1','mean2','sd2','plots','trees','threshold'];
  const controls=Object.fromEntries(keys.map(k=>[k,get('sim-'+k)]));
  const seedInput=get('sim-seed');
  let result=null,settings=null,pending=false;
  const fmt=(v,d=2)=>v===null||!Number.isFinite(v)?'—':v.toFixed(d);
  const int=v=>Number(v).toLocaleString('en-CA');
  const pformat=p=>p===null?'—':p===0?'< 1e−300':p<.001?p.toExponential(2).replace('e-','e−'):p.toFixed(4);
  function read(){const s={};for(const k of keys)s[k]=Number(controls[k].value);const seed=Number(seedInput.value);s.seed=Number.isFinite(seed)&&seed>=0&&seed<=4294967295?Math.floor(seed):defaults.seed;return s;}
  function displayOutputs(s){for(const k of keys){const out=get('sim-'+k+'-value');out.textContent=k==='threshold'?s[k].toFixed(1)+' cm':k.startsWith('mean')||k.startsWith('sd')?s[k].toFixed(1)+' cm':int(s[k]);}}
  function renderTable(r){
    const a=r.a,b=r.b;
    const stats=[['Candidate trees',int(a.candidates),int(b.candidates)],['Negative DBH deleted',int(a.negative),int(b.negative)],['Positive trees before threshold',int(a.fullCount),int(b.fullCount)],['Trees below threshold',int(a.hidden),int(b.hidden)],['Measured trees',int(a.measured.length),int(b.measured.length)],['Plots with measured trees',int(a.qmds.length),int(b.qmds.length)],['Mean measured DBH (cm)',fmt(a.dbhStats.mean),fmt(b.dbhStats.mean)],['SD of measured DBH (cm)',fmt(a.dbhStats.sd),fmt(b.dbhStats.sd)],['Mean plot QMD (cm)',fmt(a.qmdStats.mean),fmt(b.qmdStats.mean)],['SD of plot QMD (cm)',fmt(a.qmdStats.sd),fmt(b.qmdStats.sd)]];
    const tbody=get('sim-table-body');tbody.replaceChildren(...stats.map(row=>{const tr=document.createElement('tr');row.forEach((v,i)=>{const el=document.createElement(i===0?'th':'td');if(i===0)el.scope='row';el.textContent=v;tr.append(el);});return tr;}));
    const t=r.test;get('sim-qmd-diff').textContent=t?fmt(t.diff)+' cm':'—';get('sim-p-value').textContent=t?pformat(t.p):'—';get('sim-ci').textContent=t?fmt(t.lower)+' to '+fmt(t.upper):'—';
    get('sim-test-line').textContent=t?`Welch t = ${fmt(t.t,3)}, df = ${fmt(t.df,2)}. ${t.p<.05?'Reject equality at the 5% level.':'Do not reject equality at the 5% level.'}`:'Not enough eligible plots or variability to calculate a Welch test. Adjust the sampling threshold or plot count.';
  }
  const colors=['#29392f','#777e79'];
  function axes(canvas,xf,yf,xTicks,yTicks,xLabel,yLabel){
    const ratio=Math.min(window.devicePixelRatio||1,2),w=canvas.clientWidth,h=canvas.clientHeight;if(!w||!h)return null;canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);const ctx=canvas.getContext('2d');ctx.scale(ratio,ratio);ctx.clearRect(0,0,w,h);ctx.font='11px system-ui, sans-serif';const M={left:54,right:15,top:14,bottom:44},pw=w-M.left-M.right,ph=h-M.top-M.bottom;
    const X=x=>M.left+(x-xf[0])/(xf[1]-xf[0])*pw,Y=y=>M.top+(yf[1]-y)/(yf[1]-yf[0])*ph;
    ctx.lineWidth=1;ctx.textAlign='right';ctx.textBaseline='middle';for(const [v,label] of yTicks){ctx.strokeStyle='#e5e7e4';ctx.beginPath();ctx.moveTo(M.left,Y(v));ctx.lineTo(w-M.right,Y(v));ctx.stroke();ctx.fillStyle='#444';ctx.fillText(label??fmt(v,1),M.left-7,Y(v));}
    ctx.strokeStyle='#777';ctx.beginPath();ctx.moveTo(M.left,M.top);ctx.lineTo(M.left,Y(yf[0]));ctx.lineTo(w-M.right,Y(yf[0]));ctx.stroke();ctx.textAlign='center';ctx.textBaseline='top';ctx.fillStyle='#444';for(const [v,label] of xTicks){ctx.fillText(label??String(v),X(v),Y(yf[0])+6);}
    ctx.font='12px system-ui, sans-serif';ctx.fillText(xLabel,M.left+pw/2,h-16);ctx.save();ctx.translate(13,M.top+ph/2);ctx.rotate(-Math.PI/2);ctx.textBaseline='middle';ctx.fillText(yLabel,0,0);ctx.restore();return {ctx,X,Y,w,h,M,pw,ph};
  }
  function niceStep(v){const exp=10**Math.floor(Math.log10(Math.max(v,1e-12))),n=v/exp;return (n<=1?1:n<=2?2:n<=2.5?2.5:n<=5?5:10)*exp;}
  function ticks(lo,hi,step,dec=0){const out=[];for(let x=Math.ceil(lo/step)*step;x<=hi+step*1e-8;x+=step)out.push([x,x.toFixed(dec)]);return out;}
  function empty(canvas,text){const d=axes(canvas,[0,1],[0,1],[],[],'','');if(d){d.ctx.textAlign='center';d.ctx.textBaseline='middle';d.ctx.fillStyle='#707770';d.ctx.fillText(text,d.w/2,d.h/2);}}
  function histogram(r,s){
    const data=[r.a.measured,r.b.measured];if(!data[0].length&&!data[1].length){empty(get('sim-dbh-chart'),'No measured trees');return;}
    const maxObs=Math.max(r.a.dbhStats.max??0,r.b.dbhStats.max??0,s.mean1+3*s.sd1,s.mean2+3*s.sd2,s.threshold+5);
    const width=5,nb=Math.ceil(maxObs/width),hi=nb*width;const bins=data.map(vals=>{const a=Array(nb).fill(0);for(const v of vals)a[Math.min(nb-1,Math.floor(v/width))]++;return a.map(c=>vals.length?c/(vals.length*width):0);});
    const max=Math.max(...bins[0],...bins[1],.005),ystep=niceStep(max/4),yhi=Math.ceil(max/ystep)*ystep;const xstep=niceStep(hi/6);const d=axes(get('sim-dbh-chart'),[0,hi],[0,yhi],ticks(0,hi,xstep),ticks(0,yhi,ystep,ystep<.01?3:2),'Diameter at breast height (cm)','Density');if(!d)return;
    const {ctx,X,Y}=d;
    ctx.save();ctx.beginPath();ctx.rect(d.M.left,d.M.top,d.pw,d.ph);ctx.clip();
    for(let j=0;j<2;j++){if(!data[j].length)continue;ctx.beginPath();ctx.moveTo(X(0),Y(0));for(let i=0;i<nb;i++){ctx.lineTo(X(i*width),Y(bins[j][i]));ctx.lineTo(X((i+1)*width),Y(bins[j][i]));}ctx.lineTo(X(hi),Y(0));ctx.strokeStyle=colors[j];ctx.lineWidth=2.2;ctx.setLineDash(j?[6,4]:[]);ctx.stroke();}
    if(s.threshold>0){ctx.setLineDash([2,4]);ctx.strokeStyle='#a1a6a0';ctx.lineWidth=1.3;ctx.beginPath();ctx.moveTo(X(s.threshold),Y(0));ctx.lineTo(X(s.threshold),Y(yhi));ctx.stroke();}ctx.restore();
  }
  function qmdChart(r){const all=[...r.a.qmds,...r.b.qmds];if(!all.length){empty(get('sim-qmd-chart'),'No plot-level QMDs');return;}
    const min=Math.min(...all),max=Math.max(...all),step=niceStep(Math.max((max-min)/5,1)),lo=Math.max(0,Math.floor((min-step*.3)/step)*step),hi=Math.max(lo+2*step,Math.ceil((max+step*.3)/step)*step);
    const d=axes(get('sim-qmd-chart'),[.35,2.65],[lo,hi],[[1,'Population 1'],[2,'Population 2']],ticks(lo,hi,step,step<1?1:0),'','Plot QMD (cm)');if(!d)return;const {ctx,X,Y}=d;
    for(const [j,pop] of [r.a,r.b].entries()){const group=j+1;for(const p of pop.plots){if(p.qmd===null)continue;const jitter=(((p.plot*2654435761)>>>0)/4294967296-.5)*.30;ctx.beginPath();ctx.arc(X(group+jitter),Y(p.qmd),3,0,2*Math.PI);ctx.fillStyle=j?'#919892bb':'#29392f99';ctx.fill();}if(pop.qmdStats.mean!==null){ctx.strokeStyle=colors[j];ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(X(group-.24),Y(pop.qmdStats.mean));ctx.lineTo(X(group+.24),Y(pop.qmdStats.mean));ctx.stroke();}}
  }
  function update(){pending=false;settings=read();displayOutputs(settings);result=runSimulation(settings);renderTable(result);histogram(result,settings);qmdChart(result);}
  function schedule(){if(!pending){pending=true;requestAnimationFrame(update);}}
  function setDefaults(){for(const k of keys)controls[k].value=defaults[k];seedInput.value=defaults.seed;schedule();}
  for(const el of Object.values(controls))el.addEventListener('input',schedule);
  seedInput.addEventListener('change',()=>{const s=read();seedInput.value=s.seed;schedule();});
  get('sim-resample').addEventListener('click',()=>{seedInput.value=(read().seed+1)>>>0;schedule();});
  get('sim-reset').addEventListener('click',setDefaults);
  function download(filename,header,rows){const csv=[header.join(','),...rows.map(r=>r.map(v=>v??'').join(','))].join('\n')+'\n';const url=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));const a=document.createElement('a');a.href=url;a.download=filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);}
  const commonHeader=['seed','generating_mean_cm','generating_sd_cm','threshold_cm','requested_plots','mean_candidate_trees_per_plot'];
  const common=(g)=>[settings.seed,settings['mean'+g],settings['sd'+g],settings.threshold,settings.plots,settings.trees];
  get('sim-download-trees').addEventListener('click',()=>{if(result)download('stoat-interactive-dbh.csv',['population','plot_id','tree_id','dbh_cm',...commonHeader],[...result.a.observed,...result.b.observed].map(r=>[r.population,r.plot,r.tree,r.dbh,...common(r.population)]));});
  get('sim-download-plots').addEventListener('click',()=>{if(result)download('stoat-interactive-plots.csv',['population','plot_id','candidate_trees','negative_deleted','positive_trees','below_threshold','measured_trees','qmd_cm',...commonHeader],[...result.a.plots,...result.b.plots].map(r=>[r.population,r.plot,r.candidates,r.negative,r.positive,r.hidden,r.measured,r.qmd,...common(r.population)]));});
  new ResizeObserver(()=>{if(result){histogram(result,settings);qmdChart(result);}}).observe(root);
  setDefaults();
}
