const FA=require('/tmp/fa/site/engine.js'); const D=require('/tmp/fa/site/data.json');
function run(x, ctrls, fe, wt){
  const vars=[x,...ctrls]; const idx=[];
  for(let i=0;i<D.year.length;i++){ if(D.afd_share[i]==null) continue; if(vars.some(v=>D[v][i]==null)) continue; idx.push(i);}
  const st=idx.map(i=>D.ags[i].slice(0,2));
  const fes=fe.map(f=>f==='ags'?idx.map(i=>D.ags[i]):f==='year'?idx.map(i=>D.year[i]):f==='st'?st:idx.map((i,j)=>st[j]+'_'+D.year[i]));
  const r=FA.fit({y:idx.map(i=>D.afd_share[i]),X:vars.map(v=>idx.map(i=>D[v][i])),names:vars,w:wt?Float64Array.from(idx.map(i=>D.valid_votes[i])):null,fes,clusters:{ags:idx.map(i=>D.ags[i]),st}});
  const j=0; console.log(x,ctrls.join('+'),fe.join('+'),wt?'W':'', 'n',r.n,'b',r.beta[j].toFixed(5),'iid',r.se.iid[j].toFixed(5),'hc1',r.se.hc1[j].toFixed(5),'clA',r.se.cl_ags[j].toFixed(5),'clS',r.se.cl_st[j].toFixed(5),'r2w',r.r2within.toFixed(4));
}
run('y_wheat',[],['ags','year']);
run('y_wheat',['unemployment_rate'],['ags','sy']);
run('acc_total',['share_foreign'],['st','year'],true);
run('waste_total',[],[]);
run('acc_total',['share_foreign'],['st','year'],false);
run('acc_total',['share_foreign'],['ags'],true);
