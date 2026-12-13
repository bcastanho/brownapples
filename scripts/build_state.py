import json, itertools, numpy as np, pandas as pd, pyreadr
D=json.load(open('/tmp/fa/raw/destatis_state.json'))
BAD={'...','/','.','x'}
def tidy(t):
    ds=D[t]['data']['data'][0]; ids=ds['id']; dims=ds['dimension']
    cats=[sorted(dims[i]['category']['index'].items(), key=lambda kv: kv[1]) for i in ids]
    rows=[]
    for n,combo in enumerate(itertools.product(*cats)):
        v=ds['value'][n]; s=ds['status'][n] if ds.get('status') else None
        if s in BAD: v=np.nan
        elif s=='-' : v=0.0
        rows.append([c[0] for c in combo]+[v])
    return pd.DataFrame(rows,columns=ids+['value'])
names={k:v['label']['de'] for k,v in D['41243-0012']['structure']['variableValues'].items() if len(k)==2 and k.isdigit()}
pop=tidy('12411-0010'); pop['year']=pop.STAG.str[:4].astype(int); pop=pop.rename(columns={'DLAND':'st','value':'pop'})[['st','year','pop']]
ap=tidy('41243-0012'); ap=ap[ap.content.str.startswith('ERN001')]; ap['year']=ap.JAHR.astype(int)
ap=ap.pivot_table(index=['DLAND','year'],columns='APFSO1',values='value',aggfunc='first',dropna=False).reset_index().rename(columns={'DLAND':'st'})
fr=tidy('41243-0010'); fr=fr[fr.content.str.startswith('ERN001')]; fr['year']=fr.JAHR.astype(int)
fr=fr.pivot_table(index=['DLAND','year'],columns='OBSTA1',values='value',aggfunc='first',dropna=False).reset_index().rename(columns={'DLAND':'st'})
cr=tidy('41241-0010'); cr=cr[cr.content.str.startswith('ERT001')&cr.FRUA04.isin(['FRUART01111DE','FRUART01121','FRUART031','FRUART032','FRUART05111'])]; cr['year']=cr.JAHR.astype(int)
cr=cr.pivot_table(index=['DLAND','year'],columns='FRUA04',values='value',aggfunc='first',dropna=False).reset_index().rename(columns={'DLAND':'st'})
un=tidy('13211-0007'); un=un[un.content.str.startswith('ERW112')]; un['year']=un.JAHR.astype(int); un=un.rename(columns={'DLAND':'st','value':'unemp'})[['st','year','unemp']]
# outcomes
btw=pyreadr.read_r('/mnt/user-data/uploads/afd_garbage/data/processed/btw_kreis.rds')[None]
ltw=pyreadr.read_r('/mnt/user-data/uploads/afd_garbage/data/processed/ltw_kreis.rds')[None]
def agg(df,lab):
    df=df.copy(); df['st']=df.ags5.str[:2]; df['votes_afd']=df.afd_share*df.valid_votes
    g=df.groupby(['st','year']).agg(v=('valid_votes','sum'),a=('votes_afd','sum'),nk=('ags5','size')).reset_index()
    g['afd_share']=g.a/g.v; g['elec']=lab; g['year']=g.year.astype(int)
    return g[['st','year','elec','afd_share','v','nk']].rename(columns={'v':'valid_votes'})
O=pd.concat([agg(btw,'BTW'),agg(ltw,'LTW')])
print(O[O.elec=='LTW'].sort_values(['st','year']).assign(a=lambda d:d.afd_share.round(1))[['st','year','a','nk']].to_string())
O['dyear']=O.year-1
P=O.merge(pop.rename(columns={'year':'dyear'}),on=['st','dyear'],how='left')
for df in (ap,fr,cr,un): P=P.merge(df.rename(columns={'year':'dyear'}),on=['st','dyear'],how='left')
out=pd.DataFrame({'st':P.st,'name':P.st.map(names),'year':P.year,'elec':P.elec,'afd_share':P.afd_share.round(3),'valid_votes':P.valid_votes,
  'east':(P.st.astype(int)>=11).astype(int)})
out['cycle']=np.where(P.year<=2016,'2013–16',np.where(P.year<=2020,'2017–20','2021–25'))
kpop=P['pop']/1000
appl={c:'sa_'+c.split('-')[1].lower() for c in ap.columns if c.startswith('APFEL')}
for c,k in appl.items(): out[k]=(P[c]/10/kpop).round(4)   # dt -> t per 1,000 inh
for c,k in {'OBST02':'sf_apples','OBST03':'sf_pears','OBST051':'sf_sweetcherry','OBST052':'sf_sourcherry','OBST061':'sf_plums','OBST062':'sf_mirabelle'}.items():
    out[k]=(P[c]/10/kpop).round(4)
for c,k in {'FRUART01111DE':'sy_wheat','FRUART01121':'sy_rye','FRUART031':'sy_potato','FRUART032':'sy_sugarbeet','FRUART05111':'sy_rapeseed'}.items(): out[k]=P[c].where(P[c]>0)
out['unemp']=P.unemp; out['pop_m']=(P['pop']/1e6).round(3)
# INKAR population-weighted to states
cov=pyreadr.read_r('/tmp/gerda_src/sysdata.rda')['county_covariates_internal']; cov['year']=cov.year.astype(int)
cc=['gdp_per_capita','share_foreign','share_65plus','share_abitur']
cov=cov.sort_values(['county_code','year']); cov[cc]=cov.groupby('county_code')[cc].ffill()
kp=pd.read_csv('/tmp/fa/build/panel.csv',dtype={'ags':str})[['ags','year','pop_k']]
w=kp.groupby('ags').pop_k.mean().rename('w')
cov=cov.merge(w,left_on='county_code',right_index=True); cov['st']=cov.county_code.str[:2]
sc=cov.groupby(['st','year']).apply(lambda d: pd.Series({c:np.average(d[c].dropna(),weights=d.w[d[c].notna()]) if d[c].notna().any() else np.nan for c in cc})).reset_index()
full=pd.DataFrame([(s,y) for s in sc.st.unique() for y in range(1995,2026)],columns=['st','year']).merge(sc,how='left').sort_values(['st','year'])
full[cc]=full.groupby('st')[cc].ffill()
tmp=P[['st','dyear']].merge(full.rename(columns={'year':'dyear'}),how='left')
for c in cc: out[c]=tmp[c].round(3).values
out=out.sort_values(['elec','st','year']).reset_index(drop=True)
print(out.isna().mean()[lambda s:s>0].round(2).to_string())
print(out.describe().T[['mean','min','max']].round(2).to_string())
out.to_csv('/tmp/fa/build/state.csv',index=False)
js={c:[None if (isinstance(v,float) and np.isnan(v)) else v for v in out[c].tolist()] for c in out.columns}
json.dump(js,open('/home/user/fascistapples/state.json','w'),separators=(',',':'),default=float)
