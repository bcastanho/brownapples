import json, pyreadr, pandas as pd, numpy as np, re
OUT='/tmp/fa/build/'
btw=pyreadr.read_r('/mnt/user-data/uploads/afd_garbage/data/processed/btw_kreis.rds')[None]
btw['year']=btw.year.astype(int)
panel=btw[['ags5','year','afd_share','valid_votes','land']].rename(columns={'ags5':'ags'})
kreise=sorted(panel.ags.unique())
EMAP={2013:2013,2017:2017,2021:2021,2025:2024}
REMAP={'03152':'03159','03156':'03159','16056':'16063'}

def parse_wide(txt, first_is_year=True):
    rows=[]
    for l in txt.split('\n'):
        c=l.rstrip('\r').split(';')
        if first_is_year:
            if len(c)<4 or not (re.fullmatch(r'\d{5}',c[1]) or c[1] in ('02','11')): continue
            yr=int(c[0][-4:]); ags={'02':'02000','11':'11000'}.get(c[1],c[1]); name=c[2].strip(); vals=c[3:]
        rows.append((yr,ags,name,[float(v.replace(',','.')) if re.fullmatch(r'-?[\d.,]+',v) and v not in ('.',) else np.nan for v in vals]))
    return rows

def tidy(txt, cols, how='sum'):
    rows=parse_wide(txt)
    df=pd.DataFrame([[y,a]+v[:len(cols)] for y,a,n,v in rows],columns=['dyear','ags']+cols)
    df['ags']=df.ags.replace(REMAP)
    agg=df.groupby(['dyear','ags'])[cols].agg(lambda s: s.sum(min_count=1) if how=='sum' else s.mean())
    return agg.reset_index()

names={}
d=json.load(open('/tmp/fa/raw/regio.json')); crop=json.load(open('/tmp/fa/raw/crop.json'))
for y,a,n,v in parse_wide(crop['crop']): names.setdefault(a,n)
# population (special layout: no year col; columns per stichtag)
pop=[]
for l in d['fa_12411'].split('\n'):
    c=l.split(';')
    if len(c)>10 and (re.fullmatch(r'\d{5}',c[0]) or c[0] in ('02','11')):
        a0={'02':'02000','11':'11000'}.get(c[0],c[0])
        for i,yr in enumerate([2024,2021,2017,2013]):
            v=c[2+3*i]; pop.append((yr,REMAP.get(a0,a0),float(v) if v.isdigit() else np.nan))
pop=pd.DataFrame(pop,columns=['dyear','ags','pop']).groupby(['dyear','ags']).pop.sum(min_count=1).reset_index()

cropdf=tidy(crop['crop'],['y_wheat','y_rye','y_barley','y_sbarley','y_oats','y_triticale','y_potato','y_sugarbeet','y_rapeseed','y_silomaize'],how='mean')
waste=tidy(d['fa_32121'],['w_total','w_household','w_organic','w_biobin','w_garden','w_recycling','w_other'])
tour=pd.concat([tidy(d['fa_45412a'],['t_estab','t_beds','t_nights','t_arrivals']),
                tidy(d['fa_45412b'],['t_estab','t_beds','t_arrivals','t_nights'])])
acc=pd.concat([tidy(d['fa_46241a'],['a_total','a_injury','a_serious','a_drunk','a_killed','a_injured']),
               tidy(d['fa_46241b'],['a_total','a_injury','a_serious','a_killed','a_injured'])])
births=tidy(d['fa_12612'],['b_total']+[f'b_m{i}' for i in range(1,13)])
cars=[]
for y,a,n,v in parse_wide(d['fa_46251']):
    cars.append((y,REMAP.get(a,a),*v[:8]))
cars=pd.DataFrame(cars,columns=['dyear','ags','c_total','c_petrol','c_diesel','c_gas','c_hybrid','c_plugin','c_ev','c_other']).groupby(['dyear','ags']).sum(min_count=1).reset_index()
cars['dyear']=cars.dyear.map({2021:2021,2025:2024})

panel['dyear']=panel.year.map(EMAP)
for df in [pop,cropdf,waste,tour,acc,births,cars]:
    panel=panel.merge(df,on=['dyear','ags'],how='left')
P=panel
v={}
v['y_wheat']=P.y_wheat; v['y_rye']=P.y_rye; v['y_barley']=P.y_barley; v['y_potato']=P.y_potato; v['y_sugarbeet']=P.y_sugarbeet; v['y_rapeseed']=P.y_rapeseed; v['y_silomaize']=P.y_silomaize
v['waste_total']=P.w_total/P['pop']*1000; v['waste_household']=P.w_household/P['pop']*1000; v['waste_biobin']=P.w_biobin/P['pop']*1000; v['waste_recycling']=P.w_recycling/P['pop']*1000
v['tour_nights']=P.t_nights/P['pop']; v['tour_beds']=P.t_beds/P['pop']*1000
v['acc_total']=P.a_total/P['pop']*1000; v['acc_killed']=P.a_killed/P['pop']*1e5; v['acc_injured']=P.a_injured/P['pop']*1000
v['birth_rate']=P.b_total/P['pop']*1000
v['birth_dec']=P.b_m12/P.b_total*100
v['birth_capricorn']=(P.b_m1)/P.b_total*100
v['birth_summer']=(P.b_m6+P.b_m7+P.b_m8)/P.b_total*100
v['ev_share']=P.c_ev/P.c_total*100; v['diesel_share']=P.c_diesel/P.c_total*100
v['pop_k']=P['pop']/1000
for k,s in v.items(): P[k]=s
# INKAR
cov=pyreadr.read_r('/tmp/gerda_src/sysdata.rda')['county_covariates_internal']
cov['year']=cov.year.astype(int); cov=cov.sort_values(['county_code','year'])
covcols=['unemployment_rate','gdp_per_capita','share_foreign','share_65plus','median_age','share_abitur','share_no_degree','purchasing_power','share_low_income_hh','youth_unemployment_rate','share_secondary_sector','rent_level','cars_per_capita','municipal_debt_per_capita','hospital_beds_per_capita','share_female']
cov[covcols]=cov.groupby('county_code')[covcols].ffill()
for k in ['purchasing_power','share_abitur','cars_per_capita']: cov.loc[cov[k]<=0,k]=np.nan
cov.loc[cov.municipal_debt_per_capita<0,'municipal_debt_per_capita']=np.nan
cov=cov.rename(columns={'county_code':'ags','year':'cyear'})
P['cyear']=P.year.map({2013:2013,2017:2017,2021:2021,2025:2023})
P=P.merge(cov[['ags','cyear']+covcols],on=['ags','cyear'],how='left')
P['east']=(P.ags.str[:2].astype(int)>=11).astype(int)  # Berlin counted east
names.update({'02000':'Hamburg','11000':'Berlin'}); P['name']=P.ags.map(names)
keep=['ags','year','land','afd_share','valid_votes','east']+list(v.keys())+covcols
P=P[keep+['name']]
miss=P.isna().mean().round(3)
print(miss[miss>0].to_string())
print(P.describe().T[['mean','min','max']].round(2).to_string())
P.to_csv(OUT+'panel.csv',index=False)
