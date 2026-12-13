import json, re, math
REMAP={'03152':'03159','03156':'03159','16056':'16063'}
X=json.load(open('/tmp/fa/raw/extra.json'))
def rows(txt):
    for l in txt.split('\n'):
        c=l.rstrip('\r').split(';')
        if len(c)<4: continue
        if not (re.fullmatch(r'\d{5}',c[1]) or c[1] in ('02','11')): continue
        yr=int(c[0][-4:]); a={'02':'02000','11':'11000'}.get(c[1],c[1]); a=REMAP.get(a,a)
        vals=[float(v) if re.fullmatch(r'-?\d+(\.\d+)?',v) else None for v in c[3:]]
        yield yr,a,vals
def acc(d,key,v):
    if v is None: d.setdefault(key,None); return
    d[key]=(d.get(key) or 0)+v
cem={}
for yr,a,v in rows(X['fa_33111a']): acc(cem,(yr,a),v[8])      # Friedhofsfläche
for yr,a,v in rows(X['fa_33111s']): acc(cem,(yr,a),v[-1])     # Friedhof
for yr,a,v in rows(X['fa_33111d']): acc(cem,(yr,a),v[-1])
mar_tot={}; mar_jun={}
for yr,a,v in rows(X['fa_12611']): acc(mar_tot,(yr,a),sum(v[1:13]) if all(x is not None for x in v[1:13]) else None); acc(mar_jun,(yr,a),v[6])
D=json.load(open('/home/user/fascistapples/data.json'))
EMAP={2013:2013,2017:2017,2021:2021,2025:2024}
c1=[];c2=[]
for a,y,pk in zip(D['ags'],D['year'],D['pop_k']):
    k=(EMAP[y],a)
    f=cem.get(k); c1.append(round(f*1e4/(pk*1000),4) if f is not None and pk else None)  # m2 per inhabitant
    t=mar_tot.get(k); j=mar_jun.get(k); c2.append(round(j/t*100,4) if t and j is not None else None)
D['cemetery_m2']=c1; D['marr_june']=c2
json.dump(D,open('/home/user/fascistapples/data.json','w'),separators=(',',':'))
import statistics as s
for n,c in [('cem',c1),('jun',c2)]:
    ok=[x for x in c if x is not None]; print(n,len(ok),len(c),min(ok),s.median(ok),max(ok))
    for y in (2013,2017,2021,2025): print(' ',y,round(s.mean([x for x,yy in zip(c,D['year']) if yy==y and x is not None]),2))
