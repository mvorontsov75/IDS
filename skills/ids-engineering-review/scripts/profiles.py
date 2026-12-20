"""Review manually transcribed requirements and CAM measurements. No release decision."""
from decimal import Decimal as D
from collections import Counter
import json,sys,math

def val(x,zero=False):
    a=D(str(x).replace(',','.'))
    if not a.is_finite() or a<0 or (a==0 and not zero):raise ValueError('invalid positive number')
    return a

def mm(v,u):
    return val(v)*{'mm':D(1),'mil':D('.0254'),'um':D('.001'),'µm':D('.001'),'мкм':D('.001'),'мм':D(1)}[u]

def check(d):
    out={'impedance':[],'drill':[],'issues':[],'unverified':[]}
    issue=out['issues'].append;missing=out['unverified'].append
    if not d.get('source'):missing('source/revision')
    seen=set()
    for r in d.get('profiles',[]):
        name=r['id']
        if name in seen:issue('duplicate '+name)
        seen.add(name)
        target=val(r['target']);tol=val(r['tol_pct'],True)
        if tol>=100:raise ValueError('check tol_pct in percent')
        lo=target*(1-tol/100);hi=target*(1+tol/100)
        if not r.get('source'):missing(name+' location')
        if r.get('z') is None:missing(name+' Z');continue
        z=val(r['z']);margin=min(z-lo,hi-z)
        rec=dict(id=name,z=z,lower=lo,upper=hi,deviation_pct=100*(z-target)/target,margin_ohm=margin,in_range=margin>=0)
        if margin<0:issue(name+' nominal outside')
        if r.get('min_z') is not None and r.get('max_z') is not None:
            a,b=val(r['min_z']),val(r['max_z'])
            if not a<=z<=b:issue(name+' nominal outside stated corners')
            rec['corner_margin']=min(a-lo,hi-b)
            if rec['corner_margin']<0:issue(name+' corner outside')
        else:missing(name+' process corners')
        out['impedance'].append(rec)
    if 'expected' in d:
        if len(set(d['expected']))!=len(d['expected']):issue('duplicate expected ID')
        for n in sorted(set(d['expected'])-seen):missing(n+' row')
        for n in sorted(seen-set(d['expected'])):issue('unmapped '+n)
    elif seen:missing('scope of controlled profiles')
    if 'build' in d:
        b=d['build']; totals=Counter()
        for row in b['rows']:
            kind,count,v,u=row
            if not isinstance(count,int) or count<1:raise ValueError('layer count')
            totals[kind]+=count*mm(v,u)
        if not totals:raise ValueError('empty build')
        t=sum(totals.values())
        out['thickness_mm']={'by_type':dict(totals),'all':t,'without_mask':t-totals['mask']}
        if not b.get('basis'):missing('thickness basis')
        if b.get('stated_mm') is not None:
            diff=t-val(b['stated_mm'])
            out['thickness_mm']['all_minus_stated']=diff
            if diff:issue('reconcile displayed thickness sum vs stated')
    for r in d.get('drill',[]):
        name=r['id']; a=mm(r['map'],r['map_unit']);b=mm(r['nc'],r['nc_unit'])
        delta=b-a; rounded=val(r.get('rounding_mm',0),True)
        out['drill'].append(dict(id=name,map_mm=a,nc_mm=b,delta=delta))
        if abs(delta)>rounded:issue(name+' map vs NC (verify finished vs tool size)')
    for k in ('bom','placement','dnp'):
        items=[v.strip().upper() for v in d.get(k,[])]
        if any(not x for x in items):issue(k+' blank ID')
        for r,n in Counter(items).items():
            if n>1:issue(k+' duplicate '+r)
    if 'bom' in d or 'placement' in d:
        if 'bom' not in d or 'placement' not in d:missing('matched BOM and placement')
        else:
            bom,place,dnp=[set(x.strip().upper() for x in d.get(k,[])) for k in ('bom','placement','dnp')]
            for n in sorted((bom-dnp)-place):issue('BOM only '+n)
            for n in sorted(place-bom):issue('placement only '+n)
            for n in sorted(dnp & place):issue('DNP placed '+n)
            for n in sorted(dnp-bom):issue('DNP outside BOM '+n)
    if not (seen or 'build' in d or d.get('drill') or d.get('bom') or d.get('placement')):missing('no checkable data')
    return out

if __name__=='__main__':
    print(json.dumps(check(json.load(open(sys.argv[1],encoding='utf8'),parse_float=D)),default=str,ensure_ascii=False,indent=2))
