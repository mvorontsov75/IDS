"""Read-only cross-checks for explicit, absolute FSLA Gerber and Altium Excellon.
No macro evaluation, no shape reconstruction or net inference. Units in mm.
"""
import math, re
from collections import Counter,defaultdict
from pathlib import Path

def inspect(text):
    """Return metadata and explicit linear segments outside regions. Limited dialect."""
    fs=re.search(r'%FSLAX(\d)(\d)Y(\d)(\d)\*%',text)
    unit=re.search(r'%MO(MM|IN)\*%',text)
    order=re.search(r'Layer_Physical_Order=(\d+)',text)
    ref=re.search(r'TF\.SameCoordinates,([^*\s]+)',text)
    meta={'physical':int(order[1]) if order else None,'ref':ref[1] if ref else None,
          'end':text.strip().endswith('M02*'),'limitations':[]}
    warn=meta['limitations']
    if not fs or not unit or re.search(r'%(?:AM|SR|OF|SF|MI|LR|LS|LM|IPNEG|AB)|G91\*',text):
        warn.append('unsupported format / transform / aperture macro')
        return meta,[]
    u=1. if unit[1]=='MM' else 25.4
    scale=(u*10**(-int(fs[2])),u*10**(-int(fs[4])))
    meta.update(unit=unit[1],resolution=scale)
    apertures={int(k):round(float(v)*u,7) for k,v in re.findall(r'%ADD(\d+)C,([0-9.]+)\*%',text)}
    region=False
    linear=True
    dark=True
    point=[None,None]
    op=ap=None
    sizes=Counter(); seg=[]; arcs=0; flash=0; points=[]; other=0
    for idx,raw in enumerate(text.splitlines(),1):
        s=raw.strip()
        if not s or s.startswith('G04'):continue
        if s.startswith('%LP'):dark=s.startswith('%LPD')
        if s.startswith('%'):
            if s.count('%')>2:warn.append('multiple parameter blocks')
            continue
        if s.count('*')!=1:
            warn.append('multiple or incomplete commands on line')
            continue
        if s=='G36*':region=True;continue
        if s=='G37*':region=False;continue
        g=re.match('^G0?([123])(?=X|Y|I|J|D|\\*)',s)
        if g:linear=g[1]=='1';s=s[g.end():]
        if s in ('*','G71*','G70*','G74*','G75*','M02*'):continue
        m=re.search(r'D(\d+)\*$',s)
        if m:
            v=int(m[1])
            if v>=10:ap=v;continue
            op=v
        if not re.fullmatch(r'(?:[XYIJ][+\-]?\d+)*(?:D0?[123])?\*',s):
            warn.append('unsupported command');continue
        old=tuple(point)
        for i,c in enumerate('XY'):
            a=re.search(c+r'([+\-]?\d+)',s)
            if a:point[i]=int(a[1])*scale[i]
        if None in point:continue
        if op in (1,2):points.append(tuple(point))
        if op==3:flash+=1
        if region or op!=1 or not dark or None in old:continue
        if ap not in apertures:other+=1;continue
        width=apertures[ap]
        sizes[width]+=1
        if not linear:arcs+=1;continue
        if old!=tuple(point):seg.append((width,*old,*point,idx,ap))
    if region:warn.append('unclosed region')
    meta.update(width_draws=dict(sorted(sizes.items())),linear=len(seg),arc_count=arcs,
                flashes=flash,other_draws=other,limitations=sorted(set(warn)))
    if points:
        meta['endpoints_box']=[round(v,6) for v in (min(x for x,y in points),min(y for x,y in points),
                                max(x for x,y in points),max(y for x,y in points))]
    return meta,seg

def parallels(seg,minimum=2.,gap_limit=.5):
    """Straight parallel overlap candidates only. May include unrelated nets."""
    buckets=defaultdict(list)
    for w,x,y,X,Y,i,ap in seg:
        length=math.hypot(X-x,Y-y)
        if length<minimum:continue
        a,b=(X-x)/length,(Y-y)/length
        if a < -1e-8 or (abs(a)<1e-8 and b<0):a,b=-a,-b
        lo,hi=sorted((x*a+y*b,X*a+Y*b))
        buckets[w,round(a,4),round(b,4)].append((y*a-x*b,lo,hi,i,ap))
    for (w,_,_),lst in buckets.items():
        lst.sort()
        for j,(c,x,X,i,a) in enumerate(lst):
            for k in range(j+1,len(lst)):
                d,y,Y,h,b=lst[k]
                gap=d-c-w
                if gap>gap_limit+1e-8:break
                length=min(X,Y)-max(x,y)
                if gap>1e-6 and length+1e-8>=minimum:
                    yield (w,round(gap,4),round(length,4),i,h,a,b)

def drill(text):
    """Count explicit drill hits and M15/M16 slots or G85 slots only."""
    unit=re.search(r'^(METRIC|INCH)',text,re.M)
    headers={}; hits=Counter(); slots=Counter(); current=None
    issues=[];routing=False
    if not unit:issues.append('unknown units')
    for l in text.splitlines():
        s=l.strip()
        if s.startswith('T'):
            m=re.match(r'T(\d+)',s)
            if not m:issues.append('bad tool');continue
            t=int(m[1]);d=re.search(r'C([\d.]+)',s)
            if d:headers[t]=round(float(d[1])*(25.4 if unit and unit[1]=='INCH' else 1),6)
            else:current=t
        elif s.startswith('M15'):
            if routing:issues.append('nested cut')
            routing=True
        elif s.startswith('M16'):
            if not routing:issues.append('unpaired cut')
            else:slots[current]+=1
            routing=False
        elif 'G85' in s:slots[current]+=1
        elif not routing and re.match('^(?:G05)?[XY][-+.0-9]',s):hits[current]+=1
        elif s.startswith(('R','G91','M25','M01')):issues.append('unsupported drill cycle')
    if routing:issues.append('unclosed cut')
    if any(k not in headers for k in set(hits)|set(slots)):issues.append('unknown tool')
    return dict(units=unit[1] if unit else None,diameters=headers,hits=dict(hits),slots=dict(slots),
                end=bool(re.search(r'M30\s*$',text)),limitations=sorted(set(issues)))

def drr(text):
    return {int(t):dict(diameter=float(d),kind=kind,count=int(n),plating=p) for t,d,kind,n,p in
            re.findall(r'(?im)^T(\d+)\s+([\d.]+)mm\b[^\n]*?\b(Round|Slot)\s+(\d+)\s+(PTH|NPTH)\b',text)}

def match_tools(datas,report):
    findings=[]
    for t in set(report).union(*(set(ds['diameters']) for ds in datas)):
        rows=[ds for ds in datas if t in ds['diameters']]
        if t not in report or not rows:
            findings.append(f'T{t}: missing definition in NC or DRR');continue
        rec=report[t]
        if any(abs(ds['diameters'][t]-rec['diameter'])>1e-7 for ds in rows):
            findings.append(f'T{t}: diameter mismatch')
        for kind,key in (('Round','hits'),('Slot','slots')):
            count=sum(ds[key].get(t,0) for ds in rows)
            expect=rec['count'] if rec['kind'].lower()==kind.lower() else 0
            if count!=expect:findings.append(f'T{t} {kind}: {count} vs {expect}')
    return sorted(findings)

def altium_round(text):
    """Only Altium absolute Excellon METRIC,LZ (trailing zeros omitted), explicit XY."""
    m=re.search(r'FILE_FORMAT=(\d):(\d)',text)
    if not m or 'METRIC,LZ' not in text or re.search(r'(?m)^(?:G91|R|G00|M15|G85)',text):raise ValueError('unsupported drill coordinates')
    n,d=map(int,m.groups());x=y=None;t=None;rows=[]
    for l in text.splitlines():
        if re.fullmatch('T[0-9]+',l):t=int(l[1:])
        if not l.startswith(('X','Y')):continue
        if not re.fullmatch('(?:[XY][-+]?\\d+)+',l):raise ValueError('ambiguous drill line')
        for key,num in re.findall(r'([XY])([-+]?\d+)',l):
            digits=num.lstrip('+-')
            if len(digits)>n+d:raise ValueError('coordinate overflow')
            v=int(digits.ljust(n+d,'0'))*(-1 if num.startswith('-') else 1)/10**d
            if key=='X':x=v
            else:y=v
        if None in (t,x,y):raise ValueError('undefined drill coordinate')
        rows.append((x,y,t))
    if not rows:raise ValueError('no explicit hits')
    return rows

def compare_crosses(segments,box,hits,aperture,max_length=1.0,tol=.002):
    """Match short parallel-to-axis cross marks inside a specified board box. Confirm legend manually."""
    x0,y0,x1,y1=box
    h=Counter();v=Counter()
    for w,x,y,X,Y,i,a in segments:
        if a!=aperture:continue
        mx,my=(x+X)/2,(y+Y)/2
        if not (x0<=mx<=x1 and y0<=my<=y1) or math.hypot(x-X,y-Y)>max_length:continue
        if abs(Y-y)<1e-8 or abs(X-x)<1e-8:
            key=(round(mx,5),round(my,5))
            (h if abs(Y-y)<1e-8 else v)[key]+=1
    tools=Counter();ambiguous=[]
    for x,y in (h&v).elements():
        ts=[t for X,Y,t in hits if math.hypot(x-X,y-Y)<=tol]
        if len(ts)!=1:ambiguous.append((x,y,len(ts)))
        else:tools[ts[0]]+=1
    return dict(marks=sum((h&v).values()),tool_matches=dict(tools),unpaired=sum((h-v).values())+sum((v-h).values()),not_unique=ambiguous)
