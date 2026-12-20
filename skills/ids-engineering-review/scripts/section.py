"""2D quasi-static screening, lossless planar sections only. Requires NumPy + SciPy.
All lengths in mm. Use the two-mesh check, then compare with an independent model.
"""
import math, json, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def _line(parts,ds):
    v=[parts[0]]
    for a,b in zip(parts,parts[1:]):
        if b==a:continue
        n=max(3,int(math.ceil((b-a)/ds)))
        # cluster at copper edges and material boundaries
        t=np.arange(1,n+1)/n
        v.extend(a+(b-a)*(.5-.5*np.cos(np.pi*t)))
        v[-1]=b
    return np.array(v)

def _tail(a,dx,length):
    xs=[]
    while length>1e-13:
        step=min(dx,length)
        a+=step;length-=step;xs.append(a);dx*=1.10
    return np.array(xs)

def section(w,t,h,dk,*,gap=None,ht=None,dkt=None,mask=None,dkm=None,side=None,ds=.004,span=18):
    """Reference plane to trace underside h, upper core ht measured from trace top.
    Gap is edge-to-edge. side is permittivity of material between trace edges.
    No upper plane -> optional planar solder mask, thickness measured above trace.
    """
    args=[w,h,dk,ds,span]+[a for a in (gap,ht,dkt,mask,dkm,side) if a is not None]
    if not all(math.isfinite(x) and x>0 for x in args) or not math.isfinite(t) or t<0:raise ValueError('invalid dimension or Dk')
    if (ht is None)!=(dkt is None) or (mask is None)!=(dkm is None) or (mask and ht):raise ValueError('invalid stack')
    if any(x<1 for x in (dk,dkt or 1,dkm or 1,side or 1)):raise ValueError('check Dk')
    if ht and side is None and dk!=dkt:raise ValueError('state dielectric between the conductors')
    pair=gap is not None;start=gap/2 if pair else 0.;end=start+(w if pair else w/2)
    extent=span*max(h,ht or 0,w,t,mask or 0)
    if max(end,h+t+(ht or mask or 0))/ds>1200 or span>200:raise ValueError('mesh size out of bounds')
    xs=_line([0,start,end],ds);xs=np.r_[xs,_tail(xs[-1],ds,extent)]
    ys=_line([-h,0,t,t+(ht or mask or 0)],ds)
    if not ht:ys=np.r_[ys,_tail(ys[-1],ds,extent)]
    ny,nx=len(ys),len(xs)
    if nx*ny>350000:raise ValueError('mesh too large')
    idx=np.arange(nx*ny).reshape(ny,nx)
    conductor=(ys[:,None]>=0)&(ys[:,None]<=t)&(xs>=start)&(xs<=end)
    fixed=conductor.copy();fixed[0,:]=True
    if pair:fixed[:,0]=True
    if ht:fixed[-1,:]=True
    pot=conductor.ravel().astype(float)
    free=np.flatnonzero(~fixed.ravel())
    X,Y=np.diff(xs),np.diff(ys)
    ym=(ys[1:]+ys[:-1])/2
    er=np.where(ym<0,dk,np.where(ym<t,side or (dk if ht else dkm or 1.),dkt if ht else np.where(ym<t+(mask or 0),dkm or 1.,1.)))
    # Each rectangular cell contributes half its conductance to each bounding edge.
    a=np.r_[idx[:,:-1].ravel(),idx[:-1,:].ravel()]
    b=np.r_[idx[:,1:].ravel(),idx[1:,:].ravel()]
    def cap(e):
        hy=e*Y/2
        wx=(np.r_[0,hy]+np.r_[hy,0])[:,None]/X
        wy=(np.r_[0,X]+np.r_[X,0])*(e/Y)[:,None]/2
        g=np.r_[wx.ravel(),wy.ravel()]
        L=coo_matrix((np.r_[g,g,-g,-g],(np.r_[a,b,a,b],np.r_[a,b,b,a])),shape=(nx*ny,)*2).tocsr()
        v=pot.copy()
        v[free]=spsolve(L[free,:][:,free],-(L@pot)[free])
        return float(np.sum(g*(v[a]-v[b])**2))*(1 if pair else 2)
    C0=cap(np.ones_like(er)); C=cap(er)
    return (2 if pair else 1)*376.730313668/math.sqrt(C*C0)

def run(cases):
    out=[]
    for name,d in cases.items():
        z=[section(**d,ds=ds) for ds in (.004,.002)]
        out.append(dict(name=name,coarse=round(z[0],4),fine=round(z[1],4),mesh_delta=round(abs(z[0]-z[1]),4)))
    return out
if __name__=='__main__':
    print(json.dumps(run(json.load(open(sys.argv[1],encoding='utf8'))),ensure_ascii=False,indent=1))
