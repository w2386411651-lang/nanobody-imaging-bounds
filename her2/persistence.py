"""Conditional lower bounds for repeated, same-direction lesion contrasts."""
from math import floor
from itertools import product
from consistency import check
from source import require,figure

def boxes(parts,axes,r,sign):
    dx,x0,dy,y0,_,_=axes
    out=[]
    for l,h,t,b,n in parts:
        low,high=(l-r-x0)/dx,(h+r-x0)/dx
        a,z=sorted([sign*(j-y0)/dy/200 for j in (t-r,b+r)])
        require(0<low<=high and -1<a<=z<1,'Plot geometry')
        out.append((low,high,a,z))
    return out

def other(bands,x,eps,reverse,shared):
    # A=m*(1-d), B=m*(1+d). Bound B given A near x.
    vals=[]
    u,v=x-eps,x+eps
    for l,h,a,b in bands:
        if reverse:a,b=-b,-a
        if l*(1-b)>v+1e-9 or h*(1-a)<u-1e-9:continue
        low,high=l*(1+a),h*(1+b)
        if shared:
            low=max(low,2*l-v,u*(1+a)/(1-a))
            high=min(high,2*h-u,v*(1+b)/(1-b))
        require(low<=high+1e-8,'Empty band')
        vals.append((low,high))
    if not vals:return None
    return min(z[0] for z in vals),max(z[1] for z in vals)

def aggregate(rows,bands,eps,shared):
    support=both=0
    cert=[]
    for m,low,high in rows.values():
        if not len(low)==len(high)==2:continue
        z=[]
        for t in (0,1):
            lo=other(bands,low[t]/10,eps,t,shared)
            hi=other(bands,high[t]/10,eps,t,shared)
            if lo and hi:
                z.append(min((high[t]-low[t])/10-2*eps,hi[0]-lo[1]))
            else:z.append(None)
        ok=None not in z
        support+=int(ok)
        if high[0]-low[0]>30:
            both+=int(ok)
            if ok:cert.append(z)
    res={'support_complete':support,'support_initial_seven':both}
    # Do not infer persistence from empty endpoint supports.
    if both<7:return res
    weakest=min(max(z) for z in cert)
    res.update(forward=sum(z[0]>3+1e-8 for z in cert),
               backward=sum(z[1]>3+1e-8 for z in cert),
               either=sum(max(z)>3+1e-8 for z in cert),
               weakest_lower_floor=floor((weakest-1e-10)*1000)/1000)
    return res

def uniform(bands,rows,eps):
    # Global contrast-only bound, with no individual extremal scores used.
    xy=[((l*(1-b),h*(1-a)),(l*(1+a),h*(1+b))) for l,h,a,b in bands]
    limit=[max(x[s][1]-y[s][0] for x,y in product(xy,repeat=2)
               if x[1-s][0]-y[1-s][1]<=3+1e-9) for s in (0,1)]
    gaps=[[(h[i]-l[i])/10-2*eps for i in (0,1)] for m,l,h in rows.values()
          if len(l)==len(h)==2 and h[0]-l[0]>30]
    return {'max_loss_gap_ceiling':[(1+floor(x*1000))/1000 for x in limit],
            'certified_by_either_orientation':min(sum(any(z[i]>limit[i^s]+1e-9 for i in (0,1))
                for z in gaps) for s in (0,1))}

def plot(raw,rows):
    out=[]
    for gray in (75,110,135):
        p,ax=figure(raw,gray)
        for r in (0,1,1.5,2,3,4,5,6,7,8,9,10):
            f=boxes(p,ax,r,1)
            rev=boxes(p,ax,r,-1)
            for eps in (.05,.10):
                fit=check(rows,p,ax,r,eps)
                out.append(dict(gray=gray,extra_px=r,rounding=eps,
                         count=len(p),scale=[round(v,6) for v in ax],
                         largest_area=max(b[-1] for b in p),
                         independent=aggregate(rows,f,eps,False),
                         shared=aggregate(rows,f,eps,True),
                         reversed_sign=aggregate(rows,rev,eps,True),
                         extrema_feasibility=fit,
                         orientation_free=uniform(f,rows,eps)))
    return out
