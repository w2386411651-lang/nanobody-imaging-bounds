"""Anonymous feasibility checks. No identity links or scores are returned."""

def clip(corners,ax,ay,c):
    """Retain ax*x + ay*y <= c by clipping a convex polygon."""
    result=[]
    for u,v in zip(corners,corners[1:]+corners[:1]):
        a=ax*u[0]+ay*u[1]-c
        b=ax*v[0]+ay*v[1]-c
        if a<=0:result.append(u)
        if (a<0<b) or (b<0<a):
            result.append(tuple(i+a*(j-i)/(a-b) for i,j in zip(u,v)))
    return result

def exact_support(x,y,box,axes,r):
    # x,y are intervals for PET1 and PET2. D=200*(y-x)/(x+y).
    dx,x0,dy,y0,_,_=axes
    l,h,t,b,_=box
    ml,mh=(l-r-x0)/dx,(h+r-x0)/dx
    dl,dh=(b+r-y0)/dy,(t-r-y0)/dy
    polygon=[(x[0],y[0]),(x[1],y[0]),(x[1],y[1]),(x[0],y[1])]
    for a,b,c in [(1,1,2*mh),(-1,-1,-2*ml),(200+dl,dl-200,0),(-200-dh,200-dh,0)]:
        polygon=clip(polygon,a,b,c)
    return bool(polygon)

def cardinality(edges):
    use={}
    def visit(i,seen):
        for j in edges[i]:
            if j in seen:continue
            seen.add(j)
            if j not in use or visit(use[j],seen):
                use[j]=i
                return True
        return False
    return sum(visit(i,set()) for i in range(len(edges)))

def check(rows,parts,axes,r,eps):
    # Check the restrictive scenario where both extrema retain their identities.
    # This is a feasibility test only. Persistence never assumes this assignment.
    edges=[]
    high=[]
    # Demand distinct components for all entries. A successful test is sufficient.
    for m,l,h in rows.values():
        if not len(l)==len(h)==2:continue
        for z in [l,h]:
            x,y=[(u/10-eps,u/10+eps) for u in z]
            edge=[i for i,b in enumerate(parts) if exact_support(x,y,b,axes,r)]
            edges.append(edge)
            if h[0]-l[0]>30:high.append(edge)
    return {'high':cardinality(high),'all':cardinality(edges),
            'all_extra_at_largest':cardinality([e+([len(parts)] if max(range(len(parts)),key=lambda j:parts[j][-1]) in e else []) for e in edges])}
