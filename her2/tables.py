"""Deterministic sensitivity checks for printed extrema, in 0.05 g/mL units."""
from itertools import product,combinations
from source import require

def gaps(rows):
    return [tuple(2*(y-x) for x,y in zip(lo,hi))
            for m,lo,hi in rows.values() if len(lo)==len(hi)==2]

def split(pairs,err,cut=120,strict=True):
    # cut is in units of .025, twice as fine as the integer observations.
    def high(v):
        return int(v>cut) if strict else int(v>=cut)
    def states(w):
        return {high(2*max(0,w-err)),high(2*(w+err))}
    out={(0,0,0,0)}
    for u,v in pairs:
        # order [00, 01, 10, 11]
        out={tuple(c+int(j==2*a+b) for j,c in enumerate(row))
             for row in out for a,b in product(states(u),states(v))}
    return [list(a) for a in sorted(out)]

def sweep(pairs,err):
    edges=sorted({0}|{2*max(0,x+z) for a in pairs for x in a for z in (-err,err)})
    return [{'from_inclusive':t/40,'to_exclusive':u/40 if u else None,
             'states':split(pairs,err,t)}
            for t,u in zip(edges,edges[1:]+[None])]

def orders(values,err):
    n=len(values)
    def extend(opened,mask,flips):
        if not opened:
            yield flips
            return
        threshold=max(values[i]-err for i in opened)
        for j in opened:
            if values[j]+err>=threshold:
                yield from extend(opened-{j},mask|(1<<j),flips|(mask<<(j*n)))
    # One directed bit per pair, stored in the row belonging to the later item.
    return set(extend(set(range(n)),0,0))

def tops(values,err):
    n=len(values)
    out=[set() for k in range(n+1)]
    for cut in {v+err for v in values}:
        mandatory=sum(1<<i for i,v in enumerate(values) if v-err>cut)
        flexible=[1<<i for i,v in enumerate(values) if v-err<=cut<=v+err]
        for r in range(len(flexible)+1):
            for q in combinations(flexible,r):
                out[mandatory.bit_count()+r].add(mandatory+sum(q))
    return out[1:n]

def span(values):
    z=list(values)
    return [min(z),max(z)]

def comparison(z,err):
    a,b=zip(*z)
    ta,tb=tops(a,err),tops(b,err)
    oa,ob=orders(a,err),orders(b,err)
    def swaps(x,y):
        return span((i^j).bit_count()//2 for i,j in product(x,y))
    return {'top_replacements':[swaps(x,y) for x,y in zip(ta,tb)],
            'inversions':swaps(oa,ob),'n_orders':[len(oa),len(ob)]}

def analyze(rows):
    full=[r for r in rows.values() if all(len(t)==2 for t in r)]
    z=gaps(rows)
    require(len(full)==len(z)==14,'Complete extrema')
    flags={'mean_both':sum(len(m)==2 for m,l,h in rows.values()),
           'first_extremes':sum(int(bool(l and h)) for m,l,h in rows.values()),
           'both_extremes':len(full),'first_above':sum(h[0]-l[0]>30 for m,l,h in rows.values() if l and h)}
    out={'rows':flags,'cell_order':['00','01','10','11']}
    for e in (0,1,2):
        gaperr=e*2
        pos=[v for p in z if p[0]>60 for v in p]
        neg=[v for p in z if p[0]<=60 for v in p]
        lo=max(neg)+gaperr
        hi=min(pos)-gaperr
        status=split(z,gaperr)
        complete=[tuple((a+2-u,b+u,c,d)) for a,b,c,d in status for u in (0,1,2)]
        rank={label:comparison([tuple(2*k for k in r[index]) for r in full],e)
              for index,label in enumerate(['mean','low','high'])}
        rank['range']=comparison(z,gaperr)
        out[str(e/20)]={'strict':status,'inclusive':split(z,gaperr,strict=False),
            'if_16_initial_7_and_two_low_unknown_repeats':[list(t) for t in sorted(set(complete))],
            'same_initial_seven_strict_cutoffs':[lo/20,hi/20] if lo<hi else None,
            'change_up_down_unresolved':[sum(y-x>2*gaperr for x,y in z),sum(x-y>2*gaperr for x,y in z),
                                         sum(abs(x-y)<=2*gaperr for x,y in z)],
            'all_strict_cuts':sweep(z,gaperr),'rank':rank}
    return out
