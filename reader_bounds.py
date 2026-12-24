"""Aggregate outer bounds. The independent score boxes are a relaxation.

A mark represents mean m and signed difference d. Its two readings are
m+d/2 and m-d/2. Unknown markers receive all binary states and all ranks.
There is no need to identify subjects across plots or across publications.
"""
from itertools import combinations,product
from math import sqrt
import json
import argparse
from pathlib import Path

N=25
CUT=2.32
TOL={"ordinary":3.5,"wide":7.0,"extra":10.0}


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def span(values):
    v=list(values)
    return [min(v),max(v)]


def counts(u,v,h,n=N,cut=CUT,strict=False):
    """All (first high, second high, both high) from marginal boxes."""
    def sides(x,w):
        return {int(z>cut) if strict else int(z>=cut) for z in (x-w,x+w)}
    options=[(sides(x,w),sides(y,w)) for x,y,w in zip(u,v,h,strict=True)]
    require(0<len(options)<=n,"Count mismatch")
    options.extend([((0,1),(0,1))]*(n-len(options)))
    tabs={(0,0,0)}
    for left,right in options:
        tabs={(a+i,b+j,c+i*j) for a,b,c in tabs for i,j in product(left,right)}
    return tabs


def triples(tabs,n=N):
    """Match only binary margins. Enumerate the possible 111 cell."""
    found=set()
    for (a,b,ab),(a2,c,ac),(b2,c2,bc) in product(*tabs[:3]):
        if (a,b,c)!=(a2,b2,c2):
            continue
        split=a+b+c-ab-ac-bc
        lo=max(0,ab+ac-a,ab+bc-b,ac+bc-c)
        hi=min(ab,ac,bc,n-split)
        for t in range(lo,hi+1):
            found.add((a,b,c,split,n-split-t,t))
    return found


def six(tabs,order,n=N):
    """Conditional bounds for six binary scores from pair tables only.

    Given an inter-reader triple, any disagreement already makes a scan
    split. Only unanimous groups can add new split scans. In each such
    group place required repeat flips together for the minimum union,
    or spread them apart for the maximum union.
    """
    possible=set()
    for a,b,c,d,n0,n1 in triples(tabs,n):
        options=[]
        for margin,tab,which in zip((a,b,c),tabs[3:],order,strict=True):
            options.append({(pair[1-which]-pair[2],pair[which]-pair[2])
                            for pair in tab if pair[which]==margin})
        for flips in product(*options):
            low=high=d
            for z,size in enumerate((n0,n1)):
                total=(a,b,c) if z else (n-a,n-b,n-c)
                needs=[f[z] for f in flips]
                low+=max(0,max(x-(y-size) for x,y in zip(needs,total)))
                high+=min(size,sum(needs))
            possible.add((d,low,high))
    if not possible:
        return None
    return {"inter":span(x[0] for x in possible),
            "all_six":[min(x[1] for x in possible),max(x[2] for x in possible)]}


def choices(col,h,n=N):
    """All plausible top-k sets, including beneficial tie breaking.

    For selected set S choose the smallest upper endpoint among members.
    No outsider may have its lower endpoint above that value. Conversely
    the upper/lower corner realizes any set meeting this criterion.
    """
    intervals=[(v-w,v+w) for v,w in zip(col,h,strict=True)]
    intervals+=[(-float("inf"),float("inf"))]*(n-len(intervals))
    out=[set() for _ in range(n+1)]
    for cut in {b for a,b in intervals}:
        base=sum(1<<i for i,(a,b) in enumerate(intervals) if a>cut)
        flex=[1<<i for i,(a,b) in enumerate(intervals) if a<=cut<=b]
        for k in range(len(flex)+1):
            out[base.bit_count()+k].update(base+sum(xs) for xs in combinations(flex,k))
    return out


def rank_range(u,v,h,n=N):
    """Number of replacements on each side, half the symmetric difference."""
    ca,cb=choices(u,h,n),choices(v,h,n)
    return [span((i^j).bit_count()//2 for i,j in product(ca[k],cb[k]))
            for k in range(1,n)]


def matchable(x,h,y,g,n=N):
    """Can two columns share a score multiset? No mapping is returned."""
    def intervals(x,h):
        return [(v-w,v+w) for v,w in zip(x,h,strict=True)]+[(-float("inf"),float("inf"))]*(n-len(x))
    right=intervals(y,g)
    edges=[[j for j,(l,r) in enumerate(right) if b>=l and a<=r] for a,b in intervals(x,h)]
    owner=[None]*n
    def extend(i,seen):
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if owner[j] is None or extend(owner[j],seen):
                owner[j]=i
                return True
        return False
    return all(extend(i,set()) for i in range(n))


def opposite(u,v,h):
    return sum((abs(u[i]-u[j])>h[i]+h[j] and abs(v[i]-v[j])>h[i]+h[j]
                and (u[i]-u[j])*(v[i]-v[j])<0)
               for i,j in combinations(range(len(u)),2))


def abs_gap(d,err,legend):
    """Bounds on integrated disagreements divided by the full scan count."""
    import numpy as np
    low=np.maximum(0,np.abs(d)-err)
    high=np.abs(d)+err
    unseen=N-len(d)
    up,bias,down=legend
    # Conservative cap using ordinary rounded 1.96 * sample SD limits.
    cap=(N-1)*((up-down+.010001)/3.92)**2+N*(abs(bias)+.005001)**2
    require(cap>=sum(low*low),"Printed limits require a wider error model")
    add=sqrt(unseen*(cap-sum(low*low)))
    return [float(low.sum()/N),float((high.sum()+add)/N)]


def observed(tabs):
    return span(a+b-2*c for a,b,c in tabs)


def scan(images,radius,threshold=201):
    import numpy as np
    from reader_source import PANELS,LEGEND,read
    tabs=[]
    details={}
    raw={}
    for name in PANELS:
        (x,d,u,v,lines),ax,ay,check=read(images[name],name,threshold)
        err=(radius+2.5*lines)/ay
        h=radius/ax+err/2
        raw[name]=(u,v,h)
        table=counts(u,v,h)
        tabs.append(table)
        details[name]=dict(check,
            splits=observed(table),strict_splits=observed(counts(u,v,h,strict=True)),
            high_left=span(a for a,b,c in table),high_right=span(b for a,b,c in table),
            mean_abs=abs_gap(d,err,LEGEND[name]),
            rank_swaps=rank_range(u,v,h),
            guaranteed_inversions=int(opposite(u,v,h)),
            visible_summary=[float(f(col)) for col in (u,v,d)
                             for f in (np.mean,lambda a:np.std(a,ddof=1))])
    def same(k,i,l,j):
        return matchable(raw[k][i],raw[k][2],raw[l][j],raw[l][2])
    margins={}
    for tag,a,i,b,j,repeat in [("A","2a",0,"2b",0,"3a"),("B","2a",1,"2c",0,"3b"),
                                ("C","2b",1,"2c",1,"3c")]:
        margins[tag]={"between":same(a,i,b,j),
                      "repeat_1":[same(a,i,repeat,0),same(b,j,repeat,0)],
                      "repeat_2":[same(a,i,repeat,1),same(b,j,repeat,1)]}
    return dict(panels=details,margins=margins,
                inter_split=span(row[3] for row in triples(tabs)),
                if_A1_B1_C2=six(tabs,(0,0,1)),if_A1_B1_C1=six(tabs,(0,0,0)))


def simplify(z):
    if isinstance(z,dict):
        return {k:simplify(x) for k,x in z.items()}
    if isinstance(z,(list,tuple)):
        return [simplify(x) for x in z]
    if isinstance(z,float):
        return round(z,6)
    return z


def compute(data):
    from reader_source import PANELS,article
    from reader_windows import independent
    tables,images=article(data)
    result={"reported":tables}
    for label,r in TOL.items():
        result[label]=scan(images,r)
    # Post hoc segmentation check: rerun every panel at four extra cutoffs.
    robust={}
    for label,r in TOL.items():
        runs=[result[label]]+[scan(images,r,t) for t in (170,184,215,230)]
        p=[a["panels"] for a in runs]
        robust[label]=dict(
            inter_split=span(w for v in runs for w in v["inter_split"]),
            split={n:span(w for v in p for w in v[n]["splits"]) for n in PANELS},
            strict_split={n:span(w for v in p for w in v[n]["strict_splits"]) for n in PANELS},
            inversions={n:min(v[n]["guaranteed_inversions"] for v in p) for n in PANELS},
            lower_swaps={n:[min(v[n]["rank_swaps"][k][0] for v in p)
                           for k in range(N-1)] for n in PANELS},
            mean_abs={n:span(w for v in p for w in v[n]["mean_abs"]) for n in PANELS},
            margins_unchanged=all(v["margins"]==runs[0]["margins"] for v in runs))
    result["segmentation_envelope"]=robust
    result["window_check"]=independent(data["pdf"])
    return simplify(result)


def display(out):
    for case,r in TOL.items():
        record=out["segmentation_envelope"][case]
        print(case,"three-reader split range",record["inter_split"],"of",N)
        for n,pair in (("2b","A/C"),("2c","B/C")):
            first=record["lower_swaps"][n]
            second=out["window_check"][f"{r:g}"][n]
            least=[min(x,y) for x,y in zip(first,second,strict=True)]
            print(pair,"split range",record["split"][n],
                  "minimum replacements for k=1 to 24",least)


if __name__=="__main__":
    from reader_source import sources
    parser=argparse.ArgumentParser()
    modes=parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--download",action="store_true")
    modes.add_argument("--inputs",type=Path)
    args=parser.parse_args()
    out=compute(sources(args.inputs))
    expected=json.loads(Path(__file__).with_name("reader_bounds.json").read_text(encoding="utf-8"))
    require(out==expected,"Aggregate results differ. Check PDF version and extraction.")
    display(out)
    print("PASS: fixed cutoff, marginal compatibility and equal-size rank sets.")
