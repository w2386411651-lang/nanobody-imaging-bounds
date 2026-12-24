"""Post-release sensitivity analysis. No point-level results are saved."""
import argparse
import itertools as it
import json
from pathlib import Path

from reader_bounds import choices

ROOT=Path(__file__).resolve().parent


def states(boxes):
    # The smallest selected upper endpoint, infinity if all selected
    # marks are free. Unrestricted marks will be relaxed in solve().
    out=set()
    for t in {hi for lo,hi in boxes}|{float('inf')}:
        must=sum(1<<i for i,(lo,hi) in enumerate(boxes) if lo>t)
        can=sum(1<<i for i,(lo,hi) in enumerate(boxes) if hi>=t)
        out.add((must,can))
    return out


def needed(u,v):
    """Fewest wholly unreliable pairs allowing identical lists at each k."""
    n=len(u)
    best=[n]*(n-1)
    for (a,A),(b,B) in it.product(states(u),states(v)):
        union=a|b
        eligible=A&B
        conflict=(union&~eligible).bit_count()
        high=union.bit_count()
        low=eligible.bit_count()
        for k in range(1,n):
            best[k-1]=min(best[k-1],max(conflict,high-k,k-low))
    return best


def solve(u,v,q):
    n=len(u)
    assert len(v)==n and 0<=q<=n
    left=states(u)
    right=states(v)
    best=[n]*(n+1)
    # Any additional free marks can be left unchanged. Exactly q suffices.
    for changed in it.combinations(range(n),q):
        free=sum(1<<i for i in changed)
        lhs={(a&~free,A|free) for a,A in left}
        rhs={(b&~free,B|free) for b,B in right}
        for a,A in lhs:
            amin,amax=a.bit_count(),A.bit_count()
            for b,B in rhs:
                start=max(1,amin,b.bit_count())
                end=min(n-1,amax,B.bit_count())
                if start>end:
                    continue
                forced=max((a&~B).bit_count(),(b&~A).bit_count())
                high=(a|b).bit_count()
                low=(A&B).bit_count()
                for k in range(start,end+1):
                    score=max(forced,high-k,k-low)
                    if score<best[k]:
                        best[k]=score
    assert n not in best[1:n]
    return best[1:n]


def brute(u,v,q):
    # Delete q pairs and append q unrestricted pairs in both lists.
    # Enumerate all set pairs without using the overlap formula.
    n=len(u)
    best=[n]*(n-1)
    for keep in it.combinations(range(n),n-q):
        def lists(boxes):
            return choices([(boxes[i][1]+boxes[i][0])/2 for i in keep],
                           [(boxes[i][1]-boxes[i][0])/2 for i in keep],n)
        a,b=lists(u),lists(v)
        for k in range(1,n):
            for x in a[k]:
                if best[k-1]==0:
                    break
                for y in b[k]:
                    score=(x^y).bit_count()//2
                    if score<best[k-1]:
                        best[k-1]=score
    return best


def examples():
    # Identical pair types up to a common permutation.
    boxes=[(0,0),(0,1),(1,1),(1,2)]
    n=0
    for rows in it.combinations_with_replacement(list(it.product(boxes,repeat=2)),4):
        u,v=zip(*rows)
        limits=needed(u,v)
        for q in (0,1,2,3):
            row=solve(u,v,q)
            assert row==brute(u,v,q)
            assert all((v0==0)==(r<=q) for v0,r in zip(row,limits,strict=True))
            n+=1
    return n


def strict_grid(u,v,p,z):
    """Feasible upper bounds with shared coordinate errors and a supplied z.

    At each trial pair of cutoffs, minimize changes by separately charging
    one unit for a selected or excluded mark when its joint geometry fails.
    Use the k smallest incremental costs of selection. Ties are disallowed.
    """
    import numpy as np
    def mids(x):
        a=np.unique(np.r_[x-p-z,x+p+z])
        return np.r_[a[0]-1,(a[:-1]+a[1:])/2,a[-1]+1]
    x=np.array([(a+b)/2 for a,b in u])
    y=np.array([(a+b)/2 for a,b in v])
    s,t=np.meshgrid(mids(x),mids(y))
    s,t=s.reshape(-1,1),t.reshape(-1,1)
    eps=1.e-10
    take=((s+eps<x+p+z)&(t+eps<y+p+z)&(s+t+2*eps<x+y+2*p))
    drop=((s-eps>x-p-z)&(t-eps>y-p-z)&(s+t-2*eps>x+y-2*p))
    reject_cost=(~drop).astype(int)
    select_cost=(~take).astype(int)
    increments=np.sort(select_cost-reject_cost,axis=1)
    totals=reject_cost.sum(axis=1,keepdims=True)+increments.cumsum(axis=1)
    return totals[:,:-1].min(axis=0).tolist()


def get_boxes(images,sheet,panel,method):
    from reader_windows import AXES, points
    from reader_source import read
    if method=='windows':
        x0,dx,y0,dy,lines=AXES[panel]
        u,v=[],[]
        for x,y in points(panel,sheet):
            m=1+(x-x0)/dx
            d=(y0-y)/dy
            h=10/dx+(10+2.5*(min(abs(y-t) for t in lines)<=7))/(2*dy)
            u.append((m+d/2-h,m+d/2+h))
            v.append((m-d/2-h,m-d/2+h))
        return u,v,10/dx,5/dy
    (_,_,x,y,near),ax,ay,_=read(images[panel],panel,int(method))
    h=10/ax+(10+2.5*near)/(2*ay)
    return list(zip(x-h,x+h)),list(zip(y-h,y+h)),10/ax,5/ay


def smallest(rows):
    return list(map(min,zip(*rows,strict=True)))


def run(folder):
    from reader_windows import PLOTS
    from reader_source import sources, article
    data=sources(folder)
    _,images=article(data)
    import pdfplumber
    import numpy as np
    from io import BytesIO
    with pdfplumber.open(BytesIO(data['pdf'])) as doc:
        sheet=np.frombuffer(doc.pages[6].images[0]['stream'].get_data(),
                            dtype=np.uint8).reshape(1816,1961)
    prior=json.loads((ROOT/'reader_bounds.json').read_text(encoding='utf8'))
    answer={'synthetic_checks':examples(),'radius_px':10,'max_guide_extra_px':2.5,
            'q_values':[0,1,2,3],'k_values':list(range(1,25)),'panels':{}}
    for panel in PLOTS:
        out={}
        thresholds={}
        joint={}
        guided={}
        centers={}
        for method in ('170','184','201','215','230','windows'):
            u,v,p,z=get_boxes(images,sheet,panel,method)
            assert len(u)==len(v)==25
            rows=[solve(u,v,q) for q in (0,1,2,3)]
            assert rows[1]==brute(u,v,1)
            assert all(a>=b>=c>=d>=0 for a,b,c,d in zip(*rows,strict=True))
            thresholds[method]=needed(u,v)
            joint[method]=strict_grid(u,v,p,z)
            full_z=np.array([(hi-lo)/2-p for lo,hi in u])
            trial=strict_grid(u,v,p,full_z)
            guided[method]=smallest([trial,joint[method]])
            centers[method]=strict_grid(u,v,0,0)
            assert thresholds[method]==guided[method]
            assert all(x<=y for x,y in zip(thresholds[method],joint[method],strict=True))
            assert all(x<=y for x,y in zip(thresholds[method],centers[method],strict=True))
            for q,row in enumerate(rows):
                assert all((x==0)==(r<=q) for x,r in zip(row,thresholds[method],strict=True))
            out[method]=rows
        out['five_masks']=[smallest([out[m][q] for m in out if m!='windows']) for q in range(4)]
        out['combined']=[smallest([out['windows'][q],out['five_masks'][q]]) for q in range(4)]
        thresholds['combined']=smallest(thresholds.values())
        out['minimum_free_for_agreement']=thresholds
        for key,table in [('strict_shared_grid_upper',joint),('fixed_center_grid_upper',centers),
                          ('shared_with_guide_upper',guided)]:
            table['combined']=smallest(table.values())
            out[key]=table
        assert out['five_masks'][0]==prior['segmentation_envelope']['extra']['lower_swaps'][panel]
        assert out['windows'][0]==prior['window_check']['10'][panel]
        answer['panels'][panel]=out
    return answer


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    modes=parser.add_mutually_exclusive_group(required=True)
    modes.add_argument('--inputs',type=Path)
    modes.add_argument('--download',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise ValueError('Run without -O to retain verification checks.')
    answer=run(args.inputs)
    f=ROOT/'reader_contamination.json'
    assert answer==json.loads(f.read_text(encoding='utf8'))
    print('Small table comparisons',answer['synthetic_checks'])
    for panel,z in answer['panels'].items():
        print(panel,'joint strict grid',z['strict_shared_grid_upper']['combined'])
        print(panel,'fixed centers',z['fixed_center_grid_upper']['combined'])
        print(panel,'minimum free pairs for identical lists',z['minimum_free_for_agreement']['combined'])
        for q,row in enumerate(z['combined']):
            print(panel,'free pairs',q,row)
