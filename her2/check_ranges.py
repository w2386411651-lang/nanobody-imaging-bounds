"""Independent PDF-only check. All measured values stay in memory.

Use python check_ranges.py. No internet or third-party solver
required, only pdfplumber. All equations use tenths of a g/mL.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,product,permutations
from functools import lru_cache
from decimal import Decimal as D
from collections import Counter
import re
import pdfplumber

import os
DATA=Path(os.environ.get('HER2_INPUTS',Path(__file__).resolve().parent/'inputs'))

def txt(s):
    return tuple(int(D(x)*10) for x in re.findall(r'\d+(?:\.\d+)?',s.replace(',','.')))

def load_pdfs():
    with pdfplumber.open(DATA/'Belgium2024.pdf') as d:
        p=d.pages[2]
        a={}
        for line in p.extract_text_lines(return_chars=False):
            if 99<line['top']<355:
                f=line['text'].split()
                a[int(f[0])]=tuple(txt(w) for w in f[-3:])
        assert len(a)==20
    with pdfplumber.open(DATA/'supp2024.pdf') as d:
        p=d.pages[11]
        b={}
        for line in p.extract_text_lines(return_chars=False):
            if 130<line['top']<225:
                yy=line['top']
                f=[w['text'] for w in p.extract_words() if abs(w['top']-yy)<4 and w['x0']<322]
                b[int(f[0][1:])]=[txt(s)[0] for s in f[1:]]
        assert len(b)==7
    return a,b

def site_check(b):
    def site(s):
     return re.sub(r'[0-9/.,]','',s).replace('jj','ǁ').replace('†','ϯ').replace('§','$')
    with pdfplumber.open(DATA/'Belgium2024.pdf') as d:
     p=d.pages[2]
     aa={}
     for line in p.extract_text_lines(return_chars=False):
      if 99<line['top']<355:
       f=line['text'].split()
       if int(f[0]) in b:aa[int(f[0])]=tuple(site(w) for w in f[-2:])
    with pdfplumber.open(DATA/'supp2024.pdf') as d:
     p=d.pages[11];bb={}
     for line in p.extract_text_lines(return_chars=False):
      if 130<line['top']<225:
       yy=line['top']
       f=[w['text'] for w in p.extract_words() if abs(w['top']-yy)<4 and w['x0']<322]
       bb[int(f[0][1:])]=[site(s) for s in f[1:]]
    lows={i for i,v in b.items() if aa[i][0]==bb[i][v.index(min(v))]}
    highs={i for i,v in b.items() if aa[i][1]==bb[i][v.index(max(v))]}
    assert (len(lows),len(highs))==(6,7)
    assert all(aa[i][0]=='ϯ' and 'ϯ' not in bb[i] and bb[i][v.index(min(v))]=='ǁ'
               for i,v in b.items() if i not in lows)
    return lows&highs

def ranges(row):
    _,low,high=row
    return tuple(h-l for l,h in zip(low,high))

def edges(n):
    return frozenset(combinations(range(n),2))

def contrasts(x,cut=30):
    return frozenset((i,j) for i,j in edges(len(x)) if abs(x[i]-x[j])>cut)

def H(x,y):
    return max(min(abs(x[i]-x[j]),abs(y[i]-y[j])) for i,j in edges(len(x)))

def bound(n,u,v):
    a,b=max(u,v),min(u,v)
    return b if n==2 else F(b,2) if n==3 else min(F(a,3),F(b,2))

def test_bounds():
    # Check the lower bound for integer grids and its sharpness.
    ncases=0
    for n in range(2,6):
        for x in __import__('itertools').combinations_with_replacement(range(5),n):
            for y in product(range(5),repeat=n):
                assert H(x,y)>=bound(n,max(x)-min(x),max(y)-min(y))
                ncases+=1
        for a in range(1,11):
            for b in range(a+1):
                if n==2: x,y=[0,a],[0,b]
                elif n==3: x,y=[0,0,a],[0,b,F(b,2)]
                elif 2*a<=3*b:
                    x,y=[0,F(a,3),F(2*a,3),a],[F(b,3),b,0,F(2*b,3)]
                else:
                    x,y=[0,a,F(a,2),F(a,2)],[F(b,2),F(b,2),0,b]
                while len(x)<n:
                    x.append(x[0])
                    y.append(y[0])
                assert H(x,y)==bound(n,a,b)
    print('Synthetic range inequality checks',ncases)

@lru_cache(None)
def distances(g,n):
    d=[[0 if i==j else 1 if tuple(sorted((i,j))) in g else 99 for j in range(n)] for i in range(n)]
    for k in range(n):
        d=[[min(d[i][j],d[i][k]+d[k][j]) for j in range(n)] for i in range(n)]
    return d

def compatible(z,stats,eps):
    # Values measured in tenths. eps=1/2 corresponds to 0.05 g/mL.
    return all(abs(v-w)<=eps for v,w in zip((sum(z)/len(z),min(z),max(z)),stats))

@lru_cache(None)
def witness(g,n,stats,eps):
    """Fit one coordinate with every pair in g differing by at most 3.

    For ordered extrema i and j, all coordinates are 30-Lipschitz in
    graph distance. The smallest feasible profile rises toward j, the
    largest falls toward i. The value 99 stands for disconnected pairs
    and exceeds any measured range after multiplication by 30.
    Convex interpolation preserves the chosen extrema and edge constraints.
    """
    M,L,H=stats
    assert H-L>0 and H-L+2*eps<30*99
    d=distances(g,n)
    for i,j in permutations(range(n),2):
        if H-L>30*d[i][j]+2*eps: continue
        lo=[max(L,H-30*d[j][k])-eps for k in range(n)]
        hi=[min(H,L+30*d[i][k])+eps for k in range(n)]
        if sum(lo)>n*(M+eps) or sum(hi)<n*(M-eps): continue
        goal=max(sum(lo),min(n*M,sum(hi)))
        alpha=F(goal-sum(lo),sum(hi)-sum(lo)) if sum(hi)>sum(lo) else 0
        z=tuple(x+alpha*(y-x) for x,y in zip(lo,hi))
        assert compatible(z,stats,eps) and not (contrasts(z)&g)
        return z
    return None

def min_overlap_flag(n,row,eps):
    """-1 impossible summaries, 0 feasible no common edge, 1 forced."""
    first,last=zip(*row)
    allg=edges(n)
    if not all(witness(frozenset(),n,t,eps) for t in (first,last)):
        return -1
    for num in range(len(allg)+1):
        for cut in combinations(allg,num):
            g=frozenset(cut)
            x=witness(g,n,first,eps)
            if x is None:continue
            y=witness(allg-g,n,last,eps)
            if y is not None:
                assert H(x,y)<=30
                return 0
    return 1

def main():
    test_bounds()
    a,b=load_pdfs()
    q={i:ranges(row) for i,row in a.items() if len(row[1])==len(row[2])==2}
    assert len(q)==14
    assert set(b)=={i for i,(x,y) in q.items() if x>30}
    counts=Counter((x>30,y>30) for x,y in q.values())
    assert counts=={(True,True):7,(False,False):6,(False,True):1}
    assert min(min(q[i]) for i in b)==38
    assert sum(y>31 for x,y in q.values())==7
    assert sum(y>29 for x,y in q.values())==8
    print('PET1/PET2 strict >3 table',dict(counts))
    print('Strict confirmed at both after rounding',sum(min(x,y)>31 for x,y in q.values()))
    print('Change counts after rounding, increase / decrease / indeterminate',
          sum(y-x>2 for x,y in q.values()),sum(x-y>2 for x,y in q.values()),sum(abs(y-x)<=2 for x,y in q.values()))
    print('S4 lesions by count',Counter(map(len,b.values())))
    print('S4 PET1 agreement, mean within .05 and min and max exactly',
          Counter((abs(sum(v)-len(v)*a[i][0][0])*2<=len(v),
                   min(v)==a[i][1][0],max(v)==a[i][2][0]) for i,v in b.items()))
    compatible_rows={i for i,v in b.items() if min(v)==a[i][1][0] and max(v)==a[i][2][0]
                     and 2*abs(sum(v)-len(v)*a[i][0][0])<=len(v)}
    assert len(compatible_rows)==5
    joint=site_check(b)&compatible_rows
    print('Rows matching numerics and site annotations',len(joint))
    assert len(joint)==4
    # All first-scan gaps preserve their side of 3 under independent rounding.
    assert all(contrasts(v,29)==contrasts(v,31) for v in b.values())
    for eps in (F(1,2),F(49,100)):
        by_n={i:[min_overlap_flag(n,a[i],eps) for n in range(2,6)] for i in b}
        assert all(any(v>=0 for v in flags) for flags in by_n.values())
        forced={i for i,flags in by_n.items() if 0 not in flags}
        assert len(forced)==2 and forced=={i for i in b if bound(4,*(x-1 for x in q[i]))>30}
        by_count={i:flags[len(b[i])-2] for i,flags in by_n.items()}
        assert -1 not in by_count.values() and sum(by_count.values())==6
        assert sum(by_count[i] for i in compatible_rows)==4
        assert sum(by_count[i] for i in joint)==4
        # Use only S4 first-scan scores plus Table 1 second-scan summaries.
        by_s4={i:int(witness(contrasts(v),len(v),tuple(t[1] for t in a[i]),eps) is None)
               for i,v in b.items()}
        assert by_s4==by_count
        print('Half-width in tenths',eps,'forced, unspecified size / S4 count / compatible five',
              len(forced),sum(by_count.values()),sum(by_count[i] for i in compatible_rows))
    print('PASS. No per-row assignments are output.')

if __name__=='__main__':
    if not __debug__:raise ValueError('Do not disable assertions')
    main()
