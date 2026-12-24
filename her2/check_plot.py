"""Independent support checks for anonymous relative-difference coordinates.
Reads the PDF only. No rows, locations, assignments or lesion data are printed.
"""
from pathlib import Path
import re
import logging
from itertools import product
import hashlib
import numpy as np
import pdfplumber
from pypdf import PdfReader
logging.getLogger("pypdf").setLevel(logging.ERROR)
import os
DOC=Path(os.environ.get('HER2_INPUTS',Path(__file__).resolve().parent/'inputs'))/'Belgium2024.pdf'

def load():
    assert hashlib.sha256(DOC.read_bytes()).hexdigest()=="ac1ac0191b5d878dfc2ae5102470a18889745b8807f59dd6ac3eda803b9b8db8"
    with pdfplumber.open(DOC) as f:
        col=[[],[]]
        for w in f.pages[2].extract_words():
            val=re.search(r'(\d+\.\d)/(\d+\.\d)',w['text'])
            if 94<w['top']<389 and w['x0']>405 and val:
                col[int(w['x0']>460)].append((w['top'],tuple(map(float,val.groups()))))
    assert len(col[0])==len(col[1])==14
    table=[]
    for (p,l),(q,h) in zip(*map(sorted,col)):
        assert abs(p-q)<3
        table.append((l,h))
    a=np.asarray(PdfReader(DOC).pages[4].images[0].image.convert('L'))
    assert a.shape==(381,634)
    return table,a

def candidates(a,required):
    # Every location with enough dark pixels in a 5x5 window is a candidate.
    # No peak suppression or component centering.
    # A straight guide contributes at most 10 even if two pixels thick.
    c=(a[2:322,63:624]<110).astype(int)
    s=np.pad(c.cumsum(axis=0).cumsum(axis=1),((1,0),(1,0)))
    sums=s[5:,5:]-s[5:,:-5]-s[:-5,5:]+s[:-5,:-5]
    y,x=np.nonzero(sums>=required)
    return x+65,y+4

def band(c,r,scan,flip,axes):
    x,y=c
    x0,dx,y0,dy=axes
    l=(x-x0-r)/dx
    h=(x-x0+r)/dx
    sign=(-1)**(scan+flip)
    a=((y0-y)*sign-r)/dy/200.
    b=((y0-y)*sign+r)/dy/200.
    # Given value is A=m*(1-d), other value is B=m*(1+d).
    # This is an intersection of 3 slabs in (A,B).
    assert np.min(l)>0 and np.min(a)>-1 and np.max(b)<1
    def with_value(q,e,tight=True):
        x1,x2=q-e,q+e
        ok=(l*(1-b)<=x2+1e-10)&(h*(1-a)>=x1-1e-10)
        if not ok.any():return None
        lower=l*(1+a)
        upper=h*(1+b)
        if tight:
            lower=np.maximum.reduce([lower,2*l-x2,(1+a)/(1-a)*x1])
            upper=np.minimum.reduce([upper,2*h-x1,(1+b)/(1-b)*x2])
        assert np.all(lower[ok]<=upper[ok]+1e-8)
        return min(lower[ok]),max(upper[ok])
    return with_value

def aggregate(rows,c,r,e,tight,axes,flip=0):
    support=[]
    out=[]
    for t in (0,1):
        f=band(c,r,t,flip,axes)
        ok=[]
        z=[]
        for lo,hi in rows:
            x,y=f(lo[t],e,tight),f(hi[t],e,tight)
            ok.append(bool(x and y))
            if hi[0]-lo[0]>3:
                if x and y:
                    z.append(min(hi[t]-lo[t]-2*e,y[0]-x[1]))
                else:z.append(float('-inf'))
        assert len(z)==7
        out.append(np.array(z))
        support.append(ok)
    both=np.array(support).all(axis=0)
    w=np.array(out)
    return (int(both.sum()),*(int(a) for a in (w>3+1e-8).sum(axis=1)),
            int((w.max(axis=0)>3+1e-8).sum()),round(float(w.max(axis=0).min()),4))

def peaks(a):
    c=(a[2:322,63:624]<110).astype(int)
    s=np.pad(c.cumsum(axis=0).cumsum(axis=1),((1,0),(1,0)))
    sums=s[5:,5:]-s[5:,:-5]-s[:-5,5:]+s[:-5,:-5]
    centers=[]
    while sums.max()>=16:
        y,x=np.unravel_index(sums.argmax(),sums.shape)
        centers.append((x+65,y+4))
        sums[max(y-5,0):y+6,max(x-5,0):x+6]=0
    return np.array(centers).T

def hall(rows,xy,rad,eps,high_only=True):
    # A constructive compatibility check under a stronger hypothesis:
    # each printed min/max stays at the same lesion. Only aggregate
    # matching cardinalities are returned. No lesion linkage is inferred.
    x,y=xy
    l,h=(x-86-rad)/25.8,(x-86+rad)/25.8
    A,B=(163-y-rad)/960,(163-y+rad)/960
    edges=[]
    for lo,hi in rows:
        if high_only and hi[0]-lo[0]<=3:continue
        for q1,q2 in (lo,hi):
            x1,x2=q1-eps,q1+eps
            valid=(l*(1-B)<=x2)&(h*(1-A)>=x1)
            lower=np.maximum.reduce([l*(1+A),2*l-x2,(1+A)/(1-A)*x1])
            upper=np.minimum.reduce([h*(1+B),2*h-x1,(1+B)/(1-B)*x2])
            edges.append(np.flatnonzero(valid&(lower<q2+eps)&(upper>q2-eps)))
    matched={}
    def augment(i,seen):
        for node in edges[i]:
            if node in seen:continue
            seen.add(node)
            if node not in matched or augment(matched[node],seen):
                matched[node]=i
                return True
        return False
    return sum(augment(i,set()) for i in range(len(edges))),len(edges)

if __name__=="__main__":
    if not __debug__:raise ValueError('Do not disable assertions')
    data,a=load()
    xy=peaks(a)
    print('Anonymous peak count',xy.shape[1])
    for rad in (2,4,6,8):
        print('Stronger fixed endpoint compatibility, high group only',rad,hall(data,xy,rad,.05))
    # Manual tick registration at the ends of the printed axes in Fig.2.
    axes=(86.,(602.-86.)/20,163.,(307.-19.)/60)
    print('Window hits, radius, rounding, tight, (matched rows, forward, reverse, either, weakest gap)')
    for n in (11,15,18):
        c=candidates(a,n)
        for r in (4,5,6,8,10):
            for e in (.05,.10):
                for tight in (False,True):
                    print(n,r,e,tight,aggregate(data,c,r,e,tight,axes))
        print("Reverse sign check",n, aggregate(data,c,4,.05,True,axes,1))
    # Endpoint perturbation check, finite set only.
    c=candidates(a,11)
    for r,e in [(4,.05),(6,.05),(8,.10),(10,.10)]:
        for tight in (False,True):
            tbl=[]
            back=[]
            for x0,xend,top,bottom in product([85,87],[601,603],[18,20],[306,308]):
                alt=(x0,(xend-x0)/20,(top+bottom)/2,(bottom-top)/60)
                tbl.append(aggregate(data,c,r,e,tight,alt))
                back.append(aggregate(data,c,r,e,tight,alt,1)[0])
            minima=np.array(tbl).min(0)
            print('16 axis corners',r,e,tight,'elementwise minima',minima,
                  'largest reverse-sign compatible count',max(back))
            if r==4:
                assert minima[0]==14 and minima[3]==7 and minima[4]>3 and max(back)<=10
