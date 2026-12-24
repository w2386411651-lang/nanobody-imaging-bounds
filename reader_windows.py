"""Separate fixed-window extraction and rank-intersection calculation.

Uses the top-right and middle-left T:BP panels on PDF page 7. All constants
are general panel geometry. No marker coordinates are embedded in the code.
"""
from itertools import product

# Left, right, top, bottom of plot window, then right-side text exclusion.
PLOTS = {"2b": (1105,1955,58,528,1908), "2c": (90,945,670,1138,894)}
# x at 1, x scale, y at zero, y scale and three horizontal guide positions.
AXES = {"2b": (1145.8,256.46,292.52,144.14,(153.5,302.5,453.)),
        "2c": (132.,256.14,888.,157.2,(769.5,906.5,1043.))}


def points(name,sheet):
    import numpy as np
    i,j,u,v,right=PLOTS[name]
    s=np.pad((sheet[u:v,i+8:j]<190).cumsum(0).cumsum(1),((1,0),(1,0)))
    # Find at least 52 dark pixels in an 8 x 8 window. Suppress nearby peaks.
    scores=s[8:,8:]+s[:-8,:-8]-s[8:,:-8]-s[:-8,8:]
    pts=[]
    while scores.max()>=52:
        y,x=np.unravel_index(np.argmax(scores),scores.shape)
        if x+i+11.5<right:
            pts.append((float(x+i+11.5),float(y+u+3.5)))
        scores[max(y-6,0):y+7,max(x-6,0):x+7]=0
    if len(pts)!=25:
        raise ValueError("Window mask changed")
    return pts


def permissible(intervals,k):
    """All mandatory/eligible pairs from upper endpoints."""
    for t in {b for a,b in intervals}:
        must={i for i,(a,b) in enumerate(intervals) if a>t}
        eligible={i for i,(a,b) in enumerate(intervals) if b>=t}
        if len(must)<=k<=len(eligible):
            yield must,eligible


def shared(first,second,k):
    """Maximum overlap, using free slots on mandatory selections first."""
    a,A=first
    b,B=second
    left=k-len(a)
    right=k-len(b)
    common=len(a&b)
    take_left=min(left,len((b&A)-a))
    take_right=min(right,len((a&B)-b))
    rest=len((A&B)-(a|b))
    return common+take_left+take_right+min(rest,left-take_left,right-take_right)


def min_swaps(u,v,k):
    return k-max(shared(a,b,k) for a,b in product(permissible(u,k),permissible(v,k)))


def independent(pdf):
    from io import BytesIO
    import pdfplumber
    import numpy as np
    with pdfplumber.open(BytesIO(pdf)) as doc:
        raw=doc.pages[6].images[0]["stream"].get_data()
        sheet=np.frombuffer(raw,dtype=np.uint8).reshape(1816,1961)
    out={}
    for name in PLOTS:
        x0,dx,y0,dy,lines=AXES[name]
        pts=points(name,sheet)
        for r in (3.5,7,10):
            u,v=[],[]
            for x,y in pts:
                m=1+(x-x0)/dx
                d=(y0-y)/dy
                touch=min(abs(y-t) for t in lines)<=7
                h=r/dx+(r+2.5*touch)/(2*dy)
                u.append((m+d/2-h,m+d/2+h))
                v.append((m-d/2-h,m-d/2+h))
            out.setdefault(str(r),{})[name]=[min_swaps(u,v,k) for k in range(1,25)]
    return out
