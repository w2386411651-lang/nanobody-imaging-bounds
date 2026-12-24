"""Extract only chart marks from the public Hughes 2023 NM-01 article.

Pixel rectangles and scale labels are specific to the pinned PDF. They do
not describe individual observations. No cross-article linkage is used.
"""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

import numpy as np
import pdfplumber

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10232393.1/PMC10232393.1."
DIGEST = {
    "pdf": "d055a4c0d59386750d814f645e9f503aa8e54632cb54c2f8e036f7fe9e34fcef",
    "xml": "2ba3eb4e80fc2ee6a136c220a58789e2eb34b54a5bae20de149cb52480b37618",
}
PANELS = ("2a","2b","2c","3a","3b","3c")
COUNT = dict(zip(PANELS,(24,25,25,24,23,25)))
# Limits and bias printed inside the plots (upper, bias, lower).
LEGEND = dict(zip(PANELS,[(.77,.04,-.68),(.96,-.08,-1.11),(.74,-.12,-.99),
                          (.89,.08,-.74),(.40,-.05,-.50),(.29,.05,-.19)]))


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sources(folder=None):
    data={}
    for ext,digest in DIGEST.items():
        if folder is None:
            with urlopen(BASE+ext,timeout=90) as stream:
                raw=stream.read()
        else:
            name="PMC10232393.1.pdf" if ext=="pdf" else "PMC10232393.xml"
            raw=(Path(folder)/name).read_bytes()
        require(sha256(raw).hexdigest()==digest, "Article digest: "+ext)
        data[ext]=raw
    return data


def article(data):
    root=ET.fromstring(data["xml"])
    require(root.findtext(".//article-id[@pub-id-type='doi']")=="10.1186/s13550-023-01002-4","DOI")
    def text(node):
        return " ".join("".join(node.itertext()).split())
    tables=[]
    for n in (2,3):
        row,=([text(c) for c in tr] for tr in root.findall(f".//table-wrap[@id='Tab{n}']//tr")
              if len(tr) and text(tr[0])=="T:BP")
        tables.append(row[1:])
        fig=text(root.find(f".//fig[@id='Fig{n}']/caption"))
        require("T:BP (a–c)" in fig and "Bland" in fig,"Check plotted endpoint")
    require(tables[0][3].startswith("0.85") and tables[0][2]==tables[1][7]
            and tables[1][6]!=tables[1][7],"Check reader C")
    images={}
    with pdfplumber.open(BytesIO(data["pdf"])) as doc:
        for f,page in [(2,7),(3,10)]:
            obj,=doc.pages[page-1].images
            require(obj["srcsize"]==(1961,1816) and obj["bits"]==8,"Resolution")
            img=np.frombuffer(obj["stream"].get_data(),dtype=np.uint8).reshape(1816,1961)
            for label,(x,y) in zip("abc",((0,0),(1005,0),(0,611))):
                images[str(f)+label]=img[y:y+610,x:x+1005]
    return tables,images


def runs(v,gap=0):
    a=np.flatnonzero(v)
    if not len(a):
        return []
    return [(int(z[0]),int(z[-1])) for z in np.split(a,np.flatnonzero(np.diff(a)>gap+1)+1)]


def boxes(a,n,threshold=201):
    """Count a touching group only once. Other marks are left unresolved."""
    x0,x1={"2a":(110,821),"2b":(110,913),"2c":(110,908),
           "3a":(110,830),"3b":(105,850),"3c":(101,899)}[n]
    good=(a<threshold)
    good[:62]=False
    good[524:]=False
    good[:,:x0]=False
    good[:,x1:]=False
    labels={"2b":[(110,146),(155,185),(276,332),(419,491)],
            "2c":[(120,152),(163,193),(265,323),(400,475)],
            "3c":[(105,170),(251,302),(366,433)]}
    for b,e in labels.get(n,[]):
        good[b:e,870:]=False
    # A six-pixel vertical run keeps round symbols and removes chart lines.
    vv=np.zeros_like(good)
    for x in range(x0,x1):
        for b,e in runs(good[:,x]):
            if e-b+1>=6:
                vv[b:e+1,x]=True
    pix=set(zip(*vv.nonzero()))
    out=[]
    while pix:
        q=[pix.pop()]
        for y,x in q:
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    v=(y+dy,x+dx)
                    if v in pix:
                        pix.remove(v)
                        q.append(v)
        yy,xx=zip(*q)
        if len(xx)>10:
            out.append(tuple(map(int,(min(xx),max(xx),min(yy),max(yy)))))
    require(len(out)==COUNT[n], "Visible group count changed: "+n)
    return sorted(out)


def calibration(a,n):
    """Least-squares tick registration. Horizontal guides are checks only."""
    xl=(a[:,60:120]<180).sum(axis=0).argmax()+60
    yb=(a[505:550,:]<210).sum(axis=1).argmax()+505
    X=[(i+j)/2 for i,j in runs((a[yb+4:yb+23,:]<150).any(axis=0),6)]
    Y=[(i+j)/2+40 for i,j in runs((a[40:yb,xl-38:xl-4]<150).any(axis=1),2)]
    xmax=5 if n in ("2a","3a","3b") else 4
    require(len(X)==(5 if xmax==5 else 7),"Horizontal labels")
    x=np.linspace(1.,xmax,len(X))
    y0={"2a":1,"2b":1.5,"2c":1,"3a":1.5,"3b":.75,"3c":.4}[n]
    require(len(Y)==dict(zip(PANELS,(5,7,6,6,4,5)))[n],"Vertical labels")
    y=y0-np.arange(len(Y))*(.2 if n=="3c" else .5)
    ax,bx=np.polyfit(x,X,1)
    ay,by=np.polyfit(y,Y,1)
    loc=[(i+j)/2 for i,j in runs((a[:520]<180).sum(axis=1)>250)]
    rx,ry=max(abs(X-(x*ax+bx))),max(abs(Y-(y*ay+by)))
    require(rx<2 and ry<2 and len(loc)==3,"Axis residual or guide count")
    return ax,bx,ay,by,loc,rx,ry


def read(a,n,th=201):
    ax,bx,ay,by,lines,rx,ry=calibration(a,n)
    out=[]
    for l,r,b,e in boxes(a,n,th):
        touch=any(b<=q+2 and e>=q-2 for q in lines)
        x=((l+r)/2-bx)/ax
        d=((b+e)/2-by)/ay
        out.append([x,d,x+d/2,x-d/2,touch])
    guides=[(y-by)/ay for y in lines]
    check={"visible":len(out),"tick_residual_px":[round(float(rx),3),round(float(ry),3)],
           "guide_values":[round(float(z),4) for z in guides],
           "printed_guides":LEGEND[n],
           "guide_center_offset_px":round(float(lines[1]-(lines[0]+lines[2])/2),2)}
    return np.array(out).T,ax,-ay,check
