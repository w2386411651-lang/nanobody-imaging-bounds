"""Read the published chart in memory. Only aggregate results leave the audit.

These geometric rules apply exclusively to the two pinned JPEG streams, not
arbitrary scatter plots. See TRANSPORT.md for visual checks and assumptions.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import audit

S3 = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/"
FILES = {
    "PMC6735283.xml": (audit.URL, audit.SHA256),
    "PMC12081918.pdf": (S3+"PMC12081918.1.pdf",
        "eaf5ddc892e0becc092e792c98a7a5578e88ca8a6c2b5d0c29ab70b6294961f2"),
    "uk.docx": (S3+"41416_2025_2991_MOESM1_ESM.docx",
        "282a71761bedac75d4b1fc858b6e607ca352bcaeb2fe2b4d95fe5930d3fc649e"),
}


def require(ok, desc):
    if not ok:
        raise ValueError(desc)


def get_sources(folder=None):
    data = {}
    for name, (url, digest) in FILES.items():
        if folder is not None:
            raw = (Path(folder)/name).read_bytes()
        else:
            with urlopen(url, timeout=60) as r:
                raw = r.read()
        require(sha256(raw).hexdigest() == digest, "Source version mismatch for "+name)
        data[name] = raw
    return data


def grouped(raw):
    """Keep only the group counts needed to enumerate binary assay ambiguities."""
    w = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(BytesIO(raw)) as doc:
        table, = ET.fromstring(doc.read("word/document.xml")).iter(w+"tbl")
    def fields(row):
        cells = row.findall(w+"tc")
        return [" ".join("".join(t.text or "" for t in c.iter(w+"t")).split())
                for c in cells[9:11]]
    header, *rows = map(fields, table.findall(w+"tr"))
    require(header == [a+" PD-L1 TPS, % (group)" for a in ["SP263", "22C3"]]
            and len(rows) == 15, "Check supplement columns")
    def read(cell):
        if cell == "--":
            return None
        match = re.fullmatch(r"(\d{1,3})\s*\((<1|1-49|≥50)\)", cell)
        require(match, "Unrecognised pathology cell")
        x = int(match[1])
        require(x <= 100 and match[2] == ("<1","1-49","≥50")[(x >= 1)+(x >= 50)],
                "Bin mismatch")
        require(x != 1, "The two 1% conventions now need separate UK labels")
        return x
    groups = defaultdict(list)
    for a,b in rows:
        x,y = read(a),read(b)
        require(x is not None, "Missing SP263 score")
        groups[x].append(None if y is None else int(y>1))
    require(Counter(t for v in groups.values() for t in v)=={1:8,0:6,None:1}
            and (len(groups[0]),len(groups[2]))==(5,2), "Unexpected pathology counts")
    return {k:tuple(sorted(v, key=lambda t:-1 if t is None else t))
            for k,v in sorted(groups.items())}


def runs(bits, fill=0):
    """Inclusive ranges, optionally bridge narrow breaks in a vertical chord."""
    out = []
    for i, value in enumerate(bits):
        if value:
            if out and i-out[-1][1] <= fill+1:
                out[-1] = out[-1][0], i
            else:
                out.append((i,i))
    return out


def mid(run):
    return F(sum(run),2)


def read_panel(img, groups, panel, chroma=72, edge=12):
    """Vertical coordinate intervals in marker pixels, before adding tolerance."""
    from PIL import Image
    im = Image.open(BytesIO(img))
    w,h = im.size
    a = panel=="2a"
    require(im.mode=="CMYK" and im.size==((676,453) if a else (681,457)),
            "Unexpected figure resolution or colour space")
    px = im.load()
    # Inverted CMYK in the original PDF. Grey lines have little chroma.
    def chord(x, fill=0):
        return runs((px[x,y][1]-px[x,y][0] > chroma for y in range(h)),fill)
    yt = [mid(r) for r in runs(px[4,y][3]<160 for y in range(h))]
    xt = [mid(r) for r in runs(px[x,h-12][3]<160 for x in range(w))]
    vmax = 6 if a else 5
    require(len(xt)==21 and len(yt)==(4 if a else 6), "Tick count changed")
    top,bottom = yt[0],yt[-1]
    for ticks in [xt,yt]:
        require(all(abs(t-(ticks[0]+i*(ticks[-1]-ticks[0])/(len(ticks)-1)))<1
                    for i,t in enumerate(ticks)), "Nonlinear axis or tick drift")
    coords = {}
    for x,labels in groups.items():
        col = round(xt[0]+(xt[-1]-xt[0])*x/100)
        if x:
            spans = chord(col,fill=4)
            require(len(spans)==len(labels) and all(14<=hi-lo+1<=20 for lo,hi in spans),
                    "Check isolated positive markers")
            coords[x] = [(mid(r),mid(r)) for r in spans]
        elif a:
            # A left chord distinguishes all five marks in the zero column.
            spans = chord(edge)
            require(len(spans)==5 and all(7<=hi-lo+1<=14 for lo,hi in spans),
                    "Cannot distinguish five negative markers")
            coords[x] = [(mid(r),mid(r)) for r in spans]
        else:
            # Isolated mark plus top and bottom of a tall cluster. Two more
            # marks can lie anywhere between the extreme centers, even if
            # superimposed on the isolated mark. This is an outer bound.
            isolated, cluster = chord(col,fill=4)
            require(15<=isolated[1]-isolated[0]<=19 and 35<=cluster[1]-cluster[0]<=40,
                    "Unexpected negative cluster in 2b")
            first = mid(isolated)
            high,low = cluster[0]+F(17,2),cluster[1]-F(17,2)
            coords[x] = [(first,first),(high,high),(low,low),(first,low),(first,low)]
    require(sum(map(len,coords.values()))==15, "Wrong number of intervals")
    scale = vmax/(bottom-top)
    return {x:[((bottom-hi)*scale,(bottom-lo)*scale) for lo,hi in values]
            for x,values in coords.items()},scale


def read_all(data, **kwargs):
    import pdfplumber
    groups = grouped(data["uk.docx"])
    with pdfplumber.open(BytesIO(data["PMC12081918.pdf"])) as doc:
        images = {i["name"]:i["stream"].get_data() for i in doc.pages[4].images}
    require(set(images)=={"Im8","Im9"}, "Check Figure 2 panel mapping")
    panels = {name: read_panel(images[key],groups,name,**kwargs)
              for key,name in [("Im8","2a"),("Im9","2b")]}
    return audit.read_tables(data["PMC6735283.xml"]),groups,panels
