"""Read only measurement columns. No subject records are written."""
import hashlib
import re
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parent
PINS={
 'Belgium2024.pdf':'ac1ac0191b5d878dfc2ae5102470a18889745b8807f59dd6ac3eda803b9b8db8',
 'PMC10858381.xml':'46f5f17a873a3ac410ac9cef208fa23d433f11e377eb9af9ec53fb0d1a5b4415',
 'supp2024.pdf':'a3cb6205ed67a00226996ad5d52ced901fbb7b72dc5fafdcc64ffb547a693e3b'}
BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC10858381.1/PMC10858381.1.'
URL={'Belgium2024.pdf':BASE+'pdf','PMC10858381.xml':BASE+'xml',
     'supp2024.pdf':'https://jnm.snmjournals.org/highwire/filestream/117322/field_highwire_adjunct_files/0/266254_Supplemental_Data.pdf'}

def require(b,why):
    if not b:raise ValueError(why)

def inputs(folder=None,include_supplement=True):
    from urllib.request import urlopen
    out={}
    for k,h in PINS.items():
        if k=='supp2024.pdf' and not include_supplement:continue
        if folder is None:
            with urlopen(URL[k],timeout=90) as fd:data=fd.read()
        else:data=(Path(folder)/k).read_bytes()
        require(hashlib.sha256(data).hexdigest()==h,'Source changed: '+k)
        out[k]=data
    return out

def table(raw):
    xml=ET.fromstring(raw['PMC10858381.xml'])
    require(xml.findtext(".//article-id[@pub-id-type='doi']")=='10.2967/jnumed.123.266254','DOI')
    t=xml.findall('.//table-wrap')[0]
    title=''.join(t.find('.//thead').itertext())
    require(all(x in title for x in ('Lowest','Highest','Mean','PET1/PET2')),'Columns')
    def parse(c):
        s=''.join(c.itertext())
        if s=='—':return ()
        values=re.findall(r'\d+\.\d',s)
        require(len(values)==s.count('/')+1,'Scale')
        return tuple(int(v.replace('.','')) for v in values)
    rows={}
    for r in t.findall('.//tbody/tr'):
        require(len(r)==9,'Table width')
        rows[int(r[0].text)]=tuple(parse(c) for c in list(r)[6:9])
    require(len(rows)==20,'Participants')
    return rows

def supplement(raw,labels=False):
    import pdfplumber
    from io import BytesIO
    with pdfplumber.open(BytesIO(raw['supp2024.pdf'])) as f:
        page=f.pages[11]
        words=page.extract_words()
        heads=[w for w in words if w['text']=='Lesion' and 110<w['top']<130]
        ids=[w for w in words if 130<w['top']<230 and re.fullmatch('P[0-9]+',w['text'])]
        require(len(heads)==10 and len(ids)==7,'Supplement headers')
        out={}
        for tag in ids:
            nums=sorted([w for w in words if abs(w['top']-tag['top'])<3
                         and heads[0]['x0']-1<=w['x0']<heads[5]['x0']-1],key=lambda w:w['x0'])
            out[int(tag['text'][1:])]=[v['text'][-1] if labels else re.fullmatch(r'([0-9]+(?:[.,][0-9])?)[*ϯ‡$ǁ¶#]',v['text'])[1].replace(',','.') for v in nums]
        require(sum(map(len,out.values()))==21,'Supplement count')
    return out

def figure(raw,gray=110):
    import pdfplumber
    import numpy as np
    from io import BytesIO
    from PIL import Image
    with pdfplumber.open(BytesIO(raw['Belgium2024.pdf'])) as f:
        im=f.pages[4].images[0]
        require(im['srcsize']==(634,381),'Figure resolution')
        a=np.array(Image.open(BytesIO(im['stream'].get_data())).convert('L'))
    # Linear fits through printed label centers, including all five horizontal labels.
    def groups(v,gap):
        k=np.where(v)[0]
        return [(z[0]+z[-1])/2 for z in np.split(k,np.where(np.diff(k)>gap+1)[0]+1) if len(z)]
    x=groups((a[333:347,:]<130).any(0),6)
    y=groups((a[:321,25:52]<130).any(1),3)
    require((len(x),len(y))==(5,7),'Axis labels')
    dx,x0=np.polyfit(np.arange(0,21,5),x,1)
    dy,y0=np.polyfit(np.arange(30,-31,-10),y,1)
    errors=[max(abs(np.array(x)-x0-np.arange(0,21,5)*dx)),
            max(abs(np.array(y)-y0-np.arange(30,-31,-10)*dy))]
    require(max(errors)<1.5,'Calibration')
    # Keep a touching component as a box. Do not try to identify its members.
    m=a[:319,73:610]<gray
    m[m.sum(1)>200,:]=False
    active=set(zip(*np.nonzero(m)))
    parts=[]
    while active:
        q=[active.pop()]
        for r,c in q:
            for i in (-1,0,1):
                for j in (-1,0,1):
                    if (r+i,c+j) in active:
                        active.remove((r+i,c+j))
                        q.append((r+i,c+j))
        if len(q)>5:
            rr,cc=np.array(q).T
            parts.append((int(cc.min()+73),int(cc.max()+73),int(rr.min()),int(rr.max()),len(q)))
    require(len(parts)==38,'Component count')
    return sorted(parts),tuple(map(float,(dx,x0,dy,y0,*errors)))
