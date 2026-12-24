"""Recompute patient-level and conditional pair-level aggregate bounds."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
from xml.etree import ElementTree as ET
from source import inputs,table,supplement,require,ROOT
from tables import analyze,gaps
from persistence import plot

def crosscheck(raw,rows):
    raw_values=supplement(raw)
    tags=supplement(raw,True)
    xml=ET.fromstring(raw['PMC10858381.xml'])
    main={int(r[0].text):[''.join(c.itertext())[-1] for c in list(r)[7:9]]
          for r in xml.findall('.//table-wrap')[0].findall('.//tbody/tr')}
    selected={i for i,(m,l,h) in rows.items() if l and h and h[0]-l[0]>30}
    require(selected==set(raw_values),'High-group coverage')
    lo=hi=mean=site_l=site_h=all_numeric=all_ok=0
    max_diff=0
    for i in selected:
        v=[Fraction(x)*10 for x in raw_values[i]]
        m,l,h=[x[0] for x in rows[i]]
        dif=abs(sum(v)/len(v)-m)
        max_diff=max(max_diff,dif)
        a,b,c=min(v)==l,max(v)==h,dif<=Fraction(1,2)
        u,w=[x.replace('ϯ','†').replace('$','§') for x in
             (tags[i][v.index(min(v))],tags[i][v.index(max(v))])]
        d,f=u==main[i][0],w==main[i][1]
        lo+=a
        hi+=b
        mean+=c
        site_l+=d
        site_h+=f
        all_numeric+=int(a and b and c)
        all_ok+=int(a and b and c and d and f)
    return dict(n=len(selected),low_exact=lo,high_exact=hi,
                averages_within_half_unit=mean,largest_mean_difference=float(max_diff/10),
                low_site=site_l,high_site=site_h,numeric=all_numeric,numeric_and_site=all_ok)

def lower(rows):
    # In units of 0.05, with each extreme perturbed by 0.05.
    z=[(max(a,b)-2,min(a,b)-2) for a,b in gaps(rows) if a>60]
    return sum(a>3*60 and b>2*60 for a,b in z)

def compute(raw):
    rows=table(raw)
    return dict(table=analyze(rows),supplement=crosscheck(raw,rows) if 'supp2024.pdf' in raw else None,
                no_plot_same_unordered_pair=lower(rows),plot=plot(raw,rows))

def brief(out):
    print('Table counts:',out['table']['rows'])
    print('Strict >3 after rounding [00,01,10,11]:',out['table']['0.05']['strict'])
    print('Same unordered pair, ranges alone:',out['no_plot_same_unordered_pair'])
    print('Supplement:',out['supplement'])
    for r in (2,4,6,8,10):
        scenarios=[z for z in out['plot'] if z['extra_px']==r]
        print('Added pixels',r,'min over masks and rounding scenarios',
              {k:min(z[k]['either'] for z in scenarios) for k in ['independent','shared']})

if __name__=='__main__':
    p=argparse.ArgumentParser()
    choose=p.add_mutually_exclusive_group(required=True)
    choose.add_argument('--download',action='store_true')
    choose.add_argument('--inputs',type=Path)
    args=p.parse_args()
    data=compute(inputs(args.inputs,include_supplement=not args.download))
    expected=json.loads((ROOT/'summary.json').read_text(encoding='utf8'))
    if args.download:
        print('Core analysis. To include Supplemental Table 4 use --inputs with three source files.')
        expected['supplement']=None
    require(data==expected,'Results differ from archived output')
    brief(data)
    print('PASS. Aggregate results match the archive.')
