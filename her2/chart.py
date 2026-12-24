"""Draw the two aggregate figures. No figure from the article is redistributed."""
import json
from pathlib import Path
from html import escape
ROOT=Path(__file__).resolve().parent

def render(o,zh):
    def tr(en,cn):return cn if zh else en
    a=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="604" viewBox="0 0 1040 604" role="img" aria-labelledby="title desc">',
       '<title id="title">'+tr('Persistent within-person HER2 PET uptake differences','HER2 PET 复扫后的病灶间摄取差异')+'</title>',
       '<desc id="desc">'+tr('Seven large initial gaps remained. Evidence for the same pair depends on coverage.','七人的大差距都持续。是否为同一对病灶，取决于资料覆盖。')+'</desc>',
       '<rect width="1040" height="604" fill="#f6f8f8"/>',
       '<g font-family="Arial, Microsoft YaHei, sans-serif" fill="#183e49">']
    def text(x,y,v,size=17,weight=400,color='#183e49',anchor='start'):
        a.append(f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}">{escape(v)}</text>')
    def line(y):
        a.append(f'<path d="M37 {y}H1000" stroke="#c6d6d8"/>')
    text(38,41,'HER2   /   PET       ·       '+tr('REPEAT SCANS','重复扫描'),16,700,'#0b756b')
    text(38,86,tr('Did a large gap between lesions persist?','两处病灶之间的大差距，复扫后还在吗？'),32,700)
    text(38,122,tr('14 people with both scans tabulated. A large gap means a difference in SUVpeak above 3 g/mL.',
                  '14 人有两次完整的最高值和最低值。按原研究的探索性定义，SUVpeak 相差超过 3 g/mL 记为大差距。'),18)
    line(149)
    text(38,181,tr('Evidence for the seven people with a large initial gap','初扫有大差距的 7 人'),21,700)
    text(996,181,tr('Minimum count','保守人数下界'),16,700,'#45707b','end')
    initial=o['table']['0.05']['strict'][0][3]
    supported=min(z['shared']['either'] for z in o['plot'] if z['extra_px']==4)
    facts=[
      (initial,tr('Person still has a large gap','同一人仍有大差距'),tr('From Table 1. The two lesions can differ between scans.','仅依据表 1，两次可以是不同的病灶对。')),
      (o['no_plot_same_unordered_pair'],tr('Same pair, either direction','同一对病灶，高低可对调'),tr('Ranges alone, assuming the same lesions were measured twice.','只用极差，假设两次测量同一组病灶。')),
      (supported,tr('Same pair, same direction','同一对病灶，高低方向不变'),tr('Also assume all relevant lesions are covered by the plot.','再假设图 2 按指定误差覆盖相关病灶，两次相减方向如补表 1。')),
      (supported-1,tr('Same pair, same direction','同一对病灶，高低方向不变'),tr('Allow one lesion to fall outside every plotted interval.','放宽上一个假设，允许一个病灶完全落在所有读图区间以外。'))]
    for j,(n,title,body) in enumerate(facts):
        y=224+j*77
        text(38,y,title,20,700)
        text(38,y+27,body,16,400,'#42616b')
        for i in range(7):
            fill=('#1b5369' if j==0 else '#097b6c') if i<n else '#dfE7e9'
            a.append(f'<rect x="{678+i*34}" y="{y-9}" width="28" height="28" rx="4" fill="{fill}"/>')
        text(995,y+14,str(n)+' / 7',22,700,anchor='end')
    line(509)
    text(38,539,tr('Assumptions change across rows. The bars count people, with no identifiers or lesion labels.',
        '各行的证据和假设不同，方格只表示人数。图中差异不能证明病灶的 HER2 表达不同。'),16)
    text(38,574,tr('Gondry et al. 2024, Table 1 and Fig. 2   /   0.05 g/mL rounding   /   4 px extra margin   /   Exploratory',
        '来源为 Gondry 等（2024）表 1 和图 2   ·   表值容差 ±0.05 g/mL   ·   图上每侧另加 4 像素   ·   探索性复算'),15,400,'#506c76')
    return '\n'.join(a+['</g></svg>',''])

if __name__=='__main__':
    o=json.loads((ROOT/'summary.json').read_text(encoding='utf8'))
    for name,zh in [('repeat.svg',False),('repeat.zh-CN.svg',True)]:
        (ROOT/name).write_text(render(o,zh),encoding='utf8',newline='\n')
