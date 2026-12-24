"""Render the bilingual reader summary from aggregate lower bounds."""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def render(o,zh):
    def loc(en,cn):
        return cn if zh else en
    title=loc("Equal list sizes can still select different scans","选取数量相同，入选的影像仍有差别")
    desc=loc("For each k from 1 to 16, at least one reader pair disagrees even with 10 px tolerance.",
             "选取数量从 1 到 16，允许十像素误差，仍至少有一对读者的入选名单不同。")
    colors=["#e7edef","#bce3d9","#6dc4b0","#087a6f","#04534e"]
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="525" viewBox="0 0 1060 525" role="img" aria-labelledby="t d">',
         f'<title id="t">{title}</title><desc id="d">{desc}</desc>',
         '<rect width="1060" height="525" rx="15" fill="#f7f9fa"/>',
         '<g font-family="Arial, Microsoft YaHei, sans-serif" fill="#173445">']
    def text(x,y,s,size=17,bold=False,anchor="start",fill="#173445"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{anchor}" fill="{fill}">{s}</text>')
    text(31,44,title,29,True)
    text(31,79,loc("Each cell is the minimum number of scans to replace in one list to match the other.",
                   "每格表示要让两份名单相同，至少需要在其中一份名单上替换几次影像。"),19)
    text(31,124,loc("List size","入选数"),16,True)
    for i in range(24):
        text(200+35*i,124,str(i+1),16,True,"middle")
    for j,(label,r) in enumerate([("ordinary","3.5"),("wide","7"),("extra","10")]):
        y=138+j*90
        text(31,y+39,r+" px",17,True)
        for p,panel in enumerate(("2b","2c")):
            t=y+36*p
            text(123,t+22,["A / C","B / C"][p],16,True)
            a=o["segmentation_envelope"][label]["lower_swaps"][panel]
            b=o["window_check"][r][panel]
            for i,(u,v) in enumerate(zip(a,b)):
                k=min(u,v)
                svg.append(f'<rect x="{184+35*i}" y="{t}" width="32" height="32" rx="4" fill="{colors[k]}"/>')
                text(200+35*i,t+22,str(k),17,True,"middle",
                     "#ffffff" if k>=3 else ("#647681" if not k else "#103f40"))
    svg.append('<path d="M31 411 H1028" stroke="#c9d4d8"/>')
    text(31,445,desc,18,True)
    text(31,477,loc("Zero means identical sets were not ruled out. Use the smaller bound from two reading methods.",
                    "零表示无法排除名单相同的可能。两种读图方法取较小下界，横线旁另加纵向容差。"),16)
    text(31,504,loc("Hughes et al. 2023, Fig. 2b–c   /   NM-01 primary T:BP   /   25 scans in 14 participants",
                    "数据来自 Hughes 等（2023）图 2b、2c  ·  NM-01 原发瘤 T:BP  ·  14 人共 25 次影像"),15,False,"start","#486471")
    return "\n".join(svg+["</g></svg>",""])


if __name__=="__main__":
    out=json.loads((ROOT/"reader_bounds.json").read_text(encoding="utf-8"))
    for zh,name in [(True,"readers.zh-CN.svg"),(False,"readers.svg")]:
        (ROOT/name).write_text(render(out,zh),encoding="utf-8",newline="\n")
