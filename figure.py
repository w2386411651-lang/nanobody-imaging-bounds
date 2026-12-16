"""Render aggregate endpoints as an accessible SVG using only the standard library."""
import json
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parent


def render(results):
    data = results["gt1"]
    rows = [
        ("ref2", "Blood pool − lung", "2 h"),
        ("ref1", "Blood pool − lung", "1 h"),
        ("dTBP", "2 h − 1 h", "Blood pool"),
        ("dTL", "2 h − 1 h", "Lung"),
    ]
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="416" '
           'viewBox="0 0 1040 416" role="img" aria-labelledby="title desc">',
           '<title id="title">Which paired AUC differences keep their sign?</title>',
           '<desc id="desc">With missing labels and rounding, blood pool minus lung is '
           'positive at two hours. Later minus earlier is negative for lung. '
           'The other two comparisons cross zero.</desc>',
           '<rect width="1040" height="416" fill="#f9faf8"/>',
           '<g font-family="Arial, sans-serif" fill="#132d35">',
           '<text x="30" y="38" font-size="25" font-weight="bold">'
           'Which AUC differences keep their sign?</text>',
           '<text x="30" y="67" font-size="16" fill="#46606a">'
           'NM-01   /   16 rows   /   4 unknown labels   /   PD-L1 above 1%</text>',
           '<rect x="20" y="113" width="1000" height="55" rx="7" fill="#e0f3ee"/>']

    def px(value):
        return 490 + float(value) * 1120

    for tick in (-0.1, 0, 0.1, 0.2, 0.3):
        x = px(tick)
        c = "#45606b" if tick == 0 else "#d7e1e2"
        label = f"{tick:+.1f}" if tick else "0"
        svg.append(f'<path d="M{x} 109V348" stroke="{c}" stroke-width="1.5"/>')
        svg.append(f'<text x="{x}" y="100" text-anchor="middle" font-size="15">{label}</text>')

    for j, (key, label, scope) in enumerate(rows):
        y = 140 + 60 * j
        lo, hi = map(Fraction, data[key]["rounding"])
        x1, x2 = px(lo), px(hi)
        color = "#007466" if lo > 0 else "#984714" if hi < 0 else "#506479"
        svg += [
            f'<text x="31" y="{y+6}" font-size="18" font-weight="bold">{label}</text>',
            f'<text x="209" y="{y+6}" font-size="17" fill="#455f65">{scope}</text>',
            f'<path d="M{x1:.2f} {y}H{x2:.2f}" stroke="{color}" stroke-width="5"/>',
        ]
        for x, value in [(x1, lo), (x2, hi)]:
            svg.append(f'<circle cx="{x:.2f}" cy="{y}" r="6" fill="{color}"/>')
            svg.append(f'<text x="{x:.2f}" y="{y-12}" text-anchor="middle" font-size="16" '
                       f'font-weight="bold" fill="{color}">{float(value):+.3f}</text>')
    svg += ['<path d="M30 363H1010" stroke="#cad8d9"/>',
            '<text x="30" y="392" font-size="16" fill="#455f65">'
            'Lines connect attainable extrema under shared labels and rounding. '
            'They do not measure sampling uncertainty.</text>', '</g>', '</svg>']
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    data = json.loads((BASE / "results.json").read_text(encoding="utf8"))
    (BASE / "bounds.svg").write_text(render(data), encoding="utf8", newline="\n")
