"""Verify the published NM-01 table analysis. Only aggregate results are printed."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

import ordinal
from paired_auc import interval_bounds, paired_bounds

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6735283.1/PMC6735283.1.xml"
SHA256 = "d1446b996e710f3dee9f8d00ea1ea54e537bd68c713bc76d8f80f122b1b7a487"
BASE = Path(__file__).resolve().parent


def read_tables(raw):
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("XML digest mismatch. Check the article version before proceeding.")
    article = ET.fromstring(raw)

    def table(tag):
        node = article.find(f".//table-wrap[@id='{tag}']")
        return [["".join(c.itertext()).strip() for c in row] for row in node.findall(".//tr")]

    t, s = table("tbl1"), table("tbl3")
    headers = [f"SPECT T:{ref} ratio {h} h" for ref in ("L", "BP") for h in (1, 2)]
    if not (t[0][1] == s[0][0] == "Patient no." and t[0][7] == "PD-L1 expression (%)"
            and s[0][3:7] == headers):
        raise ValueError("Unexpected table header")
    tissue = {r[1]: None if r[7] == "NA" else int(r[7]) for r in t[1:]}
    primary = [(r[0], r[3:7]) for r in s[1:] if r[0].isdigit()]
    scores = dict(primary)
    if not (len(tissue) == len(t) - 1 == len(primary) == len(scores) == 16
            and tissue.keys() == scores.keys() and list(tissue.values()).count(None) == 4):
        raise ValueError("Table key, size or missing-count mismatch")
    return [(tissue[k], *scores[k]) for k in tissue]


def cell(s):
    """Preserve trailing zeros when translating displayed precision."""
    radius = F(1, 2 * 10 ** len(s.split(".")[1]))
    return F(s) - radius, F(s) + radius


def bounds(a, b, y):
    fixed = paired_bounds(a, b, y)
    exact = interval_bounds([(s, s) for s in a], [(s, s) for s in b], y)
    if fixed != exact:
        raise ArithmeticError("Midranks disagree with direct enumeration")
    rounded = interval_bounds(list(map(cell, a)), list(map(cell, b)), y)
    if not rounded[0] <= fixed[0] <= fixed[1] <= rounded[1]:
        raise ArithmeticError("Rounding bounds must include printed bounds")
    known = [i for i, t in enumerate(y) if t is not None]
    measured = paired_bounds(*[[v[i] for i in known] for v in (a, b, y)])[0]
    return dict(measured=str(measured), printed=list(map(str, fixed)),
                rounding=list(map(str, rounded)))


def sensitivity(a, b, y, flip):
    trials = []
    for i, t in enumerate(y):
        if flip:
            if t is None:
                continue
            labels = list(y)
            labels[i] = 1 - t
            trials.append(interval_bounds(a, b, labels))
        else:
            trials.append(interval_bounds(*(v[:i] + v[i+1:] for v in (a, b, y))))
    return dict(n=len(trials), positive=sum(lo > 0 for lo, _ in trials),
                bounds=[str(min(lo for lo, _ in trials)), str(max(hi for _, hi in trials))])


def evaluate(rows):
    ordinal._selftest()
    tissue, lung1, lung2, blood1, blood2 = zip(*rows)
    result = dict(n=len(tissue), missing=tissue.count(None))
    for key, inclusive in [("gt1", False), ("ge1", True)]:
        y = [None if t is None else int(t >= 1 if inclusive else t > 1) for t in tissue]
        pairs = {"ref2": (blood2, lung2), "ref1": (blood1, lung1),
                 "dTBP": (blood2, blood1), "dTL": (lung2, lung1)}
        group = {name: bounds(a, b, y) for name, (a, b) in pairs.items()}
        # A constant second score has AUC 1/2 under every valid completion.
        for name, column in [("TBP2", blood2), ("TL2", lung2)]:
            base = bounds(column, ["0.0"] * len(y), y)
            group[name] = dict(measured=str(F(base["measured"]) + F(1, 2)),
                               printed=[str(F(x) + F(1, 2)) for x in base["printed"]])
        group["unpaired_lower"] = str(F(group["TBP2"]["printed"][0])
                                      - F(group["TL2"]["printed"][1]))
        a, b = [list(map(cell, v)) for v in (blood2, lung2)]
        group["drop"] = sensitivity(a, b, y, False)
        group["flip"] = sensitivity(a, b, y, True)
        result[key] = group

    # Retain the earlier time comparison on the original percentage scale.
    original = [(t, F(s), F(u)) for t, s, u in zip(tissue, blood1, blood2)]
    for kind, discrete in [("continuous", False), ("integer", True)]:
        points = ordinal.states(original, integer=discrete)
        change = [F(b-a, 2*n) for n, a, b in points if n]
        result[kind] = dict(states=len(points), printed=[str(min(change)), str(max(change))])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--xml", type=Path, help="Read the specified article XML locally")
    src.add_argument("--download", action="store_true", help="Read the article XML into memory")
    args = parser.parse_args()
    if args.download:
        with urlopen(URL, timeout=30) as stream:
            raw = stream.read(1_000_000)
    else:
        raw = args.xml.read_bytes()
    result = evaluate(read_tables(raw))
    if result != json.loads((BASE / "results.json").read_text(encoding="utf8")):
        raise SystemExit("FAIL: aggregate results differ from results.json")
    print("PASS: article digest, table join, paired AUC and ordinal bounds")
    for name in ("ref2", "ref1", "dTBP", "dTL"):
        print(name, " | ".join(result["gt1"][name]["rounding"]))


if __name__ == "__main__":
    main()
