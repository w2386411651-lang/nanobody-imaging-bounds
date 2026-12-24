"""Aggregate threshold audit. See TRANSPORT.md for the estimand and limitations."""
import argparse
from fractions import Fraction as F
from itertools import product, permutations
import json
from math import ceil, comb
from pathlib import Path
from statistics import correlation

import audit
from read_pecan import get_sources, read_all, require

CUT = F("2.32")


def span(values):
    v = list(values)
    return [min(v), max(v)]


def exceedance_bound(positives, negatives, fp_budget):
    """Best TP count for scores >= a single cut, with ties inseparable."""
    if not (positives and negatives and 0 <= fp_budget <= len(negatives)):
        raise ValueError("Need two classes and a feasible false-positive budget")
    if fp_budget == len(negatives):
        return len(positives)
    blocker = sorted(negatives, reverse=True)[fp_budget]
    return sum(x > blocker for x in positives)


def at_target(pos, neg, sensitivity, specificity):
    """Return required TP, allowed FP, and minimum signed gap to clear.

    A strictly positive gap means feasible. This function takes point scores,
    e.g. one favorable or unfavorable corner of an uncertainty box.
    """
    k = ceil(sensitivity*len(pos))
    j = len(neg) - ceil(specificity*len(neg))
    if k==0 or j==len(neg):
        raise ValueError("Both requested rates must be positive")
    gap = sorted(pos,reverse=True)[k-1] - sorted(neg,reverse=True)[j]
    require((gap>0)==(exceedance_bound(pos,neg,j)>=k), "Order check failed")
    return k,j,gap


def rates(pos,neg,cut=CUT,strict=False):
    pred = (lambda x:x>cut) if strict else (lambda x:x>=cut)
    tp,fp = sum(map(pred,pos)),sum(map(pred,neg))
    tn,fn = len(neg)-fp,len(pos)-tp
    se,sp = F(tp,len(pos)),F(tn,len(neg))
    auc = F(sum((a>b)*2+(a==b) for a in pos for b in neg),2*len(pos)*len(neg))
    return dict(tp=tp,fp=fp,tn=tn,fn=fn,sensitivity=se,specificity=sp,
                balanced_accuracy=(se+sp)/2,auc=auc,
                tp_no_fp=exceedance_bound(pos,neg,0),
                tp_one_fp=exceedance_bound(pos,neg,1))


def interval95(k,n):
    """Two-sided equal-tailed binomial interval. Sampling model only."""
    def lower(x):
        if not x:
            return 0.
        lo,hi=0.,1.
        for _ in range(60):
            p=(lo+hi)/2
            tail=sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(x,n+1))
            if tail<.025:
                lo=p
            else:
                hi=p
        return (lo+hi)/2
    return [round(lower(k),6),round(1-lower(n-k),6)]


def reference(rows,inclusive):
    known = [(int(t>=1 if inclusive else t>1), F(s)) for t,*_,s in rows if t is not None]
    missing = [F(s) for t,*_,s in rows if t is None]
    # No Shanghai threshold crossing from either equality or print precision.
    require(all(not (audit.cell(s)[0]<=CUT<=audit.cell(s)[1]) for *_,s in rows),
            "Need an interval analysis at 2.32 for the Shanghai entries")
    def classify(pairs):
        return rates([s for y,s in pairs if y],[s for y,s in pairs if not y])
    base=classify(known)
    trials=[classify(known+list(zip(bits,missing)))
            for bits in product((0,1), repeat=len(missing))]
    targets=[(t["sensitivity"],t["specificity"]) for t in trials]
    lowest=tuple(map(min,zip(*targets)))
    require(lowest in targets, "Joint minimum is unattainable")
    fixed=(base["sensitivity"],base["specificity"])
    return dict(known=base,completions=len(trials),completed_minimum=lowest,
                completed_maximum=tuple(map(max,zip(*targets))),
                missing_above=sum(x>CUT for x in missing),
                n_at_joint_minimum=targets.count(lowest)),(fixed,targets)


def assignments(groups,coords,assay):
    """Enumerate within-score permutations. No linking between panels."""
    columns=[]
    for x,labels in groups.items():
        if assay=="SP263":
            options=[(int(x>1),)*len(labels)]
        else:
            fill={"22C3_observed":None,"22C3_fill0":0,"22C3_fill1":1}[assay]
            values=[fill if y is None else y for y in labels]
            options=set(permutations(values))
        columns.append([list(zip(alt,coords[x],strict=True)) for alt in options])
    for parts in product(*columns):
        yield [row for part in parts for row in part if row[0] is not None]


def corners(rows,delta):
    """Moving every positive up and negative down optimizes all monotone goals."""
    for favorable in (False,True):
        pos,neg = [],[]
        for y,(lo,hi) in rows:
            value=hi+delta if bool(y)==favorable else lo-delta
            (pos if y else neg).append(value)
        yield pos,neg


def summarize(parts,delta,refs,tick_error=0):
    worlds=[corner for rows in parts for corner in corners(rows,delta)]
    # Common tick calibration does not change pair order. Include it as
    # additional independent uncertainty only for the fixed cut.
    fixed_worlds=[c for rows in parts for c in corners(rows,delta+tick_error)]
    scores=[rates(p,n) for p,n in fixed_worlds]
    p,n=map(len,worlds[0])
    result={k:span(z[k] for z in scores) for k in scores[0]}
    rank_scores=[rates(p,n) for p,n in worlds]
    for key in ("auc","tp_no_fp","tp_one_fp"):
        result[key]=span(z[key] for z in rank_scores)
    for rate,key,total in [("sensitivity","tp",p),("specificity","tn",n)]:
        lo,hi=result[key]
        result[rate+"_binomial_envelope"]=[interval95(lo,total)[0],interval95(hi,total)[1]]
    strict=[rates(pp,nn,strict=True) for pp,nn in fixed_worlds]
    result["strict_cut_tp_fp"]=[span(z[k] for z in strict) for k in ["tp","fp"]]
    result["n_pos_neg"]=[p,n]
    result["assignments"]=len(parts)
    for definition,(base,targets) in refs.items():
        fixed=[at_target(pp,nn,*base)[2] for pp,nn in worlds]
        lowest=tuple(map(min,zip(*targets)))
        k,j=at_target(*worlds[0],*lowest)[:2]
        gaps=[at_target(pp,nn,*lowest)[2] for pp,nn in worlds]
        # Every completion is compared as a pair, never by mixing optima.
        possible=sum(any(at_target(pp,nn,*target)[2]>0 for pp,nn in worlds)
                     for target in targets)
        guaranteed=sum(all(at_target(pp,nn,*target)[2]>0 for pp,nn in worlds)
                       for target in targets)
        require((possible>0)==(max(gaps)>0), "Joint minimum check")
        result[definition]=dict(known_target_possible=max(fixed)>0,
            easiest_required_tp=k,easiest_allowed_fp=j,
            easiest_gap=[round(float(v),6) for v in span(gaps)],
            possible_shanghai_completions=possible,
            guaranteed_shanghai_completions=guaranteed)
    return result


def check_pearson(coords):
    """Checks compatibility, never resolves ambiguous labels from a correlation."""
    fixed=[(x,float(lo)) for x,v in coords.items() for lo,hi in v if lo==hi]
    hidden=[(x,lo,hi) for x,v in coords.items() for lo,hi in v if lo!=hi]
    if hidden:
        # Existence check only. Place both unresolved markers at the midpoint
        # of the visible lower cluster. No estimation uses this placement.
        fixed_scores=sorted(y for x,y in fixed if x==0)
        middle=sum(fixed_scores[:2])/2
        require(all(lo<=middle<=hi and x==0 for x,lo,hi in hidden), "Hidden range")
        fixed.extend((0,middle) for _ in hidden)
    return round(correlation(*zip(*fixed)),5)


def evaluate(data,**kwargs):
    rows,groups,panels=read_all(data,**kwargs)
    out={"Shanghai":{}}
    refs={}
    for key,inclusive in [("gt1",False),("ge1",True)]:
        out["Shanghai"][key],refs[key]=reference(rows,inclusive)
    for name,(coords,scale) in panels.items():
        r=check_pearson(coords)
        require(abs(r-{"2a":.45,"2b":.30}[name])<.01, "Check Figure 2 calibration")
        out[name]={"pearson_check_only":r,"unresolved":sum(a!=b for v in coords.values()
                  for a,b in v),"units_per_pixel":round(float(scale),7)}
        for err,pixels in [("reading",F(3,2)),("stress",F(9))]:
            out[name][err]={assay:summarize(list(assignments(groups,coords,assay)),
                                            pixels*scale,refs,tick_error=scale)
                            for assay in ("SP263","22C3_observed","22C3_fill0","22C3_fill1")}
    return json.loads(json.dumps(out,default=str))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    choice=parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--download",action="store_true",help="Read three pinned open sources")
    choice.add_argument("--inputs",type=Path,help="Directory with the three cached files")
    args=parser.parse_args()
    summary=evaluate(get_sources(args.inputs))
    expected=json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    require(summary==expected,"Results changed. Check pinned sources and extraction environment.")
    for panel in ("2a","2b"):
        b=summary[panel]["reading"]["SP263"]
        print(panel,"TP,FP,TN,FN ranges:",*(b[k] for k in ("tp","fp","tn","fn")))
    print("PASS: aggregate audit reproduced. No participant data saved.")
