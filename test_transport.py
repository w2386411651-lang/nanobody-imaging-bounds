"""Synthetic exhaustive checks, plus an optional independent source audit."""
import itertools as it
import os
import unittest
from fractions import Fraction as F

from read_pecan import get_sources, read_all, runs
from transport import (assignments, at_target, corners, exceedance_bound, interval95,
                       rates, reference)


def brute(p,n,budget):
    # The decision set changes only at observed scores, plus the empty set.
    return max([0]+[sum(a>=c for a in p) for c in set(p+n)
                    if sum(b>=c for b in n)<=budget])


class TestTransfer(unittest.TestCase):
    def test_exhaustive_ties(self):
        for s in it.product(range(3), repeat=6):
            p,n=s[:3],s[3:]
            for j in range(4):
                best=brute(p,n,j)
                self.assertEqual(exceedance_bound(p,n,j),best)
                if j<3:
                    for k in (1,2,3):
                        u,v,g=at_target(p,n,F(k,3),1-F(j,3))
                        self.assertEqual((u,v,g>0),(k,j,best>=k))

    def test_discrete_worlds(self):
        choices=[(0,0),(0,1),(0,2),(1,2),(2,2)]
        for spans in it.product(choices,repeat=4):
            labelled=list(zip([1,1,0,0],spans))
            def stats(p,n):
                v=rates(p,n,F(1))
                return v["auc"],v["sensitivity"],v["specificity"],brute(p,n,1)
            worlds=[stats(w[:2],w[2:]) for w in it.product(
                *(range(a,b+1) for a,b in spans))]
            ends=[stats(p,n) for p,n in corners(labelled,0)]
            self.assertEqual(ends,[tuple(map(f,zip(*worlds))) for f in (min,max)])

    def test_equality(self):
        self.assertEqual(rates([2,3],[2],2)["fp"],1)
        self.assertEqual(rates([2,3],[2],2,True)["fp"],0)
        self.assertEqual(exceedance_bound([2,3],[2],0),1)
        self.assertEqual(rates([2,3],[2],2)["auc"],F(3,4))

    def test_different_assays(self):
        g={0:(0,),2:(1,0),55:(1,None)}
        values={0:[(1,1)],2:[(2,2),(3,3)],55:[(4,4),(5,5)]}
        for a,count,n,p in [("SP263",1,5,4),("22C3_observed",4,4,2),
                             ("22C3_fill1",2,5,3),("22C3_fill0",4,5,2)]:
            parts=list(assignments(g,values,a))
            self.assertEqual(len(parts),count)
            for pairs in parts:
                self.assertEqual((len(pairs),sum(y for y,_ in pairs)),(n,p))

    def test_binomial(self):
        self.assertEqual(interval95(6,10),[.262378,.878448])
        self.assertEqual(interval95(4,4),[round(.025**.25,6),1.0])
        self.assertEqual(interval95(0,4),[0.0,round(1-.025**.25,6)])

    def test_chord_breaks(self):
        self.assertEqual(runs([1,0,1,0,0,1],1),[(0,2),(5,5)])
        self.assertEqual(runs([0,1,1,0,1]),[(1,2),(4,4)])

    @unittest.skipUnless(os.environ.get("NM01_INPUTS"),"Optional local source check")
    def test_direct_scans(self):
        # Independent sweep at every observed score. Also expand the independent
        # vertical error to ten pixels and vary the image mask and left chord.
        data=get_sources(os.environ["NM01_INPUTS"])
        for edge,chroma in it.product([11,12],[60,72,84]):
            rows,groups,panels=read_all(data,edge=edge,chroma=chroma)
            coords,scale=panels["2a"]
            self.assertEqual(reference(rows,False)[1][0],(F(3,4),F(1)))
            self.assertEqual(reference(rows,False)[0]["completed_minimum"],(F(6,11),F(4,5)))
            for a in ("SP263","22C3_observed","22C3_fill0","22C3_fill1"):
                for part in assignments(groups,coords,a):
                    for p,n in corners(part,10*scale):
                        self.assertLessEqual(brute(p,n,1),4)
                        self.assertLess(F(brute(p,n,1),len(p)),F(6,11))
                        self.assertLess(F(brute(p,n,0),len(p)),F(3,4))
                    for p,n in corners(part,0):
                        s=rates(p,n,F("3.31"))
                        self.assertEqual((s["tp"],s["fp"]),(4,1))
                        if a in ("22C3_observed","22C3_fill0"):
                            self.assertEqual(s["sensitivity"],F(1,2))
                            self.assertGreater(s["specificity"],F(3,4))
                    if a=="SP263":
                        for p,n in corners(part,F(5,2)*scale):
                            s=rates(p,n)
                            self.assertEqual((s["tp"],s["fp"],s["tn"],s["fn"]),(6,2,3,4))


if __name__=="__main__":
    unittest.main()
