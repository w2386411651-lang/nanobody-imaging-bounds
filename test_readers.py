"""Synthetic exhaustive checks and an optional pinned article test."""
import json
import os
import unittest
from collections import defaultdict
from itertools import product,combinations,combinations_with_replacement
from pathlib import Path

from reader_bounds import (choices,counts,rank_range,triples,six,matchable,
                           opposite,compute)
from reader_windows import min_swaps,shared


def pair(rows,i,j):
    return (sum(r[i] for r in rows),sum(r[j] for r in rows),
            sum(r[i]*r[j] for r in rows))


class ReaderAudit(unittest.TestCase):
    def test_threshold(self):
        self.assertEqual(counts([2.32],[2.31],[0],1),{(1,0,0)})
        self.assertEqual(counts([2.32],[2.31],[0],1,strict=True),{(0,0,0)})
        self.assertEqual(len(counts([2.32],[2.31],[0],2)),4)
        self.assertEqual(counts([2.32],[2.32],[.1],1),
                         {(0,0,0),(1,0,0),(0,1,0),(1,1,1)})

    def test_binary_tables(self):
        # All multisets of four binary triples, including both unanimous cells.
        known=defaultdict(set)
        for rows in combinations_with_replacement(list(product(range(2),repeat=3)),4):
            k=tuple(pair(rows,i,j) for i,j in [(0,1),(0,2),(1,2)])
            a,b,c=(sum(z) for z in zip(*rows))
            low=rows.count((0,0,0))
            high=rows.count((1,1,1))
            known[k].add((a,b,c,4-low-high,low,high))
        for k,v in known.items():
            self.assertEqual(triples([{t} for t in k],4),v)
        self.assertFalse(triples([{(1,1,1)},{(1,1,1)},{(1,1,0)}],2))

    def test_repeats(self):
        # Every possible unordered set of three scans with six binary scores.
        outcomes=defaultdict(set)
        for rows in combinations_with_replacement(list(product(range(2),repeat=6)),3):
            k=tuple(pair(rows,i,j) for i,j in [(0,1),(0,2),(1,2),(0,3),(1,4),(5,2)])
            outcomes[k].add(sum(0<sum(r)<6 for r in rows))
        for k,v in outcomes.items():
            pred=six([{t} for t in k],(0,0,1),3)
            self.assertEqual(pred["all_six"],[min(v),max(v)])

    def test_rank_sets(self):
        # Direct subset test, independent of scanning candidate thresholds.
        for x in product(range(3),repeat=4):
            h=(0,1,.5,0)
            a=choices(x,h,4)
            for k in range(1,4):
                possible=set()
                for chosen in combinations(range(4),k):
                    if min(x[i]+h[i] for i in chosen)>=max(
                            x[i]-h[i] for i in range(4) if i not in chosen):
                        possible.add(sum(1<<i for i in chosen))
                self.assertEqual(a[k],possible)
        # One completely unresolved pair can top both lists.
        self.assertEqual(rank_range([1,2],[2,1],[0,0],3)[0],[0,1])

    def test_two_optimizers(self):
        domain=((0,0),(0,1),(1,1),(1,2))
        for seq in product(domain,repeat=6):
            u,v=seq[:3],seq[3:]
            def solve(boxes):
                return choices([(l+r)/2 for l,r in boxes],[(r-l)/2 for l,r in boxes],3)
            a,b=solve(u),solve(v)
            for k in (1,2):
                expected=min((x^y).bit_count()//2 for x,y in product(a[k],b[k]))
                self.assertEqual(expected,min_swaps(u,v,k))

    def test_overlap_capacity(self):
        for k in (1,2,3):
            options=[]
            for z in product((0,1,2),repeat=4):
                a={i for i,j in enumerate(z) if j==2}
                A={i for i,j in enumerate(z) if j>0}
                if len(a)<=k<=len(A):
                    opts=[set(s) for s in combinations(A,k) if a<=set(s)]
                    options.append(((a,A),opts))
            for (t,u),(w,v) in product(options,repeat=2):
                self.assertEqual(shared(t,w,k),max(len(a&b) for a,b in product(u,v)))

    def test_unlabelled_margins(self):
        self.assertTrue(matchable([0,3],[0,0],[3,0],[0,0],2))
        self.assertTrue(matchable([0],[0],[3,0],[0,0],2))
        self.assertFalse(matchable([0,0],[0,0],[0,1],[0,0],2))
        self.assertEqual(opposite([0,1,2],[2,1,0],[0,0,0]),3)
        self.assertEqual(opposite([0,1,2],[2,1,0],[.5,.5,.5]),1)

    def test_reported_ranges(self):
        data=json.loads(Path(__file__).with_name("reader_bounds.json").read_text(encoding="utf8"))
        for label,r,expected in [("ordinary","3.5",[4,6]),("wide","7",[4,8]),("extra","10",[3,9])]:
            z=data["segmentation_envelope"][label]
            self.assertEqual(z["inter_split"],expected)
            self.assertEqual(z["strict_split"],z["split"])
            self.assertTrue(z["margins_unchanged"])
            self.assertGreater(z["mean_abs"]["2b"][0],3*z["mean_abs"]["3c"][1])
            for name in ("2b","2c"):
                for swaps in [z["lower_swaps"][name],data["window_check"][r][name]]:
                    self.assertEqual(len(swaps),24)
                    self.assertGreaterEqual(min(swaps[13:16]),1)
                    self.assertGreaterEqual(min(swaps[5:8]),2)
                    self.assertGreaterEqual(swaps[5],3)
            self.assertTrue(all(max(
                min(z["lower_swaps"][k][i],data["window_check"][r][k][i])
                for k in ("2b","2c"))>=1 for i in range(16)))

    def test_figure_and_discrepancies(self):
        from reader_figure import render
        from xml.etree import ElementTree as ET
        folder=Path(__file__).parent
        data=json.loads((folder/"reader_bounds.json").read_text(encoding="utf8"))
        changes=[]
        minima=[]
        for label,r in [("ordinary","3.5"),("wide","7"),("extra","10")]:
            z=data["segmentation_envelope"][label]
            for name in ("2b","2c"):
                x=z["lower_swaps"][name]
                y=data["window_check"][r][name]
                for k,(i,j) in enumerate(zip(x,y,strict=True),1):
                    minima.append(min(i,j))
                    if i!=j:
                        changes.append((label,name,k,i,j))
        self.assertEqual(changes,[("wide","2b",22,1,0)])
        inv=data["segmentation_envelope"]["extra"]["inversions"]
        self.assertEqual((inv["2b"],inv["2c"]),(25,23))
        self.assertEqual(len(minima),144)
        for zh,name in [(True,"readers.zh-CN.svg"),(False,"readers.svg")]:
            svg=(folder/name).read_text(encoding="utf8")
            self.assertEqual(svg,render(data,zh))
            cells=[int(t.text) for t in ET.fromstring(svg).iter("{http://www.w3.org/2000/svg}text")
                   if t.get("text-anchor")=="middle" and t.get("y")!="124"]
            self.assertEqual(cells,minima)

    @unittest.skipUnless(os.environ.get("NM01_READER_INPUTS"),"Optional local paper check")
    def test_source(self):
        from reader_source import sources
        data=sources(os.environ["NM01_READER_INPUTS"])
        path=Path(__file__).with_name("reader_bounds.json")
        self.assertEqual(compute(data),json.loads(path.read_text(encoding="utf8")))


if __name__=="__main__":
    unittest.main()
