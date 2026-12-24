"""Combinatorial checks, adversarial examples and optional full source checks."""
from itertools import combinations,permutations,product
import json
import os
from pathlib import Path
import unittest
from source import inputs
from tables import orders,split,tops
from consistency import cardinality,exact_support
from persistence import other,aggregate
from repeat import compute

def read_summary():
    return json.loads(Path(__file__).with_name('summary.json').read_text(encoding='utf8'))

class Repeat(unittest.TestCase):
    def test_strict_boundary(self):
        self.assertEqual(split([(60,60)],0),[[1,0,0,0]])
        self.assertEqual(split([(60,60)],0,strict=False),[[0,0,0,1]])
        self.assertEqual(len(split([(58,62)],2)),2)
        self.assertEqual(split([(58,62)],2,strict=False),[[0,0,0,1],[0,1,0,0]])

    def test_top_sets_and_inversions(self):
        for vals in product(range(4),repeat=4):
            exact=set()
            sets=[set(),set(),set()]
            for seq in permutations(range(4)):
                if any(vals[j]-vals[i]>2 for i,j in combinations(seq,2)):continue
                exact.add(sum(1<<(j*4+i) for i,j in combinations(seq,2)))
                for k in range(1,4):
                    sets[k-1].add(sum(1<<i for i in seq[:k]))
            self.assertEqual(orders(vals,1),exact)
            self.assertEqual(tops(vals,1),sets)

    def test_joint_geometry(self):
        # Scores A, B have mean 5 and fractional half-difference .2.
        self.assertEqual(other([(5,5,.2,.2)],4,0,False,False),(6,6))
        self.assertIsNone(other([(5,5,.2,.2)],3,.5,False,True))
        self.assertEqual(other([(5,5,.2,.2)],6,0,True,False),(4,4))
        for x in [2.,3.,4.,5.,6.,7.,8.,9.]:
            bands=[(3,7,-.25,.35)]
            for flip in (True,False):
                interval=other(bands,x,.22,flip,True)
                if (x,flip) in ((2.,True),(9.,False)):
                    self.assertIsNone(interval)
                    continue
                lo,hi=interval
                for j in range(31):
                    for k in range(51):
                        m=3+4*j/30
                        d=(-.25+.6*k/50)*(-1 if flip else 1)
                        if abs(m*(1-d)-x)<=.22:
                            self.assertTrue(lo-1.e-8<=m*(1+d)<=hi+1.e-8)

    def test_polytope(self):
        axes=(10,0,-2,100,0,0)
        # Synthetic x,y=4,6 yields panel x=50,y=20.
        patch=(49,51,19,21,4)
        self.assertTrue(exact_support((3.9,4.1),(5.9,6.1),patch,axes,0))
        self.assertFalse(exact_support((5.9,6.1),(3.9,4.1),patch,axes,0))
        self.assertEqual(cardinality([[0,1],[0],[0,1]]),2)

    def test_empty_support_cannot_certify(self):
        r={i:((50,50),(20,20),(80,80)) for i in range(7)}
        self.assertNotIn('either',aggregate(r,[(2,3,-.2,.2)],.05,True))

    def test_table_results(self):
        z=read_summary()
        self.assertEqual(z['no_plot_same_unordered_pair'],2)
        t=z['table']['0.05']
        self.assertEqual(t['strict'],[[6,1,0,7],[7,0,0,7]])
        self.assertEqual(t['same_initial_seven_strict_cutoffs'],[3.2,3.7])
        self.assertEqual(t['rank']['range']['top_replacements'][6],[0,0])
        self.assertEqual(t['rank']['high']['top_replacements'][6],[1,2])
        self.assertEqual(t['rank']['range']['inversions'],[0,10])
        self.assertEqual(z['supplement']['numeric_and_site'],4)

    def test_all_masks(self):
        z=read_summary()['plot']
        self.assertEqual(len(z),72)
        for q in z:
            if q['extra_px']==4:
                self.assertEqual(q['independent']['either'],7)
                self.assertEqual(q['shared']['support_complete'],14)
                self.assertEqual(q['extrema_feasibility']['high'],14)
                self.assertLess(q['reversed_sign']['support_complete'],14)
            if 2<=q['extra_px']<=8:
                self.assertEqual(q['shared']['either'],7)
        self.assertEqual(min(q['shared']['either'] for q in z if q['extra_px']==10),6)

    def test_chart(self):
        from chart import render
        import xml.etree.ElementTree as ET
        for name,zh in [('repeat.svg',False),('repeat.zh-CN.svg',True)]:
            raw=Path(__file__).with_name(name).read_text(encoding='utf8')
            self.assertEqual(render(read_summary(),zh),raw)
            counts=[e.text for e in ET.fromstring(raw).iter('{http://www.w3.org/2000/svg}text')
                    if e.text.endswith(' / 7')]
            self.assertEqual(counts,['7 / 7','2 / 7','7 / 7','6 / 7'])

    @unittest.skipUnless(os.environ.get('HER2_INPUTS'),'Use HER2_INPUTS for the source check')
    def test_source(self):
        self.assertEqual(compute(inputs(os.environ['HER2_INPUTS'])),read_summary())

if __name__=='__main__':
    unittest.main()
