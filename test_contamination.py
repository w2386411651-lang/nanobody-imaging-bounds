"""Synthetic and aggregate regression tests for arbitrary paired errors."""
import json
import os
from pathlib import Path
import unittest

from reader_contamination import examples, run, needed, solve


def reference():
    path=Path(__file__).with_name('reader_contamination.json')
    return json.loads(path.read_text(encoding='utf8'))


class Contamination(unittest.TestCase):
    def test_exhaustive_small(self):
        self.assertEqual(examples(),15504)

    def test_edits_and_replacements(self):
        a=[(2,2),(1,1),(0,0)]
        b=[(0,0),(1,1),(2,2)]
        self.assertEqual(solve(a,b,0),[1,1])
        self.assertEqual(needed(a,b),[1,1])
        # The published example at k=7 needs three free pairs for equality,
        # even though only two replacements are forced at q=0.
        for panel in reference()['panels'].values():
            self.assertEqual(panel['combined'][0][6],2)
            self.assertEqual(panel['minimum_free_for_agreement']['combined'][6],3)

    def test_aggregate(self):
        for p,z in reference()['panels'].items():
            self.assertEqual([row[5] for row in z['combined']],[3,2,1,0])
            self.assertEqual(z['combined'][1][14:16],[0,0])
            limits=z['minimum_free_for_agreement']['combined']
            self.assertEqual(len(limits),24)
            for q,row in enumerate(z['combined']):
                self.assertEqual(len(row),24)
                self.assertEqual([x==0 for x in row],[r<=q for r in limits])

    def test_joint_grid(self):
        gaps=[]
        for p,z in reference()['panels'].items():
            lower=z['minimum_free_for_agreement']
            upper=z['strict_shared_grid_upper']
            self.assertEqual(lower,z['shared_with_guide_upper'])
            self.assertEqual(lower['combined'],upper['combined'])
            for m in lower:
                self.assertEqual(z['fixed_center_grid_upper'][m][5:7],[3,4])
                for k,(a,b) in enumerate(zip(lower[m],upper[m],strict=True),1):
                    if a!=b:
                        gaps.append((p,m,k,a,b))
        self.assertEqual(sorted(gaps),[('2b','201',19,0,1),('2b','215',19,0,1)])

    @unittest.skipUnless(os.environ.get('NM01_READER_INPUTS'),'Optional local paper check')
    def test_pinned_paper(self):
        self.assertEqual(run(os.environ['NM01_READER_INPUTS']),reference())


if __name__=='__main__':
    unittest.main()
