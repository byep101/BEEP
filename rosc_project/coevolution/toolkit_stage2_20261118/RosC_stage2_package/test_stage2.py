import tempfile,unittest
from pathlib import Path
import numpy as np
from analyze_stage2 import neighbors_and_distances,parse_newick,splits
from alignment_review import compare,correspondence
class Checks(unittest.TestCase):
    def test_shared_site_threshold_and_self(self):
        a=np.array([list('AAAAAAAAAA'),list('AAAAAA----'),list('AAAAAAACCC')])
        n,w,d=neighbors_and_distances(a)
        self.assertEqual(n.tolist(),[1,1,1])
        self.assertAlmostEqual(d[0,1],0)
    def test_weight_symmetry(self):
        a=np.array([list('AAAAAAAAAA'),list('AAAAAAAACC'),list('CCCCCCCCCC')])
        n,w,d=neighbors_and_distances(a)
        self.assertEqual(n.tolist(),[2,2,1]);self.assertAlmostEqual(w.sum(),2)
    def test_unrooted_splits(self):
        a=parse_newick('((a:1,b:1)0.9:1,(c:1,d:1)0.8:1);')
        b=parse_newick('(a:1,b:1,(c:1,d:1)0.8:1);')
        self.assertEqual(set(splits(a)),set(splits(b)))
    def test_changed_input_is_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(ValueError):compare({'r':'AA','x':'AA'},{'r':'AA','x':'AC'},'r',Path(td)/'out')
    def test_same_aa_different_raw_residue_detectable(self):
        old={'r':'AAA-','x':'A-AA'};new={'r':'AAA-','x':'AA-A'}
        self.assertNotEqual(correspondence(old,'r')['x'][1],correspondence(new,'r')['x'][1])
if __name__=='__main__':unittest.main()
