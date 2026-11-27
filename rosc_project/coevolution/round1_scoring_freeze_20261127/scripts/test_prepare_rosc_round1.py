import unittest
import numpy as np
from prepare_rosc_round1 import REF, stabilize, weights_for

class PreparationBoundaries(unittest.TestCase):
    def test_discontinuous_numbering_and_reference_duplicate(self):
        ids, seqs, pos, dup, events, cycles = stabilize(['other',REF,'third'], ['ACD','ACD','ACE'], [12,107,354])
        self.assertEqual(ids,[REF,'third'])
        self.assertEqual(list(enumerate(pos,1)),[(1,12),(2,107),(3,354)])
        self.assertEqual(dup[0]['representative'],REF)

    def test_shared_coverage_inclusive(self):
        w,c=weights_for(['AAAAAAAAAA','AAAAAAA---'])
        self.assertEqual(list(c),[2,2])  # seven shared pass
        w,c=weights_for(['AAAAAAA---','AAAAAA-A--'])
        self.assertEqual(list(c),[1,1])  # six shared do not; both rows have 70% coverage

    def test_identity_inclusive_and_below(self):
        w,c=weights_for(['AAAAAAAAAA','AAAAAAAACC','AAAAAAACCC'])
        self.assertEqual(int(c[0]),2)  # eight identical pass; seven do not

    def test_iterated_column_drop_and_duplicate(self):
        ids, seqs, pos, dup, events, cycles=stabilize([REF,'x','y','z'],['AAAA','AAAC','AAA-','AAA-'],[1,7,20,100])
        self.assertEqual(ids,[REF])
        self.assertEqual(pos,[1,7,20])
        self.assertGreater(cycles,1)

if __name__=='__main__':
    unittest.main()
