"""Small semantic checks, including numbering and the specified Neff boundaries."""
import importlib.util
import math
import tempfile
import unittest
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('kit', BASE/'toolkit_stage1_20261204/mpad_stage1.py')
kit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kit)


class Stage1Tests(unittest.TestCase):
    def test_reference(self):
        with tempfile.TemporaryDirectory(dir=BASE) as d:
            run = Path(d)/'reference'
            kit.reference(BASE.parents[1], run)
            for name in ['query.faa', 'reference.faa', 'reference.json']:
                self.assertEqual((run/name).read_text(), (BASE/'round1_stage1_01'/name).read_text())

    def test_weights(self):
        cases = [({'a':'AAAAAAAAAA','b':'AAAAAAAACC'},[2,2],1),
                 ({'a':'AAAAAAA---','b':'AAAAAA----'},[1,1],2),
                 ({'a':'AAAAAAA---','b':'AAAAAAA---'},[2,2],1)]
        for model, expected, neff in cases:
            neighbors, weights = kit.weights(model)
            self.assertEqual(neighbors, expected)
            self.assertTrue(math.isclose(math.fsum(weights), neff))

    def test_focus(self):
        q = kit.fasta((BASE/'round1_stage1_01/query.faa').read_text())[kit.CORE]
        mutated = list(q)
        mutated[449-52] = 'A'
        model, mapping, dropped = kit.focus({kit.CORE:q,'same':q,'bad_anchor':''.join(mutated)},q)
        self.assertEqual(list(model), [kit.CORE])
        self.assertEqual(len(model[kit.CORE]), 450)
        self.assertEqual(dropped['bad_anchor'], 'anchor_mismatch')
        self.assertTrue(dropped['same'].startswith('focus_duplicate:'))
        self.assertEqual([row[0] for row in mapping], list(range(52,502)))


if __name__ == '__main__':
    unittest.main()
