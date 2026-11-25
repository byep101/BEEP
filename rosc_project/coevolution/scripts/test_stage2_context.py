import unittest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature,FeatureLocation,BeforePosition,AfterPosition
from review_stage2_context import translate_feature

class TranslationChecks(unittest.TestCase):
    def feature(self,start,end,strand=1,**qualifiers):
        return SeqFeature(FeatureLocation(start,end,strand=strand),type='CDS',qualifiers={'transl_table':['11'],**qualifiers})
    def test_complete_alternative_start(self):
        value,meta=translate_feature(self.feature(0,9),Seq('GTGAAATAA'))
        self.assertEqual(value,'MK');self.assertTrue(meta['CDS_5prime_complete'])
    def test_reverse_strand(self):
        value,_=translate_feature(self.feature(0,9,-1),Seq('TTATTTCAC'))
        self.assertEqual(value,'MK')
    def test_partial_start_preserves_valine(self):
        value,meta=translate_feature(self.feature(BeforePosition(0),9),Seq('GTGAAATAA'))
        self.assertEqual(value,'VK');self.assertFalse(meta['CDS_5prime_complete'])
    def test_partial_end_and_codon_phase(self):
        value,meta=translate_feature(self.feature(BeforePosition(0),AfterPosition(8),codon_start=['2']),Seq('AGTGAAAC'))
        self.assertEqual(value,'VK');self.assertEqual(meta['CDS_partial_terminal_bases_omitted'],1)
    def test_internal_stop_rejected(self):
        with self.assertRaises(ValueError):translate_feature(self.feature(BeforePosition(0),AfterPosition(9)),Seq('AAATAAAAA'))

if __name__=='__main__':unittest.main()
