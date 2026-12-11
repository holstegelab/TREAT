"""Regression tests for the flanking sequence (GitHub issues #6 and #9)."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import functions_assembly_based as assembly


class AssemblyTrimmingTest(unittest.TestCase):
    def test_sequence_is_exactly_the_bed_interval(self):
        # Exact GRCh38 sequence at chr10:16854109-16854118 (BED) with otter's
        # 20-base flanks. The old default window=10 retained those flanks (#6),
        # and the anchor base was counted in the allele length (#9).
        padded = 'TGAGGATCTCAACTGTTCCAAGGAGGAGGTGATTTGGATCTGGGTCTTG'
        with tempfile.TemporaryDirectory(prefix='treat_issue6_') as temp:
            root = Path(temp)
            fasta = root / 'sample.fa'
            fasta.write_text('>sample.fa#chr10:16854109-16854118#0'
                             '#tc:i:30#ac:i:30#sc:i:30\n' + padded + '\n')
            results = assembly.run_trf_asm_opt(str(fasta), 20)
            self.assertTrue(results)
            for row in results:
                self.assertEqual(row[15], 'AGGAGGAGG')
                self.assertEqual(row[16], 16854118 - 16854109)
            # Move the same locus to BED 20-29 in a tiny reference.
            reference = root / 'reference.fa'
            reference.write_text('>chr10\n' + padded + '\n')
            ref_rows = assembly.measureDistance_reference_opt(
                ['chr10:20-29'], str(reference), 10)
            self.assertEqual(ref_rows[0][6], results[0][15])
            # the anchor base for the VCF is the base before the BED interval
            self.assertEqual(ref_rows[0][7], padded[19])

    def test_zero_window_keeps_the_whole_sequence(self):
        self.assertEqual(assembly.trimAssembly('ACGTACGT', 0), 'ACGTACGT')
        self.assertEqual(assembly.trimAssembly('AACGTAA', 2), 'CGT')


if __name__ == '__main__':
    unittest.main()
