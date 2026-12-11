"""Tests for the VCF output (GitHub issues #7 and #9)."""

from pathlib import Path
import sys
import tempfile
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import functions_assembly_based as assembly
import functions_read_based as reads
import vcf_utils


class GenotypeTest(unittest.TestCase):
    def test_reference_and_alternative_alleles(self):
        ref = 'AAAAG' * 4
        longer = ref + 'AAAAG'
        gt, alt = assembly.manageSequence([ref, longer], [], ref)
        self.assertEqual((gt, alt), ('0|1', [longer]))
        # homozygous alternative: both haplotypes are the same ALT allele
        gt, alt = assembly.manageSequence([longer, longer], [], ref)
        self.assertEqual((gt, alt), ('1|1', [longer]))
        # a second sample reuses the ALT alleles of the first one
        alt = []
        self.assertEqual(assembly.manageSequence([longer], alt, ref)[0], '1|1')
        self.assertEqual(assembly.manageSequence([ref + 'A', longer], alt, ref)[0], '2|1')
        self.assertEqual(alt, [longer, ref + 'A'])

    def test_full_deletion_is_the_anchor_base(self):
        gt, alt = assembly.manageSequence(['', 'ACGT'], [], 'ACGT')
        self.assertEqual(gt, '1|0')
        self.assertEqual(vcf_utils.anchored('T', alt[0]), 'T')


class ReadExtractionTest(unittest.TestCase):
    def test_read_sequence_is_anchor_plus_bed_interval(self):
        # read aligned from 0-based 1000 without differences; BED 1050-1100
        start, end, ref_start = 1050, 1100, 1000
        query = ''.join('ACGT'[i % 4] for i in range(200))
        pos = reads.findPositionOfInterestWhile([(0, 200)], start, end, ref_start, ref_start + 200, 10)
        self.assertEqual(query[pos[0]:pos[1]], query[start - 1 - ref_start:end - ref_start])
        self.assertEqual(query[pos[2]:pos[3]], query[start - 11 - ref_start:end + 10 - ref_start])

    def test_insertion_aligned_before_the_anchor_is_kept(self):
        # 5 inserted bases placed between the base before the anchor and the anchor
        start, end, ref_start = 1050, 1100, 1000
        cigar = [(0, start - 1 - ref_start), (1, 5), (0, 200 - (start - 1 - ref_start))]
        query = 'C' * (start - 1 - ref_start) + 'GGGGG' + 'T' * (200 - (start - 1 - ref_start))
        pos = reads.findPositionOfInterestWhile(cigar, start, end, ref_start, ref_start + 200, 10)
        sequence = query[pos[0]:pos[1]]
        self.assertTrue(sequence.startswith('GGGGG'))
        # length without the anchor base: BED length + insertion
        self.assertEqual(len(sequence) - 1, end - start + 5)


class VcfFileTest(unittest.TestCase):
    def test_output_is_parsed_by_htslib(self):
        with tempfile.TemporaryDirectory(prefix='treat_vcf_') as temp:
            root = Path(temp)
            bam = root / 'sample.bam'
            with pysam.AlignmentFile(str(bam), 'wb', header={'SQ': [{'SN': 'chr4', 'LN': 400}]}):
                pass
            ref, anchor = 'AAAAG' * 4, 'C'
            longer = ref + 'AAAAG'
            gt, alt = assembly.manageSequence([ref, longer], [], ref)
            record = ['chr4', 100, 'chr4:100-120', vcf_utils.anchored(anchor, ref),
                      ','.join(vcf_utils.anchored(anchor, a) for a in alt), '.', '.',
                      vcf_utils.info_field(120, 'AAAAG', 4, len(ref)), vcf_utils.FORMAT_FIELD,
                      vcf_utils.sample_field(gt, 'PASS', [20, 25], ['AAAAG', 'AAAAG'], [4, 5], [4, 5], [10, 12]),
                      vcf_utils.missing_sample_field('NO_ASSEMBLY')]
            out = vcf_utils.write_vcf(str(root / 'sample.vcf'), 'assembly', [record], ['s1', 's2'], str(bam))
            with pysam.VariantFile(out) as vcf:
                self.assertEqual(list(vcf.header.samples), ['s1', 's2'])
                records = list(vcf)
            self.assertEqual(len(records), 1)
            rec = records[0]
            self.assertEqual((rec.pos, rec.ref, rec.alts), (100, 'C' + ref, ('C' + longer,)))
            self.assertEqual(rec.stop, 120)
            self.assertEqual(rec.info['REF_LEN'], 20)
            s1, s2 = rec.samples['s1'], rec.samples['s2']
            self.assertEqual((s1['GT'], s1.phased), ((0, 1), True))
            self.assertEqual(s1['GT_LEN'], (20.0, 25.0))
            self.assertEqual(s1['DP'], (10, 12))
            self.assertEqual(s2['GT'], (None, None))
            self.assertEqual(s2['QC'], 'NO_ASSEMBLY')

    def test_missing_values(self):
        self.assertEqual(vcf_utils.format_pair(['NA', float('nan')], 'float'), '.,.')
        self.assertEqual(vcf_utils.format_pair([12.6000001], 'float'), '12.6,12.6')
        self.assertEqual(vcf_utils.format_pair(['11+2.5', 'AAAG;x'], 'str'), '11+2.5,AAAG_x')


class SampleNameTest(unittest.TestCase):
    def test_sample_names(self):
        bams = ['/data/a.bam', '/data/b.bam']
        self.assertEqual(vcf_utils.sample_name_map(bams, 'None'), {'a': 'a', 'b': 'b'})
        self.assertEqual(vcf_utils.sample_name_map(bams, 'x,y'), {'a': 'x', 'b': 'y'})
        for wrong in ['x', 'x,x', 'x,y z']:
            with self.assertRaises(ValueError):
                vcf_utils.sample_name_map(bams, wrong)


if __name__ == '__main__':
    unittest.main()
