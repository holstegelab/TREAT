"""Tests for BAM/CRAM input handling (GitHub issue #8)."""

from pathlib import Path
import sys
import tempfile
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import alignment_inputs as inputs
import functions_assembly_based as assembly
import functions_read_based as reads


class AlignmentInputsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='treat_cram_')
        self.root = Path(self.temp.name)
        self.sequence = ''.join('ACGT'[(i * 7 + i // 5) % 4] for i in range(400))
        self.ref = self.root / 'ref.fa'
        self.ref.write_text('>chr4\n' + self.sequence + '\n')
        pysam.faidx(str(self.ref))
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr4', 'LN': 400}]}
        self.bam = self.root / 'sampleA.bam'
        with pysam.AlignmentFile(str(self.bam), 'wb', header=header) as out:
            for i, start in enumerate([0, 10, 150, 300]):
                read = pysam.AlignedSegment()
                read.query_name = 'read_%s' % i
                read.query_sequence = self.sequence[start:start + 80]
                read.flag = 0
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.cigar = [(0, 80)]
                read.query_qualities = pysam.qualitystring_to_array('I' * 80)
                out.write(read)
        pysam.index(str(self.bam))
        self.cram = self.root / 'sampleB.cram'
        pysam.view('-C', '-T', str(self.ref), '-o', str(self.cram), str(self.bam), catch_stdout=False)
        pysam.index(str(self.cram))

    def tearDown(self):
        self.temp.cleanup()

    def test_sample_names_and_discovery(self):
        self.assertEqual(inputs.sample_name('/x/HG002.cram'), 'HG002')
        self.assertEqual(inputs.sample_name('/x/HG002.bam'), 'HG002')
        self.assertEqual(inputs.find_alignments(str(self.root)), [str(self.bam), str(self.cram)])
        self.assertEqual(inputs.find_alignments('%s,%s' % (self.bam, self.cram)), [str(self.bam), str(self.cram)])
        self.assertEqual(inputs.check_alignments([str(self.bam), str(self.cram)]), [])

    def test_input_errors(self):
        noindex = self.root / 'noindex.cram'
        noindex.write_bytes(self.cram.read_bytes())
        duplicate = self.root / 'sampleA.cram'
        duplicate.write_bytes(self.cram.read_bytes())
        Path(str(duplicate) + '.crai').write_bytes(Path(str(self.cram) + '.crai').read_bytes())
        self.assertIn('has no index', inputs.check_alignments([str(noindex)])[0])
        self.assertIn('same sample name', inputs.check_alignments([str(self.bam), str(duplicate)])[0])
        self.assertIn('is not a .bam or .cram', inputs.check_alignments([str(self.ref)])[0])
        self.assertIn('does not exist', inputs.check_alignments([str(self.root / 'missing.bam')])[0])

    def test_cram_extraction_gives_the_same_reads(self):
        bed = self.root / 'targets.bed'
        bed.write_text('chr4\t40\t60\n')
        padded = inputs.padded_bed(str(bed), str(self.root / 'padded.bed'), 20)
        self.assertEqual(Path(padded).read_text(), 'chr4\t20\t80\n')
        out = inputs.extract_targets(str(self.cram), padded, str(self.root / 'extract'), str(self.ref))
        self.assertEqual(Path(out).name, 'sampleB.bam')
        with pysam.AlignmentFile(out, 'rb') as extracted, pysam.AlignmentFile(str(self.bam), 'rb') as original:
            got = [(r.query_name, r.query_sequence) for r in extracted]
            expected = [(r.query_name, r.query_sequence) for r in original.fetch('chr4', 20, 80)]
        self.assertEqual(got, expected)
        # otter receives BAM files only
        inputs_otter = assembly.prepareOtterInputs([str(self.bam), str(self.cram)], str(bed), str(self.root), str(self.ref), 20, 1)
        self.assertEqual(inputs_otter[0], str(self.bam))
        self.assertTrue(inputs_otter[1].endswith('cram_extract/sampleB.bam'))

    def test_cram_extraction_covers_otter_query(self):
        # otter fetches "chr:<start - w>-<end + w>" with the 0-based BED start, read by htslib as 1-based:
        # read_2 (0-based [150, 230)) ends on the extra base 229 and must reach otter
        bed = self.root / 'targets.bed'
        bed.write_text('chr4\t250\t270\n')
        window = 20
        otter_query = 'chr4:%s-%s' % (250 - window, 270 + window)
        inputs_otter = assembly.prepareOtterInputs([str(self.cram)], str(bed), str(self.root), str(self.ref), window, 1)
        with pysam.AlignmentFile(inputs_otter[0], 'rb') as extracted, pysam.AlignmentFile(str(self.bam), 'rb') as original:
            got = [r.query_name for r in extracted.fetch(region=otter_query)]
            expected = [r.query_name for r in original.fetch(region=otter_query)]
        self.assertEqual(expected, ['read_2'])
        self.assertEqual(got, expected)

    def test_read_based_extract_read_cram_equals_bam(self):
        bed = self.root / 'regions.bed'
        bed.write_text('chr4\t40\t60\nchr4\t160\t170\nchr4\t320\t330\n')
        names = {}
        for label, path in (('bam', self.bam), ('cram', self.cram)):
            out_dir = self.root / ('reads_' + label)
            out_dir.mkdir()
            temp_bams, _ = reads.extractRead([str(path)], str(bed), str(out_dir), 2, 3, str(self.ref))
            got = set()
            for temp in temp_bams:
                with pysam.AlignmentFile(temp, 'rb') as handle:
                    got.update(r.query_name for r in handle)
            names[label] = got
            # the full-file extraction of the CRAM is removed once the chunks are extracted
            self.assertFalse((out_dir / 'cram_extract').exists())
        self.assertEqual(names['bam'], {'read_0', 'read_1', 'read_2', 'read_3'})
        self.assertEqual(names['cram'], names['bam'])

    def test_read_based_extraction_from_cram(self):
        bed = self.root / 'tmp_bed.aa'
        bed.write_text('chr4\t40\t60\n')
        out = reads.samtoolsExtract(str(bed), str(self.cram), str(self.root), 'tmp_sampleB.bam', str(self.ref))
        self.assertTrue(out.endswith('aa.tmp_sampleB.bam'))
        with pysam.AlignmentFile(out, 'rb') as extracted:
            self.assertEqual(sorted(r.query_name for r in extracted), ['read_0', 'read_1'])


if __name__ == '__main__':
    unittest.main()
