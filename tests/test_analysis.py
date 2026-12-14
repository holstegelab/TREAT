"""Tests for the analysis module (outlier analysis and output directory)."""

import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'bin' / 'treat_analysis.py'
FORMAT = 'GT:QC:GT_LEN:MOTIF:CN:CN_REF:DP'
SAMPLES = ['S%s' % i for i in range(10)]


def sample_field(length):
    return '.|.:PASS:%s,%s:AAAAG,AAAAG:%s,%s:%s,%s:20,20' % (length, length, length / 5, length / 5, length / 5, length / 5)


def record(start, end, outlier_sample):
    lengths = [end - start + 5 * (i % 3) for i in range(len(SAMPLES))]
    lengths[outlier_sample] = 1000
    info = 'END=%s;REF_MOTIF=AAAAG;REF_CN=%s;REF_LEN=%s' % (end, (end - start) / 5, end - start)
    fields = ['chr4', str(start), 'chr4:%s-%s' % (start, end), 'A', '.', '.', '.', info, FORMAT]
    return '\t'.join(fields + [sample_field(x) for x in lengths])


class OutlierAnalysisTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='treat_analysis_')
        self.root = Path(self.temp.name)
        self.vcf = self.root / 'sample.vcf.gz'
        header = ['##fileformat=VCFv4.2', '\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + SAMPLES)]
        records = [record(100, 130, 2), record(500, 540, 7)]
        with gzip.open(str(self.vcf), 'wt') as out:
            out.write('\n'.join(header + records) + '\n')

    def tearDown(self):
        self.temp.cleanup()

    def run_outlier(self, out_dir, known='none', cwd=None):
        cmd = [sys.executable, str(SCRIPT), '--analysis', 'outlier', '--vcf', str(self.vcf), '--outDir', out_dir,
               '--outName', 'outliers.txt', '--region', 'all', '--madThr', '5', '--labels', 'None', '--cpu', '1',
               '--known', known, '--covariate', 'None']
        return subprocess.run(cmd, cwd=cwd or str(self.root), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)

    def test_all_regions_without_known_boundaries(self):
        result = self.run_outlier(str(self.root / 'out'))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertNotIn('Traceback', result.stdout)
        table = (self.root / 'out' / 'outliers.txt').read_text()
        self.assertIn('chr4:100-130\t', table)
        self.assertIn('chr4:500-540\t', table)
        self.assertFalse((self.root / 'out' / 'outliers_boundaries.txt').exists())

    def test_known_boundaries(self):
        known = self.root / 'known.txt'
        known.write_text('CHROM\tSTART\tEND\tBOUNDARY\nchr4\t500\t540\t200\n')
        result = self.run_outlier(str(self.root / 'out'), known=str(known))
        self.assertEqual(result.returncode, 0, result.stdout)
        table = (self.root / 'out' / 'outliers.txt').read_text()
        self.assertIn('chr4:100-130\t', table)
        self.assertIn('chr4:500-540\t', table)
        boundaries = (self.root / 'out' / 'outliers_boundaries.txt').read_text()
        self.assertIn('S7', boundaries)

    def test_output_directory_bare_name_and_parents(self):
        result = self.run_outlier('bare_name')
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((self.root / 'bare_name' / 'outliers.txt').exists())
        result = self.run_outlier(str(self.root / 'new' / 'nested'))
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((self.root / 'new' / 'nested' / 'outliers.txt').exists())


if __name__ == '__main__':
    unittest.main()
