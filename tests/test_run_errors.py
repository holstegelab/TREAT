"""Tests for failed runs: exit codes and reference index handling."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))
import functions_assembly_based as assembly


class RunErrorsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='treat_errors_')
        self.root = Path(self.temp.name)

    def tearDown(self):
        for path in [self.root] + list(self.root.iterdir()):
            os.chmod(str(path), 0o755)
        self.temp.cleanup()

    def test_failed_run_exits_with_error(self):
        out_dir = self.root / 'not_empty'
        out_dir.mkdir()
        (out_dir / 'file').write_text('x')
        cmd = [sys.executable, str(ROOT / 'bin' / 'TREAT.py'), 'assembly', '-b', str(ROOT / 'test_data' / 'RFC1_TR_example.bed'),
               '-i', str(ROOT / 'test_data' / 'HG002.bam'), '-r', str(self.root / 'missing.fa'), '-o', str(out_dir)]
        env = dict(os.environ, PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ.get('PATH', ''))
        result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, env=env)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('not empty', result.stdout)
        # the messages of TREAT.py come before those of the script it runs
        self.assertLess(result.stdout.index('Assembly-based analysis selected'), result.stdout.index('not empty'))

    def write_reference(self):
        fasta = self.root / 'ref.fa'
        fasta.write_text('>chr1\n' + 'ACGT' * 30 + '\n')
        index = self.root / 'ref.fa.fai'
        index.write_text('chr1\t120\t6\t120\t121\n')
        # index older than the FASTA: pyfaidx rebuilds it
        os.utime(str(index), (1000000000, 1000000000))
        return fasta, index

    def test_stale_index_is_rebuilt(self):
        fasta, index = self.write_reference()
        assembly.prepareReference(str(fasta))
        self.assertGreaterEqual(index.stat().st_mtime, fasta.stat().st_mtime)

    @unittest.skipIf(hasattr(os, 'geteuid') and os.geteuid() == 0, 'root can write read-only files')
    def test_stale_index_not_writable(self):
        fasta, index = self.write_reference()
        os.chmod(str(index), 0o444)
        os.chmod(str(self.root), 0o555)
        with self.assertRaises(ValueError) as error:
            assembly.prepareReference(str(fasta))
        self.assertIn('samtools faidx', str(error.exception))


if __name__ == '__main__':
    unittest.main()
