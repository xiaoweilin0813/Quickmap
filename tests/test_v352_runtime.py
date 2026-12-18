"""Runtime-only regression checks for v3.5.2 speed optimizations."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from qm3 import pipeline


class FastStats(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.fa = self.base / 'genome.fa'
        self.fa.write_text('>chr1\nACGTACGTAC\n>chr2\nNNNNN\n', encoding='utf-8')

    def test_fai_matches_full_scan(self):
        baseline = pipeline.fasta_stats(str(self.fa))
        (self.base / 'genome.fa.fai').write_text('chr1\t10\t6\t10\t11\nchr2\t5\t22\t5\t6\n', encoding='utf-8')
        self.assertEqual(pipeline.fasta_stats(str(self.fa)), baseline)

    def test_cache_matches_full_scan_after_index_removed(self):
        baseline = pipeline.fasta_stats(str(self.fa))
        self.assertEqual(pipeline.fasta_stats(str(self.fa), cache_dir=str(self.base)), baseline)
        cached = pipeline.fasta_stats(str(self.fa), cache_dir=str(self.base))
        self.assertEqual(cached, baseline)
        self.assertTrue(any(p.name.startswith('fasta_stats_') for p in self.base.iterdir()))


class ImportCache(unittest.TestCase):
    def test_mpl_import_is_cached(self):
        from qm3 import figure2
        self.assertIs(figure2._mpl(), figure2._mpl())


if __name__ == '__main__':
    unittest.main()
