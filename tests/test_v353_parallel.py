"""v3.5.3 regression checks: parallel export helpers and binary FASTA scan."""
import gzip
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))

from qm3 import figure2, pipeline


class ParallelHelpers(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)

    def test_default_jobs_env_override(self):
        with patch.dict(os.environ, {'QUICKMAP_JOBS': '7'}):
            self.assertEqual(figure2._default_jobs(), 7)
        with patch.dict(os.environ, {'QUICKMAP_JOBS': ''}):
            n = figure2._default_jobs()
            self.assertGreaterEqual(n, 1)
            self.assertLessEqual(n, 4)

    def test_render_projection_task_writes_three_formats(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'projection_fixture')
        gene = result['genes'][0]
        out = self.base / 'out'
        res = figure2._render_task(('projection', (str(out), result, 0, result.get('query_name') or 'query')))
        self.assertIsNone(res['error'])
        self.assertEqual(len(res['files']), 3)
        for ext in ('.pdf', '.svg', '.png'):
            self.assertTrue(any(f.endswith(ext) and Path(f).is_file() for f in res['files']))
        self.assertTrue(Path(res['pdf']).is_file())
        svg_path = next(f for f in res['files'] if f.endswith('.svg'))
        svg_text = Path(svg_path).read_text(encoding='utf-8')
        self.assertIn("font-family: 'DejaVu Sans'", svg_text)
        self.assertNotIn('Bitstream Vera Sans', svg_text)

    def test_parallel_orchestrator_single_gene_combined_copy(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'orchestration_fixture')
        genes = result['genes'][:1]
        out = self.base / 'out_orch'
        files = figure2._create_figures_parallel(str(out), result, genes, result.get('query_name') or 'query',
                                                 'schematic', 'publication', 'normalized', 1, 'pdfunite')
        combined = out / 'figures' / 'projection_figure.pdf'
        self.assertTrue(combined.is_file() and combined.stat().st_size > 0)
        self.assertIn(str(combined), files)


class FastaScanVariants(unittest.TestCase):
    def test_gzip_and_plain_statistics_match(self):
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        fa = Path(tmp.name) / 'x.fa'
        fa.write_text('>c1\nACGTACGTAC\n>c2\nNNNNN\n', encoding='utf-8')
        plain = pipeline.fasta_stats(str(fa))
        gz = Path(tmp.name) / 'x.fa.gz'
        with open(fa, 'rb') as fi, gzip.open(gz, 'wb') as fo:
            fo.write(fi.read())
        self.assertEqual(pipeline.fasta_stats(str(gz)), plain)


if __name__ == '__main__':
    unittest.main()
