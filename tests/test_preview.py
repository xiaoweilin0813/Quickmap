# -*- coding: utf-8 -*-
"""Regression tests for quickmap-preview input, reporting and metadata features."""
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from qm3 import banner, clades, cli, config, multi, pipeline, preview_report, version


class PreviewMetadata(unittest.TestCase):
    def test_version_and_metadata(self):
        self.assertEqual(version.RELEASE_NAME, 'quickmap-preview')
        self.assertEqual(version.VERSION, 'preview')
        self.assertNotIn('3.6.3', cli.RUN_HELP)
        self.assertNotIn('3.6.3', banner.banner_text())
        self.assertEqual(version.PROJECT_URL, 'https://github.com/xiaoweilin0813/Quickmap')
        self.assertEqual(version.CONTACT_EMAIL, 'xiaoweilin21@mails.ucas.ac.cn')
        self.assertEqual(version.AUTHOR, 'Weilin Xiao')

    def test_help_and_defaults(self):
        self.assertIn(version.VERSION, cli.RUN_HELP.splitlines()[0])
        self.assertIn('journal', cli.RUN_HELP)
        self.assertIn(version.PROJECT_URL, cli.RUN_HELP)
        args = cli._run_parser().parse_args([])
        self.assertEqual(args.synteny_layout, 'both')
        self.assertEqual(args.validate_loss, 'all')

    def test_banner_box_is_aligned(self):
        lines = banner.banner_text().strip('\n').splitlines()
        self.assertGreaterEqual(len(lines), 8)
        widths = {banner._width(x) for x in lines}
        self.assertEqual(len(widths), 1, widths)


class QueryDirectory(unittest.TestCase):
    def test_directory_manifest_reads_dna_and_skips_protein(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / 'HER.fa').write_text('>' + 'c1' + '\n' + ('ACGTN' * 1000) + '\n')
            (p / 'Fugu.genome.fasta').write_text('>' + 'c2' + '\n' + ('ACGTN' * 1000) + '\n')
            (p / 'proteins.faa').write_text('>' + 'p1' + '\n' + ('EFILPQZ' * 600) + '\n')
            rows = multi.read_query_manifest(str(p))
            self.assertEqual([r['label'] for r in rows], ['Fugu.genome', 'HER'])
            self.assertTrue(all(os.path.isfile(r['genome']) for r in rows))

    def test_duplicate_labels_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / 'sam.fa').write_text('>' + 'c1' + '\n' + ('ACGTN' * 1000) + '\n')
            (p / 'sam.fasta').write_text('>' + 'c2' + '\n' + ('ACGTN' * 1000) + '\n')
            with self.assertRaises(ValueError):
                multi.read_query_manifest(str(p))

    def test_empty_directory_is_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(RuntimeError):
                multi.read_query_manifest(td)


class CladeRanking(unittest.TestCase):
    def _make_lib(self, root):
        keys = ('zebrafish', 'stickleback', 'pike', 'medaka')
        root = Path(root)
        for k in keys:
            d = root / k
            d.mkdir(parents=True)
            for name in ('genome.fa', 'transcripts.bed', 'proteins.faa'):
                (d / name).write_text('x')

        class Lib:
            def sdir(self, k):
                return str(root / k)

            def paths(self, k):
                return {'genome_fa': str(root / k / 'genome.fa')}

            def meta(self, k):
                return {'accession': 'acc_' + k}

            def resolve(self, k):
                return {'common_name': 'name_' + k}
        return Lib(), keys

    def test_parallel_queries_preserve_order_and_preferred_reference(self):
        with tempfile.TemporaryDirectory() as td:
            lib, keys = self._make_lib(Path(td) / 'refs')
            work = Path(td) / 'work'
            work.mkdir()
            queries = {
                'qA': str(Path(td) / 'qA.fa'),
                'qB': str(Path(td) / 'qB.fa'),
                'qC': str(Path(td) / 'qC.fa'),
            }
            calls = []

            def fake_qmfast(tools, args, log_path=None, preload=None):
                calls.append(args[2])
                # Make qB closest to medaka, but verify explicit preferred override.
                rows = []
                for k in keys:
                    if 'reference' in log_path:
                        a, b, c = 100, 100, 50
                    else:
                        a, b, c = 100, 100, 90 if k == 'medaka' else 20
                    rows.append('%s\t%d\t%d\t%d' % (k, a, b, c))
                return 'species\tquery_hashes\tref_hashes\tshared_hashes\n' + '\n'.join(rows) + '\n'

            with mock.patch.object(pipeline, '_run_qmfast', side_effect=fake_qmfast), \
                    mock.patch.object(Path, 'symlink_to', lambda self, target: self.write_text('x')):
                rank = clades.rank(lib, keys, queries, None, work, 4)
                self.assertEqual(rank['reference'], 'medaka')
                self.assertEqual(rank['queries'], ['qA', 'qB', 'qC'])
                self.assertEqual(list(rank['query_distances'].keys()), ['qA', 'qB', 'qC'])
                self.assertEqual(len(calls), 4)
                calls[:] = []
                rank2 = clades.rank(lib, keys, queries, None, Path(td) / 'work2', 4,
                                    preferred='zebrafish')
                self.assertEqual(rank2['reference'], 'zebrafish')
                self.assertEqual(rank2['queries'], ['qA', 'qB', 'qC'])
                with self.assertRaises(ValueError):
                    clades.rank(lib, keys, queries, None, Path(td) / 'work3', 4, preferred='human')


class PreviewReport(unittest.TestCase):
    def test_report_written_with_methods_and_versions_cached(self):
        payload = {
            'flow': 'single-genome / window analysis', 'mode': 'window',
            'inputs': [{'label': 'q', 'path': 'q.fa', 'note': ''}],
            'reference': {'species': 'zebrafish', 'method': 'auto-selected', 'rows': [{'species': 'zebrafish'}]},
            'parameters': {'window_bp': 100, 'step_bp': 5, 'conservation_threshold': 70.0},
            'genes': [preview_report.gene_payload({
                'gene_key': 'tbx4', 'status': 'FI', 'ref_chrom': 'chr1', 'ref_start1': 10, 'ref_end': 20,
                'transcripts': [{'tx_name': 'tx1', 'has_query': True, 'loss_status': 'FI',
                                 'query_chrom': 'c1', 'query_start0': 0, 'query_end0': 9, 'strand': '+',
                                 'mutations': [{'projection': 'tx1', 'exon': 1, 'category': 'premature_stop',
                                                'description': 'stop'}]}],
                'locus_validation': {'validation_status': 'CONSERVED', 'validation_name': 'Intact',
                                     'metrics': {'core_collinearity': 'CONSERVED'}},
            })],
            'elapsed_s': 1.5, 'figures': [], 'outdir': '',
        }
        with tempfile.TemporaryDirectory() as td:
            payload['outdir'] = td
            with mock.patch.object(preview_report, '_cmd_version', return_value='vtest') as mv:
                v1 = preview_report.software_versions()
                n1 = mv.call_count
                v2 = preview_report.software_versions()
                self.assertEqual(mv.call_count, n1)
                self.assertEqual(v1, v2)
                preview_report._SOFTWARE_CACHE.clear()
            paths = preview_report.write_preview_report(td, payload)
            self.assertEqual([os.path.basename(p) for p in paths], ['quickmap_report.md', 'quickmap_report.log'])
            md = Path(paths[0]).read_text(encoding='utf-8')
            log = Path(paths[1]).read_text(encoding='utf-8')
            for token in ('quickmap-preview', version.PROJECT_URL, version.CONTACT_EMAIL,
                          'Publication-grade Methods', 'LASTZ', 'miniprot', 'TOGA2', 'VISTA', 'THIRD_PARTY_NOTICES.md',
                          'tbx4', 'premature_stop', 'MIT License'):
                self.assertIn(token, md)
            self.assertNotIn('## ', log)
            self.assertIn('Publication-grade Methods', log)


class AutoCombinedMain(unittest.TestCase):
    def test_version_prints_preview_only(self):
        import io
        from contextlib import redirect_stdout
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = cli.main(['--version'])
        self.assertEqual(rc, 0)
        self.assertEqual(buf.getvalue().strip(), 'Quickmap preview')

    def test_main_runs_legacy_and_auto_four_reference(self):
        with tempfile.TemporaryDirectory() as td:
            genome = Path(td) / 'g.fa'
            genome.write_text('>c\n' + ('ACGTN' * 1000) + '\n')
            out = Path(td) / 'out'
            calls = []
            def fake_legacy(args):
                calls.append(('legacy', getattr(args, 'clade', None)))
                (out / 'figures').mkdir(parents=True, exist_ok=True)
                (out / 'figures' / 'legacy_projection.svg').write_text('<svg/>')
                return 0
            def fake_compare(args, lib, keys):
                calls.append(('panel', args.clade, str(args.out), args.vista_style))
                p = Path(args.out)
                (p / 'figures').mkdir(parents=True)
                (p / 'figures' / 'multi_tbx4_vista.svg').write_text('<svg/>')
                (p / 'quickmap_report.md').write_text('# report')
                (p / 'quickmap_report.log').write_text('report')
                return 0
            with mock.patch.object(cli, '_auto_four_reference_keys', return_value=('zebrafish', 'stickleback', 'pike', 'medaka')), \
                    mock.patch('qm3.catalog.RefLibrary'), \
                    mock.patch('qm3.pipeline.run_pipeline', side_effect=fake_legacy), \
                    mock.patch('qm3.panel.compare', side_effect=fake_compare):
                rc = cli.main(['-g', 'tbx4', str(genome), '-o', str(out), '--threads', '1'])
            self.assertEqual(rc, 0)
            self.assertEqual(calls[0], ('legacy', None))
            self.assertEqual(calls[1][0], 'panel')
            self.assertEqual(calls[1][1], 'teleost')
            self.assertEqual(calls[1][3], 'journal')
            self.assertTrue((out / 'figures' / 'multi_tbx4_vista.svg').is_file())
            self.assertTrue((out / 'four_reference_report.md').is_file())


class AutoFourReference(unittest.TestCase):
    def _lib(self, td):
        from types import SimpleNamespace
        return SimpleNamespace(tools=SimpleNamespace(cache_dir=td),
                               resolve=lambda x: {'species': 'zebrafish'})

    def test_auto_keys_only_for_genome_input_without_clade(self):
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / 'genome.fa'
            p.write_text('>c\n' + ('ACGTN' * 1000) + '\n')
            lib = self._lib(td)
            keys = ('zebrafish', 'stickleback', 'pike', 'medaka')
            base = dict(clade=None, gene='tbx4', no_figure=False, ref=None,
                        query_list=None, input=str(p))
            with mock.patch.object(clades, 'require_panel', return_value=keys), \
                    mock.patch.object(pipeline, 'fasta_stats', return_value={'total': 20_000_000}), \
                    mock.patch.object(pipeline, 'detect_mode', return_value='genome'):
                self.assertEqual(cli._auto_four_reference_keys(SimpleNamespace(**base), lib), keys)
            with mock.patch.object(clades, 'require_panel', return_value=keys), \
                    mock.patch.object(pipeline, 'fasta_stats', return_value={'total': 5000}), \
                    mock.patch.object(pipeline, 'detect_mode', return_value='window'):
                self.assertIsNone(cli._auto_four_reference_keys(SimpleNamespace(**base), lib))
            with mock.patch.object(clades, 'require_panel', return_value=keys), \
                    mock.patch.object(pipeline, 'fasta_stats', return_value={'total': 20_000_000}), \
                    mock.patch.object(pipeline, 'detect_mode', return_value='genome'):
                self.assertIsNone(cli._auto_four_reference_keys(SimpleNamespace(**dict(base, clade='teleost')), lib))
                self.assertIsNone(cli._auto_four_reference_keys(SimpleNamespace(**dict(base, gene=None)), lib))

    def test_merge_panel_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / 'out'
            panel = Path(td) / 'panel'
            (out / 'figures').mkdir(parents=True)
            (panel / 'figures').mkdir(parents=True)
            (panel / 'figures' / 'multi_tbx4_vista.svg').write_text('<svg/>')
            (panel / 'quickmap_report.md').write_text('# report')
            (panel / 'quickmap_report.log').write_text('report')
            cli._merge_panel_outputs(str(out), str(panel))
            self.assertTrue((out / 'figures' / 'multi_tbx4_vista.svg').is_file())
            self.assertTrue((out / 'four_reference_report.md').is_file())
            self.assertTrue((out / 'four_reference_report.log').is_file())


class PreviewDocsContract(unittest.TestCase):
    def test_readme_is_concise_english_without_old_version(self):
        root = Path(__file__).resolve().parents[1]
        en = (root / 'README.md').read_text(encoding='utf-8')
        zh = (root / 'README.zh-CN.md').read_text(encoding='utf-8')
        for text in (en, zh):
            self.assertIn('quickmap_logo.svg', text)
            self.assertIn('TOGA2', text)
            self.assertIn('VISTA', text)
            self.assertIn('tbx4_vista.svg', text)
            self.assertIn('tbx4_synteny_genomic.svg', text)
            self.assertIn('HER.genome_tbx4_projection.png', text)
            self.assertNotIn('tbx4_synteny.svg', text)
            self.assertNotIn('3.6.3', text)
            self.assertNotIn('bash quickmap3', text)
        self.assertNotIn('## Performance', en)
        self.assertNotIn('## Methods', en)
        self.assertNotIn('## Known limitations', en)
        self.assertFalse((root / 'README.en.md').exists())
        self.assertFalse((root / 'quickmap.bat').exists())
        notices = (root / 'THIRD_PARTY_NOTICES.md').read_text(encoding='utf-8')
        for token in ('VISTA', 'Mayor', 'Frazer', 'TOGA2', 'Poppler', 'NCBI', 'DejaVu', 'YaHei'):
            self.assertIn(token, notices)
        install = (root / 'install.sh').read_text(encoding='utf-8')
        self.assertIn('$HOME/.local/bin', install)
        self.assertIn('$BIN_DIR/quickmap', install)


class LegacyFolderRouting(unittest.TestCase):
    def test_genome_folder_routes_only_for_multiple_genome_fastas(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            for name in ('A.fa', 'B.fa'):
                (p / name).write_text('>' + name + '\n' + ('ACGTN' * 1000) + '\n')
            genome_stats = {'sizes': {'c': 20_000_000}, 'total': 20_000_000, 'max_contig': 20_000_000, 'n_contigs': 1}
            with mock.patch.object(pipeline, 'fasta_stats', return_value=genome_stats), \
                    mock.patch.object(pipeline, 'detect_mode', return_value='genome'):
                rows = pipeline.legacy_multi_query_rows(td)
                self.assertEqual([x['label'] for x in rows], ['A', 'B'])
            window_stats = {'sizes': {'c': 5000}, 'total': 5000, 'max_contig': 5000, 'n_contigs': 1}
            with mock.patch.object(pipeline, 'fasta_stats', return_value=window_stats), \
                    mock.patch.object(pipeline, 'detect_mode', return_value='window'):
                self.assertIsNone(pipeline.legacy_multi_query_rows(td))
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / 'only.fa').write_text('>c\n' + ('ACGTN' * 1000) + '\n')
            self.assertIsNone(pipeline.legacy_multi_query_rows(td))


if __name__ == '__main__':
    unittest.main()
