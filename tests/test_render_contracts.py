"""End-to-end rendering edge cases using small, synthetic inputs only."""
import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import matplotlib as mpl
import numpy as np
from qm3 import figure2, figure_style, figure_vista as vista, render


class RenderContracts(unittest.TestCase):
    def setUp(self):
        self.plt = figure2._mpl()[0]
        self.addCleanup(self.plt.close, 'all')
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.pf = self.base / 'fixture.npz'
        np.savez(self.pf, x=[0., 1000.], score=[88., 88.], coverage=[100., 100.])
        self.lv = {'reference': {'chrom': 'chr1', 'start': 1000, 'end': 2200,
                   'target': {'gene_key': 'test', 'start': 1040, 'end': 1250}},
                   'conservation': {'window': 100, 'step': 5, 'threshold': 70., 'profile_file': str(self.pf)}}
        self.gene = {'gene_key': 'test', 'locus_validation': self.lv,
                     'transcripts': [{'tx_name': 'synthetic', 'ref_chrom': 'chr1', 'ref_exons': [[1040, 1250]]}]}
        self.result = {'ref_species': 'zebrafish', 'query_name': 'example', 'genes': [self.gene]}

    def test_terminal_exon_is_one_event_even_with_distinct_loss_categories(self):
        tx = {'query_start0': 100, 'query_end0': 300,
              'exons': [{'exon': 1, 'exon_presence': 'D', 'coordinate_type': 'reference_only'},
                        {'exon': 2, 'exon_presence': 'I', 'start': 100, 'end': 300}],
              'mutations': [{'exon': '1', 'category': 'exon_missing', 'coordinate_type': 'reference_only'},
                            {'exon': '1', 'category': 'indel', 'start': 120, 'end': 121}]}
        events = figure2._collect_events(tx)
        self.assertEqual([e['cat'] for e in events], ['exon_loss', 'indel'])
        self.assertLess(events[0]['pos'], 100)
        self.assertEqual(events[0]['coordinate_type'], 'reference_only')

    def test_projected_target_is_distinct_from_an_inferred_interval(self):
        from qm3.figure_synteny import _draw_synteny_figure
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'projected')
        gene = result['genes'][0]
        lv = gene['locus_validation']
        for source, projected in [('target_projection', True), ('flanking_anchors', False)]:
            with self.subTest(source=source):
                lv['synteny']['expected_target_region']['source'] = source
                fig, _ = _draw_synteny_figure(self.plt, figure2._mpl()[3], result, gene, lv)
                labels = [t.get_text() for legend in fig.legends for t in legend.get_texts()]
                self.assertEqual('Projected target' in labels, projected)
                self.assertEqual('Expected interval †' in labels, not projected)
                self.assertEqual(any('†' in t.get_text() for t in fig.axes[0].texts), not projected)
                self.assertEqual(any('not an observed' in ' '.join(t.get_text().split()) for t in fig.texts), not projected)
                ribbons = [p for p in fig.axes[0].patches if isinstance(p, mpl.patches.PathPatch)]
                self.assertEqual(sum(p.get_facecolor()[-1] == 0 for p in ribbons), int(not projected))

    def test_genomic_gap_legend_only_for_visible_query_intervals(self):
        from qm3.figure_synteny import _draw_synteny_figure
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'synteny')
        gene = result['genes'][0]
        lv = gene['locus_validation']
        for mode in ('raw', 'normalized'):
            for start, visible in [(2040000, False), (2130000, True)]:
                with self.subTest(mode=mode, start=start):
                    lv['assembly']['query_gaps'] = [{'start': start, 'end': start + 3000}]
                    fig, _ = _draw_synteny_figure(self.plt, figure2._mpl()[3], result, gene, lv,
                                                  layout='genomic', orientation=mode)
                    hatches = [p for p in fig.axes[0].patches if p.get_hatch()]
                    labels = [text.get_text() for legend in fig.legends for text in legend.get_texts()]
                    self.assertEqual(len(hatches), int(visible))
                    self.assertEqual('Assembly gap' in labels, visible)
                    if visible:
                        # Visible window is target +/-1 flanking genes: q span 2042810..2120190.
                        self.assertAlmostEqual(hatches[0].get_width(), 0.96 * 3000 / 77380)

    def test_isolated_observation_visible_without_an_artificial_peak(self):
        _, ax = self.plt.subplots()
        vista._draw_pub_track(ax, [5., 10., 15.], [0., 89., 0.], [0., 100., 0.],
                              5, 0, 20, [], {}, sample_step=5)
        self.assertFalse(ax.collections)
        point = next(line for line in ax.lines if line.get_zorder() == 4)
        self.assertEqual(list(point.get_xdata()), [10.])
        self.assertEqual(list(point.get_ydata()), [89.])
        self.assertNotIn(point.get_marker(), [None, '', 'None', ' '])

    def test_publication_dense_reference_names_do_not_collide(self):
        self.lv['reference']['genes'] = [dict(start=1111 + 3*i, end=1113 + 3*i, gene_key='nearby_gene_%s' % i)
                                         for i in range(6)]
        self.lv['reference']['plot_genes'] = [g['gene_key'] for g in self.lv['reference']['genes']]
        track = {'lv': self.lv, 'label': 'demo', 'profile_file': str(self.pf)}
        def inspect(fig, *args):
            fig.canvas.draw()
            labels = [text.get_window_extent() for text in fig.axes[0].texts]
            self.assertEqual(len(labels), 6)
            for i, label in enumerate(labels):
                self.assertFalse(any(label.overlaps(other) for other in labels[:i]))
            return []
        with patch.object(figure_style, 'save_figure', side_effect=inspect):
            vista.draw_publication_vista(str(self.base), 'zebrafish', 'test', self.lv, [track], 'dense')

    def test_all_n_reference_window_is_unknown_not_no_alignment(self):
        from qm3.locus import _profile_from_dense
        for sequence, unknown in [('NNNNN', True), ('ACGTA', False)]:
            with self.subTest(sequence=sequence):
                arr = np.zeros(5, dtype=bool)
                p = _profile_from_dense(arr, arr, sequence, window=5, step=5)
                _, ax = self.plt.subplots()
                flags = vista._draw_pub_track(ax, p['x'] + 2.5, p['score'], p['coverage'],
                                              5, 0, 5, [], {}, sample_step=5)
                self.assertEqual(flags['has_unknown'], unknown)
                self.assertEqual(flags['has_noaln'], not unknown)

    def test_uncovered_display_interval_marks_unknown(self):
        _, ax = self.plt.subplots()
        flags = vista._draw_pub_track(ax, [101., 106.], [88., 88.], [100., 100.],
                                      5, 0, 50, [], {}, sample_step=5)
        self.assertTrue(flags['has_unknown'])
        self.assertFalse(flags['has_noaln'])
        self.assertEqual([(p.get_x(), p.get_width()) for p in ax.patches], [(0, 50)])

    def test_legacy_match_percentage_is_not_labeled_coverage(self):
        self.lv['metrics'] = {'target_cds_alignment_pct': 38.5, 'regional_collinearity': 'REVERSED'}
        fig, _ = figure2._build_no_projection_page(self.plt, figure2._mpl()[3], self.result, self.gene)
        texts = ' '.join(t.get_text() for t in fig.texts)
        self.assertIn('match 38.5%', texts)
        self.assertNotIn('38.5% coverage', texts)
        self.assertNotIn('Inverted', texts)

    def test_multitrack_step_mismatch_is_rejected(self):
        other = copy.deepcopy(self.lv)
        other['conservation']['step'] = 30
        tracks = [{'lv': lv, 'label': str(i), 'profile_file': str(self.pf)} for i, lv in enumerate([self.lv, other])]
        for style in ('publication', 'report'):
            with self.subTest(style=style), self.assertRaisesRegex(ValueError, 'step'):
                vista.create_multi_vista_figure(str(self.base), 'zebrafish', 'test', self.lv, tracks, style=style)

    def test_report_never_fills_between_isolated_samples(self):
        fig, _ = vista._draw_vista_page(self.plt, self.result, self.gene, self.lv)
        ax = fig.axes[-1]
        self.assertEqual(len(ax.collections), 0)
        self.assertFalse(any(line.get_zorder() == 4 and len(line.get_xdata()) > 1 for line in ax.lines))
        self.assertTrue(any(p.get_x() <= 1053 and p.get_x() + p.get_width() >= 2047 for p in ax.patches))

    def test_report_rejects_mismatched_target(self):
        other = copy.deepcopy(self.lv)
        other['reference']['target'].update(start=1650, end=1820)
        tracks = [{'lv': lv, 'label': str(i), 'profile_file': str(self.pf)} for i, lv in enumerate([self.lv, other])]
        with self.assertRaisesRegex(ValueError, 'target interval'):
            vista.create_multi_vista_figure(str(self.base), 'zebrafish', 'test', self.lv, tracks, style='report')

    def test_classic_caption_matches_visible_60_percent_fill(self):
        np.savez(self.pf, x=[0., 5.], score=[60., 60.], coverage=[100., 100.])
        track = {'lv': self.lv, 'label': 'demo', 'profile_file': str(self.pf)}
        def inspect(fig, *args):
            self.assertEqual(len(fig.axes[-1].collections), 1)
            caption = ' '.join(t.get_text() for t in fig.texts)
            self.assertIn('colored peaks ≥50%', caption)
            self.assertNotIn('colored peaks ≥70%', caption)
            return []
        with patch.object(figure_style, 'save_figure', side_effect=inspect):
            vista.draw_publication_vista(str(self.base), 'zebrafish', 'test', self.lv, [track], 'classic', 'classic')

    def test_tight_user_settings_cannot_shrink_canvas(self):
        fig = self.plt.figure(figsize=(180 / 25.4, 1.0))
        fig.text(.5, .5, 'Example')
        with mpl.rc_context({'savefig.bbox': 'tight'}):
            _, svg, _ = figure_style.save_figure(fig, str(self.base / 'fixed'), 'Example')
            self.assertEqual(mpl.rcParams['savefig.bbox'], 'tight')
        width = float(ET.parse(svg).getroot().attrib['width'].removesuffix('pt'))
        self.assertAlmostEqual(width * 25.4 / 72, 180., places=3)

    def test_render_keeps_different_references_separate(self):
        args = []
        for ref in ('zebrafish', 'medaka'):
            source = self.base / (ref + '.json')
            source.write_text(json.dumps(dict(self.result, ref_species=ref)), encoding='utf-8')
            args.append(str(source))
        dest = self.base / 'out'
        self.assertEqual(render.main(args + ['-o', str(dest)]), 0)
        files = json.loads((dest / 'render_manifest.json').read_text(encoding='utf-8'))['outputs']
        self.assertEqual(len(files), len(set(files)))
        svgs = list((dest / 'figures').glob('multi_*.svg'))
        self.assertEqual(len(svgs), 2)
        labels = [' '.join(ET.parse(p).getroot().itertext()) for p in svgs]
        self.assertEqual(sum('Danio rerio' in text for text in labels), 1)
        self.assertEqual(sum('medaka' in text for text in labels), 1)

    def test_report_status_band_clears_ticks_and_long_names_fit(self):
        name = 'HER_genome_long_identifier_for_layout_regression_01'
        fig, _ = vista._draw_vista_page(self.plt, dict(self.result, query_name=name), self.gene, self.lv)
        fig.canvas.draw()
        ax = fig.axes[-1]
        self.assertTrue(ax.patches and ax.get_xticklabels())
        bottom = min(p.get_window_extent().y0 for p in ax.patches)
        self.assertLess(max(t.get_window_extent().y1 for t in ax.get_xticklabels()), bottom - 2.)
        self.assertTrue(all(fig.bbox.x0 <= t.get_window_extent().x0 and t.get_window_extent().x1 <= fig.bbox.x1 for t in fig.texts))
        self.assertIn(vista.METRIC_LABELS['score'], [t.get_text() for t in fig.texts] + [ax.get_ylabel()])

    def test_report_model_labels_clear_scale_bar(self):
        gene = {'start': 2010, 'end': 2180, 'gene_key': 'brip1', 'exons': [(2030, 2100)]}
        fig = self.plt.figure(figsize=(180 / 25.4, 1.), dpi=300)
        ax = fig.add_axes([.2, .1, .75, .62])
        vista._draw_locus_models(fig, ax, [gene], {}, 1000, 2200, label_size=7.)
        fig.canvas.draw()
        name = next(t for t in ax.texts if t.get_text() == 'brip1')
        self.assertLess(name.get_window_extent().y1 + 2, ax.lines[-3].get_window_extent().y0)
        self.assertEqual(name.get_fontstyle(), 'italic')

    def test_report_last_unavailable_track_keeps_shared_axis(self):
        tracks = [{'label': 'demo', 'lv': self.lv, 'profile_file': str(self.pf)},
                  {'label': 'absent', 'lv': {}, 'profile_file': None}]
        def inspect(fig, *args):
            axes = [ax for ax in fig.axes if ax.axison and ax.get_xlabel() == 'Reference position (kb)']
            self.assertEqual(len(axes), 1)
            self.assertEqual(axes[0].get_xlim(), (1000., 2200.))
            return []
        with patch.object(figure_style, 'save_figure', side_effect=inspect):
            vista.create_multi_vista_figure(str(self.base), 'zebrafish', 'test', self.lv, tracks, style='report')

    def test_single_mutated_transcript_has_no_plural_count(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'one_isoform')
        fig, _ = figure2._build_projected_page(self.plt, figure2._mpl()[3], result, result['genes'][2])
        labels = ' '.join(t.get_text() for t in fig.texts)
        self.assertNotIn('1 isoforms', labels)
        assessment, _ = figure2._build_no_projection_page(self.plt, figure2._mpl()[3], result, result['genes'][0])
        self.assertNotIn('1 isoforms', ' '.join(t.get_text() for t in assessment.texts))

    def test_dense_callouts_clear_other_labels_and_keep_exact_leader_origins(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'dense_callouts')
        fig, _ = figure2._build_projected_page(self.plt, figure2._mpl()[3], result, result['genes'][-1])
        fig.canvas.draw()
        ax = next(ax for ax in fig.axes if any(t.get_text() == '10' for t in ax.texts))
        labels = [t.get_bbox_patch().get_window_extent() for t in ax.texts if t.get_text().isdigit()]
        leaders = [line for line in ax.lines if line.get_zorder() == 6]
        self.assertEqual([line.get_xdata()[0] for line in leaders[-7:]],
                         [2080001, 2080013, 2080025, 2080037, 2080049, 2080061, 2080073])
        with self.subTest(check='no leader under a different number'):
            for i, line in enumerate(leaders):
                segment = line.get_transform().transform_path(line.get_path())
                self.assertFalse(any(segment.intersects_bbox(box, filled=False)
                                     for j, box in enumerate(labels) if j != i), i + 1)
        with self.subTest(check='symbols readable at print size'):
            points = [ax.transData.transform(c.get_offsets()[0]) for c in ax.collections]
            self.assertEqual(len(points), 10)
            for i, xy in enumerate(points):
                self.assertTrue(all(np.linalg.norm(xy - prev) > 5 * fig.dpi / 72 for prev in points[:i]), i + 1)

    def test_dense_events_have_numbered_key_without_invented_coordinates(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'dense')
        gene = result['genes'][-1]
        fig, _ = figure2._build_projected_page(self.plt, figure2._mpl()[3], result, gene)
        labels = [t.get_text() for ax in fig.axes for t in ax.texts]
        rows = [t.get_text() for t in fig.texts if t.get_text().partition('.')[0].isdigit()]
        self.assertEqual(sorted(int(s) for s in labels if s.isdigit()), list(range(1, 11)))
        self.assertEqual(len(rows), 10)
        loss = next(row for row in rows if 'Exon 2 loss' in row)
        self.assertIn('reference_only', loss)
        self.assertIn('1,077,100', loss)
        self.assertNotIn('scaffoldSynthetic:', loss)

    def test_reverse_terminal_loss_is_on_transcript_start_side(self):
        tx = {'strand': '-', 'exons': [{'exon': 1, 'exon_presence': 'D', 'coordinate_type': 'reference_only'},
              {'exon': 2, 'exon_presence': 'I', 'start': 400, 'end': 500},
              {'exon': 3, 'exon_presence': 'I', 'start': 100, 'end': 200}]}
        self.assertGreater(figure2._collect_events(tx)[0]['pos'], 500)

    def test_multi_query_directory_uses_its_own_v35_validation(self):
        query = self.base / 'queries' / 'example'
        proj = query / 'projection' / 'result.json'
        proj.parent.mkdir(parents=True)
        vdir = query / 'locus_validation' / 'test'
        vdir.mkdir(parents=True)
        sidecar = vdir / 'validation.json'
        self.gene.pop('locus_validation')
        proj.write_text(json.dumps(self.result), encoding='utf-8')
        self.lv['conservation']['profile_file'] = '/old/server/locus_validation/test/conservation.npz'
        self.lv['gene_key'] = 'test'
        sidecar.write_text(json.dumps(self.lv), encoding='utf-8')
        pf = vdir / 'conservation.npz'
        pf.write_bytes(self.pf.read_bytes())
        dest = self.base / 'out'
        try:
            result = render.main([str(query), '-o', str(dest)])
        except OSError as exc:
            self.fail('Cannot load selected v3.5 query directory: %s' % exc)
        self.assertEqual(result, 0)
        manifest = json.loads((dest / 'render_manifest.json').read_text(encoding='utf-8'))
        self.assertEqual({Path(item['path']) for item in manifest['sources']}, {proj, sidecar, pf})
        self.assertTrue((dest / 'figures' / 'example_test_vista.svg').is_file())

    def test_render_fails_if_vista_svg_is_missing(self):
        source = self.base / 'input.json'
        source.write_text(json.dumps(self.result), encoding='utf-8')
        dest = self.base / 'out'
        original = figure_style.save_figure
        def omit_svg(fig, base, title):
            if base.endswith('_vista'):
                fig.savefig(base + '.pdf')
                return [base + '.pdf']
            return original(fig, base, title)
        with patch.object(figure_style, 'save_figure', side_effect=omit_svg):
            with self.assertRaisesRegex(RuntimeError, 'vista'):
                render.main([str(source), '-o', str(dest)])
        self.assertFalse((dest / 'render_manifest.json').exists())
