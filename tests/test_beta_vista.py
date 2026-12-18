"""Position, missing-data and layout checks independent of private result files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import numpy as np
from qm3 import figure2, figure_style, figure_vista as vista, figure_synteny


class BetaVista(unittest.TestCase):
    def setUp(self):
        self.plt = figure2._mpl()[0]
        self.addCleanup(self.plt.close, 'all')
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.pf = self.base / 'track.npz'
        self.x = np.arange(0, 99901, 5)
        self.y = np.zeros(len(self.x))
        self.y[1000:1040] = 88
        self.y[15800:15850] = 93
        self.target = dict(start=30000, end=40000, gene_key='locus', is_target=True,
                           exons=[[30050, 31200]], cds=[[30100, 31000]], strand='+')
        self.lv = {'reference': dict(start=0, end=100000, chrom='chr01', genes=[self.target],
                     target=self.target, zoom_start=25000, zoom_end=45000),
                   'conservation': dict(window=100, step=5, threshold=70., profile_file=str(self.pf))}

    def plate(self, style='publication'):
        np.savez(self.pf, x=self.x, score=self.y, coverage=np.where(self.y > 0, 100., 0.))
        track = {'label':'sample', 'lv':self.lv, 'profile_file':str(self.pf)}
        if style == 'report':
            return vista._draw_vista_page(self.plt, {'query_name':'sample'}, {'gene_key':'locus'}, self.lv)[0]
        with patch.object(figure_style, 'save_figure', return_value=[]) as save:
            vista.draw_publication_vista(str(self.base), 'zebrafish', 'locus', self.lv, [track], 'demo', style)
        return save.call_args.args[0]

    @staticmethod
    def text(fig):
        return ' '.join(t.get_text() for t in fig.texts + [t for a in fig.axes for t in a.texts])

    def test_flank_details_preserve_full_span_and_raw_window_centers(self):
        for style in ('publication', 'report'):
            with self.subTest(style=style):
                fig = self.plate(style)
                axes = [a for a in fig.axes if a.axison]
                self.assertIn((0., 100000.), [a.get_xlim() for a in axes])
                if style == 'report':
                    self.assertIn((25000., 45000.), [a.get_xlim() for a in axes])
                closeups = [a for a in axes if a.get_xlim()[1] - a.get_xlim()[0] < 10000]
                self.assertEqual(len(closeups), 2)
                self.assertAlmostEqual(np.diff(closeups[0].get_xlim())[0], np.diff(closeups[1].get_xlim())[0])
                for ax, expected, count in zip(closeups, [5050, 79050], [40, 50]):
                    curves = [ln for ln in ax.lines if ln.get_zorder() == 4]
                    self.assertEqual(len(curves), 1)
                    np.testing.assert_equal(curves[0].get_xdata(), expected + 5*np.arange(count))
                self.assertIn('0 / 2,000', self.text(fig))

    def test_unknown_gap_and_missing_centers_never_become_zero_alignment_claims(self):
        for mode in ('unknown', 'gap', 'missing', 'all masked'):
            with self.subTest(mode=mode):
                self.lv.pop('assembly', None)
                if mode == 'unknown': self.y[6100] = np.nan
                if mode == 'gap':
                    self.y[6100] = 0
                    self.lv['assembly'] = {'gap_ref_ranges': [[31231, 31232]]}
                if mode == 'missing':
                    self.x = np.delete(self.x, 6200); self.y = np.delete(self.y, 6200)
                if mode == 'all masked': self.y[:] = np.nan
                text = self.text(self.plate())
                self.assertNotIn('0 / 2,000', text)
                self.assertIn('incomplete', text.lower())

    def test_dense_signal_stays_compact_and_keeps_color_contrast(self):
        self.y[:] = 96.
        fig = self.plate()
        axes = [a for a in fig.axes if a.axison]
        self.assertEqual(len(axes), 1)
        self.assertIn('2,000 / 2,000', self.text(fig))
        polygons = [c.get_paths()[0].vertices for c in axes[0].collections]
        self.assertTrue(all(min(p[:,1]) == 50. and max(p[:,1]) == 96. for p in polygons))
        self.assertIn((30050., 31200.), [(min(p[:,0]), max(p[:,0])) for p in polygons])

    def test_dense_internal_dropout_is_located_without_filling_the_break(self):
        self.y[:] = 98.
        self.y[6100:6120] = 0.
        fig = self.plate('report')
        views = [a for a in fig.axes if a.axison and np.diff(a.get_xlim())[0] < 3000]
        self.assertEqual(len(views), 1)
        a = views[0]
        self.assertLess(a.get_xlim()[0], 30550)
        self.assertGreater(a.get_xlim()[1], 30645)
        for c in a.collections:
            for p in c.get_paths():
                self.assertFalse(min(p.vertices[:,0]) < 30550 < max(p.vertices[:,0]))

    def test_no_details_for_gap_only_or_below_threshold_flanks(self):
        self.lv['assembly'] = {'gap_ref_ranges': [[5000, 5500]]}
        self.lv['conservation']['threshold'] = 95
        fig = self.plate()
        self.assertEqual(sum(a.axison for a in fig.axes), 1)
        self.assertIn('0 / 2,000', self.text(fig))
        self.assertIn('95%', self.text(fig))

    def test_clipping_keeps_neighbor_status_but_never_adds_curve_samples(self):
        for edge, gap, unknown in [(0., [], False), (np.nan, [], True), (np.nan, [(0, 3)], False)]:
            with self.subTest(edge=edge, gap=gap):
                _, ax = self.plt.subplots()
                info = vista._draw_pub_track(ax, [0, 5, 10, 15], [edge, 92, 88, 60],
                    [0, 100, 100, 90], 100, 1, 14, [], {}, sample_step=5, gap_ranges=gap)
                self.assertEqual(info['has_unknown'], unknown)
                self.assertEqual(info['has_noaln'], edge == 0.)
                self.assertTrue(info['has_low'])
                self.assertEqual(info['has_gap'], bool(gap))
                curve, = [ln for ln in ax.lines if ln.get_zorder() == 4]
                np.testing.assert_equal(curve.get_xdata(), [5, 10])
                self.assertTrue(all(1 <= p.get_x() < p.get_x()+p.get_width() <= 14 for p in ax.patches))

    def test_score_cannot_cross_a_short_unsampled_strip(self):
        _, ax = self.plt.subplots()
        info = vista._draw_pub_track(ax, [0, 5, 11, 16], [90]*4, [100]*4,
            100, 0, 16, [], {}, sample_step=5)
        self.assertTrue(info['has_unknown'])
        self.assertEqual(len(ax.collections), 2)
        for c in ax.collections:
            self.assertLessEqual(np.ptp(c.get_paths()[0].vertices[:, 0]), 5)

    def test_gap_fully_covering_missing_samples_does_not_add_unknown_key(self):
        _, ax = self.plt.subplots()
        info = vista._draw_pub_track(ax, [0, 5, 15, 20], [90]*4, [100]*4,
            100, 0, 20, [], {}, sample_step=5, gap_ranges=[(7.5, 12.5)])
        self.assertTrue(info['has_gap'])
        self.assertFalse(info['has_unknown'])
        self.assertEqual(len(ax.collections), 2)

    def test_legend_matches_fill_and_target_in_every_panel(self):
        self.y[:] = 96.
        self.y[6100:6120] = 0.
        self.y[20:30] = 60.
        self.lv['assembly'] = {'gap_ref_ranges': [[2300, 2400]]}
        fig = self.plate('report')
        fig.canvas.draw()
        keys = {t.get_text(): p.get_facecolor() for leg in fig.legends
                for t, p in zip(leg.get_texts(), leg.get_patches())}
        self.assertIn('Target interval', keys)
        for ax in (a for a in fig.axes if a.axison):
            for c in ax.collections:
                self.assertTrue(any(np.allclose(c.get_facecolor()[0], keys[k]) for k in ['Exonic', 'Non-exonic']))
            self.assertTrue(any(np.allclose(p.get_facecolor(), keys['Target interval']) for p in ax.patches))
        caption = next(t for t in fig.texts if 'colored peaks' in t.get_text())
        self.assertGreater(caption.get_window_extent().y0, 0)
        self.assertTrue(all(l.get_window_extent().y0 > caption.get_window_extent().y1 for l in fig.legends))

    def test_projection_label_distinguishes_primary_call_from_secondary_assessment(self):
        from render_gallery import build_fixture
        result = build_fixture(self.base / 'events')
        gene = result['genes'][2]
        gene['locus_validation'] = {'validation_name': 'Target present with coding disruption'}
        fig, _ = figure2._build_projected_page(self.plt, figure2._mpl()[3], result, gene)
        labels = [line for t in fig.texts for line in t.get_text().splitlines()]
        self.assertTrue(any('Projection' in s and '(L)' in s for s in labels))
        self.assertIn('Secondary assessment: Target present with coding disruption', labels)

    def test_help_reports_the_running_version(self):
        from qm3 import cli, __version__
        self.assertIn(__version__, cli.RUN_HELP.splitlines()[0])

    def test_schematic_shows_only_target_and_immediate_flanks(self):
        from render_gallery import build_fixture
        j = build_fixture(self.base / 'syn')
        gene = j['genes'][0]
        for mode in ('schematic', 'genomic'):
            with self.subTest(layout=mode):
                fig, _ = figure_synteny._draw_synteny_figure(self.plt, figure2._mpl()[3], j, gene,
                    gene['locus_validation'], layout=mode, orientation='normalized')
                texts = [t.get_text().replace('† ', '') for t in fig.axes[0].texts]
                for key in ('tbx2b', 'brip1', 'tbx4'):
                    labels = [t.get_position() for t in fig.axes[0].texts if t.get_text().replace('† ', '') == key]
                    self.assertEqual(len(labels), 2)
                    if mode == 'schematic':
                        self.assertAlmostEqual(labels[0][0], labels[1][0])
                for key in ('bcas3', 'lhx1a'):
                    self.assertNotIn(key, texts)
