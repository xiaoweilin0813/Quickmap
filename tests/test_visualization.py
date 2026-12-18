"""Scientific rendering regressions; fixtures are synthetic, not biological evidence."""
import unittest
import numpy as np
from qm3.figure2 import _mpl
from qm3 import figure_vista as vista


class ConservationGeometry(unittest.TestCase):
    def setUp(self):
        self.plt = _mpl()[0]
        self.fig, self.ax = self.plt.subplots()

    def tearDown(self):
        self.plt.close(self.fig)

    def test_peak_fill_uses_display_baseline(self):
        vista._fill_publication_peaks(self.ax, np.array([0., 5., 10.]),
            np.array([60., 90., 60.]), np.zeros(3, bool), 70.,
            {'exon': 'blue', 'non': 'red'}, 1.)
        vertices = np.concatenate([p.vertices for c in self.ax.collections for p in c.get_paths()])
        self.assertEqual(vertices[:, 1].min(), 50.)
        self.assertAlmostEqual(vertices[:, 0].min(), 5. / 3.)
        self.assertAlmostEqual(vertices[:, 0].max(), 25. / 3.)

    def test_exact_exon_boundary_inside_sampling_interval(self):
        vista._fill_publication_peaks(self.ax, np.array([100., 150.]),
            np.array([90., 90.]), np.array([False, True]), 70.,
            {'exon': 'blue', 'non': 'red'}, 1., exon_intervals=[(125., 160.)])
        paths = [p.vertices for c in self.ax.collections for p in c.get_paths()]
        self.assertEqual(sorted((float(p[:, 0].min()), float(p[:, 0].max())) for p in paths),
                         [(100., 125.), (125., 150.)])

    def test_missing_samples_break_curve(self):
        vista._draw_pub_track(self.ax, np.array([0., 5., 10., 100., 105.]),
            np.full(5, 80.), np.full(5, 100.), 100, 0, 110, [], {}, sample_step=5.)
        curves = [ln for ln in self.ax.lines if len(ln.get_xdata()) >= 2 and ln.get_zorder() == 4]
        self.assertTrue(curves)
        self.assertFalse(any(np.min(ln.get_xdata()) <= 10 and np.max(ln.get_xdata()) >= 100 for ln in curves))

    def test_gap_coordinates_are_not_expanded(self):
        vista._draw_pub_track(self.ax, np.arange(0., 55., 5.), np.full(11, 80.),
            np.full(11, 100.), 100, 0, 50, [], {}, gap_ranges=[(22., 28.)], sample_step=5.)
        gaps = [p for p in self.ax.patches if p.get_hatch()]
        self.assertEqual(len(gaps), 1)
        self.assertEqual((gaps[0].get_x(), gaps[0].get_width()), (22., 6.))

    def test_unknown_is_not_reported_as_no_alignment(self):
        flags = vista._draw_pub_track(self.ax, np.array([0., 5., 10.]),
            np.full(3, np.nan), np.full(3, np.nan), 100, 0, 10, [], {}, sample_step=5.)
        self.assertFalse(flags['has_noaln'])
        self.assertTrue(flags['has_unknown'])


class FigureDataContracts(unittest.TestCase):
    def test_inferred_loss_does_not_cover_present_exon(self):
        from qm3.figure2 import _collect_events
        tx = {'exons': [
            {'exon': 1, 'exon_presence': 'I', 'start': 100, 'end': 200},
            {'exon': 2, 'exon_presence': 'D', 'coordinate_type': 'query_inferred', 'start': 100, 'end': 200},
            {'exon': 3, 'exon_presence': 'I', 'start': 400, 'end': 500}]}
        events = _collect_events(tx)
        self.assertEqual(len(events), 1)
        self.assertTrue(events[0]['inferred'])
        self.assertFalse(events[0]['box'])
        self.assertGreater(events[0]['pos'], 200)
        self.assertLess(events[0]['pos'], 400)

    def test_long_identifier_wrapping_keeps_every_character(self):
        from qm3.figure_style import measure_text, wrap_text
        text = 'Synthetic_comparison_with_a_long_technical_sample_name'
        lines = wrap_text(text, 1.1, 7.)
        self.assertEqual(''.join(lines), text)
        self.assertTrue(all(measure_text(s, 7.) <= 1.1 for s in lines))

    def test_tracks_use_their_own_reference_start(self):
        from unittest.mock import patch, MagicMock
        from qm3.figure_style import save_figure
        lv = {'reference': {'start': 1000, 'end': 2000, 'chrom': 'chr1'},
              'conservation': {'window': 100, 'threshold': 70., 'step': 5}}
        tr_lv = {'reference': {'start': 1200, 'end': 2200, 'chrom': 'chr1'},
                 'conservation': {'window': 100, 'threshold': 70., 'step': 5}}
        loaded = MagicMock()
        loaded.__enter__.return_value = {'x': np.array([0., 5.]), 'score': np.array([80., 80.]),
                                         'coverage': np.array([100., 100.])}
        flags = dict.fromkeys(['has_exon', 'has_non', 'has_low', 'has_noaln', 'has_gap', 'has_unknown'], False)
        with patch('qm3.figure_vista.os.path.isfile', return_value=True), patch('qm3.figure_vista.np.load', return_value=loaded), \
             patch('qm3.figure_vista._draw_pub_track', return_value=flags) as draw, \
             patch('qm3.figure_style.save_figure', return_value=[]):
            vista.draw_publication_vista('.', 'zebrafish', 'demo', lv,
                [{'label': 'sample', 'lv': tr_lv, 'profile_file': 'selected.npz'}], 'demo')
        np.testing.assert_array_equal(draw.call_args.args[1], np.array([1250., 1255.]))

    def test_track_threshold_mismatch_is_explicit(self):
        from unittest.mock import patch
        lv = {'reference': {'start': 1000, 'end': 2000, 'chrom': 'chr1'}, 'conservation': {'threshold': 70.}}
        track = {'label': 'sample', 'profile_file': 'selected.npz',
                 'lv': {'reference': lv['reference'], 'conservation': {'threshold': 80.}}}
        with patch('qm3.figure_vista.os.path.isfile', return_value=True), self.assertRaisesRegex(ValueError, 'threshold differs'):
            vista.draw_publication_vista('.', 'zebrafish', 'demo', lv, [track], 'demo')
        _mpl()[0].close('all')


if __name__ == '__main__':
    unittest.main()
