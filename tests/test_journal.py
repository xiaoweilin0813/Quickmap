"""Contracts for the journal plate and the optional local-alignment audit."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import importlib.util
import numpy as np
from qm3 import figure_vista as v, cli


class Journal(unittest.TestCase):
    def setUp(self):
        self.plt = v._mpl()[0]
        self.addCleanup(self.plt.close, 'all')
        tmp = TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(tmp.cleanup)
        self.file = str(Path(tmp.name) / 'a.npz')
        np.savez(self.file, x=np.arange(0, 91, 5), score=[91, 81, 10, 0, np.nan] + [85]*14,
                 coverage=[100, 100, 20, 0, 0] + [100]*14)
        g = dict(gene_key='demo', start=1030, end=1080, exons=[[1031, 1040], [1070, 1080]], strand='-')
        self.lv = dict(reference=dict(start=1000, end=1100, chrom='chr1', genes=[g], target=g),
                       conservation=dict(window=10, step=5, threshold=70), assembly=dict(gap_ref_ranges=[[1050, 1060]]))

    def plate(self, n=3):
        tracks = [dict(lv=self.lv, label='sample'+str(i), subtitle='method '+str(i),
                       profile_file=self.file) for i in range(n)]
        return v._vista_plate(self.plt, 'zebrafish', 'demo', self.lv, tracks, 'journal')

    def test_cli_exposes_journal_in_both_help_and_parser(self):
        self.assertIn('journal', cli.RUN_HELP)
        self.assertEqual(cli._run_parser().parse_args(['--vista-style','journal']).vista_style, 'journal')

    def test_shared_model_and_axis_with_no_report_headers(self):
        f = self.plate()
        labels = [t.get_text() for t in f.texts]
        self.assertIn('Reference', labels)
        self.assertIn('method 2', labels)
        self.assertNotIn('Regional overview', labels)
        self.assertEqual(sum(t.get_rotation() == 90 for t in f.texts), 1)
        self.assertEqual(len(f.axes), 4)
        self.assertEqual([len(a.get_xticks()) > 0 for a in f.axes[1:]], [False, False, True])
        self.assertTrue(all(a.get_xlim() == (1000., 1100.) for a in f.axes))
        self.assertTrue(any(list(l.get_xdata()) == [1030, 1030, 1080, 1080] for l in f.axes[0].lines))

    def test_gap_unknown_and_unaligned_have_separate_keys_without_target_wash(self):
        fig = self.plate(1)
        keys = [t.get_text() for leg in fig.legends for t in leg.get_texts()]
        self.assertNotIn('Target interval', keys)
        for key in ['Below 70%', 'No alignment', 'Assembly gap', 'Not sampled / unknown', 'Exonic', 'Non-exonic']:
            self.assertIn(key, keys)
        ax = fig.axes[-1]
        self.assertEqual(ax.get_facecolor(), (1.,1.,1.,1.))
        self.assertEqual([list(l.get_xdata()) for l in ax.lines if l.get_zorder()==4],
                         [[1005,1010,1015],[1030,1035,1040,1045],list(range(1060,1100,5))])

    def test_full_range_preserves_weak_score_without_connecting_missing_centers(self):
        f = self.plt.figure()
        ax = f.add_subplot()
        v._draw_pub_track(ax, [5,10,15,20,25], [12,25,0,78,94], [25,40,0,100,100],
                          10,0,30,[],{},style='journal',sample_step=5,ymin=0)
        self.assertEqual(ax.get_ylim(), (0.,100.))
        self.assertEqual([list(l.get_ydata()) for l in ax.lines if l.get_zorder()==4],[[12,25],[78,94]])
        self.assertEqual(min(ax.collections[0].get_paths()[0].vertices[:,1]),0)

    def test_full_range_single_query_and_disclosure(self):
        self.lv['figure_note'] = 'Synthetic validation only'
        fig = self.plate(1)
        self.assertIn('Synthetic validation only', [t.get_text() for t in fig.texts])
        self.assertIn('sample0', [t.get_text() for t in fig.texts])


    def test_one_shared_axis_for_unavailable_final_query(self):
        tracks = [dict(label='A',lv=self.lv,profile_file=self.file),dict(label='missing',lv=self.lv)]
        fig = v._vista_plate(self.plt,'zebrafish','demo',self.lv,tracks,'journal')
        self.assertIn('No usable conservation profile',[t.get_text() for t in fig.axes[-1].texts])
        self.assertTrue(len(fig.axes[-1].get_xticks()))
        self.assertFalse(len(fig.axes[1].get_xticks()))

    def test_missing_grid_is_not_plotted_as_a_contiguous_score(self):
        _, ax = self.plt.subplots()
        with self.assertRaisesRegex(ValueError,'step'):
            v._draw_pub_track(ax,[10,15,85],[88,70,91],[95,85,100],10,0,90,[],{},style='journal')


class LocalAudit(unittest.TestCase):
    def function(self):
        self.assertIsNotNone(importlib.util.find_spec('qm3.vista_audit'))
        from qm3.vista_audit import best_windows
        return best_windows

    def test_adjacent_overlapping_hits_share_one_detail_but_distant_hits_do_not(self):
        from qm3 import vista_audit as audit
        self.assertTrue(hasattr(audit,'detail_ranges'))
        self.assertEqual(audit.detail_ranges([(4500,4750),(4550,4680),(7000,7100)]),
                         [(4125,5125),(6550,7550)])

    def test_mask_excluded_hits_are_distinguished_from_no_alignment(self):
        from qm3 import vista_audit as audit
        self.assertTrue(hasattr(audit,'filtered_profile'))
        y, a = audit.filtered_profile([0,65,0], [0,92,0], [0,92,75])
        np.testing.assert_equal(y,[0,65,np.nan])
        np.testing.assert_equal(a,[0,92,np.nan])

    def test_overlapping_blocks_do_not_manufacture_a_perfect_peak(self):
        calc = self.function()
        score, cov = calc('ACGTACGT', [(0,'ACGT','ACGT'),(4,'ACGT','ACGT')], [0], 8)
        np.testing.assert_equal(score, [50.])
        np.testing.assert_equal(cov, [50.])

    def test_gapped_strings_and_all_n_windows(self):
        calc = self.function()
        score,cov = calc('ACGTNNNN', [(0,'A-CGT','ATG-T')], [0,4], 4)
        np.testing.assert_equal(score,[50.,np.nan])
        np.testing.assert_equal(cov,[75.,0.])

    def test_zero_matches_still_count_aligned_bases(self):
        score,cov = self.function()('ACGTACGT', [(0,'ACGT','TGCA')], [0,4], 4)
        np.testing.assert_equal(score, [0.,0.])
        np.testing.assert_equal(cov,[100.,0.])
