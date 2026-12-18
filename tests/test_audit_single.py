"""Single-sample audit plots use the unfiltered local alignment profile."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from qm3 import vista_audit


class SingleAudit(unittest.TestCase):
    def setUp(self):
        scratch = Path(__file__).resolve().parents[1]/'validation'/'legacy_audit_test'
        scratch.mkdir(parents=True,exist_ok=True)
        tmp = TemporaryDirectory(dir=scratch)
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        gene = dict(gene_key='demo',start=1100,end=3900,exons=[[2300,2600]],strand='+')
        self.record = dict(reference=dict(chrom='chr1',start=1000,end=4000,plot_start=1000,
                           plot_end=4000,genes=[gene],target=gene),
                           conservation=dict(window=100,step=100,threshold=70),
                           journal_caption='Fish.A  ·  LG5  ·  LASTZ minus strand',
                           details=[[1000,2000],[2000,3000],[3000,4000]],tracks=[])
        x = np.arange(0,3000,100)
        for name,label,sub,y in [('filtered','LASTZ','sdust filter',np.full(30,np.nan)),
                                 ('quickmap','Quickmap','fast + exons',np.full(30,99)),
                                 ('local','LASTZ','Local hits',np.repeat([62,74,89],10))]:
            file = name+'.npz'
            np.savez(self.root/file,x=x,score=y,coverage=np.full(30,100))
            self.record['tracks'].append(dict(label=label,subtitle=sub,profile_file=file,filtered=name=='filtered'))

    def render(self):
        (self.root/'audit.json').write_text(json.dumps(self.record),encoding='utf-8')
        figures = {}
        def collect(fig,base,title):
            figures[Path(base).name] = fig
        with patch('qm3.figure_style.save_figure',side_effect=collect):
            vista_audit.draw(self.root,self.root/'plots')
        return figures

    def test_legacy_redraw_shows_only_local_scores_and_sample(self):
        pages = self.render()
        for name in ('overview','overview_full','target_full'):
            with self.subTest(page=name):
                fig = pages[name]
                self.assertEqual(len(fig.axes),2)  # reference and one sample
                curves = [line.get_ydata() for line in fig.axes[1].lines if line.get_zorder()==4]
                self.assertEqual(len(curves),1)
                self.assertEqual(set(curves[0]),{62,74,89})
                self.check_labels(fig,'Fish.A')

    def test_saved_sample_name_without_detail_clusters(self):
        self.record.update(query_name='Fish.B',journal_caption='LG5  ·  LASTZ minus strand (unfiltered)',details=[])
        pages = self.render()
        self.assertNotIn('target_details',pages)
        self.check_labels(pages['overview'],'Fish.B')

    def test_detail_peaks_and_ticks_share_one_row(self):
        fig = self.render()['target_details']
        self.assertEqual(len(fig.axes),3)
        self.assertEqual(len({a.get_position().y0 for a in fig.axes}),1)
        self.assertTrue(all(len(a.get_xticks())==3 for a in fig.axes))
        self.assertEqual([t.get_text() for t in fig.texts if t.get_text().startswith('Peak ')],
                         ['Peak 62%','Peak 74%','Peak 89%'])
        self.check_labels(fig,'Fish.A')

    def check_labels(self,fig,sample):
        labels = [t.get_text() for t in fig.texts]
        keys = [t.get_text() for legend in fig.legends for t in legend.get_texts()]
        self.assertIn(sample,labels)
        self.assertIn('Below 70%',keys)
        self.assertFalse(set(labels+keys) & {'Quickmap','fast + exons','LASTZ','Local hits',
                                            'sdust filter','Excluded by sdust'})
        self.assertTrue(any('LASTZ' in s and 'unfiltered' in s for s in labels))
