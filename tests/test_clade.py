import importlib.util
from pathlib import Path
import contextlib, io, json, tempfile, unittest
import numpy as np
from qm3 import cli, catalog


class CladeTest(unittest.TestCase):
    def setUp(self):
        self.assertIsNotNone(importlib.util.find_spec('qm3.clades'), 'no clade selection yet')
        from qm3 import clades
        self.c = clades
        self.keys = ('zebrafish', 'stickleback', 'pike', 'medaka')

    def test_preset_exactly_four_no_fugu(self):
        panel = self.c.members('teleost')
        self.assertEqual(set(panel), set(self.keys))
        self.assertEqual({catalog.resolve_species(x)['common_name'] for x in panel},
                         {'Danio rerio','Gasterosteus aculeatus','Esox lucius','Oryzias latipes'})
        with self.assertRaises(ValueError): self.c.members('primates')

    def test_missing_or_empty_indexes_fail_before_comparison(self):
        with tempfile.TemporaryDirectory() as d:
            lib = catalog.RefLibrary(d)
            for key in self.keys:
                p = Path(d)/key
                p.mkdir()
                row = lib.resolve(key)
                (p/'meta.json').write_text(json.dumps(dict(row,complete=True,n_genes=3,n_transcripts=4)))
                for name in ('genome.fa','transcripts.bed','isoforms.tsv','genes.tsv.gz','proteins.faa','chrom.sizes'):
                    (p/name).write_text('x')
            self.c.require_panel(lib,'teleost')
            (Path(d)/'pike'/'proteins.faa').write_text('')
            (Path(d)/'medaka'/'meta.json').unlink()
            with self.assertRaisesRegex(RuntimeError,'(?s)(pike.*medaka|medaka.*pike)'):
                self.c.require_panel(lib,'teleost')

    def test_mean_not_first_and_both_groups_sorted(self):
        # First sample is closer to pike. Pooled minimum is stickleback.
        m={'Q2':dict(zip(self.keys,[.35,.13,.11,.24])), 'Q1':dict(zip(self.keys,[.31,.07,.21,.15]))}
        ref={'zebrafish':.36,'stickleback':0,'pike':.24,'medaka':.19}
        for rows in [m,dict(reversed(list(m.items())))]:
            sp,means=self.c.nearest(self.keys,rows)
            self.assertEqual(sp,'stickleback')
            self.assertAlmostEqual(means[sp],.10)
            self.assertEqual(self.c.order(sp,rows,ref),(['medaka','pike','zebrafish'],['Q1','Q2']))

    def test_ties_and_unknown_distances(self):
        q={'B':dict.fromkeys(self.keys,.1),'A':dict.fromkeys(self.keys,.1)}
        sp,_=self.c.nearest(self.keys,q)
        self.assertEqual(sp,'medaka')
        self.assertEqual(self.c.order(sp,q,dict.fromkeys(self.keys,.2))[1],['A','B'])
        for x in [None, -0.1, np.nan, np.inf]:
            q['A']['pike']=x
            with self.assertRaises(ValueError):self.c.nearest(self.keys,q)

    def test_mash_from_counts_and_zero_overlap_rejected(self):
        self.assertAlmostEqual(self.c.distance({'query_hashes':'120','ref_hashes':'80','shared_hashes':'50'}),.0330070086,places=8)
        with self.assertRaises(ValueError):self.c.distance({'query_hashes':'120','ref_hashes':'80','shared_hashes':'0'})

    def test_panel_label_checks(self):
        for labels in [['x','X'],['bad/dir'],['..'],['A','A']]:
            with self.assertRaises(ValueError): self.c.validate_labels(labels)


class EntryTest(unittest.TestCase):
    def test_unprepared_clade_is_actionable(self):
        with tempfile.TemporaryDirectory() as d:
            err=io.StringIO()
            with contextlib.redirect_stderr(err):
                try: code=cli.main(['--clade','teleost','-g','tbx4','q.fa','--ref-dir',d,'-o',str(Path(d)/'out')])
                except SystemExit as e:code=e.code
            self.assertEqual(code,2)
            self.assertIn('ref download --clade teleost',err.getvalue())
            self.assertFalse((Path(d)/'out').exists())

    def test_clade_rejects_unsupported_explicit_style(self):
        err=io.StringIO()
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stderr(err),self.assertRaises(SystemExit):
            cli.main(['--ref-dir',d,'--clade','teleost','--vista-style','classic','-g','tbx4','q.fa'])
        self.assertIn('journal-full',err.getvalue())

    def test_single_and_list_use_same_panel(self):
        p=cli._run_parser()
        self.assertIn('clade',vars(p.parse_args([])))
        for argv in [['q.fa'],['--query-list','input.tsv']]:
            self.assertEqual(p.parse_args(['--clade','teleost']+argv).clade,'teleost')


class PanelTest(unittest.TestCase):
    def setUp(self):
        self.assertIsNotNone(importlib.util.find_spec('qm3.panel'), 'no multi-species alignment yet')
        from qm3 import panel
        self.p=panel

    def test_reverse_parts_match_query_flanks_without_target_projection(self):
        r=dict(start=100,end=900,plot_start=200,plot_end=800,target=dict(start=410,end=520))
        q=dict(start=1000,end=1750,chrom='LG')
        a=[dict(gene='L',ref_start=220,ref_end=330,chrom='LG',start0=1500,end0=1650,ref_strand='+',strand='-',identity=.85,coverage=.9),
           dict(gene='R',ref_start=550,ref_end=780,chrom='LG',start0=1100,end0=1200,ref_strand='-',strand='+',identity=.8,coverage=.9)]
        strand,parts=self.p.partitions(r,q,a,50)
        self.assertEqual(strand,'minus')
        self.assertEqual(parts,[(150,330,1500,1720),(330,550,1200,1500),(550,850,1030,1200)])
        a[1]['strand']='-'
        with self.assertRaises(ValueError): self.p.partitions(r,q,a,50)

    def test_manifest_keeps_sample_named_sample_in_both_orders(self):
        from qm3.multi import read_query_manifest
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'a.fa').write_text('>A\nACGT\n')
            (p/'b.fa').write_text('>B\nACGG\n')
            for prefix,content in [('', 'sample\ta.fa\nB\tb.fa\n'),('', 'B\tb.fa\nsample\ta.fa\n'),
                                   ('# two fish\nlabel\tgenome\n','sample\ta.fa\nB\tb.fa\n')]:
                (p/'m.tsv').write_text(prefix+content)
                self.assertEqual(sorted(r['label'] for r in read_query_manifest(p/'m.tsv')),['B','sample'])

    def test_duplicate_assembly_not_counted_twice_or_as_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            a,b,c=[Path(tmp)/name for name in ('A','B','C')]
            a.write_bytes(b'>a\nACGT\n'); b.write_bytes(a.read_bytes()); c.write_bytes(b'>a\nACGG\n')
            self.assertTrue(hasattr(self.p,'check_assemblies'))
            self.p.check_assemblies({'A':a,'B':c},{})
            for queries,refs in [({'A':a,'B':a},{}),({'A':a,'B':b},{}),({'A':a},{'medaka':b})]:
                with self.assertRaisesRegex(ValueError,'[Dd]uplicate'):self.p.check_assemblies(queries,refs)

    def test_cut_uses_projected_transcript_not_outer_utr(self):
        hit=dict(ref_chrom='chr',ref_strand='+',tx_name='tx1',ref_cds_blocks=[['chr',80,220],['chr',310,330]],
                 query_chrom='q',query_start0=800,query_end0=1050,strand='-',identity=.8,coverage=.7)
        self.assertTrue(hasattr(self.p,'flank_anchor'))
        a=self.p.flank_anchor(dict(chrom='chr',gene_key='L',start=20,end=600,strand='+'),hit)
        self.assertEqual((a['ref_start'],a['ref_end'],a['start0'],a['end0']),(80,330,800,1050))

    def test_identical_genomes_score_100_across_both_search_cuts(self):
        ref='ACGT'*300
        cores=[(0,400,0,400),(400,800,400,800),(800,1200,800,1200)]
        self.assertTrue(hasattr(self.p,'search_ranges'))
        regions=self.p.search_ranges(cores,100)
        blocks=[(a,ref[a:b],ref[c:d],True) for a,b,c,d in regions]
        profile=self.p.score_windows(ref,blocks,np.arange(0,1101,5),100)
        np.testing.assert_allclose(profile['score'],100)
        reverse=[(0,400,800,1200),(400,800,400,800),(800,1200,0,400)]
        self.assertEqual(self.p.search_ranges(reverse,100),[(0,500,700,1200),(300,900,300,900),(700,1200,0,500)])

    def test_failed_build_never_exposes_partial_index(self):
        from qm3 import pipeline
        from unittest.mock import patch
        import os,subprocess
        with tempfile.TemporaryDirectory() as tmp,patch.dict(os.environ,QUICKMAP3_CACHE_DIR=tmp):
            genome=Path(tmp)/'genome.fa';genome.write_bytes(b'>t\nACGT\n')
            def interrupted(cmd,**kwargs):
                Path(cmd[cmd.index('-d')+1]).write_bytes(b'a'*1024)
                return subprocess.CompletedProcess(cmd,1)
            with patch.object(pipeline.subprocess,'run',interrupted),self.assertRaises(RuntimeError):
                pipeline.prepare_genome_index(str(genome),1)
            self.assertEqual(list((Path(tmp)/'mpi').glob('*.mpi')),[])

    def test_filtered_hits_do_not_disappear_from_raw_score(self):
        ref='ACGTACGTNNNNACGT'
        scores=self.p.score_windows(ref,[(0,'ACGT','ACGT',False),(4,'ACGT','ACGC',True)],np.array([0,4,8,12]),4)
        np.testing.assert_allclose(scores['score'],[100,75,np.nan,0],equal_nan=True)
        np.testing.assert_allclose(scores['coverage'],[100,100,0,0])
        np.testing.assert_array_equal(scores['dust_sensitive'],[True,False,False,False])
        self.assertTrue(np.isnan(scores['strict_score'][0]))
        self.assertEqual(scores['strict_score'][3],0)

    def test_redraw_one_curve_per_assembly_preserves_roles_and_audit(self):
        import hashlib
        from xml.etree import ElementTree as ET
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as tmp:
            root=Path(tmp)
            g=dict(gene_key='tbx4',start=30,end=80,exons=[[45,52]],strand='+')
            lv=dict(reference=dict(start=0,end=100,plot_start=5,plot_end=95,chrom='chr',target=g,genes=[g]),
                    conservation=dict(window=10,step=5,threshold=70),annotation_name='Test fish',ref_species='anchor',tracks=[])
            for i,label in enumerate(['Near','Middle','Far','User']):
                pf=root/(str(i)+'.npz')
                np.savez(pf,x=np.arange(0,91,5),score=np.full(19,73+i),coverage=np.full(19,90),dust_sensitive=np.arange(19)==9)
                lv['tracks'].append(dict(label=label,role='query' if i==3 else 'reference',distance=.1*i,
                    profile_file=pf.name,sha256=hashlib.sha256(pf.read_bytes()).hexdigest(),assembly={'unmapped_gap_count':int(i==0)}))
            lv['tracks'][0].update(query=dict(chrom='NC_019871.2',start=29904379,end=30073456),strand='minus')
            lv['tracks'][1].update(query=dict(chrom='no_end',start=10))
            lv['tracks'][3].update(query=dict(chrom='LG5',start=0,end=12345),strand='plus')
            model=root/'panel.json'
            model.write_text(json.dumps(lv))
            self.assertTrue(hasattr(self.p,'redraw'))
            self.p.redraw(model,root/'plots')
            view=ET.parse(root/'plots/figures/multi_tbx4_vista.svg')
            text=[''.join(t.itertext()) for t in view.iter() if t.tag.endswith('}text')]
            self.assertEqual([s for s in text if s in ('Near','Middle','Far','User')],['Near','Middle','Far','User'])
            self.assertIn('Test fish',text)
            for suffix in ('','_full','_target'):
                doc=ET.parse(root/'plots/figures'/('multi_tbx4_vista'+suffix+'.svg'))
                names=[''.join(t.itertext()) for t in doc.findall('.//{*}text')]
                self.assertEqual(names[names.index('Near')+1],'NC_019871.2:29,904,380–30,073,456')
                self.assertEqual(names[names.index('User')+1],'LG5:1–12,345')
                self.assertNotRegex(' '.join(names),r'chr:|no_end|None:')
            self.assertNotRegex(' '.join(text),r'D =|Reference annotation|Query |LASTZ|Mash|bp window|threshold|Reference position|unplaced gap')
            self.assertIn('Mask-sensitive',text)
            self.assertIn('10 bp',text)
            self.assertNotIn('UTR',text)  # No CDS annotation in this fixture
            self.assertEqual(json.loads(model.read_text()),lv)
            self.assertEqual(len([t for t in view.iter() if t.get('id','').startswith('axes_')]),5)
            with self.assertRaises(ValueError):self.p.redraw(model,root/'plots')
            pf.write_bytes(b'broken')
            with self.assertRaisesRegex(ValueError,'digest'):self.p.redraw(model,root/'new')

    def test_paper_query_interval_below_single_label_and_clear_of_axis(self):
        from qm3 import journal
        from matplotlib import pyplot as plt
        g=dict(start=100,end=800,gene_key='t',strand='-')
        lv=dict(reference=dict(g,chrom='ref_id',genes=[g],target=g),annotation_name='Test species',
                conservation=dict(window=10,step=5))
        track=dict(label='Sample',role='query',query=dict(chrom='NC_019871.2',start=29904379,end=30073456))
        fig=journal.plate(plt,'test','t',lv,[track])
        self.addCleanup(plt.close,fig)
        fig.canvas.draw()
        boxes={t.get_text():t.get_window_extent() for t in fig.texts}
        key='NC_019871.2:29,904,380–30,073,456'
        self.assertIn(key,boxes)
        self.assertLess(boxes[key].y1,boxes['Sample'].y0)
        self.assertLess(boxes[key].x1,boxes['Conservation (%)'].x0)
        self.assertGreater(boxes[key].y0,fig.axes[-1].bbox.y0)
        self.assertFalse(any('ref_id' in k for k in boxes))

    def test_paper_scale_tracks_reference_span_not_pixel_size(self):
        from qm3 import journal
        from matplotlib import pyplot as plt
        for length, bp, label in [(22318,2000,'2 kb'),(115142,20000,'20 kb'),(800,100,'100 bp')]:
            g=dict(start=230,end=230+length,gene_key='t',strand='-')
            lv=dict(reference=dict(g,genes=[g],target=g),annotation_name='Test species',
                    conservation=dict(window=10,step=5))
            fig=journal.plate(plt,'test','t',lv,[dict(label='Q',role='query')])
            self.addCleanup(plt.close,fig)
            texts=[t.get_text() for ax in fig.axes for t in ax.texts]
            self.assertIn(label,texts)
            bars=[l for l in fig.axes[-1].lines if len(l.get_xdata())==2 and
                  l.get_ydata()[0]==l.get_ydata()[1] and l.get_ydata()[0]<0]
            self.assertEqual(len(bars),1)
            self.assertAlmostEqual(np.diff(bars[0].get_xdata())[0],bp)

    def test_union_keeps_short_cds_and_separate_leader_exons(self):
        from qm3 import journal
        from matplotlib import pyplot as plt
        g=dict(start=100,end=321,exons=[[100,180],[181,281],[301,321]],
               cds=[[100,122],[100,120]],strand='-',gene_key='t')
        lv=dict(reference=dict(g,genes=[g],target=g),annotation_name='Test species',
                conservation=dict(window=10,step=5))
        fig=journal.plate(plt,'test','t',lv,[dict(label='Q',role='query')])
        self.addCleanup(plt.close,fig)
        rects=fig.axes[0].patches
        pieces={(p.get_x(),p.get_x()+p.get_width()):p for p in rects}
        self.assertEqual(set(pieces),{(100,122),(122,180),(181,281),(301,321)})
        self.assertGreater(pieces[100,122].get_height(),pieces[122,180].get_height())
        self.assertNotEqual(pieces[100,122].get_facecolor(),pieces[122,180].get_facecolor())
        self.assertEqual(pieces[301,321].get_facecolor(),pieces[122,180].get_facecolor())

    def test_overview_retains_fractional_pixel_area_of_short_cds(self):
        from qm3 import journal
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        # At journal width this 22 bp CDS covers 0.554 pixel across a pixel boundary.
        fig=Figure(figsize=(180/25.4,.47),dpi=600)
        canvas=FigureCanvasAgg(fig)
        ax=fig.add_axes([.29,0,.682,1])
        g=dict(start=85000,end=87827,exons=[[85073,85153]],cds=[[85073,85095]],strand='-')
        journal._models(ax,[(86500,0,'t',g)],g,0,115142,.47,split_cds=True)
        canvas.draw()
        x,y=ax.transData.transform((85073,.191))
        red=np.asarray(canvas.buffer_rgba())[int(fig.bbox.height-y),int(x)-1:int(x)+3,0]
        area=np.sum((255.-red)/(255-36))
        self.assertAlmostEqual(area,.554,delta=.04)

    def test_starts_are_zero_based_once(self):
        r=dict(start=5,target=dict(start=31,end=55),genes=[dict(start=31,end=55,exons=[[30,35]])])
        out=self.p.bed_reference(r)
        self.assertEqual((out['start'],out['target']['start'],out['genes'][0]['start'],out['genes'][0]['exons']), (5,30,30,[[30,35]]))
        self.assertEqual(r['target']['start'],31)
