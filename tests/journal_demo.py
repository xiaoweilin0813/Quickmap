"""Render a deterministic synthetic three-track VISTA example with the real engine."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from qm3.figure_vista import draw_publication_vista


def demo(out):
    out.mkdir(parents=True,exist_ok=False)
    rng = np.random.default_rng(3517)
    genes = []
    for key, strand, positions in [
        ('tbx2b','+',[(2100,2780),(3550,3910),(4620,5340),(6030,6810),(7440,8230),(9820,10140),(11350,12200)]),
        ('tbx4','+',[(21000,21600),(23450,23850),(24300,25330),(27900,28600),(31800,32700),(34700,35100),(36000,36500),(37900,39000)]),
        ('brip1','-',[(47000,47550),(49600,50050),(51200,52100),(53500,54100),(54800,55500),(58600,59100),(61100,61800),(62400,62800),(65400,66200),(67800,68900)])]:
        genes.append(dict(gene_key=key,strand=strand,start=positions[0][0],end=positions[-1][1],exons=positions))
    ref = dict(start=-50,end=72050,plot_start=0,plot_end=72000,genes=genes,plot_genes=[g['gene_key'] for g in genes],target=genes[1])
    x = np.arange(0,72001,20)
    peaks = [(1020,215,24),(2450,245,36),(3740,155,39),(4900,225,29),(6450,240,23),
        (7850,300,28),(10000,115,26),(11780,270,32),(14250,395,37),(15400,180,22),
        (18400,340,36),(21300,230,43),(23650,125,35),(24700,400,38),(26700,240,27),
        (28220,220,47),(30400,120,24),(32200,350,25),(33700,285,31),(34900,150,33),
        (36200,200,36),(38500,310,39),(41800,290,25),(42700,180,22),(44700,380,25),
        (47280,190,44),(48500,350,18),(49820,190,28),(51650,300,28),(53900,290,46),
        (55200,250,39),(57350,360,22),(58800,190,43),(61400,310,33),(62700,110,46),
        (64000,470,39),(65900,270,36),(68400,470,40),(70800,160,24)]
    tracks = []
    for i,sub in enumerate(['Aligned locus','No alignment','Assembly gap']):
        y = 52 + np.interp(x,x[::12],rng.normal(0,3.6,len(x[::12])))+rng.normal(0,.9,len(x))
        for center,width,amplitude in peaks:
            y += (amplitude+rng.normal(0,2.1))*np.exp(-.5*((x-center)/width)**2)
        y = np.clip(y,30,99.5)
        coverage = np.full_like(y,100.)
        gaps = []
        if i==1:
            absent = (x>=19500)&(x<40200)
            y[absent],coverage[absent] = 0.,0.
        if i==2:
            gaps = [[26300,34400]]
            gap = (x>=26300)&(x<34400)
            y[gap],coverage[gap] = np.nan,np.nan
        pf = out/('example_%d.npz'%i)
        np.savez_compressed(pf,x=x,score=y,coverage=coverage)
        lv = dict(reference=ref,figure_note='SYNTHETIC DATA',assembly=dict(gap_ref_ranges=gaps),
                  conservation=dict(window=100,step=20,threshold=70))
        tracks.append(dict(label='Example '+chr(65+i),subtitle=sub,lv=lv,profile_file=str(pf)))
    (out/'model.json').write_text(json.dumps(ref,indent=2),encoding='utf-8')
    draw_publication_vista(str(out),'reference','tbx4',tracks[0]['lv'],tracks,'synthetic_example','journal')


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('-o','--out',type=Path,required=True)
    demo(ap.parse_args().out)
