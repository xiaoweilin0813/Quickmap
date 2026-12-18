"""Optional fish-locus sensitivity audit. Runs separately from loss assessment.

Usage: python -m qm3.vista_audit LOCUS_DIR -o NEW_DIR [--lastz PATH]
The input contains validation.json, conservation.npz and the two Quickmap FASTAs.
No nucleotide strings are written to the returned data bundle.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import numpy as np


def best_windows(ref, blocks, x, window):
    """Best single local alignment per reference window. Break ties by coverage."""
    x = np.asarray(x,dtype=np.int64)
    if window < 1 or np.any(x<0) or np.any(np.diff(x)<=0) or np.any(x>=len(ref)):
        raise ValueError('invalid window grid')
    valid = np.frombuffer(ref.upper().encode('ascii'),dtype='S1') != b'N'
    prefix = np.r_[0,valid.cumsum()]
    denom = prefix[np.minimum(x+window,len(ref))]-prefix[x]
    hits = np.zeros_like(x)
    aligned = np.zeros_like(x)
    for start, target, query in blocks:
        if len(target)!=len(query) or start<0 or not ref.startswith(target.replace('-',''),start):
            raise ValueError('inconsistent alignment columns or reference coordinates')
        t = np.frombuffer(target.encode('ascii'),dtype='S1')
        q = np.frombuffer(query.encode('ascii'),dtype='S1')
        take = t!=b'-'
        pairs = (q[take]!=b'-') & (t[take]!=b'N') & (q[take]!=b'N')
        exact = pairs & (q[take]==t[take])
        n = len(pairs)
        i,j = x.searchsorted([start-window+1,start+n])
        u,v = np.clip(x[i:j]-start,0,n),np.clip(x[i:j]+window-start,0,n)
        m,a = np.r_[0,exact.cumsum()], np.r_[0,pairs.cumsum()]
        m,a = m[v]-m[u],a[v]-a[u]
        better = (m>hits[i:j]) | ((m==hits[i:j]) & (a>aligned[i:j]))
        hits[i:j][better] = m[better]
        aligned[i:j][better] = a[better]
    scale = 100./np.maximum(denom,1)
    return np.where(denom>0,hits*scale,np.nan), aligned*scale


def filtered_profile(score,coverage,raw):
    removed = (np.asarray(raw)>0) & (np.asarray(coverage)==0)
    return np.where(removed,np.nan,score),np.where(removed,np.nan,coverage)


def detail_ranges(blocks):
    merged = []
    for u,v in sorted(blocks):
        if merged and u<=merged[-1][1]: merged[-1] = (merged[-1][0],max(merged[-1][1],v))
        else: merged.append((u,v))
    return [((a+b)//2-500,(a+b)//2+500) for a,b in merged]


def _read_fasta(file,region):
    head,*body = file.read_text(encoding='ascii').splitlines()
    seq = ''.join(body).upper()
    if not head.endswith(' {chrom}:{start}-{end}'.format(**region)) or len(seq)!=region['end']-region['start']:
        raise ValueError('FASTA and validation coordinates disagree: '+file.name)
    return seq


def _run(cmd):
    return subprocess.run(cmd, text=True, capture_output=True, check=True, timeout=90).stdout


def _mask(sdust,file,n):
    mask = np.zeros(n,bool)
    for line in _run([sdust,str(file)]).splitlines():
        _,a,b = line.split()
        mask[int(a):int(b)] = True
    return mask


def _sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def audit(root,out,lastz,sdust):
    inputs = [root/f for f in ('validation.json','reference.fa','query.fa','conservation.npz','local.paf')]
    result = root.parent.parent/'result.json'
    sample = root.parent.parent.name
    if result.is_file():
        inputs.append(result)
        sample = json.loads(result.read_text(encoding='utf-8')).get('query_name') or sample
    before = {f.name:_sha(f) for f in inputs}
    lv = json.loads(inputs[0].read_text(encoding='utf-8'))
    r,sy,c = lv['reference'],lv['synteny'],lv['conservation']
    t,q,expect = r['target'],sy['query_context_region'],sy['expected_target_region']
    if expect['chrom']!=q['chrom'] or expect.get('source')!='flanking_anchors' or expect.get('orientation') not in ('reverse','forward'):
        raise ValueError('requires a flank-bounded interval with known orientation')
    if lv['assembly'].get('query_gaps') or lv['assembly'].get('gap_ref_ranges'):
        raise ValueError('this audit requires an ungapped query locus')
    ref,query = _read_fasta(inputs[1],r),_read_fasta(inputs[2],q)
    rm,qm = _mask(sdust,inputs[1],len(ref)),_mask(sdust,inputs[2],len(query))
    rs,qs = r['start'],q['start']
    w,step,thr = c['window'],c['step'],c['threshold']
    lo,hi = r['plot_start'],r['plot_end']
    a,b = t['start'],t['end']
    anchors = [g for g in sy['anchors'] if g.get('has_query') and g.get('chrom')==q['chrom']]
    left = max((g for g in anchors if g['ref_end']<=a),key=lambda g:g['ref_end'])
    right = min((g for g in anchors if g['ref_start']>=b),key=lambda g:g['ref_start'])
    reverse = expect['orientation']=='reverse'
    strand = 'minus' if reverse else 'plus'
    lower,upper = (right,left) if reverse else (left,right)
    if (lower['end0'],upper['start0']) != (expect['start'],expect['end']):
        raise ValueError('inconsistent anchor coordinates')
    rf = [max(rs,lo-w),left['ref_end'],right['ref_start'],min(r['end'],hi+w)]
    flank = max(left['ref_start']-lo,hi-right['ref_end'],0)+w
    qf = [max(qs,lower['start0']-flank),lower['end0'],upper['start0'],min(q['end'],upper['end0']+flank)]
    if not all(y>x for z in (rf,qf) for x,y in zip(z,z[1:])):
        raise ValueError('plot must include both anchors')
    with np.load(inputs[3],allow_pickle=False) as src:
        x = src['x'].astype(int)
        centers = rs+x+w/2
        use = (centers>=lo-step)&(centers<=hi+step)
        x,centers = x[use],centers[use]
        original = src['score'][use],src['coverage'][use]
        bases = {k:int(src[k][a-rs:b-rs].sum()) for k in src.files if k.startswith('src_')}
    out.mkdir(parents=True,exist_ok=False)
    rows,raw,filtered,regions = [],[],[],[]
    genes = [g for g in r['genes'] if g['gene_key'] in r['plot_genes']]
    cds = np.zeros(len(ref),bool)
    for u,v in t['cds']: cds[u-rs:v-rs] = True
    exons = np.zeros(len(ref),bool)
    for u,v in t['exons']: exons[u-rs:v-rs] = True
    for i in range(3):
        k = 2-i if reverse else i
        u,v,p,h = rf[i]-rs,rf[i+1]-rs,qf[k]-qs,qf[k+1]-qs
        regions.append([u+rs,v+rs,p+qs,h+qs])
        result = _run([lastz,str(inputs[1])+f'[{u+1}..{v}]',str(inputs[2])+f'[{p+1}..{h}]',
                       '--strand='+strand,'--format=general:strand2,zstart1,end1,zstart2+,end2+,score,identity,text1,text2'])
        for line in result.splitlines():
            if line.startswith('#'): continue
            s,j,l,m,n,sc,ident,pct,aa,bb = line.upper().split()
            j,l,m,n = map(int,(j,l,m,n))
            expected = query[m:n]
            if reverse: expected = expected.translate(str.maketrans('ACGT','TGCA'))[::-1]
            if not (u<=j<l<=v and p<=m<n<=h and s==('-' if reverse else '+') and
                    aa.replace('-','')==ref[j:l] and bb.replace('-','')==expected):
                raise ValueError('LASTZ coordinates or strand do not match input FASTA')
            overlapping = j+rs<b and l+rs>a
            dust1,dust2 = int(rm[j:l].sum()),int(qm[m:n].sum())
            # Conservative sensitivity check: discard whole HSPs touching either mask.
            keep = not (dust1 or dust2)
            raw.append((j,aa,bb))
            if keep: filtered.append((j,aa,bb))
            pairs = np.array([y!='-' for z,y in zip(aa,bb) if z!='-'])
            rows.append([j+rs,l+rs,m+qs,n+qs,s,int(sc),ident,pct,dust1,dust2,int(keep),int(overlapping),
                         int((pairs&exons[j:l]).sum()),int((pairs&cds[j:l]).sum())])
    with (out/'blocks.tsv').open('x',encoding='utf-8',newline='') as stream:
        tab = csv.writer(stream,delimiter='\t',lineterminator='\n')
        tab.writerow('ref_start ref_end query_start query_end strand score matches_over_pairs identity ref_dust_bp query_dust_bp retained target_overlap target_exon_pairs target_CDS_pairs'.split())
        tab.writerows(rows)
    target_rows = [row for row in rows if row[11]]
    if ('N' in ref[max(0,lo-rs-w):hi-rs+w] or np.any(np.diff(x)!=step) or not len(centers)
            or centers[0]>lo or centers[-1]<hi or not np.all(np.isfinite(original))):
        raise ValueError('sensitivity display requires a complete reference grid without N')
    tracks = []
    summaries = {}
    for name,sub,(scores,cov) in [('Quickmap',c['alignment_mode']+' + exons',original),
             ('LASTZ','Local hits',best_windows(ref,raw,x,w)),
             ('LASTZ','sdust filter',best_windows(ref,filtered,x,w))]:
        key = ['quickmap','local','filtered'][len(tracks)]
        if key=='local': raw_cov = cov
        if key=='filtered': scores,cov = filtered_profile(scores,cov,raw_cov)
        np.savez_compressed(out/(key+'.npz'),x=x,score=scores,coverage=cov)
        tracks.append(dict(label=name,subtitle=sub,profile_file=key+'.npz',filtered=key=='filtered'))
        summaries[key] = {}
        for label,start,end in [('overview',lo,hi),('target',a,b)]:
            mask = (centers>=start)&(centers<end)
            y = scores[mask]
            summaries[key][label] = dict(windows=int(mask.sum()),aligned=int((cov[mask]>0).sum()),
                excluded=int(np.isnan(y).sum()),positive=int((y>0).sum()),weak_positive=int(((y>0)&(y<50)).sum()),
                high=int((y>=thr).sum()),maximum=float(np.nanmax(y)))
    record = {'reference':{**r,'genes':genes},'conservation':dict(window=w,step=step,threshold=thr),
        'query_name':sample,'journal_caption':'{}  ·  LASTZ {} strand (unfiltered local)'.format(q['chrom'],strand),
        'details':detail_ranges([row[:2] for row in target_rows]),
        'assembly':{'gap_ref_ranges':[]},'tracks':tracks,'input_sha256':before,'query':q,
        'target_region':expect,'regions_ref_query':regions,'target_sources_bp':bases,'statistics':summaries,
        'filter':'Exclude an entire local hit if either interval intersects sdust. Default sdust and LASTZ scoring.',
        'score':'Most exact matches in a single hit per window / non-N reference length x 100. Tie: most paired bases.',
        'target_blocks':len(target_rows),'retained_target_blocks':sum(row[10] for row in target_rows),
        'target_cds_pairs_summed':sum(row[13] for row in target_rows),'target_exon_pairs_summed':sum(row[12] for row in target_rows),
        'executables':{name:_sha(Path(shutil.which(exe))) for name,exe in [('sdust',sdust),('lastz',lastz)]}}
    if before != {f.name:_sha(f) for f in inputs}: raise RuntimeError('inputs changed')
    (out/'audit.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
    print(json.dumps(summaries,indent=2));print('target hits:',target_rows)


def draw_details(out,lv,tracks):
    """Three equal-scale views of the observed clusters in the target."""
    from . import figure_vista as v
    from .figure_style import FIG_WIDTH_IN,RC,save_figure,wrap_text
    from .journal import INK,GREY
    import matplotlib as mpl
    plt = v._mpl()[0]
    r,c = lv['reference'],lv['conservation']
    track, = tracks
    x,y,cov,gaps = v._profile(track,r,c)
    flags = {'fill_alpha':.94}
    with mpl.rc_context(RC):
        fig = plt.figure(figsize=(FIG_WIDTH_IN,2.28),dpi=180)
        def text(x,y,s,size=7,ink=INK,**kw):
            fig.text(x,y,s,va='center',fontsize=size,color=ink,**kw)
        text(.02,.91,r['target']['gene_key'],9,style='italic',weight='bold')
        text(.02,.82,r['chrom'],6.4,GREY)
        text(.02,.56,'\n'.join(wrap_text(track['label'],.105*FIG_WIDTH_IN,7.4)),7.4,weight='bold')
        text(.137,.56,'Conservation (%)',6.6,GREY,rotation=90,ha='center')
        for j,(a,b) in enumerate(lv['details']):
            left = .19+j*.27
            text(left+.119,.91,'{:,}–{:,}'.format(a,b),7.1,ha='center',weight='bold')
            sel = (x>=a)&(x<b)
            text(left+.119,.82,'Peak %g%%'%np.nanmax(y[sel]),6.4,GREY,ha='center')
            ax = fig.add_axes([left,.36,.238,.40])
            info = v._draw_pub_track(ax,x,y,cov,c['window'],a,b,r['genes'],r['target'],
                threshold=c['threshold'],gap_ranges=gaps,sample_step=c['step'],style='journal',ymin=0,
                fill_alpha=flags['fill_alpha'])
            flags.update({k:True for k,vv in info.items() if k.startswith('has_') and vv})
            if j: ax.set_yticks([])
            ax.set_xticks([a,a+500,b],labels=['0','500','1,000'])
            ax.tick_params(axis='x',length=0,pad=6.5,labelsize=6.2,colors=GREY)
        text(.58,.195,'Reference offset within each interval (bp)',7,ha='center')
        text(.5,.128,lv['journal_caption']+'  ·  %d bp window  ·  %d bp step  ·  threshold %g%%'%(
            c['window'],c['step'],c['threshold']),6.15,GREY,ha='center')
        v._report_legend(fig,flags,2.09,c['threshold'],'journal')
        try: save_figure(fig,str(out/'figures'/'target_details'),track['label']+' target local alignments')
        finally: plt.close(fig)


def draw(root,out):
    from .figure_vista import draw_publication_vista
    lv = json.loads((root/'audit.json').read_text(encoding='utf-8'))
    sample = lv.get('query_name')
    if not sample:  # v3.5.3beta2 stored the sample only in the caption.
        sample,caption = lv['journal_caption'].split('  ·  ',1)
        lv['journal_caption'] = caption+' (unfiltered local)'
    profiles = {Path(t['profile_file']).stem:t['profile_file'] for t in lv['tracks']}
    tracks = [dict(label=sample,lv=lv,profile_file=str(root/profiles['local']))]
    out.mkdir(parents=True,exist_ok=False)
    ref = lv['reference']
    target = ref['target']
    key = target['gene_key']
    if len(lv.get('details',[]))==3:
        draw_details(out,lv,tracks)
    for stem,style,lo,hi in [('overview','journal',ref['plot_start'],ref['plot_end']),
                            ('overview_full','journal-full',ref['plot_start'],ref['plot_end']),
                            ('target_full','journal-full',target['start'],target['end'])]:
        ref.update(plot_start=lo,plot_end=hi)
        draw_publication_vista(str(out),'reference',key,lv,tracks,stem,style)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('-o','--out',type=Path,required=True)
    parser.add_argument('--lastz',default='lastz')
    parser.add_argument('--sdust',default='sdust')
    parser.add_argument('--redraw',action='store_true',help='render the unfiltered local profile from audit.json and local.npz')
    args = parser.parse_args()
    if args.redraw: draw(args.root,args.out)
    else:
        audit(args.root,args.out,args.lastz,args.sdust)
        draw(args.out,args.out/'plots')
