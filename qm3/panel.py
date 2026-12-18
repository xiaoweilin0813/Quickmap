"""Reference-anchored multi-genome VISTA. All exported intervals are 0-based, half-open."""
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from . import clades, fasta_utils, locus, multi, pipeline, vista_audit
from .config import default_threads, parallel_budget, prepare_scratch_env
from .version import VERSION


def bed_reference(r):
    # The existing gene index preserves GFF starts. BED exons and sequence offsets are already 0-based.
    return dict(r, target=dict(r['target'], start=r['target']['start']-1),
                genes=[dict(g, start=g['start']-1) for g in r['genes']])


def reference(lib, sp, key, args, work):
    directory = lib.sdir(sp)
    pad = args.flanking_padding
    region = locus.select_locus_context(directory, key, args.flanking_genes, args.flanking_max_distance, pad)
    if not region or not region['left_keys'] or not region['right_keys']:
        raise ValueError('Both flanking genes required for '+key)
    keep = [region['left_keys'][0], key, region['right_keys'][0]]
    models = locus._gene_models_from_reference(directory, key, region, str(work))
    genes = [g for g in models if g['gene_key'] in keep]
    if len(genes) != 3 or any(not g['cds'] for g in genes):
        raise ValueError('Missing BED annotation for '+key)
    target = next(g for g in genes if g['gene_key']==key)
    chrom = region['chrom']
    with open(lib.paths(sp)['chrom_sizes']) as f:
        size = int(dict(line.split() for line in f)[chrom])
    lo = max(0, min(g['start'] for g in genes)-1-pad)
    hi = min(size, max(g['end'] for g in genes)+pad)
    w = args.vista_window
    return bed_reference(dict(ref_species=sp, chrom=chrom, start=max(0,lo-w), end=min(size,hi+w),
                              plot_start=lo, plot_end=hi, plot_genes=keep, genes=genes, target=target))


def partitions(r, q, anchors, w):
    """Split on inner boundaries of the same two anchors in both genomes."""
    a,b = sorted(anchors, key=lambda g:g['ref_start'])
    reverse = a['start0'] > b['start0']
    low,high = (b,a) if reverse else (a,b)
    if (not a['ref_end'] <= r['target']['start'] < r['target']['end'] <= b['ref_start']
        or low['end0'] >= high['start0'] or any(g['chrom'] != q['chrom']
        or not (g['identity']>=.45 and g['coverage']>=.40)
        or g['strand'] not in ('+','-') or g['ref_strand'] not in ('+','-')
        or (g['strand'] != g['ref_strand']) != reverse for g in (a,b))):
        raise ValueError('Unresolved or inconsistent flanking anchors')
    pad = max(a['ref_start']-r['plot_start'],r['plot_end']-b['ref_end']) + w
    rf = [max(r['start'],r['plot_start']-w),a['ref_end'],b['ref_start'],min(r['end'],r['plot_end']+w)]
    qf = [max(q['start'],low['start0']-pad),low['end0'],high['start0'],min(q['end'],high['end0']+pad)]
    if any(x>=y for grid in (rf,qf) for x,y in zip(grid,grid[1:])):
        raise ValueError('Empty anchor partition')
    return ('minus' if reverse else 'plus'), [(rf[i],rf[i+1],qf[j],qf[j+1])
                for i,j in enumerate((2,1,0) if reverse else (0,1,2))]


def score_windows(ref, blocks, x, w):
    raw = [b[:3] for b in blocks]
    kept = [b[:3] for b in blocks if b[3]]
    score,cov = vista_audit.best_windows(ref,raw,x,w)
    strict,scov = vista_audit.best_windows(ref,kept,x,w)
    changed = (score > strict) | ((score == strict) & (cov > scov))
    strict,scov = vista_audit.filtered_profile(strict,scov,cov)
    return dict(x=x, score=score, coverage=cov, strict_score=strict, strict_coverage=scov, dust_sensitive=changed)


def extract(genome, index, region, path):
    seq = locus.fetch_region(genome,index,region['chrom'],region['start'],region['end'])
    if not seq or len(seq)!=region['end']-region['start']:
        raise ValueError('Reference or query sequence is incomplete')
    seq = re.sub('[^ACGTN]','N',seq.upper())
    fasta_utils.write_fasta(str(path), [('locus','{chrom}:{start}-{end}'.format(**region),seq)])
    return seq


def search_ranges(parts, w):
    """Allow a complete window on either side of each internal CDS boundary."""
    lo,hi = min(p[2] for p in parts),max(p[3] for p in parts)
    return [(max(parts[0][0],a-w),min(parts[-1][1],b+w),max(lo,c-w),min(hi,d+w))
            for a,b,c,d in parts]


def flank_anchor(g,hit):
    cds = hit.get('ref_cds_blocks')
    if not cds or any(c != g['chrom'] or not g['start']<=a<b<=g['end'] for c,a,b in cds):
        raise ValueError('Invalid reference CDS for '+g['gene_key'])
    return dict(gene=g['gene_key'],transcript=hit['tx_name'],ref_start=min(b[1] for b in cds),
                ref_end=max(b[2] for b in cds),ref_strand=g['strand'],chrom=hit['query_chrom'],
                start0=int(hit['query_start0']),end0=int(hit['query_end0']),strand=hit['strand'],
                identity=float(hit['identity']),coverage=float(hit['coverage']))


def project(lib, sp, genome, r, work, args, threads, index):
    job = locus._project_flanks(lib.tools,lib,sp,genome,'genome',r['plot_genes'],str(work/'projection'),threads)
    projections = {g['gene_key']:locus._best_projection(g) for g in job['genes']}
    anchors = []
    for g in r['genes']:
        if g['gene_key'] == r['target']['gene_key']:
            continue
        hit = projections.get(g['gene_key'])
        if not hit:
            raise ValueError('No usable flank projection for '+g['gene_key'])
        anchors.append(flank_anchor(g,hit))
    chrom = anchors[0]['chrom']
    if chrom not in index:
        raise ValueError('Projection contig absent from FASTA')
    pad = args.flanking_padding+args.vista_window
    q = dict(chrom=chrom, start=max(0,min(a['start0'] for a in anchors)-pad),
             end=min(index[chrom][0],max(a['end0'] for a in anchors)+pad))
    strand,parts = partitions(r,q,anchors,args.vista_window)
    return q,anchors,strand,parts


def align(lastz, refpath, qpath, ref, query, r, q, strand, parts, rm, qm, dest):
    blocks = []
    seen = set()
    rs,qs = r['start'],q['start']
    with dest.open('x',encoding='utf-8',newline='') as stream:
        writer = csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow('ref_start ref_end query_start query_end strand score matches_over_pairs identity ref_dust_bp query_dust_bp retained'.split())
        for a,b,c,d in parts:
            u,v,p,h = a-rs,b-rs,c-qs,d-qs
            cmd = [lastz,str(refpath)+f'[{u+1}..{v}]',str(qpath)+f'[{p+1}..{h}]','--strand='+strand,
                   '--format=general:strand2,zstart1,end1,zstart2+,end2+,score,identity,text1,text2']
            result = subprocess.run(cmd,text=True,capture_output=True,timeout=450)
            if result.returncode:
                raise RuntimeError('LASTZ failed: '+result.stderr[-800:])
            for line in result.stdout.splitlines():
                if not line or line.startswith('#'): continue
                s,j,l,m,n,sc,ident,pct,aa,bb = line.upper().split()
                j,l,m,n = map(int,(j,l,m,n))
                expected = query[m:n] if strand=='plus' else fasta_utils.revcomp(query[m:n])
                if not (u<=j<l<=v and p<=m<n<=h and s==('+' if strand=='plus' else '-') and
                        aa.replace('-','')==ref[j:l] and bb.replace('-','')==expected):
                    raise ValueError('LASTZ columns do not agree with the source intervals')
                key = (j,m,aa,bb)
                if key in seen:
                    continue
                seen.add(key)
                dust1,dust2 = int(rm[j:l].sum()),int(qm[m:n].sum())
                keep = not (dust1 or dust2)
                blocks.append((j,aa,bb,keep))
                writer.writerow([j+rs,l+rs,m+qs,n+qs,s,sc,ident,pct,dust1,dust2,int(keep)])
    return blocks


def summarize(data,r,w,threshold):
    centers = r['start'] + data['x'] + w/2
    stats = {}
    for name,lo,hi in [('overview',r['plot_start'],r['plot_end']),('target',r['target']['start'],r['target']['end'])]:
        take = (centers>=lo) & (centers<hi)
        y = data['score'][take]
        cov = data['coverage'][take]
        stats[name] = dict(windows=len(y),aligned=int((cov>0).sum()),positive=int((y>0).sum()),
             high=int((y>=threshold).sum()),unknown=int(np.isnan(y).sum()),
             no_alignment=int(((cov==0)&np.isfinite(y)).sum()),dust_sensitive=int(data['dust_sensitive'][take].sum()),
             strict_positive=int((data['strict_score'][take]>0).sum()),
             maximum=float(np.nanmax(y)) if np.isfinite(y).any() else None)
    return stats


def fresh(out):
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError('Select a new or empty output directory. Existing results are preserved.')
    out.mkdir(parents=True,exist_ok=True)


def render(model, out, style='journal'):
    from .figure_vista import draw_publication_vista
    lv = json.loads(model.read_text(encoding='utf-8'))
    ref, sp = lv['reference'],lv['ref_species']
    key = ref['target']['gene_key']
    if not re.fullmatch(r'[\w.-]+',key): raise ValueError('Invalid gene key')
    tracks = []
    for t in lv['tracks']:
        fp = (model.parent/t['profile_file']).resolve()
        if not fp.is_relative_to(model.parent.resolve()) or vista_audit._sha(fp)!=t['sha256']:
            raise ValueError('Profile path or digest mismatch for '+t['label'])
        with np.load(fp,allow_pickle=False) as z:
            dust = z['dust_sensitive'].astype(bool)
        tracks.append(dict(t, profile_file=str(fp), lv={'assembly':t['assembly']}, dust_sensitive=dust))
    if not tracks: raise ValueError('Empty panel')
    stem = 'multi_'+key+'_vista'
    outputs = draw_publication_vista(str(out),sp,key,lv,tracks,stem,style)
    if style=='journal':
        outputs += draw_publication_vista(str(out),sp,key,lv,tracks,stem+'_full','journal-full')
    ref.update(plot_start=ref['target']['start'],plot_end=ref['target']['end'])
    outputs += draw_publication_vista(str(out),sp,key,lv,tracks,stem+'_target','journal-full')
    return outputs


def redraw(model, out):
    fresh(out)
    return render(model,out)


def genome_index(path, work):
    fai = Path(path+'.fai')
    if fai.is_file() and fai.stat().st_mtime>=Path(path).stat().st_mtime:
        return locus._load_fai_index(path,str(fai))
    return locus._load_fai_index(path,str(work))


def check_assemblies(queries,refs):
    """Reject repeated FASTAs including symlinks and identical uncompressed copies."""
    sizes = {}
    for role,group in [('query',queries),('reference',refs)]:
        for label,genome in group.items():
            path = Path(genome)
            sizes.setdefault(path.stat().st_size,[]).append((role,label,path))
    for group in sizes.values():
        if len(group)<2 or group[0][0]!='query':
            continue
        seen = {}
        for role,label,path in group:
            digest = hashlib.sha256()
            with path.open('rb') as stream:
                for chunk in iter(lambda:stream.read(1024*1024),b''):
                    digest.update(chunk)
            key = digest.digest()
            if key in seen:
                raise ValueError('Duplicate assembly: '+seen[key]+' and '+label)
            if role=='query':
                seen[key] = label


def compare(args,lib,keys):
    if bool(args.input)==bool(args.query_list) or not args.gene:
        raise ValueError('Provide one genome, a genome folder or --query-list, and -g. The panel selects --ref automatically unless --ref is supplied.')
    if (args.vista_step<1 or args.vista_window<1 or not 0<args.vista_threshold<=100 or args.flanking_genes<1
            or args.flanking_padding<0 or args.threads<0 or args.no_vista):
        raise ValueError('Invalid window, step, threshold, flanks, thread count or --no-vista')
    prepare_scratch_env()
    preferred=None
    if args.ref:
        row_ref=lib.resolve(args.ref)
        preferred=row_ref['species']
        if preferred not in keys:
            raise ValueError('Reference %s is not one of the panel species: %s'%(args.ref,', '.join(keys)))
        if not lib.installed(preferred):
            raise RuntimeError('Reference %s not installed in %s'%(preferred,lib.root))
    if args.query_list:
        rows = multi.read_query_manifest(args.query_list)
        if os.path.isfile(args.query_list):
            with open(args.query_list,encoding='utf-8') as f:
                lines = [s.strip().split('\t') for s in f if s.strip() and not s.lstrip().startswith('#')]
            if any(len(row)!=2 or not all(x.strip() for x in row) for row in lines):
                raise ValueError('Expected two nonempty TSV columns for every query')
    elif os.path.isdir(args.input):
        rows = multi.read_query_manifest(args.input)
    else:
        rows = [dict(label=Path(args.input.removesuffix('.gz')).stem,genome=args.input)]
    clades.validate_labels([row['label'] for row in rows])
    tools=lib.tools
    sdust=shutil.which(os.environ.get('QUICKMAP3_SDUST','sdust'))
    if not sdust or not tools.lastz or not tools.miniprot or not Path(tools.qmfast).is_file():
        raise RuntimeError('The genome panel requires qmfast, miniprot, LASTZ and sdust')
    t0=time.time()
    out=Path(args.out or 'quickmap3_panel').resolve()
    fresh(out)
    work=out/'work'
    work.mkdir()
    queries={}
    query_sources={}
    for i,row in enumerate(rows):
        query_sources[row['label']]=os.path.abspath(row['genome'])
        genome=pipeline.ensure_plain_fasta(os.path.abspath(row['genome']),str(work/('input_%d'%i)))
        if pipeline.detect_mode(pipeline.fasta_stats(genome,cache_dir=tools.cache_dir))!='genome':
            raise ValueError('Supply genomic assemblies, not short windows: '+row['label'])
        queries[row['label']]=genome
    check_assemblies(queries,{k:lib.paths(k)['genome_fa'] for k in keys})
    threads=args.threads or default_threads()
    pipeline.log('Computing Mash distances to all four references')
    rank=clades.rank(lib,keys,queries,tools,work,threads,preferred=preferred)
    sp=rank['reference']
    (out/'distances.json').write_text(json.dumps(rank,indent=2),encoding='utf-8')
    rank_report=dict(rank,query_sources=query_sources)
    pipeline.log('Annotation: '+rank['names'][sp]+' | references: '+', '.join(rank['references'])+' | queries: '+', '.join(rank['queries']))
    tokens=pipeline.parse_gene_spec(args.gene)
    matches,warnings=lib.resolve_genes(sp,tokens)
    if not matches or warnings:
        raise ValueError('Use exact target gene keys in '+sp+': '+' / '.join(warnings))
    ref_file=lib.paths(sp)['genome_fa']
    ridx=genome_index(ref_file,work/'ref.fai')
    ordered=[('reference',rank['names'][k],lib.paths(k)['genome_fa'],rank['reference_distances'][k])
             for k in rank['references']]+[('query',k,queries[k],rank['query_distances'][k][sp]) for k in rank['queries']]
    w,step,threshold=args.vista_window,args.vista_step,args.vista_threshold
    panel_figs=[]; panel_genes=[]
    for gene in matches:
        key=gene['gene_key']
        if not re.fullmatch(r'[\w.-]+',key) or key in ('.','..'):raise ValueError('Invalid gene key')
        folder=out/key
        folder.mkdir()
        r=reference(lib,sp,key,args,work)
        refpath=work/(key+'.fa')
        ref=extract(ref_file,ridx,r,refpath)
        rm=vista_audit._mask(sdust,refpath,len(ref))
        x=np.arange(0,len(ref)-w+1,step)
        if not len(x):raise ValueError('Window exceeds the reference locus')
        workers,per_thread=parallel_budget(len(ordered),threads)
        track_args=SimpleNamespace(**vars(args))
        track_args.threads=per_thread if workers>1 else threads
        def run_track(i,role,label,genome,dist):
            pipeline.log('%s: %s %s'%(key,role,label))
            job=work/key/str(i)
            job.mkdir(parents=True)
            index=genome_index(genome,work/('track_%d.fai'%i))
            pipeline.prepare_genome_index(genome,threads=track_args.threads)
            q,anchors,strand,parts=project(lib,sp,genome,r,job,track_args,track_args.threads,index)
            qpath=job/'query.fa'
            query=extract(genome,index,q,qpath)
            qm=vista_audit._mask(sdust,qpath,len(query))
            blocks_file=folder/('track_%02d.tsv'%i)
            ranges=search_ranges(parts,w)
            blocks=align(tools.lastz,refpath,qpath,ref,query,r,q,strand,ranges,rm,qm,blocks_file)
            data=score_windows(ref,blocks,x,w)
            pf=folder/('track_%02d.npz'%i)
            np.savez_compressed(pf,**data)
            gaps=[[q['start']+u,q['start']+v] for u,v in locus._find_n_runs(query)]
            stats=summarize(data,r,w,threshold)
            pipeline.log('%s [%s] target: %s'%(key,label,stats['target']))
            return dict(role=role,label=label,distance=dist,query=q,strand=strand,anchors=anchors,
               partitions=parts,search_ranges=ranges,assembly=dict(query_gaps=gaps,unmapped_gap_count=len(gaps),gap_ref_ranges=[]),
               profile_file=pf.name,sha256=vista_audit._sha(pf),blocks_file=blocks_file.name,
               blocks_sha256=vista_audit._sha(blocks_file),n_blocks=len(blocks),statistics=stats,
               query_sha256=hashlib.sha256(query.encode()).hexdigest())
        if workers>1:
            with ThreadPoolExecutor(max_workers=workers,thread_name_prefix='quickmap-track') as pool:
                futures=[pool.submit(run_track,i,role,label,genome,dist) for i,(role,label,genome,dist) in enumerate(ordered)]
                tracks=[f.result() for f in futures]
        else:
            tracks=[run_track(i,role,label,genome,dist) for i,(role,label,genome,dist) in enumerate(ordered)]
        lv=dict(version=VERSION,clade=args.clade,ref_species=sp,annotation_name=rank['names'][sp],
                reference=r,tracks=tracks,reference_sha256=hashlib.sha256(ref.encode()).hexdigest(),
                journal_caption='Pairwise LASTZ   ·   D = Mash distance',ranking=rank,
                conservation=dict(window=w,step=step,threshold=threshold,alignment_mode='LASTZ',
                  score='100 * best single hit exact matches / valid reference bp',
                  dust_sensitive='Score or tie-breaking paired coverage changes when HSPs touching sdust are removed.'),
                executables={k:vista_audit._sha(Path(p)) for k,p in [('lastz',tools.lastz),('sdust',sdust),('qmfast',tools.qmfast),('miniprot',tools.miniprot)]})
        model=folder/'panel.json'
        model.write_text(json.dumps(lv,indent=2,allow_nan=False),encoding='utf-8')
        panel_genes.append({'gene_key':key,'lv':lv})
        if not args.no_figure:
            drew=render(model,out,'journal-full' if args.vista_style=='journal-full' else 'journal')
            panel_figs.extend(drew or [])
    elapsed=time.time()-t0
    try:
        from . import preview_report
        params={'window_bp':getattr(args,'vista_window',100),'step_bp':getattr(args,'vista_step',5),
                'conservation_threshold':getattr(args,'vista_threshold',70.0),
                'vista_style':getattr(args,'vista_style','journal'),'threads':getattr(args,'threads',0),
                'flanking_genes':getattr(args,'flanking_genes',2),
                'flanking_padding_bp':getattr(args,'flanking_padding',5000)}
        panel_genes=[preview_report.panel_gene_payload(g['gene_key'],g['lv'],params) for g in panel_genes]
        payload=preview_report.panel_payload(args,str(out),rank_report,panel_genes,panel_figs,elapsed)
        preview_report.write_preview_report(str(out),payload,tools)
        pipeline.log('Report   : '+str(out/'quickmap_report.md'))
    except Exception as exc:
        pipeline.log('! detailed report generation failed: %s'%exc)
    return 0


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Offline redraw of a shared-axis panel')
    parser.add_argument('model',type=Path)
    parser.add_argument('-o','--out',type=Path,required=True)
    args=parser.parse_args()
    redraw(args.model,args.out)
