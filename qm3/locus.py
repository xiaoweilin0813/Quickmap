# -*- coding: utf-8 -*-
"""Secondary locus validation for Quickmap v3.3.

For a gene whose primary projection status suggests loss / uncertainty (or when
requested), expand the reference locus to protein-coding neighbours on both sides,
project them to the query, assess local synteny, extract the orthologous query
interval, run a local DNA alignment (minimap2) and compute a VISTA-style
reference-normalised conservation profile.
"""
import gzip
import json
import os
import re
import shutil
import subprocess

from .pipeline import log  # late import safe: pipeline imports locus lazily

VALIDATION_NAMES = {
    'STRONG_LOSS_SUPPORT': 'Strong loss support',
    'POSSIBLE_PSEUDOGENIZATION': 'Possible pseudogenization',
    'ASSEMBLY_UNCERTAINTY': 'Assembly uncertainty',
    'INSUFFICIENT_EVIDENCE': 'Insufficient evidence',
    'PARTIAL_LOSS_SUPPORT': 'Partial loss support',
    'SYNTENY_UNRESOLVED': 'Synteny unresolved',
    'CLASSIFICATION_CONFLICT': 'Classification conflict',
    'TARGET_CODING_DISRUPTION': 'Target present with coding disruption',
    'NOT_EVALUATED': 'Not evaluated',
}


def _find_minimap2():
    cand = [os.environ.get('QUICKMAP2_MINIMAP2'), shutil.which('minimap2'),
            '/public/home/xiaoweilin/miniconda3/envs/liftoff/bin/minimap2',
            '/public/home/xiaoweilin/miniconda3/envs/ragtag/bin/minimap2',
            '/public/home/xiaoweilin/miniconda3/envs/winnowmap/bin/minimap2']
    for p in cand:
        if p and os.path.isfile(p) and os.access(p, os.X_OK):
            return p
    return None


def _load_gene_index(refdir):
    path = os.path.join(refdir, 'genes.tsv.gz')
    genes = []
    if not os.path.isfile(path):
        return genes
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < len(hdr):
                continue
            d = dict(zip(hdr, p))
            try:
                d['start'] = int(d.get('start') or 0)
                d['end'] = int(d.get('end') or 0)
            except ValueError:
                continue
            if d['end'] <= d['start']:
                continue
            genes.append(d)
    return genes


def select_locus_context(refdir, target_gene_key, n_flanks=2, max_distance=2_000_000, padding=5000):
    """Choose nearest non-overlapping left/right protein-coding genes around target."""
    genes = _load_gene_index(refdir)
    target = next((g for g in genes if g.get('gene_key') == target_gene_key), None)
    if target is None:
        target = next((g for g in genes if (g.get('gene_name') or '').lower() == target_gene_key.lower()), None)
    if target is None:
        return None
    chrom = target['chrom']
    same = [g for g in genes if g['chrom'] == chrom]
    left, right = [], []
    for g in same:
        if g is target:
            continue
        if g.get('biotype') and g['biotype'] != 'protein_coding':
            continue
        if g['gene_key'] == target['gene_key']:
            continue
        if g['end'] <= target['start']:
            dist = target['start'] - g['end']
            if dist <= max_distance:
                left.append((dist, g))
        elif g['start'] >= target['end']:
            dist = g['start'] - target['end']
            if dist <= max_distance:
                right.append((dist, g))
    left.sort(key=lambda x: x[0])
    right.sort(key=lambda x: x[0])
    left_sel = [g for _, g in left[:n_flanks]]
    right_sel = [g for _, g in right[:n_flanks]]
    selected = left_sel + [target] + right_sel
    start = max(0, min(g['start'] for g in selected) - padding)
    end = max(g['end'] for g in selected) + padding
    region_genes = sorted([g for g in same if g['start'] < end and g['end'] > start], key=lambda g: g['start'])
    return {
        'chrom': chrom, 'start': start, 'end': end, 'span': end - start,
        'padding': padding, 'target': target,
        'left_flanks': left_sel, 'right_flanks': right_sel,
        'region_genes': region_genes,
        'left_keys': [g['gene_key'] for g in left_sel],
        'right_keys': [g['gene_key'] for g in right_sel],
    }


def _load_fai_index(fasta_path, fai_path=None):
    """Return dict name -> (len, offset, linebases, linewidth), building a .qfai if needed."""
    if fai_path is None:
        fai_path = fasta_path + '.qfai'
        if not os.path.exists(fai_path) and os.path.exists(fasta_path + '.fai'):
            fai_path = fasta_path + '.fai'
    def parse(p):
        out = {}
        try:
            with open(p) as fh:
                for line in fh:
                    q = line.rstrip('\n').split('\t')
                    if len(q) >= 5:
                        out[q[0]] = (int(q[1]), int(q[2]), int(q[3]), int(q[4]))
        except Exception:
            return {}
        return out
    if os.path.exists(fai_path):
        idx = parse(fai_path)
        if idx:
            return idx
    # build simple index
    idx = {}
    try:
        with open(fasta_path, 'rb') as fh:
            pos = 0
            cur = None
            while True:
                line = fh.readline()
                if not line:
                    break
                raw = len(line)
                s = line.rstrip(b'\r\n')
                if s.startswith(b'>'):
                    if cur:
                        name, o, l, lb, lw = cur
                        idx[name] = (l, o, lb, lw)
                    name = s[1:].split()[0].decode() if s[1:].split() else ''
                    cur = [name, pos + raw, 0, 0, 0]
                elif cur:
                    if cur[3] == 0:
                        cur[3] = len(s); cur[4] = raw
                    cur[2] += len(s)
                pos += raw
            if cur:
                name, o, l, lb, lw = cur
                idx[name] = (l, o, lb, lw)
        with open(fai_path, 'w') as fh:
            for name, (l, o, lb, lw) in idx.items():
                fh.write('%s\t%d\t%d\t%d\t%d\n' % (name, l, o, lb, lw))
    except Exception:
        pass
    return idx


def fetch_region(fasta_path, idx, chrom, start, end):
    if chrom not in idx:
        return ''
    ln, off, lb, lw = idx[chrom]
    start = max(0, int(start)); end = min(int(end), ln)
    if end <= start or lb <= 0:
        return ''
    parts = []
    pos = start
    with open(fasta_path, 'rb') as fh:
        while pos < end:
            li = pos // lb; lo = pos % lb
            take = min(lb - lo, end - pos)
            fh.seek(off + li * lw + lo)
            buf = fh.read(take)
            parts.append(buf.replace(b'\n', b'').replace(b'\r', b''))
            pos += take
    return b''.join(parts).decode('ascii', errors='replace').upper()


def _parse_attrs(s):
    attrs = {}
    for kv in s.split(';'):
        for part in kv.replace(' = ', '=').replace('=', '=').split(';'):
            pass
    for m in re.finditer(r'(\w+)=([^;]+)', s):
        attrs[m.group(1)] = m.group(2).strip()
    return attrs


def _gene_models_from_bed(refdir, target_gene_key, region):
    """Fast gene exon/CDS models from transcripts.bed (BED12) for genes overlapping region."""
    bed = os.path.join(refdir, 'transcripts.bed')
    if not os.path.isfile(bed):
        return []
    region_genes = region.get('region_genes') or []
    genes = {}
    for g in region_genes:
        genes[g['gene_key']] = {
            'gene_id': g.get('gene_id', ''), 'gene_key': g['gene_key'], 'gene_name': g.get('gene_name', g['gene_key']),
            'chrom': g['chrom'], 'start': g['start'], 'end': g['end'], 'strand': g.get('strand', '+'),
            'gene_rank': g.get('gene_rank', ''), 'biotype': g.get('biotype', ''), 'exons': [], 'cds': [],
            'is_target': g['gene_key'] == target_gene_key,
        }
    if not genes:
        return []
    lo, hi = region['start'], region['end']
    chrom = region['chrom']
    with open(bed) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < 12 or p[0] != chrom:
                continue
            try:
                ts = int(p[1]); te = int(p[2])
            except ValueError:
                continue
            if te < lo or ts > hi:
                continue
            name = p[3]
            gkey = name.split('#')[-1] if '#' in name else name
            g = genes.get(gkey)
            if g is None:
                continue
            try:
                thick_s = int(p[6]); thick_e = int(p[7]); bc = int(p[9])
                sizes = [int(x) for x in p[10].rstrip(',').split(',') if x]
                starts = [int(x) for x in p[11].rstrip(',').split(',') if x]
            except ValueError:
                continue
            for bs, bo in zip(sizes, starts):
                s = ts + bo; e = s + bs
                if e <= lo or s >= hi or e <= s:
                    continue
                g['exons'].append((s, e))
                cs = max(s, thick_s); ce = min(e, thick_e)
                if ce > cs:
                    g['cds'].append((cs, ce))
    out = []
    for g in genes.values():
        g['exons'] = sorted(set(g['exons']))
        g['cds'] = sorted(set(g['cds']))
        if not g['exons']:
            g['exons'] = [(g['start'], g['end'])]
        out.append(g)
    return out


def _gene_models_from_reference(refdir, target_gene_key, region, outdir):
    """Parsed reference gene models (all isoforms) inside region, using GFF if available."""
    bed_models = _gene_models_from_bed(refdir, target_gene_key, region)
    if bed_models and any(g.get('exons') for g in bed_models):
        # BED12 provides exon/CDS models for the genes we need; avoid scanning huge GFF.
        return bed_models
    gff = None
    for cand in ('annotation.gff.gz', 'annotation.gff', 'annotations.gff.gz'):
        p = os.path.join(refdir, cand)
        if os.path.exists(p):
            gff = p; break
    # If GFF is unavailable, still return gene boxes from genes.tsv.gz (no exon models).
    region_genes = region.get('region_genes') or []
    genes = {}
    for g in region_genes:
        genes[g['gene_key']] = {
            'gene_id': g.get('gene_id', ''), 'gene_key': g['gene_key'], 'gene_name': g.get('gene_name', g['gene_key']),
            'chrom': g['chrom'], 'start': g['start'], 'end': g['end'], 'strand': g.get('strand', '+'),
            'gene_rank': g.get('gene_rank', ''), 'biotype': g.get('biotype', ''), 'exons': [], 'cds': [],
            'is_target': g['gene_key'] == target_gene_key,
        }
    if gff and region_genes:
        ids = {g.get('gene_id'): g['gene_key'] for g in region_genes}
        names = {g['gene_key'] for g in region_genes}
        lo, hi = region['start'], region['end']
        op = gzip.open if gff.endswith('.gz') else open
        tx_to_gene = {}
        cur_attrs = None
        with op(gff, 'rt', errors='ignore') as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                p = line.rstrip('\n').split('\t')
                if len(p) < 9:
                    continue
                ftype = p[2]
                if ftype not in ('gene', 'mRNA', 'transcript', 'exon', 'CDS'):
                    continue
                a = _parse_attrs(p[8])
                gid = a.get('gene') or a.get('gene_id') or a.get('ID') if ftype == 'gene' else a.get('gene') or a.get('gene_id')
                if ftype == 'gene':
                    gname = a.get('Name') or a.get('gene') or a.get('ID')
                    key = ids.get(gname) or ids.get(a.get('ID')) or gname
                    if key in genes:
                        genes[key]['gff_gene_id'] = a.get('ID')
                    continue
                key = None
                if ftype in ('mRNA', 'transcript'):
                    pid = a.get('ID')
                    parent = (a.get('Parent') or '').split(',')[0]
                    key = ids.get(parent) or parent
                    if key not in genes:
                        nm = a.get('Name') or a.get('gene') or ''
                        if nm in names:
                            key = nm
                    if key in genes:
                        tx_to_gene[pid] = key
                    continue
                # exon/CDS
                parent = (a.get('Parent') or '').split(',')[0]
                key = tx_to_gene.get(parent)
                if key is None:
                    key = ids.get(parent)
                if key not in genes:
                    continue
                try:
                    s = int(p[3]) - 1; e = int(p[4])
                except ValueError:
                    continue
                if e < lo or s > hi:
                    continue
                if ftype == 'exon':
                    genes[key]['exons'].append((s, e))
                elif ftype == 'CDS':
                    genes[key]['cds'].append((s, e))
    for g in genes.values():
        g['exons'] = sorted(set(g['exons']))
        g['cds'] = sorted(set(g['cds']))
        if not g['exons']:
            g['exons'] = [(g['start'], g['end'])]
    return list(genes.values())


def _parse_paf_profile(paf_path, ref_region, ref_len, window=100, step=5, threshold=70.0):
    """Parse minimap2 PAF (query first, reference target second) into a reference-coordinate
    normalized conservation profile."""
    import numpy as np
    n = max(1, int(ref_len))
    match = np.zeros(n, dtype=np.int32)
    aligned = np.zeros(n, dtype=np.int32)
    ref_seq = ref_region.ref_seq if hasattr(ref_region, 'ref_seq') else None
    valid_mask = None
    if ref_seq is not None:
        arr = np.frombuffer(ref_seq.encode('ascii', errors='replace'), dtype=np.uint8)
        valid_mask = (arr != ord('N')) & (arr != ord('n'))
    records = []
    with open(paf_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 12:
                continue
            try:
                qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
                tlen, ts, te = int(p[6]), int(p[7]), int(p[8])
            except ValueError:
                continue
            strand = p[4]
            cg = ''
            for tag in p[12:]:
                if tag.startswith('cg:Z:'):
                    cg = tag[5:]
            if not cg:
                continue
            # walk CIGAR along target
            tpos = ts
            qpos = qs
            for m in re.finditer(r'(\d+)([=XIDM])', cg):
                ln = int(m.group(1)); op = m.group(2)
                if op in ('=', 'X', 'M'):
                    if op == 'M':
                        # without --eqx M is unspecified; treat as aligned but not match
                        pass
                    for k in range(ln):
                        pos = tpos + k
                        if 0 <= pos < n:
                            aligned[pos] += 1
                            if op == '=':
                                match[pos] += 1
                    tpos += ln; qpos += ln
                elif op == 'D':
                    tpos += ln
                elif op == 'I':
                    qpos += ln
            records.append({'query': p[0], 'q_start': qs, 'q_end': qe, 'strand': strand,
                            't_start': ts, 't_end': te, 'n_match': int(p[9]) if p[9].isdigit() else 0,
                            'block_len': int(p[10]) if p[10].isdigit() else 0, 'cigar': cg})
    import math
    xs = list(range(0, max(1, n - window + 1), step))
    if not xs or xs[-1] != max(0, n - window):
        xs.append(max(0, n - window))
    score, ident, cov = [], [], []
    for x in xs:
        y = min(n, x + window)
        v = valid_mask[x:y].sum() if valid_mask is not None else (y - x)
        if v <= 0:
            score.append(math.nan); ident.append(math.nan); cov.append(0.0); continue
        m = int(match[x:y].sum()); a = int(aligned[x:y].sum())
        score.append(100.0 * m / v)
        cov.append(100.0 * a / v)
        ident.append(100.0 * m / a if a > 0 else math.nan)
    return {
        'x': np.array(xs, dtype=np.int32), 'score': np.array(score, dtype=np.float32),
        'identity': np.array(ident, dtype=np.float32), 'coverage': np.array(cov, dtype=np.float32),
        'alignments': records,
    }


def _find_n_runs(seq, min_len=100):
    runs = []
    start = None
    for i, ch in enumerate(seq.upper()):
        if ch == 'N':
            if start is None:
                start = i
        else:
            if start is not None and i - start >= min_len:
                runs.append((start, i))
            start = None
    if start is not None and len(seq) - start >= min_len:
        runs.append((start, len(seq)))
    return runs


def _run_minimap2(mm2, ref_fa, query_fa, paf_path, threads=4, mode='fast'):
    # minimap2 syntax: minimap2 [opts] <target/ref.fa> <query.fa>
    if mode == 'sensitive':
        # More sensitive seed settings than fast mode (independent data source).
        # Evaluated on the 855 kb tbx4 locus: k11/w4 yielded ~15 local blocks / 3.7 kb
        # matched vs 7 blocks / 2.7 kb for fast mode (modest gain; still divergence-limited).
        cmd = [mm2, '-k', '11', '-w', '4', '-A', '1', '-B', '2', '-O', '3,12', '-E', '2,1',
               '-r', '50,500', '--eqx', '-c', '--secondary=no',
               '-t', str(max(1, threads)), ref_fa, query_fa]
    else:
        cmd = [mm2, '-k', '11', '-w', '5', '-A', '1', '-B', '2', '-O', '4,24', '-E', '2,1',
               '-r', '100,1000', '--eqx', '-c', '--secondary=no', '-t', str(max(1, threads)),
               ref_fa, query_fa]
    with open(paf_path, 'w') as outf, open(paf_path + '.log', 'w') as errf:
        p = subprocess.run(cmd, stdout=outf, stderr=errf)
    if p.returncode != 0:
        tail = ''
        try:
            tail = open(paf_path + '.log').read()[-500:]
        except Exception:
            pass
        raise RuntimeError('minimap2 failed (exit %d): %s' % (p.returncode, tail))


def _project_flanks(tools, lib, sp, dna_plain, mode, genes, workdir, threads=0):
    """Run qmfast project for a list of genes and return parsed JSON."""
    from . import pipeline
    os.makedirs(workdir, exist_ok=True)
    json_path = os.path.join(workdir, 'result.json')
    cargs = ['project', '--mode', mode, '--input', dna_plain,
             '--refdir', lib.paths(sp)['dir'], '--species', sp,
             '--outdir', workdir, '--json', json_path, '--query-name', 'locus_ctx',
             '--threads', str(threads), '--cache-dir', tools.cache_dir, '--gene', ','.join(genes)]
    pipeline._run_qmfast(tools, cargs, os.path.join(workdir, 'qmfast.log'))
    with open(json_path) as fh:
        return json.load(fh)


def _best_projection(gene_obj):
    """Best transcript projection candidate of a gene (non-paralog with query coordinates)."""
    txs = gene_obj.get('transcripts') or []
    best = None
    for t in txs:
        if not t.get('has_query') or t.get('is_paralog'):
            continue
        if t.get('query_start0') is None or t.get('query_end0') is None:
            continue
        score = float(t.get('orthology_score') or 0)
        if best is None or score > float(best.get('orthology_score') or 0):
            best = t
    return best


def _assess(orig_status, target_projected, target_has_inactivating, metrics, gap_runs,
            target_cds_align_pct, mode):
    """Secondary assessment based on orientation-normalized core collinearity.

    Strong loss support requires supported immediate local bracketing, credible
    immediate-anchor orthology and a conserved orientation-normalized core block;
    distal discordant anchors (e.g. positionally/strand-discordant lhx1a) are
    reported separately and do not by themselves imply a local inversion.
    """
    if target_projected:
        if target_has_inactivating:
            return 'TARGET_CODING_DISRUPTION', 'Target locus is projected but carries inactivating coding lesions.'
        if orig_status in ('L', 'UL', 'M', 'PM', 'PG'):
            return 'CLASSIFICATION_CONFLICT', 'Target locus has an apparently intact orthologous projection despite primary loss/uncertain status.'
        return 'NOT_EVALUATED', 'Primary projection is intact; no loss validation required.'
    if mode == 'window':
        return 'INSUFFICIENT_EVIDENCE', 'Window input lacks flanking genomic context for synteny validation.'
    local = str(metrics.get('local_bracketing') or 'NOT_SUPPORTED')
    orth = str(metrics.get('anchor_orthology') or 'LOW')
    regional = str(metrics.get('regional_collinearity') or 'UNRESOLVED')
    core = str(metrics.get('core_collinearity') or 'UNRESOLVED')
    if regional == 'UNRESOLVED' and local != 'SUPPORTED':
        return 'SYNTENY_UNRESOLVED', 'Flanking anchors are missing, on different query chromosomes, or not orderable.'
    if local != 'SUPPORTED':
        if metrics.get('anchor_recovery', 0) >= 1:
            return 'INSUFFICIENT_EVIDENCE', 'Immediate flanking anchors do not robustly bracket the expected target region in a consistent orientation.'
        return 'INSUFFICIENT_EVIDENCE', 'No reliable flanking anchors were detected.'
    if gap_runs:
        return 'ASSEMBLY_UNCERTAINTY', 'Large assembly gap(s) occur in the expected target region.'
    if orth == 'LOW':
        return 'PARTIAL_LOSS_SUPPORT', 'Local bracketing is present but immediate anchor orthology is weak; strong loss support is not warranted.'
    match_pct = metrics.get('target_cds_match_pct', target_cds_align_pct)
    if match_pct is not None and match_pct >= 50.0:
        return 'POSSIBLE_PSEUDOGENIZATION', 'Flanking synteny brackets the locus and residual target CDS alignment/matching is detected.'
    if core != 'CONSERVED':
        return 'PARTIAL_LOSS_SUPPORT', 'Immediate anchors bracket the absent target, but the orientation-normalized core block is not fully collinear/strand-consistent.'
    core_genes = ', '.join(metrics.get('core_anchors') or [])
    disc = ', '.join(str(d.get('gene')) for d in (metrics.get('discordant_anchors') or [])) or 'none'
    tau = metrics.get('core_kendall_tau')
    tau_txt = ('%.2f' % tau) if tau is not None else 'NA'
    reason = ('Orientation-normalized core anchors (%s) are collinear and strand-consistent '
              '(core tau=%s; order pairs %s; strand consistency %s); immediate flanking anchors %s/%s '
              'bracket the absent target with no assembly gap. Discordant distal anchor(s): %s. '
              'Current evidence does not establish a local inversion at the expected locus.' % (
                  core_genes, tau_txt, metrics.get('core_order_pairs', '—'),
                  metrics.get('core_strand_consistency', '—'),
                  metrics.get('immediate_left'), metrics.get('immediate_right'), disc))
    return 'STRONG_LOSS_SUPPORT', reason


def validate_gene(tools, lib, sp, dna_plain, mode, gene_obj, outdir, args, precomputed_flanks=None):
    """Run secondary locus validation for one gene; returns dict stored under gene['locus_validation'].

    precomputed_flanks: optional dict gene_key -> gene JSON (from a combined target+flank run).
    """
    import time as _time
    _t_total = _time.time()
    timings = {}
    gene_key = gene_obj.get('gene_key', '?')
    orig_status = gene_obj.get('status', 'N')
    result = {'enabled': True, 'gene_key': gene_key, 'original_status': orig_status,
              'reference': None, 'synteny': None, 'assembly': None, 'conservation': None,
              'validation_status': 'NOT_EVALUATED'}
    n_flanks = int(getattr(args, 'flanking_genes', 2) or 2)
    padding = int(getattr(args, 'flanking_padding', 5000) or 5000)
    refdir = lib.paths(sp)['dir']
    vdir = os.path.join(outdir, 'locus_validation', gene_key)
    os.makedirs(vdir, exist_ok=True)
    region = select_locus_context(refdir, gene_key, n_flanks=n_flanks,
                                  max_distance=int(getattr(args, 'flanking_max_distance', 2000000) or 2000000),
                                  padding=padding)
    if not region:
        result['validation_status'] = 'NOT_EVALUATED'
        result['reason'] = 'Target gene not found in reference gene index.'
        return result
    if mode == 'window':
        # Window input contains only the local target context: validate target/VISTA
        # without attempting to project flanks outside the supplied window.
        t0 = region['target']
        region = dict(region)
        region['start'] = max(0, int(t0['start']) - padding)
        region['end'] = int(t0['end']) + padding
        region['span'] = region['end'] - region['start']
        region['left_keys'] = []; region['right_keys'] = []
        region['left_flanks'] = []; region['right_flanks'] = []
        region['region_genes'] = [g for g in region.get('region_genes', []) if g['start'] < region['end'] and g['end'] > region['start']]
    ref_genes_models = _gene_models_from_reference(refdir, gene_key, region, vdir)
    flanks = region['left_keys'] + region['right_keys']
    target_proj = _best_projection(gene_obj)
    # project flanking genes to query (target already projected in the primary run)
    flank_json = None
    flank_gene_objs = {}
    _t_flank = _time.time()
    if flanks:
        try:
            if precomputed_flanks is not None:
                for gk, gobj in precomputed_flanks.items():
                    flank_gene_objs[gk] = gobj
            else:
                proj_dir = os.path.join(vdir, 'projection')
                flanks_to_run = [g for g in flanks if g != gene_key]
                flank_json = _project_flanks(tools, lib, sp, dna_plain, mode, flanks_to_run,
                                             proj_dir, threads=int(getattr(args, 'threads', 0) or 0))
                for g in flank_json.get('genes', []):
                    flank_gene_objs[g.get('gene_key', '')] = g
        except Exception as exc:
            log('  ! locus validation flank projection failed for %s: %s' % (gene_key, exc))
    timings['flank_projection'] = round(_time.time() - _t_flank, 3)
    # Determine anchors and query intervals
    anchors = []
    anchor_rows = []
    ref_info = {}
    for g in (region.get('left_flanks') or []) + (region.get('right_flanks') or []):
        ref_info[g['gene_key']] = {'ref_start': int(g['start']), 'ref_end': int(g['end']),
                                   'ref_strand': g.get('strand', '+')}
    for side, keys in (('left', region['left_keys']), ('right', region['right_keys'])):
        for dist_i, key in enumerate(keys):
            gobj = flank_gene_objs.get(key)
            t = _best_projection(gobj) if gobj else None
            ri = ref_info.get(key, {'ref_start': 0, 'ref_end': 0, 'ref_strand': ''})
            if t:
                anchors.append({'gene': key, 'side': side, 'dist_rank': dist_i + 1,
                                'ref_start': ri['ref_start'], 'ref_end': ri['ref_end'],
                                'ref_strand': ri['ref_strand'],
                                'chrom': t.get('query_chrom') or '', 'start0': int(t.get('query_start0')),
                                'end0': int(t.get('query_end0')), 'strand': t.get('strand', '+'),
                                'identity': float(t.get('identity') or 0), 'coverage': float(t.get('coverage') or 0),
                                'projection_status': t.get('loss_status', ''), 'has_query': True})
            else:
                anchor_rows.append({'side': side, 'dist_rank': dist_i + 1, 'gene': key,
                                    'ref_start': ri['ref_start'], 'ref_end': ri['ref_end'],
                                    'query_chrom': '', 'start0': '', 'end0': '', 'strand': '',
                                    'identity': '', 'coverage': '', 'projection_status': 'NOT_FOUND'})
    # ---- orientation normalization + separated synteny metrics ----
    by_ref = sorted([a for a in anchors if a.get('ref_start')], key=lambda a: a['ref_start'])
    for idx, a in enumerate(by_ref):
        a['ref_order'] = idx + 1
    qchroms = sorted({a['chrom'] for a in anchors if a['chrom']})
    q_single_chrom = (len(qchroms) == 1)
    left_im = sorted([a for a in anchors if a['side'] == 'left'], key=lambda a: a['dist_rank'])
    right_im = sorted([a for a in anchors if a['side'] == 'right'], key=lambda a: a['dist_rank'])
    im_left = left_im[0] if left_im else None
    im_right = right_im[0] if right_im else None
    def _sgn(s):
        return 1 if str(s) == '+' else -1
    metrics = {
        'anchor_recovery': '%d/%d' % (len(anchors), len(region['left_keys']) + len(region['right_keys'])),
        'anchor_recovery_frac': (len(anchors) / float(max(1, len(region['left_keys']) + len(region['right_keys'])))),
        'regional_collinearity': 'UNRESOLVED', 'kendall_tau': None, 'regional_kendall_tau': None,
        'consistent_order_pairs': 0, 'total_order_pairs': 0,
        'largest_collinear_block': 0, 'regions_detected': [],
        'query_orientation': None, 'query_orientation_sign': None,
        'orientation_status': 'UNRESOLVED',
        'core_collinearity': 'UNRESOLVED', 'core_anchors': [],
        'core_kendall_tau': None, 'core_order_pairs': '0/0', 'core_consistent_pairs': 0,
        'core_total_pairs': 0, 'core_strand_consistency': '0/0',
        'core_strand_consistent_count': 0, 'core_strand_total': 0,
        'discordant_anchors': [],
        'local_bracketing': 'NOT_SUPPORTED', 'local_orientation': None,
        'local_inversion': 'UNRESOLVED', 'anchor_orthology': 'LOW',
        'immediate_left': im_left['gene'] if im_left else None,
        'immediate_right': im_right['gene'] if im_right else None,
        'min_anchor_identity': None, 'min_anchor_coverage': None,
        'interval_integrity': 'NOT_EVALUATED',
        'target_cds_coverage': None, 'target_cds_match_pct': None, 'target_cds_identity': None,
    }
    synteny_status = 'UNRESOLVED'
    orientation = None
    consistent = 0
    total_order_pairs = 0
    expected_anchor = None
    local_status = 'NOT_SUPPORTED'
    local_orientation = None
    query_orientation_sign = None
    # --- immediate flanking anchors, query orientation and orthology credibility ---
    if im_left and im_right:
        lq, rq = im_left, im_right
        min_id = min(lq['identity'], rq['identity'])
        min_cov = min(lq['coverage'], rq['coverage'])
        metrics['min_anchor_identity'] = min_id
        metrics['min_anchor_coverage'] = min_cov
        if min_id >= 0.70 and min_cov >= 0.80:
            metrics['anchor_orthology'] = 'HIGH'
        elif min_id >= 0.50 and min_cov >= 0.50:
            metrics['anchor_orthology'] = 'MODERATE'
        else:
            metrics['anchor_orthology'] = 'LOW'
        if lq['chrom'] and lq['chrom'] == rq['chrom'] and (lq['end0'] <= rq['start0'] or rq['end0'] <= lq['start0']):
            # query segment orientation is defined by the immediate left/right anchor order
            sign = 1 if lq['start0'] < rq['start0'] else -1
            rel_l = _sgn(lq['ref_strand']) * _sgn(lq['strand'])
            rel_r = _sgn(rq['ref_strand']) * _sgn(rq['strand'])
            credible = (min_id >= 0.45 and min_cov >= 0.40)
            if not credible:
                metrics['orientation_status'] = 'LOW_ORTHOLOGY'
            elif rel_l != sign or rel_r != sign:
                metrics['orientation_status'] = 'ORIENTATION_UNRESOLVED'
            else:
                metrics['orientation_status'] = 'CONSISTENT'
                query_orientation_sign = sign
                metrics['query_orientation_sign'] = sign
                metrics['query_orientation'] = 'FORWARD' if sign > 0 else 'REVERSE'
                local_orientation = 'forward' if sign > 0 else 'reverse'
                if lq['end0'] <= rq['start0']:
                    expected_anchor = {'chrom': lq['chrom'], 'start': lq['end0'], 'end': rq['start0'],
                                       'source': 'flanking_anchors', 'orientation': local_orientation}
                else:
                    expected_anchor = {'chrom': rq['chrom'], 'start': rq['end0'], 'end': lq['start0'],
                                       'source': 'flanking_anchors', 'orientation': local_orientation}
                if expected_anchor['end'] > expected_anchor['start']:
                    local_status = 'SUPPORTED'
    metrics['local_bracketing'] = local_status
    metrics['local_orientation'] = local_orientation
    metrics['local_inversion'] = 'UNRESOLVED'
    # expected target interval in query (raw coordinates)
    expected = None
    if target_proj:
        expected = {'chrom': target_proj.get('query_chrom'), 'start': int(target_proj.get('query_start0')),
                    'end': int(target_proj.get('query_end0')),
                    'source': 'target_projection'}
    elif expected_anchor:
        expected = dict(expected_anchor)
    # query context region = span of anchors/target + padding (raw coordinates)
    spans = []
    for a in anchors:
        spans.append((a['chrom'], a['start0'], a['end0']))
    if target_proj:
        spans.append((target_proj.get('query_chrom'), int(target_proj.get('query_start0')), int(target_proj.get('query_end0'))))
    if expected:
        spans.append((expected['chrom'], expected['start'], expected['end']))
    q_region = None
    if spans:
        chroms = {s[0] for s in spans if s[0]}
        if len(chroms) == 1:
            qc = next(iter(chroms))
            same = [s for s in spans if s[0] == qc]
            qs = max(0, min(s[1] for s in same) - padding)
            qe = max(s[2] for s in same) + padding
            q_region = {'chrom': qc, 'start': qs, 'end': qe}
    # --- normalize query coordinates only for comparison/plotting copies (raw TSV preserved) ---
    if q_region:
        C_const = q_region['start'] + q_region['end']
        for a in anchors:
            if a.get('chrom') != q_region['chrom']:
                continue
            if query_orientation_sign == -1:
                a['norm_start0'] = C_const - a['end0']
                a['norm_end0'] = C_const - a['start0']
                a['norm_strand'] = '-' if str(a.get('strand', '+')) == '+' else '+'
            else:
                a['norm_start0'] = a['start0']
                a['norm_end0'] = a['end0']
                a['norm_strand'] = a.get('strand', '+')
            a['strand_consistent'] = (str(a.get('norm_strand', '+')) == str(a.get('ref_strand', '+')))
            a['strand_relation'] = 1 if a['strand_consistent'] else -1
        if predicted_expected := expected:
            if predicted_expected.get('chrom') == q_region['chrom']:
                if query_orientation_sign == -1:
                    predicted_expected['norm_start'] = C_const - int(predicted_expected['end'])
                    predicted_expected['norm_end'] = C_const - int(predicted_expected['start'])
                else:
                    predicted_expected['norm_start'] = int(predicted_expected['start'])
                    predicted_expected['norm_end'] = int(predicted_expected['end'])
        # normalized order
        norm_sorted = sorted(anchors, key=lambda a: a.get('norm_start0', a['start0']))
        for idx, a in enumerate(norm_sorted):
            a['query_order'] = idx + 1
            a['norm_order'] = idx + 1
        raw_sorted = sorted(anchors, key=lambda a: a['start0'])
        for idx, a in enumerate(raw_sorted):
            a['raw_query_order'] = idx + 1
        if anchors and q_single_chrom:
            rank_map = {a['gene']: a.get('ref_order', 0) for a in by_ref}
            seq = [rank_map.get(a['gene'], 0) for a in norm_sorted]
            def _rank_pairs(vals):
                conc = 0; disc = 0
                for i in range(len(vals)):
                    for k in range(i + 1, len(vals)):
                        ra, rb = vals[i], vals[k]
                        if ra == 0 or rb == 0 or ra == rb:
                            continue
                        if ra < rb: conc += 1
                        else: disc += 1
                return conc, disc
            conc, disc = _rank_pairs(seq)
            total_pairs = conc + disc
            tau = ((conc - disc) / float(total_pairs)) if total_pairs else None
            def _lis(seq_vals):
                import bisect
                tails = []
                for v in seq_vals:
                    if v == 0: continue
                    i = bisect.bisect_left(tails, v)
                    if i == len(tails): tails.append(v)
                    else: tails[i] = v
                return len(tails)
            lis = _lis(seq)
            lds = _lis([-v for v in seq if v > 0])
            if tau is None:
                synteny_status = 'UNRESOLVED'
            elif tau >= 0.999:
                synteny_status = 'CONSERVED'; orientation = '+'
            elif tau <= -0.999:
                synteny_status = 'REVERSED'; orientation = '-'
            else:
                synteny_status = 'PARTIAL'; orientation = '+' if conc >= disc else '-'
            consistent = max(conc, disc)
            total_order_pairs = total_pairs
            regions = []
            if synteny_status == 'PARTIAL':
                for i in range(len(norm_sorted) - 1):
                    a, b = norm_sorted[i], norm_sorted[i + 1]
                    if a.get('ref_order', 0) > b.get('ref_order', 0):
                        regions.append('%s>%s' % (a['gene'], b['gene']))
            metrics.update({
                'regional_collinearity': synteny_status, 'kendall_tau': tau, 'regional_kendall_tau': tau,
                'consistent_order_pairs': consistent, 'total_order_pairs': total_order_pairs,
                'largest_collinear_block': max(lis, lds), 'regions_detected': regions,
                'query_order_genes': [a['gene'] for a in norm_sorted],
                'raw_query_order_genes': [a['gene'] for a in raw_sorted],
                'reference_order_genes': [a['gene'] for a in by_ref],
            })
            # --- core collinearity block around immediate flanking anchors ---
            if local_status == 'SUPPORTED' and im_left and im_right:
                norm_pos = {a['gene']: a.get('norm_order', 0) for a in norm_sorted}
                ref_sorted = sorted(anchors, key=lambda a: a['ref_order'])
                ref_idx = {a['gene']: i for i, a in enumerate(ref_sorted)}
                li = ref_idx.get(im_left['gene']); ri = ref_idx.get(im_right['gene'])
                if li is not None and ri is not None:
                    lo, hi = min(li, ri), max(li, ri)
                    core_idx = set(range(lo, hi + 1))
                    core_ok = lambda inds: (all(ref_sorted[i].get('strand_consistent', False) for i in inds)
                                            and all(norm_pos[ref_sorted[i]['gene']] < norm_pos[ref_sorted[k]['gene']]
                                                    for i in inds for k in inds if ref_sorted[i]['ref_order'] < ref_sorted[k]['ref_order']))
                    changed = True
                    while changed:
                        changed = False
                        if lo - 1 >= 0:
                            trial = core_idx | {lo - 1}
                            if core_ok(trial):
                                core_idx = trial; lo -= 1; changed = True
                        if hi + 1 < len(ref_sorted):
                            trial = core_idx | {hi + 1}
                            if core_ok(trial):
                                core_idx = trial; hi += 1; changed = True
                    core = [ref_sorted[i] for i in sorted(core_idx)]
                    core_genes = [a['gene'] for a in core]
                    core_seq = [rank_map.get(g, 0) for g in core_genes]
                    cc, cd = _rank_pairs(core_seq)
                    c_tot = cc + cd
                    c_tau = ((cc - cd) / float(c_tot)) if c_tot else None
                    c_strand_ok = sum(1 for a in core if a.get('strand_consistent'))
                    c_cons = ('CONSERVED' if c_tot > 0 and cc == c_tot and c_strand_ok == len(core)
                              else ('PARTIAL' if c_tot > 0 and cc >= cd else 'UNRESOLVED'))
                    disc_list = []
                    for a in anchors:
                        if a['gene'] in core_genes:
                            a['in_core'] = True; a['discordant'] = False
                            continue
                        a['in_core'] = False
                        strand_disc = not bool(a.get('strand_consistent', False))
                        pos_disc = False
                        for c_anc in core:
                            if ((a.get('ref_order', 0) - c_anc.get('ref_order', 0)) *
                                    (norm_pos.get(a['gene'], 0) - norm_pos.get(c_anc['gene'], 0))) < 0:
                                pos_disc = True; break
                        a['discordant'] = bool(strand_disc or pos_disc)
                        if a['discordant']:
                            disc_list.append({'gene': a['gene'],
                                              'position_discordance': bool(pos_disc),
                                              'strand_discordance': bool(strand_disc),
                                              'ref_strand': a.get('ref_strand', ''),
                                              'raw_query_strand': a.get('strand', ''),
                                              'normalized_strand': a.get('norm_strand', '')})
                    for a in anchors:
                        if 'in_core' not in a:
                            a['in_core'] = False; a['discordant'] = False
                    metrics.update({
                        'core_collinearity': c_cons,
                        'core_anchors': core_genes,
                        'core_kendall_tau': c_tau,
                        'core_order_pairs': '%d/%d' % (cc, c_tot),
                        'core_consistent_pairs': cc, 'core_total_pairs': c_tot,
                        'core_strand_consistency': '%d/%d' % (c_strand_ok, len(core)),
                        'core_strand_consistent_count': c_strand_ok, 'core_strand_total': len(core),
                        'discordant_anchors': disc_list,
                    })
    # focused VISTA display interval: target + nearest left/right anchors (keep readable peak widths)
    plot_keys = set([gene_key] + region['left_keys'][:1] + region['right_keys'][:1])
    plot_models = [g for g in ref_genes_models if g['gene_key'] in plot_keys]
    if not plot_models:
        plot_models = ref_genes_models
    p_start = max(region['start'], min(g['start'] for g in plot_models) - padding)
    p_end = min(region['end'], max(g['end'] for g in plot_models) + padding)
    zoom_pad = int(getattr(args, 'vista_zoom_padding', 20000) or 20000)
    tgt_start = int(region['target']['start']); tgt_end = int(region['target']['end'])
    z_start = max(p_start, tgt_start - zoom_pad)
    z_end = min(p_end, tgt_end + zoom_pad)
    result['reference'] = {
        'ref_species': sp, 'chrom': region['chrom'], 'start': region['start'], 'end': region['end'],
        'plot_start': p_start, 'plot_end': p_end, 'plot_genes': sorted(plot_keys),
        'zoom_start': z_start, 'zoom_end': z_end,
        'span': region['span'], 'target_gene_key': gene_key,
        'target': {'gene_key': gene_key, 'gene_name': region['target'].get('gene_name', gene_key),
                   'chrom': region['chrom'], 'start': region['target']['start'], 'end': region['target']['end'],
                   'strand': region['target'].get('strand', '+'),
                   'exons': next((g['exons'] for g in ref_genes_models if g['gene_key'] == gene_key), []),
                   'cds': next((g['cds'] for g in ref_genes_models if g['gene_key'] == gene_key), [])},
        'genes': ref_genes_models,
        'left_flanks': region['left_keys'], 'right_flanks': region['right_keys'],
    }
    metrics['target_cds_coverage'] = None
    result['synteny'] = {
        'status': synteny_status, 'orientation': orientation, 'consistent_pairs': consistent,
        'total_order_pairs': total_order_pairs,
        'query_orientation': metrics.get('query_orientation'), 'query_orientation_sign': metrics.get('query_orientation_sign'),
        'core_collinearity': metrics.get('core_collinearity'), 'core_anchors': metrics.get('core_anchors') or [],
        'discordant_anchors': metrics.get('discordant_anchors') or [],
        'local_inversion': 'UNRESOLVED',
        'total_anchors': len(anchors), 'expected_anchors': len(region['left_keys']) + len(region['right_keys']),
        'anchors': anchors, 'expected_target_region': expected, 'query_context_region': q_region,
        'metrics': metrics,
    }
    result['metrics'] = metrics
    # write anchors.tsv
    try:
        with open(os.path.join(vdir, 'anchors.tsv'), 'w') as fh:
            fh.write('ref_order\tgene\tside\tdist_rank\tref_chrom\tref_start\tref_end\tref_strand\traw_query_order\tquery_order\tquery_chrom\tquery_start0\tquery_end0\tquery_strand\tnorm_start0\tnorm_end0\tnorm_strand\tstrand_consistent\tin_core\tdiscordant\tidentity\tcoverage\tprojection_status\n')
            for a in sorted(anchors, key=lambda x: (x.get('ref_start', 0), x['gene'])):
                fh.write('%s\t%s\t%s\t%d\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.4f\t%.4f\t%s\n' % (
                    a.get('ref_order', ''), a['gene'], a['side'], a['dist_rank'], region['chrom'],
                    a.get('ref_start', 0), a.get('ref_end', 0), a.get('ref_strand', ''),
                    a.get('raw_query_order', ''), a.get('query_order', ''), a['chrom'], a['start0'], a['end0'], a['strand'],
                    a.get('norm_start0', ''), a.get('norm_end0', ''), a.get('norm_strand', ''),
                    a.get('strand_consistent', ''), a.get('in_core', ''), a.get('discordant', ''),
                    a['identity'], a['coverage'], a['projection_status']))
            for r in anchor_rows:
                fh.write('\t%s\t%s\t%d\t%s\t%d\t%d\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t%s\n' % (
                    r['gene'], r['side'], r['dist_rank'], region['chrom'], r.get('ref_start', 0), r.get('ref_end', 0), r['projection_status']))
        with open(os.path.join(vdir, 'synteny.tsv'), 'w') as fh:
            fh.write('gene\tside\tref_chrom\tref_start\tref_end\tref_strand\tref_order\tquery_chrom\traw_query_start0\traw_query_end0\traw_query_strand\traw_query_order\tnorm_query_start0\tnorm_query_end0\tnorm_query_strand\tquery_order\tstrand_consistent\tin_core\tdiscordant\tquery_orientation\tregional_collinearity\tcore_collinearity\tlocal_bracketing\tlocal_inversion\n')
            for a in sorted(anchors, key=lambda x: (x.get('ref_start', 0), x['gene'])):
                fh.write('%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (
                    a['gene'], a['side'], region['chrom'], a.get('ref_start', 0), a.get('ref_end', 0),
                    a.get('ref_strand', ''), a.get('ref_order', ''), a['chrom'], a['start0'], a['end0'],
                    a['strand'], a.get('raw_query_order', ''), a.get('norm_start0', ''), a.get('norm_end0', ''),
                    a.get('norm_strand', ''), a.get('query_order', ''), a.get('strand_consistent', ''),
                    a.get('in_core', ''), a.get('discordant', ''), metrics.get('query_orientation') or '',
                    synteny_status, metrics.get('core_collinearity', ''), metrics.get('local_bracketing', ''),
                    metrics.get('local_inversion', '')))
        with open(os.path.join(vdir, 'synteny_order.tsv'), 'w') as fh:
            fh.write('metric\tvalue\n')
            for k in ('anchor_recovery', 'regional_collinearity', 'regional_kendall_tau', 'kendall_tau',
                      'consistent_order_pairs', 'total_order_pairs', 'largest_collinear_block',
                      'query_orientation', 'query_orientation_sign', 'orientation_status',
                      'core_collinearity', 'core_kendall_tau', 'core_order_pairs', 'core_consistent_pairs',
                      'core_total_pairs', 'core_strand_consistency', 'core_strand_consistent_count',
                      'core_strand_total', 'local_bracketing', 'local_orientation', 'local_inversion',
                      'anchor_orthology', 'immediate_left', 'immediate_right', 'min_anchor_identity',
                      'min_anchor_coverage'):
                fh.write('%s\t%s\n' % (k, metrics.get(k)))
            fh.write('core_anchors\t%s\n' % ','.join(metrics.get('core_anchors') or []))
            fh.write('discordant_anchors\t%s\n' % ','.join(d.get('gene', '') for d in (metrics.get('discordant_anchors') or [])))
            fh.write('reference_order_genes\t%s\n' % ','.join(metrics.get('reference_order_genes') or []))
            fh.write('query_order_genes\t%s\n' % ','.join(metrics.get('query_order_genes') or []))
            fh.write('raw_query_order_genes\t%s\n' % ','.join(metrics.get('raw_query_order_genes') or []))
    except Exception:
        pass
    # assembly gap analysis in query expected/context region
    gap_runs = []
    query_gaps = []
    query_seq = ''
    if q_region:
        qidx = _load_fai_index(dna_plain, os.path.join(outdir, 'work', 'query.qfai'))
        qseq_full = fetch_region(dna_plain, qidx, q_region['chrom'], q_region['start'], q_region['end'])
        query_seq = qseq_full
        n_runs = _find_n_runs(qseq_full, min_len=100)
        run_frac = (sum(e - s for s, e in n_runs) / float(max(1, len(qseq_full))))
        query_gaps = [{'start': q_region['start'] + s, 'end': q_region['start'] + e, 'length': e - s} for s, e in n_runs]
        if expected and expected.get('chrom') == q_region['chrom']:
            for gr in query_gaps:
                if gr['end'] > expected['start'] and gr['start'] < expected['end']:
                    gap_runs.append(gr)
        elif n_runs and run_frac > 0.05:
            gap_runs.append({'chrom': q_region['chrom'], 'fraction': run_frac})
    result['assembly'] = {'query_gaps': query_gaps, 'gap_in_expected_region': gap_runs,
                          'n_fraction': (sum(g['length'] for g in query_gaps) / float(max(1, len(query_seq)))) if query_seq else None}
    metrics['interval_integrity'] = 'GAP_PRESENT' if gap_runs else ('SUPPORTED' if expected else 'NOT_EVALUATED')
    result['metrics'] = metrics
    result['synteny']['metrics'] = metrics
    # local alignment + conservation profile
    conservation = None
    mm2 = _find_minimap2()
    if q_region and not getattr(args, 'no_vista', False):
        try:
            import numpy as np
            ridx = _load_fai_index(lib.paths(sp)['genome_fa'])
            ref_fa_path = lib.paths(sp)['genome_fa']
            ref_seq = fetch_region(ref_fa_path, ridx, region['chrom'], region['start'], region['end'])
            ref_fa = os.path.join(vdir, 'reference.fa')
            query_fa = os.path.join(vdir, 'query.fa')
            with open(ref_fa, 'w') as fh:
                fh.write('>ref_locus %s:%d-%d\n' % (region['chrom'], region['start'], region['end']))
                for i in range(0, len(ref_seq), 60):
                    fh.write(ref_seq[i:i + 60] + '\n')
            with open(query_fa, 'w') as fh:
                fh.write('>query_locus %s:%d-%d\n' % (q_region['chrom'], q_region['start'], q_region['end']))
                for i in range(0, len(query_seq), 60):
                    fh.write(query_seq[i:i + 60] + '\n')
            paf_path = os.path.join(vdir, 'local.paf')
            n_paf = 0
            paf_match = np.zeros(len(ref_seq), dtype=bool)
            paf_aligned = np.zeros(len(ref_seq), dtype=bool)
            if mm2:
                try:
                    _run_minimap2(mm2, ref_fa, query_fa, paf_path, threads=int(getattr(args, 'threads', 4) or 4))
                    paf_match, paf_aligned, n_paf = _dense_paf_arrays(paf_path, len(ref_seq))
                except Exception as exc:
                    log('  ! minimap2 local alignment warning for %s: %s' % (gene_key, exc))
            # protein-guided exon alignment for all projected genes in this locus
            qidx = _load_fai_index(dna_plain, os.path.join(outdir, 'work', 'query.qfai'))
            proj_txs = []
            for go in [gene_obj] + list(flank_gene_objs.values()):
                if not go:
                    continue
                for t in (go.get('transcripts') or []):
                    if t.get('has_query') and not t.get('is_paralog') and t.get('query_cds_blocks') and int(t.get('coverage') or 0) >= 0:
                        if float(t.get('coverage') or 0) >= 0.3 and float(t.get('identity') or 0) >= 0.4:
                            proj_txs.append(t)
            exon_match, exon_aligned = _dense_from_projections(
                proj_txs, ref_seq, region['start'], region['chrom'],
                ref_fa_path, dna_plain, ridx, qidx, q_region['chrom'], region['end'])
            # optional independent sensitive local alignment mode (paper-grade data source evaluation)
            align_mode = str(getattr(args, 'vista_alignment', 'fast') or 'fast')
            paf2_match = np.zeros(len(ref_seq), dtype=bool)
            paf2_aligned = np.zeros(len(ref_seq), dtype=bool)
            n_sens = 0
            if align_mode == 'sensitive' and mm2:
                try:
                    sens_paf = os.path.join(vdir, 'local_sensitive.paf')
                    _run_minimap2(mm2, ref_fa, query_fa, sens_paf,
                                  threads=int(getattr(args, 'threads', 4) or 4), mode='sensitive')
                    paf2_match, paf2_aligned, n_sens = _dense_paf_arrays(sens_paf, len(ref_seq))
                except Exception as exc:
                    log('  ! sensitive local alignment warning for %s: %s' % (gene_key, exc))
            match_b = exon_match | paf_match | paf2_match
            aligned_b = exon_aligned | paf_aligned | paf2_aligned
            window = int(getattr(args, 'vista_window', 100) or 100)
            step = int(getattr(args, 'vista_step', 5) or 5)
            threshold = float(getattr(args, 'vista_threshold', 70.0) or 70.0)
            prof = _profile_from_dense(match_b, aligned_b, ref_seq, window=window, step=step)
            # target CDS metrics: N=valid ref CDS bases, A=aligned, M=matched (three distinct quantities)
            target_cds = result['reference']['target'].get('cds') or []
            t_valid = 0; t_aligned = 0; t_match = 0
            for s, e in target_cds:
                a0 = max(0, int(s) - region['start']); b0 = min(len(ref_seq), int(e) - region['start'])
                if b0 <= a0: continue
                for p in range(a0, b0):
                    if ref_seq[p] in ('N', 'n'): continue
                    t_valid += 1
                    if aligned_b[p]:
                        t_aligned += 1
                        if match_b[p]:
                            t_match += 1
            target_cds_coverage = (100.0 * t_aligned / t_valid) if t_valid else 0.0
            target_cds_match_pct = (100.0 * t_match / t_valid) if t_valid else 0.0
            target_cds_identity = (100.0 * t_match / t_aligned) if t_aligned else None
            npz = os.path.join(vdir, 'conservation.npz')
            mapped_gaps = []
            try:
                if mm2 and os.path.isfile(paf_path):
                    mapped_gaps = _map_gaps_to_reference(query_gaps, paf_path, region['start'], region['end'])
            except Exception:
                mapped_gaps = []
            np.savez_compressed(npz, x=prof['x'], score=prof['score'], identity=prof['identity'],
                                coverage=prof['coverage'],
                                src_exon=exon_match.astype(np.uint8), src_local=paf_match.astype(np.uint8),
                                src_local_aligned=paf_aligned.astype(np.uint8),
                                src_sensitive=paf2_match.astype(np.uint8),
                                gaps=np.array([[g['start'], g['end']] for g in query_gaps], dtype=np.int64) if query_gaps else np.zeros((0, 2), dtype=np.int64),
                                gaps_ref=np.array([[g['ref_start'], g['ref_end']] for g in mapped_gaps if g.get('mapped')], dtype=np.int64) if mapped_gaps else np.zeros((0, 2), dtype=np.int64))
            conservation = {
                'window': window, 'step': step, 'threshold': threshold,
                'profile_file': npz, 'n_alignments': int(n_paf),
                'n_alignments_sensitive': int(n_sens),
                'alignment_mode': align_mode,
                'n_projected_transcripts': len(proj_txs),
                'target_cds_coverage': target_cds_coverage,
                'target_cds_match_pct': target_cds_match_pct,
                'target_cds_identity': target_cds_identity,
                'target_cds_alignment_pct': target_cds_match_pct,
                'sources': {'projection_exons': int(exon_match.sum()), 'minimap2_fast': int(paf_match.sum()),
                            'minimap2_sensitive': int(paf2_match.sum())},
                'mean_score': float(np.nanmean(prof['score'])) if len(prof['score']) else 0.0,
                'max_score': float(np.nanmax(prof['score'])) if len(prof['score']) else 0.0,
                'minimap2': mm2 or '',
            }
            result['assembly']['mapped_gap_ranges'] = mapped_gaps
            result['assembly']['unmapped_gap_count'] = sum(1 for g in mapped_gaps if not g.get('mapped'))
            result['assembly']['gap_ref_ranges'] = [[g['ref_start'], g['ref_end']] for g in mapped_gaps if g.get('mapped')]
        except Exception as exc:
            log('  ! local alignment/VISTA failed for %s: %s' % (gene_key, exc))
            conservation = {'error': str(exc), 'window': 100, 'step': 5, 'threshold': 70.0}
    result['conservation'] = conservation
    target_cds_align_pct = None
    if conservation:
        target_cds_align_pct = conservation.get('target_cds_match_pct')
        metrics['target_cds_coverage'] = conservation.get('target_cds_coverage')
        metrics['target_cds_match_pct'] = conservation.get('target_cds_match_pct')
        metrics['target_cds_identity'] = conservation.get('target_cds_identity')
    result['metrics'] = metrics
    result['synteny']['metrics'] = metrics
    # target inactivating mutation check
    has_inact = False
    for t in gene_obj.get('transcripts') or []:
        for m in t.get('mutations') or []:
            if m.get('category') in ('premature_stop', 'frameshift', 'exon_loss', 'exon_missing', 'splice_site', 'start_loss', 'stop_loss'):
                has_inact = True
    vstatus, reason = _assess(orig_status, bool(target_proj), has_inact, metrics, gap_runs,
                              target_cds_align_pct, mode)
    result['validation_status'] = vstatus
    result['validation_name'] = VALIDATION_NAMES.get(vstatus, vstatus)
    result['reason'] = reason
    timings['total'] = round(_time.time() - _t_total, 3)
    result['timings'] = timings
    try:
        with open(os.path.join(vdir, 'validation.json'), 'w') as fh:
            json.dump(result, fh, indent=2, default=str)
    except Exception:
        pass
    return result



def _map_gaps_to_reference(query_gaps, paf_path, ref_locus_start, ref_locus_end):
    """Map query assembly-gap intervals to reference locus coordinates via aligned blocks.

    Only gaps bounded on both sides by aligned query blocks receive a mapped reference range;
    otherwise mapped=False (never silently replaced by the whole target interval).
    """
    if not query_gaps or not paf_path or not os.path.isfile(paf_path):
        return []
    segs = []
    try:
        with open(paf_path) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 12:
                    continue
                try:
                    qs, qe = int(p[2]), int(p[3])
                    ts = int(p[7])
                except ValueError:
                    continue
                strand = p[4]
                cg = ''
                for tag in p[12:]:
                    if tag.startswith('cg:Z:'):
                        cg = tag[5:]
                if not cg:
                    continue
                qcur = qs if strand == '+' else qe
                tcur = ts
                for mm in re.finditer(r'(\d+)([=XIDM])', cg):
                    ln = int(mm.group(1)); op = mm.group(2)
                    if op in ('=', 'X', 'M'):
                        if strand == '+':
                            q0, q1 = qcur, qcur + ln
                            t0, t1 = tcur, tcur + ln
                            qcur += ln
                        else:
                            q0, q1 = qcur - ln, qcur
                            t0, t1 = tcur, tcur + ln
                            qcur -= ln
                        tcur += ln
                        segs.append({'q0': q0, 'q1': q1, 't0': t0, 't1': t1, 'strand': strand})
                    elif op == 'D':
                        tcur += ln
                    elif op == 'I':
                        if strand == '+':
                            qcur += ln
                        else:
                            qcur -= ln
    except Exception:
        return [{'query_start': g['start'], 'query_end': g['end'], 'mapped': False} for g in query_gaps]
    out = []
    for g in query_gaps:
        gs, ge = int(g['start']), int(g['end'])
        left = [s for s in segs if s['q1'] <= gs]
        right = [s for s in segs if s['q0'] >= ge]
        rec = {'query_start': gs, 'query_end': ge, 'mapped': False, 'length': int(g.get('length', ge - gs))}
        if left and right:
            ls = max(left, key=lambda s: s['q1'])
            rs = min(right, key=lambda s: s['q0'])
            tl = ls['t1'] if ls['strand'] == '+' else ls['t0']
            tr = rs['t0'] if rs['strand'] == '+' else rs['t1']
            if tl != tr:
                a, b = min(tl, tr), max(tl, tr)
                rec.update({'ref_start': ref_locus_start + a, 'ref_end': ref_locus_start + b,
                            'mapped': True})
        out.append(rec)
    return out


def _revcomp(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def _dense_paf_arrays(paf_path, ref_len):
    """Return (match_bool, aligned_bool, n_records) in reference coordinates from PAF CIGAR."""
    import numpy as np
    m = np.zeros(ref_len, dtype=bool)
    a = np.zeros(ref_len, dtype=bool)
    nrec = 0
    if not os.path.isfile(paf_path):
        return m, a, 0
    with open(paf_path) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < 12:
                continue
            try:
                ts = int(p[7]); te = int(p[8])
            except ValueError:
                continue
            cg = ''
            for tag in p[12:]:
                if tag.startswith('cg:Z:'):
                    cg = tag[5:]
            if not cg:
                continue
            nrec += 1
            tpos = ts
            for mm in re.finditer(r'(\d+)([=XIDM])', cg):
                ln = int(mm.group(1)); op = mm.group(2)
                if op in ('=', 'X', 'M'):
                    s = max(0, tpos); e = min(ref_len, tpos + ln)
                    if e > s:
                        a[s:e] = True
                        if op == '=':
                            m[s:e] = True
                    tpos += ln
                elif op == 'D':
                    tpos += ln
    return m, a, nrec


def _align_block_pairs(ref_s, q_s):
    """Yield aligned block coordinate pairs (r_start, q_start, length) for two equal-strand seqs."""
    try:
        from Bio import Align
        aligner = Align.PairwiseAligner()
        aligner.mode = 'global'
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -3
        aligner.extend_gap_score = -1
        aln = aligner.align(ref_s, q_s)[0]
        out = []
        for (ra, rb), (qa, qb) in zip(aln.aligned[0], aln.aligned[1]):
            out.append((int(ra), int(qa), int(min(rb - ra, qb - qa))))
        return out
    except Exception:
        out = []
        ln = min(len(ref_s), len(q_s))
        if ln > 0:
            out.append((0, 0, ln))
        return out


def _dense_from_projections(proj_txs, ref_seq, ref_start, ref_chrom, ref_fa_path, query_fa_path,
                            ref_idx, q_idx, q_chrom, ref_end):
    """Paint per-reference-base matches/aligned flags from protein-projection exon blocks.

    Uses the per-exon mapping (exons[] with query coordinates and presence) so exon
    loss/missing events do not desynchronise the remaining blocks.
    """
    import numpy as np
    n = len(ref_seq)
    match = np.zeros(n, dtype=bool)
    aligned = np.zeros(n, dtype=bool)
    for t in proj_txs:
        rb = []
        for blk in (t.get('ref_cds_blocks') or []):
            try:
                rb.append((blk[0], int(blk[1]), int(blk[2])))
            except Exception:
                pass
        rb.sort(key=lambda x: x[1])
        ref_strand = str(t.get('ref_strand', '+'))
        if ref_strand == '-':
            rb = list(reversed(rb))
        q_strand = str(t.get('strand', '+'))
        exons_info = t.get('exons') or []
        pairs = []
        if exons_info and len(exons_info) == len(rb):
            for rblk, ex in zip(rb, exons_info):
                pres = str(ex.get('exon_presence') or 'I').upper()
                if pres not in ('I', 'P', 'PARTIAL', 'PI'):
                    continue
                if ex.get('chrom') != q_chrom or ex.get('start') is None or ex.get('end') is None:
                    continue
                try:
                    qs, qe = int(ex['start']), int(ex['end'])
                except Exception:
                    continue
                if qe <= qs:
                    continue
                pairs.append((rblk, (q_chrom, qs, qe)))
        else:
            qb = t.get('query_cds_blocks') or []
            if len(qb) == len(rb):
                for rblk, qblk in zip(rb, qb):
                    try:
                        pairs.append((rblk, (qblk[0], int(qblk[1]), int(qblk[2]))))
                    except Exception:
                        pass
        for (rc, rs, re_), (qc, qs, qe) in pairs:
            if rc != ref_chrom or qc != q_chrom:
                continue
            a0 = max(0, rs - ref_start); b0 = min(n, re_ - ref_start)
            if b0 <= a0:
                continue
            rsub = ref_seq[a0:b0]
            try:
                qsub = fetch_region(query_fa_path, q_idx, qc, qs, qe)
            except Exception:
                qsub = ''
            if not qsub:
                continue
            if ref_strand != q_strand:
                qsub = _revcomp(qsub)
            for ra, qa, ln in _align_block_pairs(rsub, qsub):
                for k in range(ln):
                    if ra + k >= len(rsub) or qa + k >= len(qsub):
                        break
                    pos = a0 + ra + k
                    aligned[pos] = True
                    if rsub[ra + k].upper() == qsub[qa + k].upper():
                        match[pos] = True
    return match, aligned


def _profile_from_dense(match_b, aligned_b, ref_seq, window=100, step=5):
    import math
    import numpy as np
    n = max(1, len(ref_seq))
    if len(match_b) != n:
        match_b = np.zeros(n, dtype=bool)
    if len(aligned_b) != n:
        aligned_b = np.zeros(n, dtype=bool)
    valid = np.array([c not in ('N', 'n') for c in ref_seq], dtype=np.int32) if len(ref_seq) == n else np.ones(n, dtype=np.int32)
    m = match_b.astype(np.int32); a = aligned_b.astype(np.int32)
    cm = np.concatenate([[0], np.cumsum(m)])
    ca = np.concatenate([[0], np.cumsum(a)])
    cv = np.concatenate([[0], np.cumsum(valid)])
    xs = list(range(0, max(1, n - window + 1), step))
    if not xs or xs[-1] != max(0, n - window):
        xs.append(max(0, n - window))
    score, ident, cov = [], [], []
    for x in xs:
        y = min(n, x + window)
        v = int(cv[y] - cv[x]); mm = int(cm[y] - cm[x]); aa = int(ca[y] - ca[x])
        if v <= 0:
            score.append(math.nan); ident.append(math.nan); cov.append(0.0)
        else:
            score.append(100.0 * mm / v)
            cov.append(100.0 * aa / v)
            ident.append(100.0 * mm / aa if aa > 0 else math.nan)
    return {'x': np.array(xs, dtype=np.int32), 'score': np.array(score, dtype=np.float32),
            'identity': np.array(ident, dtype=np.float32), 'coverage': np.array(cov, dtype=np.float32),
            'alignments': [True] * 0}


def _dense_target_match(paf_path, ref_len):
    import numpy as np
    arr = np.zeros(ref_len, dtype=np.int8)
    with open(paf_path) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) < 12:
                continue
            ts = int(p[7]); te = int(p[8])
            cg = ''
            for tag in p[12:]:
                if tag.startswith('cg:Z:'):
                    cg = tag[5:]
            if not cg:
                continue
            tpos = ts
            for m in re.finditer(r'(\d+)([=XIDM])', cg):
                ln = int(m.group(1)); op = m.group(2)
                if op == '=':
                    for k in range(ln):
                        if 0 <= tpos + k < ref_len: arr[tpos + k] = 1
                    tpos += ln
                elif op in ('X', 'M'):
                    tpos += ln
                elif op == 'D':
                    tpos += ln
                elif op == 'I':
                    pass
    return arr


def should_validate(gene, mode='auto'):
    if mode == 'off':
        return False
    if mode == 'all':
        return True
    status = str(gene.get('status', 'N')).upper()
    if status in ('L', 'UL', 'M', 'PM', 'PG'):
        return True
    txs = gene.get('transcripts') or []
    orth = [t for t in txs if t.get('has_query') and not t.get('is_paralog')]
    if not orth:
        return True
    return False
