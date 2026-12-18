# -*- coding: utf-8 -*-
"""miniprot runner + genome window segmentation + protein->reference model building."""
import os
import re
import subprocess
import sys
import time

from . import fasta_utils as fu

_TIME_FMT = '%H:%M:%S'


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime(_TIME_FMT), msg))
    sys.stderr.flush()


def _safe(s):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', (s or '').strip()).strip('_') or 'NA'


def run_miniprot(tools, genome_fa, proteins_fa, out_gff, threads=16, outn=50, outs=0.5, outc=0.3, log_path=None):
    if not tools.miniprot or not os.path.exists(tools.miniprot):
        raise RuntimeError('miniprot not found; set QUICKMAP3_MINIPROT or install miniprot in PATH')
    cmd = [tools.miniprot, '-t', str(threads), '--gff', '-N', '200', '--outn', str(outn),
           '--outs', str(outs), '--outc', str(outc), '--no-cs', genome_fa, proteins_fa]
    log('miniprot: %s -> %s (%d threads)' % (os.path.basename(genome_fa), os.path.basename(out_gff), threads))
    t0 = time.time()
    err_path = log_path or (out_gff + '.log')
    with open(out_gff, 'w') as fo, open(err_path, 'w') as fe:
        rc = subprocess.call(cmd, stdout=fo, stderr=fe)
    if rc != 0:
        tail = ''
        try:
            tail = open(err_path).read()[-1500:]
        except Exception:
            pass
        raise RuntimeError('miniprot failed (exit %d): %s' % (rc, tail))
    log('miniprot done in %.1fs' % (time.time() - t0))
    return out_gff


def parse_miniprot_models(gff_path):
    """Parse miniprot GFF into transcript models.

    Returns list of dicts with keys: tx_id, protein, chrom, start, end, strand, score,
    identity, rank, cds_blocks (list of (start,end) 1-based inclusive).
    """
    models = {}
    order = []
    with open(gff_path) as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9:
                continue
            attrs = {}
            for part in f[8].split(';'):
                if '=' in part:
                    k, v = part.split('=', 1)
                    attrs[k.strip()] = v.strip()
            if f[2] == 'mRNA':
                tx_id = attrs.get('ID', '')
                tgt = attrs.get('Target', '').split()
                prot = tgt[0] if tgt else tx_id
                tl = None
                if len(tgt) >= 3:
                    try:
                        tl = abs(int(tgt[2]) - int(tgt[1])) + 1
                    except ValueError:
                        tl = None
                try:
                    identity = float(attrs.get('Identity', '0'))
                except ValueError:
                    identity = 0.0
                try:
                    rank = int(attrs.get('Rank', '1'))
                except ValueError:
                    rank = 1
                m = {'tx_id': tx_id, 'protein': prot, 'chrom': f[0], 'start': int(f[3]), 'end': int(f[4]),
                     'strand': f[6], 'score': float(f[5]) if f[5] not in ('.', '') else 0.0,
                     'identity': identity, 'rank': rank, 'target_len': tl, 'cds_blocks': []}
                models[tx_id] = m
                order.append(tx_id)
            elif f[2] == 'CDS':
                pid = attrs.get('Parent', '').split(',')[0]
                if pid in models:
                    models[pid]['cds_blocks'].append((int(f[3]), int(f[4])))
    out = []
    for tid in order:
        m = models[tid]
        m['cds_blocks'] = sorted(set(m['cds_blocks']))
        if m['cds_blocks']:
            m['start'] = min(m['start'], m['cds_blocks'][0][0])
            m['end'] = max(m['end'], m['cds_blocks'][-1][1])
        out.append(m)
    return out


def build_query_windows(models, chrom_sizes, protein_lengths, flank=20000,
                        max_hits_per_protein=20, min_cov=0.15, min_score=40.0,
                        merge_gap=5000):
    """Group miniprot hits into query windows (divide & conquer on query genome).

    Returns (windows, protein_windows, kept_hits).
    window dict: id, chrom, start (1-based), end (inclusive), length
    """
    per_prot = {}
    for m in models:
        per_prot.setdefault(m['protein'], []).append(m)
    kept = []
    for prot, ms in per_prot.items():
        plen = protein_lengths.get(prot) or 0
        ms = sorted(ms, key=lambda x: x['score'], reverse=True)[:max_hits_per_protein]
        best = ms[0]['score'] if ms else 0.0
        for m in ms:
            cov = (m['target_len'] or 0) / float(plen) if plen else 1.0
            if m['score'] < max(min_score, 0.15 * best):
                continue
            if cov < min_cov and m['score'] < 0.5 * best:
                continue
            m2 = dict(m)
            m2['cov'] = cov
            kept.append(m2)
    # make regions per hit and merge overlapping/adjacent
    chrom_order = {}
    for i, c in enumerate(chrom_sizes.keys()):
        chrom_order[c] = i
    regs = []
    for m in kept:
        clen = chrom_sizes.get(m['chrom'])
        if not clen:
            continue
        s = max(1, m['start'] - flank)
        e = min(clen, m['end'] + flank)
        regs.append({'chrom': m['chrom'], 'start': s, 'end': e, 'hits': [m]})
    regs.sort(key=lambda r: (chrom_order.get(r['chrom'], 99999), r['start'], r['end']))
    merged = []
    for r in regs:
        if merged and merged[-1]['chrom'] == r['chrom'] and r['start'] <= merged[-1]['end'] + merge_gap:
            m = merged[-1]
            m['end'] = max(m['end'], r['end'])
            m['start'] = min(m['start'], r['start'])
            m['hits'].extend(r['hits'])
        else:
            merged.append({'chrom': r['chrom'], 'start': r['start'], 'end': r['end'], 'hits': list(r['hits'])})
    windows = []
    protein_windows = {}
    for i, r in enumerate(merged):
        wid = 'w%04d' % (i + 1)
        w = {'id': wid, 'chrom': r['chrom'], 'start': r['start'], 'end': r['end'], 'length': r['end'] - r['start'] + 1}
        windows.append(w)
        for h in r['hits']:
            protein_windows.setdefault(h['protein'], set()).add(wid)
            h['window_id'] = wid
    protein_windows = dict((k, sorted(v)) for k, v in protein_windows.items())
    return windows, protein_windows, kept


def build_reference_models_from_miniprot(models, flank=20000, ref_chrom_sizes=None):
    """Turn miniprot protein->reference-genome hits into reference gene models (BED12).

    One best (highest score, Rank=1) model per input protein is used.
    Returns (bed_lines, isoform_lines, loci, model_info).
    """
    best_by_prot = {}
    for m in models:
        if not m['cds_blocks']:
            continue
        cur = best_by_prot.get(m['protein'])
        if cur is None or (m['rank'], -m['score']) < (cur['rank'], -cur['score']):
            best_by_prot[m['protein']] = m
    bed_lines = []
    iso_lines = []
    loci = []
    infos = []
    used = set()
    for prot in sorted(best_by_prot.keys()):
        m = best_by_prot[prot]
        blocks = sorted(m['cds_blocks'])
        # merge touching blocks
        merged = []
        for s, e in blocks:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        gstart = merged[0][0]
        gend = merged[-1][1]
        chrom = m['chrom']
        strand = m['strand']
        tx_base = _safe(prot) + '.mp'
        gene_key = _safe(prot)
        tx_name = '%s#%s' % (tx_base, gene_key)
        k = 2
        while tx_name in used:
            tx_name = '%s.%d#%s' % (tx_base, k, gene_key)
            k += 1
        used.add(tx_name)
        sizes = [e - s + 1 for s, e in merged]
        starts = [s - gstart for s, e in merged]
        bed_line = '\t'.join([chrom, str(gstart - 1), str(gend), tx_name, '0', strand,
                               str(gstart - 1), str(gend), '0', str(len(merged)),
                               ','.join(str(x) for x in sizes) + ',',
                               ','.join(str(x) for x in starts) + ','])
        bed_lines.append(bed_line)
        iso_lines.append('%s\t%s' % (gene_key, tx_name))
        clen = (ref_chrom_sizes or {}).get(chrom)
        ls = max(1, gstart - flank)
        le = gend + flank
        if clen:
            le = min(clen, le)
        loci.append({'chrom': chrom, 'start': ls, 'end': le})
        infos.append({'gene_key': gene_key, 'tx_name': tx_name, 'protein': prot, 'chrom': chrom,
                      'start': gstart, 'end': gend, 'strand': strand})
    return bed_lines, iso_lines, loci, infos


def read_protein_fasta(path):
    recs = fu.read_fasta(path)
    out = []
    for r in recs:
        seq = r['seq'].strip().rstrip('*')
        name = r['name']
        out.append({'id': name, 'desc': r['desc'], 'seq': seq})
    return out
