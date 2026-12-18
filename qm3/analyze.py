# -*- coding: utf-8 -*-
"""Parse TOGA2 outputs, remap window coordinates back to original query genome coordinates."""
import csv
import gzip
import io
import os
import re
import sys
import time

from . import fasta_utils as fu
from .fasta_utils import revcomp, translate


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime('%H:%M:%S'), msg))
    sys.stderr.flush()


STATUS_ORDER = ['FI', 'I', 'PI', 'UL', 'L', 'M', 'PM', 'PG', 'PP', 'N']
STATUS_NAME = {
    'FI': 'Fully Intact', 'I': 'Intact', 'PI': 'Partially Intact', 'UL': 'Uncertain Loss',
    'L': 'Lost', 'M': 'Missing', 'PM': 'Partially Missing', 'PG': 'Paralogous Projection',
    'PP': 'Processed Pseudogene', 'N': 'Not determined',
}
STATUS_COLOR = {
    'FI': '#000064', 'I': '#0000C8', 'PI': '#00C8FF', 'UL': '#FFA078',
    'L': '#FF3232', 'M': '#828282', 'PM': '#828282', 'PG': '#9F8170',
    'PP': '#FA32C8', 'N': '#666666',
}
RGB_STATUS = {
    '0,0,100': 'FI', '0,0,200': 'I', '0,200,255': 'PI', '255,160,120': 'UL',
    '255,50,50': 'L', '130,130,130': 'M', '159,129,112': 'PG', '250,50,200': 'PP',
}


def rgb_to_status(rgb):
    return RGB_STATUS.get((rgb or '').strip().replace(' ', ''), '')


STATUS_PRESENT = set(['FI', 'I', 'PI'])
STATUS_LOST = set(['L', 'M', 'PM'])
STATUS_PARALOG = set(['PG', 'PP'])


def open_gz(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', errors='replace')
    return io.open(path, 'r', encoding='utf-8', errors='replace')


def read_bed12_lines(lines):
    out = []
    for line in lines:
        if not line or line.startswith('#') or line.startswith('track') or line.startswith('browser'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 12:
            continue
        try:
            start = int(f[1]); end = int(f[2])
            thick_s = int(f[6]); thick_e = int(f[7])
            sizes = [int(x) for x in f[10].rstrip(',').split(',') if x]
            starts = [int(x) for x in f[11].rstrip(',').split(',') if x]
        except ValueError:
            continue
        exons = [(start + starts[i], start + starts[i] + sizes[i]) for i in range(min(len(sizes), len(starts)))]
        exons = [e for e in exons if e[1] > e[0]]
        cds = []
        for s, e in sorted(exons):
            cs = max(s, thick_s); ce = min(e, thick_e)
            if ce > cs:
                cds.append((cs, ce))
        out.append({
            'chrom': f[0], 'start': start, 'end': end, 'name': f[3], 'score': f[4], 'strand': f[5],
            'thick_start': thick_s, 'thick_end': thick_e, 'item_rgb': f[8], 'block_count': int(f[9]),
            'sizes': sizes, 'starts': starts, 'exons': sorted(exons), 'cds_blocks': cds,
        })
    return out


def read_bed12(path):
    if not os.path.isfile(path):
        return []
    with open_gz(path) as fh:
        return read_bed12_lines(fh.readlines())


def map_coord(window_map, chrom, pos):
    wm = window_map.get(chrom)
    if wm is None:
        return chrom, pos
    return wm['chrom'], int(wm['offset0']) + int(pos)


def map_chrom_span(window_map, chrom, st, en):
    """Map (chrom, start, end) from possibly window-composite locus names back to original query coords."""
    if chrom in window_map:
        om, s0 = map_coord(window_map, chrom, st) if st is not None else (window_map[chrom]['chrom'], None)
        _, e0 = map_coord(window_map, chrom, en) if en is not None else (om, None)
        return om, s0, e0
    if chrom and '_' in chrom:
        parts = chrom.split('_')
        matched = [p for p in parts if p in window_map]
        if matched:
            w0 = window_map[matched[0]]
            wl = window_map[matched[-1]]
            s0 = (w0['offset0'] + st) if st is not None else None
            e0 = (wl['offset0'] + en) if en is not None else None
            return w0['chrom'], s0, e0
    return chrom, st, en


def map_window_to_orig(window_map, bed):
    """Return copy of bed with chrom/coords mapped to original query genome coords."""
    if bed is None:
        return None
    orig_chrom, off = map_coord(window_map, bed['chrom'], 0)
    b = dict(bed)
    b['local_chrom'] = bed['chrom']
    b['local_start'] = bed['start']
    b['local_end'] = bed['end']
    b['chrom'] = orig_chrom
    b['start'] = bed['start'] + off
    b['end'] = bed['end'] + off
    b['thick_start'] = bed['thick_start'] + off
    b['thick_end'] = bed['thick_end'] + off
    b['exons'] = [(s + off, e + off) for s, e in bed['exons']]
    b['cds_blocks'] = [(s + off, e + off) for s, e in bed['cds_blocks']]
    return b


def _read_tsv(path):
    if not os.path.isfile(path):
        return [], []
    with open_gz(path) as fh:
        rd = csv.reader(fh, delimiter='\t')
        try:
            header = next(rd)
        except StopIteration:
            return [], []
        rows = []
        for r in rd:
            if r:
                rows.append(r)
        return header, rows


def parse_toga_output(outdir, window_map, ref_bed_lines, query_fasta_path,
                      gene_info=None, query_name='query', ref_name='ref',
                      orig_chrom_sizes=None):
    """Parse TOGA2 output directory into a normalized result dictionary."""
    gene_info = gene_info or {}
    res = {
        'query_name': query_name, 'ref_name': ref_name, 'toga_dir': outdir,
        'genes': {}, 'projections': [], 'mutations': [], 'exon_meta': [],
        'splice_sites': [], 'splice_shifts': [], 'transcript_meta': {},
        'window_map': window_map, 'orig_chrom_sizes': orig_chrom_sizes or {},
        'ref_models': {}, 'gene_status': {}, 'transcript_status': {},
    }
    ref_models = read_bed12_lines(ref_bed_lines)
    res['ref_models'] = dict((m['name'], m) for m in ref_models)
    by_gene = {}
    for m in ref_models:
        gkey = m['name'].split('#', 1)[1] if '#' in m['name'] else m['name']
        by_gene.setdefault(gkey, []).append(m['name'])
    res['ref_by_gene'] = by_gene

    # loss summary (gene / transcript / projection statuses)
    gene_status = {}
    tx_status = {}
    proj_status = {}
    path = os.path.join(outdir, 'loss_summary.tsv')
    if os.path.isfile(path):
        with open_gz(path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            next(rd, None)
            for r in rd:
                if len(r) < 3:
                    continue
                lvl, entry, st = r[0].strip().upper(), r[1].strip(), r[2].strip()
                if lvl == 'GENE':
                    gene_status[entry] = st
                elif lvl == 'TRANSCRIPT':
                    tx_status[entry] = st
                elif lvl == 'PROJECTION':
                    proj_status[entry] = st
    # extended loss summary (meta/loss_summary_extended.tsv) has all projection statuses incl. PG/UL
    ext = os.path.join(outdir, 'meta', 'loss_summary_extended.tsv')
    if os.path.isfile(ext):
        with open_gz(ext) as fh:
            rd = csv.reader(fh, delimiter='\t')
            next(rd, None)
            for r in rd:
                if len(r) < 3:
                    continue
                lvl, entry, st = r[0].strip().upper(), r[1].strip(), r[2].strip()
                if lvl == 'PROJECTION':
                    proj_status[entry] = st
                elif lvl == 'TRANSCRIPT':
                    tx_status[entry] = st
                elif lvl == 'GENE':
                    gene_status[entry] = st
    res['gene_status'] = gene_status
    res['transcript_status'] = tx_status
    res['projection_status'] = proj_status

    # also read rejected_items for missing/lost transcripts
    rej = os.path.join(outdir, 'rejected_items.tsv')
    if os.path.isfile(rej):
        with open_gz(rej) as fh:
            rd = csv.reader(fh, delimiter='\t')
            next(rd, None)
            for r in rd:
                if len(r) >= 6 and r[0].strip().upper() == 'TRANSCRIPT':
                    if r[1].strip() not in tx_status and r[5].strip():
                        tx_status[r[1].strip()] = r[5].strip()

    # query annotation with UTRs (exon structure) and CDS-only
    q_bed_utr = dict((b['name'], b) for b in read_bed12(os.path.join(outdir, 'query_annotation.with_utrs.bed')))
    q_bed_cds = dict((b['name'], b) for b in read_bed12(os.path.join(outdir, 'query_annotation.bed')))

    # toga.table.gz (per reference transcript orthology & loss)
    table_path = os.path.join(outdir, 'toga.table.gz')
    toga_rows = []
    if os.path.isfile(table_path):
        with open_gz(table_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            for r in rd:
                if len(r) >= 5:
                    toga_rows.append(r)
    if not toga_rows and os.path.isfile(os.path.join(outdir, 'orthology_classification.tsv')):
        with open_gz(os.path.join(outdir, 'orthology_classification.tsv')) as fh:
            rd = csv.reader(fh, delimiter='\t')
            next(rd, None)
            for r in rd:
                if len(r) >= 5:
                    toga_rows.append([r[0], r[1], r[2], r[3], r[4], '', '', ''])

    # load query fasta (windows or window input) for CDS/protein extraction
    fasta = {}
    if query_fasta_path and os.path.isfile(query_fasta_path):
        for rec in fu.read_fasta(query_fasta_path):
            fasta[rec['name']] = rec['seq']

    # map base projection name -> toga.table row (skip #paralog companion rows)
    toga_map = {}
    for r in toga_rows:
        t_gene, t_tx, q_gene, q_tx, class_, status, score = (r + [''] * 8)[:7]
        if '#paralog' in (q_tx or '') or (q_gene or '').startswith('paralog_'):
            continue
        if q_tx and q_tx not in ('None', ''):
            toga_map[q_tx] = {'ref_gene': t_gene, 'ref_tx': t_tx, 'query_gene': q_gene,
                              'query_tx': q_tx, 'orthology_class': class_, 'loss_status': status,
                              'orthology_score': score}

    def _get_cds_prot(qb_local, qtx):
        blocks_local = qb_local.get('cds_blocks') or []
        if qtx in q_bed_cds:
            blocks_local = q_bed_cds[qtx].get('cds_blocks') or q_bed_cds[qtx].get('exons') or blocks_local
        cds_seq = ''
        prot_seq = ''
        if blocks_local and fasta:
            chrom_seq = fasta.get(qb_local['chrom'], '')
            if chrom_seq:
                parts = [chrom_seq[s:e] for s, e in sorted(blocks_local) if e <= len(chrom_seq)]
                cds_seq = ''.join(parts)
                if qb_local['strand'] == '-':
                    cds_seq = revcomp(cds_seq)
                cds_seq = cds_seq.upper()
                prot_seq = translate(cds_seq)
        return blocks_local, cds_seq, prot_seq

    projections = []
    covered_ref_tx = set()
    for qtx in q_bed_utr:
        qb_local = q_bed_utr[qtx]
        is_paralog = qtx.endswith('#paralog')
        base_tx = qtx[:-len('#paralog')] if is_paralog else qtx
        ref_tx = re.sub(r'#\d+$', '', base_tx)
        ref_model = res['ref_models'].get(ref_tx)
        row = toga_map.get(base_tx, {})
        ref_gene = ''
        if ref_model and '#' in ref_model['name']:
            ref_gene = ref_model['name'].split('#', 1)[1]
        if not ref_gene:
            ref_gene = row.get('ref_gene', '') or (ref_tx.split('#', 1)[1] if '#' in ref_tx else ref_tx)
        rgb_status = rgb_to_status(qb_local.get('item_rgb'))
        if is_paralog:
            loss_status = 'PG'
            orth_class = 'paralog'
        else:
            loss_status = rgb_status or proj_status.get(base_tx, '') or row.get('loss_status', '') or 'N'
            orth_class = row.get('orthology_class', '') or ''
        score = row.get('orthology_score', '') if not is_paralog else ''
        qb = map_window_to_orig(window_map, qb_local)
        blocks_local, cds_seq, prot_seq = _get_cds_prot(qb_local, qtx)
        if is_paralog and not blocks_local and qtx in q_bed_utr:
            pass
        if ref_tx:
            covered_ref_tx.add(ref_tx)
        projections.append({
            'query_tx': qtx, 'base_tx': base_tx, 'ref_tx': ref_tx, 'ref_gene': ref_gene,
            'query_gene': row.get('query_gene', '') or ('paralog_' + ref_gene if is_paralog else ref_gene),
            'orthology_class': orth_class, 'loss_status': loss_status,
            'orthology_score': score, 'is_paralog': is_paralog,
            'has_query': True,
            'query_chrom': qb['chrom'], 'query_start0': qb['start'], 'query_end0': qb['end'],
            'query_start1': qb['start'] + 1, 'query_end': qb['end'], 'strand': qb['strand'],
            'query_local_chrom': qb_local['chrom'],
            'query_exons': qb['exons'], 'query_cds_blocks': qb['cds_blocks'],
            'query_exons_local': qb_local['exons'], 'query_cds_blocks_local': qb_local['cds_blocks'],
            'query_bed': qb, 'query_bed_local': qb_local,
            'cds_seq': cds_seq, 'protein_seq': prot_seq,
            'ref_exons': ref_model['exons'] if ref_model else [],
            'ref_cds_blocks': ref_model['cds_blocks'] if ref_model else [],
            'ref_chrom': ref_model['chrom'] if ref_model else '',
            'ref_start1': ref_model['start'] + 1 if ref_model else None,
            'ref_end': ref_model['end'] if ref_model else None,
            'ref_strand': ref_model['strand'] if ref_model else '.',
            'is_isoform_missing': False,
        })

    # add missing / non-projected reference transcripts (M, PG, UL without final bed, etc.)
    for gkey, txs in by_gene.items():
        for tx in txs:
            if tx in covered_ref_tx:
                continue
            ref_model = res['ref_models'].get(tx)
            st = tx_status.get(tx, '')
            orth_class = ''
            score = ''
            qgene = ''
            for r in toga_rows:
                t_gene, t_tx, q_gene, q_tx, class_, status, sc = (r + [''] * 8)[:7]
                if t_tx == tx and '#paralog' not in (q_tx or '') and not (q_gene or '').startswith('paralog_'):
                    orth_class = class_ or orth_class
                    if sc:
                        score = sc
            if not st:
                st = 'M'
            if not orth_class:
                orth_class = 'one2zero' if st in ('M', 'L', 'PM') else ''
            projections.append({
                'query_tx': '', 'base_tx': '', 'ref_tx': tx, 'ref_gene': gkey,
                'query_gene': qgene, 'orthology_class': orth_class,
                'loss_status': st, 'orthology_score': score, 'is_paralog': False,
                'has_query': False, 'query_chrom': '', 'query_start1': None, 'query_end': None,
                'strand': ref_model['strand'] if ref_model else '.',
                'query_exons': [], 'query_cds_blocks': [], 'cds_seq': '', 'protein_seq': '',
                'ref_exons': ref_model['exons'] if ref_model else [],
                'ref_cds_blocks': ref_model['cds_blocks'] if ref_model else [],
                'ref_chrom': ref_model['chrom'] if ref_model else '',
                'ref_start1': ref_model['start'] + 1 if ref_model else None,
                'ref_end': ref_model['end'] if ref_model else None,
                'ref_strand': ref_model['strand'] if ref_model else '.',
                'is_isoform_missing': True,
            })
    res['projections'] = projections

    # build per-gene summary
    all_genes = {}
    for gkey, txs in by_gene.items():
        gi = gene_info.get(gkey, {})
        all_genes[gkey] = {
            'gene_key': gkey, 'gene_name': gi.get('gene_name', gkey),
            'chrom': gi.get('chrom', ''), 'start': gi.get('start', ''), 'end': gi.get('end', ''),
            'strand': gi.get('strand', ''), 'biotype': gi.get('biotype', 'protein_coding'),
            'status': gene_status.get(gkey, ''),
            'transcripts': txs, 'n_isoforms': len(txs),
        }
    for gkey, g in all_genes.items():
        if g['status']:
            continue
        gprojs = [p for p in projections if p['ref_gene'] == gkey]
        # priority: lost/missing > uncertain/paralog > intact
        pref = [p for p in gprojs if not p.get('is_paralog')]
        chosen = ''
        for stc in ('L', 'M', 'PM', 'UL', 'PI', 'I', 'FI', 'PG', 'PP'):
            if any(p['loss_status'] == stc for p in pref):
                chosen = stc
                break
        if not chosen:
            chosen = gprojs[0]['loss_status'] if gprojs else 'N'
        g['status'] = chosen
    res['genes'] = all_genes

    # ---- mutations ----
    mut_path = os.path.join(outdir, 'inactivating_mutations.tsv')
    if os.path.isfile(mut_path):
        with open_gz(mut_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            for r in rd:
                if len(r) < 8:
                    continue
                r = r + [''] * (12 - len(r))
                proj, exon, triplet, ref_codon, chrom, start, end, mtype, desc, is_masked, mreason, mid = r[:12]
                try:
                    st = int(start); en = int(end)
                except ValueError:
                    st = None; en = None
                orig_chrom, st_o, en_o = map_chrom_span(window_map, chrom, st, en)
                res['mutations'].append({
                    'projection': proj, 'exon': exon, 'triplet': triplet, 'ref_codon': ref_codon,
                    'window_chrom': chrom, 'chrom': orig_chrom, 'start': st_o, 'end': en_o,
                    'type': mtype, 'category': classify_mutation(mtype, desc),
                    'description': desc, 'is_masked': is_masked, 'masking_reason': mreason,
                    'mut_id': mid,
                })

    # ---- exon meta ----
    em_path = os.path.join(outdir, 'meta', 'exon_meta.tsv.gz')
    if os.path.isfile(em_path):
        with open_gz(em_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            h = dict((k, i) for i, k in enumerate(header))
            for r in rd:
                if len(r) < len(header):
                    continue
                def g(k):
                    return r[h[k]] if k in h else ''
                chrom = g('chrom')
                try:
                    st = int(g('start')); en = int(g('end'))
                except ValueError:
                    st = None; en = None
                orig_chrom, st_o, en_o = map_chrom_span(window_map, chrom, st, en)
                res['exon_meta'].append({
                    'projection': g('projection'), 'exon': g('exon'), 'chain': g('chain'),
                    'window_chrom': chrom, 'chrom': orig_chrom, 'start': st_o, 'end': en_o,
                    'strand': g('strand'), 'exon_presence': g('exon_presence'),
                    'was_aligned': g('was_aligned'), 'alignment_class': g('alignment_class'),
                    'acceptor_support': g('acceptor_support'), 'donor_support': g('donor_support'),
                    'expected_locus': g('expected_locus'), 'found_in_expected_locus': g('found_in_expected_locus'),
                    'nuc_id': g('nuc_id%'), 'blosum_id': g('blosum_id%'),
                })

    # ---- transcript meta ----
    tm_path = os.path.join(outdir, 'meta', 'transcript_meta.tsv.gz')
    if os.path.isfile(tm_path):
        with open_gz(tm_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            for r in rd:
                if len(r) >= 2:
                    d = dict(zip(header, r))
                    res['transcript_meta'][r[0]] = d

    # ---- splice sites / shifts ----
    ss_path = os.path.join(outdir, 'meta', 'splice_sites.tsv.gz')
    if not os.path.isfile(ss_path):
        ss_path = os.path.join(outdir, 'meta', 'splice_sites.tsv')
    if os.path.isfile(ss_path):
        with open_gz(ss_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            for r in rd:
                if len(r) >= 4:
                    res['splice_sites'].append({'projection': r[0], 'exon': r[1], 'acceptor': r[2], 'donor': r[3]})
    sh_path = os.path.join(outdir, 'meta', 'splice_site_shifts.tsv')
    if os.path.isfile(sh_path):
        with open_gz(sh_path) as fh:
            rd = csv.reader(fh, delimiter='\t')
            header = next(rd, None)
            for r in rd:
                if len(r) >= 6:
                    d = dict(zip(header, r))
                    res['splice_shifts'].append(d)
    return res


def classify_mutation(mtype, desc=''):
    t = (mtype or '').upper().strip()
    d = (desc or '').lower()
    if 'SPLICE' in t or t.startswith('SS') or t.startswith('SSM'):
        return 'splice_site'
    if 'STOP' in t and 'LOSS' in t:
        return 'stop_loss'
    if 'STOP' in t or 'NONSENSE' in t or 'premature stop' in d:
        return 'premature_stop'
    if 'FRAME' in t or t.startswith('FS_') or t == 'FS':
        return 'frameshift'
    if 'MISS_EXON' in t or 'EXON_MISS' in t:
        return 'exon_missing'
    if 'DEL_EXON' in t or 'EXON_DEL' in t or 'EXON' in t and 'DEL' in t:
        return 'exon_loss'
    if 'INTRON' in t:
        return 'intron_gain'
    if 'START' in t:
        return 'start_loss'
    if 'COMPENS' in t:
        return 'compensation'
    if 'INDEL' in t:
        return 'indel'
    if 'BIG_DEL' in t or 'DEL' in t:
        return 'deletion'
    return (mtype or 'other').lower()


# ---------- per-gene helper views for report/figure ----------

def gene_projection_summary(res, gene_key):
    projs = [p for p in res['projections'] if p['ref_gene'] == gene_key]
    return projs


def _proj_names(query_tx):
    base = re.sub(r'#paralog$', '', query_tx or '')
    return set([query_tx, base])


def mutations_for_projection(res, query_tx):
    names = _proj_names(query_tx)
    return [m for m in res['mutations'] if m['projection'] in names]


def exon_meta_for_projection(res, query_tx):
    names = _proj_names(query_tx)
    return [e for e in res['exon_meta'] if e['projection'] in names]


def splice_issues_for_projection(res, query_tx):
    """Return splice-site anomaly markers from splice_sites.tsv / splice_site_shifts.tsv."""
    out = []
    names = _proj_names(query_tx)
    for s in res['splice_sites']:
        if s['projection'] not in names:
            continue
        acc = (s['acceptor'] or '').upper(); don = (s['donor'] or '').upper()
        if acc not in ('AG', 'NA', '') and acc not in ('AC',):
            out.append({'exon': s['exon'], 'site': 'acceptor', 'dinucleotide': s['acceptor']})
        if don not in ('GT', 'GC', 'NA', ''):
            out.append({'exon': s['exon'], 'site': 'donor', 'dinucleotide': s['donor']})
    for sh in res['splice_shifts']:
        if sh.get('projection') in names:
            out.append({'exon': sh.get('exon', ''), 'site': sh.get('site', 'shift'),
                        'dinucleotide': sh.get('dinucleotide', ''), 'shift': sh.get('shift', '')})
    return out
