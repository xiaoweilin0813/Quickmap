# -*- coding: utf-8 -*-
"""Quickmap-compatible outputs (report.txt / GFF3 / CDS / protein / quality report) and summary tables."""
import csv
import gzip
import io
import os
import re
import time

from . import fasta_utils as fu
from .analyze import STATUS_ORDER, STATUS_NAME, STATUS_PRESENT, STATUS_LOST, STATUS_PARALOG, exon_meta_for_projection


def wrap_seq(seq, width=60):
    return '\n'.join(seq[i:i + width] for i in range(0, len(seq), width))


def _gid(s):
    return re.sub(r'[^A-Za-z0-9_.:-]', '_', str(s))


def _qtag(query_name, n_queries, name):
    return name if n_queries == 1 else '%s|%s' % (query_name, name)


def _categories(p):
    seq = p.get('cds_seq') or ''
    prot = p.get('protein_seq') or ''
    info = {
        'cds_len': len(seq),
        'aa_len': len(prot.rstrip('*')),
        'start_codon': seq[:3].upper() if len(seq) >= 3 else '',
        'stop_codon': seq[-3:].upper() if len(seq) >= 3 else '',
        'internal_stops': prot[:-1].count('*') if prot.endswith('*') else prot.count('*'),
        'multiple_of_3': (len(seq) % 3 == 0 and len(seq) > 0),
    }
    return info


def write_quickmap_outputs(out_root, results):
    """results: list of (query_name, analyzed_result). Writes <out_root>/quickmap_output/* and returns dir."""
    qdir = os.path.join(out_root, 'quickmap_output')
    os.makedirs(qdir, exist_ok=True)
    n_queries = len(results)
    gff_lines = ['##gff-version 3']
    bed_lines = []
    cds_recs = []
    prot_recs = []
    ts = time.strftime('%a %b %d %H:%M:%S %Y')
    report_chunks = []
    quality_lines = []
    gene_spans = {}

    # report header
    report_chunks.append('=' * 80)
    report_chunks.append('Quickmap preview (TOGA/TOGA2-style directed projection) - FGENESH-style prediction report')
    report_chunks.append('Time : %s' % ts)
    report_chunks.append('Reference species : %s' % ', '.join(sorted(set(r[1].get('ref_name', '') for r in results))))
    report_chunks.append('Query genome(s)   : %s' % ', '.join(q for q, _ in results))
    report_chunks.append('All isoforms of all genes are concatenated in this single report file.')
    report_chunks.append('=' * 80)
    report_chunks.append('')

    for query_name, res in results:
        gff_by_key = {}
        gene_chroms = {}
        for _p in res['projections']:
            if _p.get('has_query'):
                gene_chroms.setdefault((query_name, _p['ref_gene']), set()).add(_p['query_chrom'])
        projs = res['projections']
        # per gene ordering
        gene_keys = list(res['genes'].keys())
        for gkey in gene_keys:
            gene = res['genes'][gkey]
            g_projs = [p for p in projs if p['ref_gene'] == gkey]
            g_projs.sort(key=lambda p: (not p['has_query'], p['ref_tx']))
            if not g_projs:
                # gene without any projection row: emit missing block
                g_projs = [{
                    'query_tx': '', 'ref_tx': (gene['transcripts'][0] if gene['transcripts'] else ''),
                    'ref_gene': gkey, 'query_gene': '', 'orthology_class': 'one2zero',
                    'loss_status': gene.get('status') or 'M', 'orthology_score': '',
                    'has_query': False, 'query_chrom': '', 'query_start1': None, 'query_end': None,
                    'strand': gene.get('strand', '.'), 'query_exons': [], 'query_cds_blocks': [],
                    'cds_seq': '', 'protein_seq': '', 'ref_exons': [], 'ref_cds_blocks': [],
                    'ref_chrom': gene.get('chrom', ''), 'ref_start1': gene.get('start'), 'ref_end': gene.get('end'),
                    'ref_strand': gene.get('strand', '.'), 'is_isoform_missing': True,
                }]
            for p in g_projs:
                status = p.get('loss_status') or 'N'
                orth = p.get('orthology_class') or 'NA'
                score = p.get('orthology_score') or ''
                qchrom = p.get('query_chrom') or ''
                qstart = p.get('query_start1')
                qend = p.get('query_end')
                block = []
                block.append('=' * 80)
                block.append('FGENESH 2.6 Prediction of potential genes in genomic DNA')
                block.append('Time : %s' % ts)
                block.append('Seq name: %s [query=%s]' % (qchrom if qchrom else (p.get('ref_chrom') or 'NA'), query_name))
                seq_len = (res.get('orig_chrom_sizes') or {}).get(qchrom, '')
                if not seq_len and qend:
                    seq_len = qend
                block.append('Length of sequence: %s' % (seq_len if seq_len != '' else 'NA'))
                block.append('Gene: %s  Isoform: %s  Query: %s' % (gkey, p.get('query_tx') or 'NA', query_name))
                block.append('Reference: %s  Orthology: %s  Loss status: %s (%s)' % (
                    p.get('ref_tx') or 'NA', orth, status, STATUS_NAME.get(status, status)))
                block.append('')

                if p['has_query'] and p.get('query_cds_blocks'):
                    strand = p.get('strand', '+') or '+'
                    cds_blocks = p['query_cds_blocks']
                    # transcript direction ordering
                    ordered = sorted(cds_blocks, key=lambda x: x[0], reverse=(strand == '-'))
                    n_ex = len(ordered)
                    plus_genes = 1 if strand == '+' else 0
                    minus_genes = 1 if strand == '-' else 0
                    plus_exons = n_ex if strand == '+' else 0
                    minus_exons = n_ex if strand == '-' else 0
                    block.append('Number of predicted genes 1: in +chain %d, in -chain %d.' % (plus_genes, minus_genes))
                    block.append('Number of predicted exons %d: in +chain %d, in -chain %d.' % (n_ex, plus_exons, minus_exons))
                    block.append('Positions of predicted genes and exons: Variant 1 from 1, Score:0.000000')
                    block.append(' G Str Feature Start End Score ORF Len')
                    block.append('')
                    gstart = qstart
                    gend = qend
                    for idx, (s0, e0) in enumerate(ordered, 1):
                        s1 = s0 + 1; e1 = e0
                        ln = e1 - s1 + 1
                        if n_ex == 1:
                            feature = 'CDSf+l'
                        elif idx == 1:
                            feature = 'CDSf'
                        elif idx == n_ex:
                            feature = 'CDSl'
                        else:
                            feature = 'CDSi'
                        block.append('  %d %s    %-8s  %-7d -  %-7d 0.00       %-7d -  %-7d    %d' % (
                            1, strand, feature, s1, e1, s1, e1, ln))
                    block.append('')
                    block.append('Predicted protein(s):')
                    block.append('')
                    seq_cds = p.get('cds_seq') or ''
                    seq_prot = (p.get('protein_seq') or '').rstrip('*')
                    block.append('>FGENESH:[mRNA]  1   %d exon (s)   %d -   %d  %d bp, chain %s' % (
                        n_ex, gstart, gend, len(seq_cds), strand))
                    block.append(wrap_seq(seq_cds))
                    block.append('')
                    block.append('>FGENESH:   1   %d exon (s)   %d -   %d  %d aa, chain %s' % (
                        n_ex, gstart, gend, len(seq_prot), strand))
                    block.append(wrap_seq(seq_prot))
                else:
                    block.append('No projected isoform in query genome (loss status: %s - %s).' % (
                        status, STATUS_NAME.get(status, status)))
                    if p.get('ref_chrom'):
                        block.append('Reference locus: %s:%s-%s (%s)' % (
                            p.get('ref_chrom'), p.get('ref_start1') or 'NA', p.get('ref_end') or 'NA', p.get('ref_strand') or '.'))
                block.append('=' * 80)
                block.append('')
                report_chunks.append('\n'.join(block))

                # GFF3 + FASTA for projected isoforms
                if p['has_query'] and p.get('query_bed'):
                    b = p['query_bed']
                    qtx_disp = _qtag(query_name, n_queries, p['query_tx'])
                    gene_disp = _qtag(query_name, n_queries, gkey)
                    _chs = gene_chroms.get((query_name, gkey), set())
                    _csuf = ('' if len(_chs) <= 1 else '_' + _gid(b['chrom']))
                    gene_id = 'gene_' + _gid(gene_disp) + _csuf
                    tx_id = 'mRNA_' + _gid(qtx_disp)
                    attrs_common = 'gene=%s;organism=%s;loss_status=%s;orthology_class=%s;orthology_score=%s' % (
                        gkey, query_name, status, orth, score)
                    feats = []
                    g_start1 = b['start'] + 1
                    g_end = b['end']
                    gskey = (query_name, gene_id)
                    gs = gene_spans.get(gskey)
                    if gs is None:
                        gene_spans[gskey] = {'chrom': b['chrom'], 'start': g_start1, 'end': g_end,
                                             'strand': b['strand'], 'gkey': gkey, 'query': query_name,
                                             'attrs': attrs_common}
                    else:
                        gs['start'] = min(gs['start'], g_start1)
                        gs['end'] = max(gs['end'], g_end)
                    feats.append((g_start1, g_end, 'mRNA', 'ID=%s;Parent=%s;Name=%s;transcript_id=%s;%s' % (
                        tx_id, gene_id, p['query_tx'], p['query_tx'], attrs_common)))
                    # exons/cds/UTR
                    exons = b['exons']; cds_blocks = b['cds_blocks']
                    for i, (s0, e0) in enumerate(sorted(exons), 1):
                        feats.append((s0 + 1, e0, 'exon', 'ID=exon_%s_%d;Parent=%s' % (_gid(qtx_disp), i, tx_id)))
                    for i, (s0, e0) in enumerate(sorted(cds_blocks), 1):
                        feats.append((s0 + 1, e0, 'CDS', 'ID=cds_%s_%d;Parent=%s' % (_gid(qtx_disp), i, tx_id)))
                    # UTRs
                    if cds_blocks:
                        cds_s = min(s for s, e in cds_blocks); cds_e = max(e for s, e in cds_blocks)
                        for s0, e0 in sorted(exons):
                            if e0 <= cds_s:
                                utr = 'five_prime_UTR' if b['strand'] == '+' else 'three_prime_UTR'
                                feats.append((s0 + 1, e0, utr, 'Parent=%s' % tx_id))
                            elif s0 >= cds_e:
                                utr = 'three_prime_UTR' if b['strand'] == '+' else 'five_prime_UTR'
                                feats.append((s0 + 1, e0, utr, 'Parent=%s' % tx_id))
                    seqid = b['chrom']
                    strand = b['strand']
                    for s1, e1, ft, attr in sorted(feats, key=lambda x: (x[0], -x[1], 1 if x[2] == 'mRNA' else 2)):
                        gff_lines.append('\t'.join([seqid, 'Quickmap3', ft, str(s1), str(e1), '.', strand, '.', attr]))
                    # BED12 mapped
                    sizes = [e - s for s, e in sorted(exons)]
                    starts = [s - b['start'] for s, e in sorted(exons)]
                    bed_lines.append('\t'.join([seqid, str(b['start']), str(b['end']), qtx_disp, '0', strand,
                                                 str(b['thick_start']), str(b['thick_end']), '0', str(len(exons)),
                                                 ','.join(str(x) for x in sizes) + ',',
                                                 ','.join(str(x) for x in starts) + ',']))
                    if p.get('cds_seq'):
                        cds_recs.append((qtx_disp, 'gene=%s query=%s status=%s coords=%s:%d-%d' % (
                            gkey, query_name, status, seqid, g_start1, g_end), p['cds_seq']))
                    if p.get('protein_seq'):
                        prot_recs.append((qtx_disp, 'gene=%s query=%s status=%s' % (gkey, query_name, status),
                                          p['protein_seq'].rstrip('*')))

        # gene-level GFF for missing genes (so loss is represented in GFF3 too)
        for gkey, gene in res['genes'].items():
            if gene.get('status') not in ('M', 'L', 'PM') or any(p['has_query'] for p in projs if p['ref_gene'] == gkey):
                continue
            if not gene.get('chrom'):
                continue
            gene_disp = _qtag(query_name, n_queries, gkey)
            s1 = int(gene['start']); e1 = int(gene['end'])
            gene_id = 'gene_' + _gid(gene_disp)
            gskey = (query_name, gene_id)
            if gskey not in gene_spans:
                gene_spans[gskey] = {
                    'chrom': gene['chrom'], 'start': s1, 'end': e1, 'strand': gene.get('strand', '.'),
                    'gkey': gkey, 'query': query_name,
                    'attrs': 'organism=%s;loss_status=%s;description=No+orthologous+projection+in+query' % (
                        query_name, gene.get('status') or 'M')}

    # prepend one merged gene feature per gene before transcript features
    gene_lines = []
    for (_q, gene_id), gs in gene_spans.items():
        attr = 'ID=%s;Name=%s;%s' % (gene_id, gs['gkey'], gs['attrs'])
        gene_lines.append('\t'.join([gs['chrom'], 'Quickmap3', 'gene', str(gs['start']), str(gs['end']),
                                      '.', gs['strand'], '.', attr]))
    all_gff = ['##gff-version 3'] + sorted(gene_lines) + [l for l in gff_lines if not l.startswith('##gff-version')]
    # write outputs
    with open(os.path.join(qdir, 'standard.gff3'), 'w') as fh:
        fh.write('\n'.join(all_gff) + '\n')
    with open(os.path.join(qdir, 'projected.bed12'), 'w') as fh:
        fh.write('\n'.join(bed_lines) + ('\n' if bed_lines else ''))
    with open(os.path.join(qdir, 'cds.fa'), 'w') as fh:
        for name, desc, seq in cds_recs:
            fh.write('>%s %s\n%s\n' % (name, desc, wrap_seq(seq)))
    with open(os.path.join(qdir, 'protein.fa'), 'w') as fh:
        for name, desc, seq in prot_recs:
            fh.write('>%s %s\n%s\n' % (name, desc, wrap_seq(seq)))
    rpt_path = os.path.join(qdir, 'report.txt')
    with open(rpt_path, 'w') as fh:
        fh.write('\n'.join(report_chunks) + '\n')

    # quality report
    q = ['Quickmap v3.1 CDS quality report', 'Time: %s' % ts, '=' * 72, '']
    n_pass = n_fail = 0
    for query_name, res in results:
        for p in res['projections']:
            if not p.get('has_query') or not p.get('cds_seq'):
                continue
            info = _categories(p)
            problems = []
            if info['start_codon'] != 'ATG':
                problems.append('start codon is %s (not ATG)' % (info['start_codon'] or 'NA'))
            if info['stop_codon'] not in ('TAA', 'TAG', 'TGA'):
                problems.append('no terminal stop codon (last codon %s)' % (info['stop_codon'] or 'NA'))
            if info['internal_stops'] > 0:
                problems.append('%d internal stop codon(s)' % info['internal_stops'])
            if not info['multiple_of_3']:
                problems.append('CDS length not multiple of 3')
            ok = not problems
            if ok:
                n_pass += 1
            else:
                n_fail += 1
            q.append('>%s [%s] %s (%s)' % (_qtag(query_name, n_queries, p['query_tx']), query_name,
                                           p['ref_gene'], p.get('loss_status') or 'N'))
            q.append('  Query locus     : %s:%s-%s (%s)' % (p['query_chrom'], p['query_start1'], p['query_end'], p['strand']))
            q.append('  Orthology       : %s   score=%s' % (p.get('orthology_class'), p.get('orthology_score')))
            q.append('  CDS length      : %d bp (%d codons)' % (info['cds_len'], info['cds_len'] // 3))
            q.append('  Protein length  : %d aa' % info['aa_len'])
            q.append('  Start / Stop    : %s / %s' % (info['start_codon'], info['stop_codon']))
            q.append('  Internal stops  : %d' % info['internal_stops'])
            q.append('  Length %%3 == 0  : %s' % ('yes' if info['multiple_of_3'] else 'no'))
            q.append('  CDS quality     : %s' % ('PASS' if ok else 'WARN: ' + '; '.join(problems)))
            q.append('')
    q.append('=' * 72)
    q.append('Summary: %d projected isoforms PASS, %d with warnings' % (n_pass, n_fail))
    with open(os.path.join(qdir, 'quality_report.txt'), 'w') as fh:
        fh.write('\n'.join(q) + '\n')
    return qdir


def write_summary_tables(out_root, results):
    sdir = os.path.join(out_root, 'summary')
    os.makedirs(sdir, exist_ok=True)
    # gene loss matrix
    gene_list = []
    for q, res in results:
        for g in res['genes']:
            if g not in gene_list:
                gene_list.append(g)
    with open(os.path.join(sdir, 'gene_loss_matrix.tsv'), 'w') as fh:
        fh.write('\t'.join(['reference_gene'] + [q for q, _ in results]) + '\n')
        for g in gene_list:
            row = [g]
            for q, res in results:
                row.append(res['genes'].get(g, {}).get('status', '-'))
            fh.write('\t'.join(row) + '\n')
    # loss stats
    with open(os.path.join(sdir, 'loss_stats.tsv'), 'w') as fh:
        fh.write('query\tlevel\tstatus\tcount\tpercent\n')
        for q, res in results:
            # gene level
            lvls = {'gene': {}, 'transcript': {}, 'projection': {}}
            for g in res['genes'].values():
                st = g.get('status') or 'N'
                lvls['gene'][st] = lvls['gene'].get(st, 0) + 1
            for p in res['projections']:
                st = p.get('loss_status') or 'N'
                lvls['transcript'][st] = lvls['transcript'].get(st, 0) + 1
                if p.get('has_query'):
                    lvls['projection'][st] = lvls['projection'].get(st, 0) + 1
            for lvl, cnt in lvls.items():
                tot = sum(cnt.values()) or 1
                for st in sorted(cnt, key=lambda x: (STATUS_ORDER.index(x) if x in STATUS_ORDER else 99)):
                    fh.write('%s\t%s\t%s\t%d\t%.2f\n' % (q, lvl, st, cnt[st], 100.0 * cnt[st] / tot))
    # orthology classification
    with open(os.path.join(sdir, 'orthology_classification.tsv'), 'w') as fh:
        fh.write('query\treference_gene\treference_transcript\tquery_gene\tquery_transcript\torthology_class\tloss_status\torthology_score\n')
        for q, res in results:
            for p in res['projections']:
                fh.write('\t'.join(str(x) for x in [q, p.get('ref_gene', ''), p.get('ref_tx', ''), p.get('query_gene', ''),
                                     p.get('query_tx', ''), p.get('orthology_class', ''), p.get('loss_status', ''),
                                     p.get('orthology_score', '')]) + '\n')
    # mutations table
    with open(os.path.join(sdir, 'mutations.tsv'), 'w') as fh:
        fh.write('query\tprojection\treference_gene\texon\ttriplet\tref_codon\tchrom\tstart\tend\ttype\tcategory\tdescription\tis_masked\tmasking_reason\tmut_id\n')
        for q, res in results:
            pmap = dict((p['query_tx'], p['ref_gene']) for p in res['projections'])
            for m in res['mutations']:
                fh.write('\t'.join(str(x) for x in [
                    q, m['projection'], pmap.get(m['projection'], ''), m['exon'], m['triplet'], m['ref_codon'],
                    m['chrom'], m['start'], m['end'], m['type'], m['category'], m['description'],
                    m['is_masked'], m['masking_reason'], m['mut_id']]) + '\n')
    # exon status table
    with open(os.path.join(sdir, 'exon_status.tsv'), 'w') as fh:
        fh.write('query\tprojection\texon\tchrom\tstart\tend\texon_presence\twas_aligned\talignment_class\tnuc_id\tblosum_id\tacceptor_support\tdonor_support\tfound_in_expected_locus\n')
        for q, res in results:
            for e in res['exon_meta']:
                fh.write('\t'.join(str(x) for x in [
                    q, e['projection'], e['exon'], e['chrom'], e['start'], e['end'], e['exon_presence'],
                    e['was_aligned'], e['alignment_class'], e['nuc_id'], e['blosum_id'], e['acceptor_support'],
                    e['donor_support'], e['found_in_expected_locus']]) + '\n')
    # run summary
    with open(os.path.join(sdir, 'run_summary.tsv'), 'w') as fh:
        fh.write('query\treference\tn_genes\tn_isoforms\tn_projections\tn_fi\tn_pi\tn_lost\tn_missing\tn_paralog\tn_mutations\n')
        for q, res in results:
            genes = res['genes']
            projs = res['projections']
            with_q = [p for p in projs if p.get('has_query')]
            def cnt(sts):
                return sum(1 for g in genes.values() if (g.get('status') or 'N') in sts)
            fh.write('\t'.join(str(x) for x in [
                q, res.get('ref_name', ''), len(genes), len(projs), len(with_q),
                cnt(set(['FI'])), cnt(set(['PI'])), cnt(STATUS_LOST), cnt(set(['M'])), cnt(STATUS_PARALOG),
                len(res['mutations'])]) + '\n')

    # codon / protein alignment aggregation (only for legacy TOGA2 results; v3.2 Rust engine writes them directly)
    cdir = os.path.join(out_root, 'codon_alignment')
    os.makedirs(cdir, exist_ok=True)
    if not any(res.get('toga_dir') for _q, res in results):
        return sdir
    combined_codon = open(os.path.join(cdir, 'all_codon_alignment.fa'), 'w')
    combined_prot = open(os.path.join(cdir, 'all_protein_alignment.fa'), 'w')
    for q, res in results:
        tdir = res.get('toga_dir', '')
        for key, outfh in (('codon_aln.fa.gz', combined_codon), ('protein_aln.fa.gz', combined_prot)):
            src = os.path.join(tdir, key)
            if not os.path.isfile(src):
                continue
            per_q = os.path.join(cdir, '%s.%s' % (q, key.replace('.gz', '')))
            with gzip.open(src, 'rt', errors='replace') as fi, open(per_q, 'w') as fo:
                buf = []
                cur = None
                for line in fi:
                    if line.startswith('>'):
                        if cur is not None:
                            fo.write(cur)
                            outfh.write(cur)
                        if len(results) > 1:
                            cur = '>' + q + '::' + line[1:]
                        else:
                            cur = line
                    else:
                        cur += line
                if cur is not None:
                    fo.write(cur)
                    outfh.write(cur)
    combined_codon.close()
    combined_prot.close()
    return sdir
