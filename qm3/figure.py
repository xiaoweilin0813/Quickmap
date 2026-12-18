# -*- coding: utf-8 -*-
"""Publication-grade vector PDF figure: genome-browser-like exon projection tracks with loss/mutation annotation."""
import os
import sys
import time
from collections import Counter

from .analyze import STATUS_NAME, STATUS_COLOR, STATUS_ORDER, exon_meta_for_projection, splice_issues_for_projection

MUT_COLOR = {
    'premature_stop': '#d62728', 'frameshift': '#ff7f0e', 'splice_site': '#9467bd',
    'exon_loss': '#c0392b', 'exon_missing': '#8e44ad', 'start_loss': '#8c564b',
    'stop_loss': '#e377c2', 'indel': '#17becf', 'intron_gain': '#7f7f7f',
    'deletion': '#c0392b', 'compensation': '#2ca02c', 'other': '#555555',
}
MUT_MARKER = {
    'premature_stop': 'X', 'frameshift': '^', 'splice_site': 'D', 'start_loss': 'v',
    'stop_loss': 's', 'indel': 'o', 'compensation': 'P', 'exon_loss': 's',
    'exon_missing': 's', 'deletion': 'v', 'intron_gain': '|', 'other': 'o',
}
MUT_SHORT = {
    'premature_stop': 'PTC', 'frameshift': 'FS', 'splice_site': 'Splice',
    'exon_loss': 'Exon loss', 'exon_missing': 'Exon missing', 'start_loss': 'Start loss',
    'stop_loss': 'Stop loss', 'indel': 'Indel', 'intron_gain': 'Intron gain',
    'deletion': 'Deletion', 'compensation': 'Comp.', 'other': 'Var',
}
MUT_LABEL = {
    'premature_stop': 'Premature stop', 'frameshift': 'Frameshift', 'splice_site': 'Splice-site mutation',
    'exon_loss': 'Exon loss', 'exon_missing': 'Exon missing', 'start_loss': 'Start loss',
    'stop_loss': 'Stop loss', 'indel': 'Indel', 'intron_gain': 'Intron gain',
    'deletion': 'Deletion', 'compensation': 'Compensated frameshift', 'other': 'Variant',
}


def _import_mpl():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon
    from matplotlib.lines import Line2D
    from matplotlib.backends.backend_pdf import PdfPages
    return matplotlib, plt, Rectangle, FancyBboxPatch, Polygon, Line2D, PdfPages


def _exon_rects(ax, x_off, blocks, strand, color, edge, y=0.0, height=0.52, utr_blocks=None, alpha=1.0, zorder=3):
    from matplotlib.patches import Rectangle
    cds = list(blocks)
    for s, e in cds:
        w = max(e - s, 0.004 * max(1, x_off[1] - x_off[0]))
        ax.add_patch(Rectangle((s, y - height / 2), w, height, facecolor=color, edgecolor=edge,
                               linewidth=0.8, alpha=alpha, zorder=zorder))


def _draw_track(ax, chrom_start, chrom_end, exons, cds_blocks, strand, color, edge, label_left, label_right,
                y=0.0, is_ref=False, alpha=1.0):
    from matplotlib.patches import Rectangle
    span = max(1, chrom_end - chrom_start)
    ax.set_xlim(chrom_start - 0.02 * span, chrom_end + 0.02 * span)
    ax.set_ylim(-0.75, 1.35)
    ax.axis('off')
    # intron backbone
    tx_s = min(s for s, e in exons) if exons else chrom_start
    tx_e = max(e for s, e in exons) if exons else chrom_end
    ax.plot([tx_s, tx_e], [y, y], color='#555555', lw=0.9, zorder=1, solid_capstyle='butt')
    # strand arrows on introns
    exons_sorted = sorted(exons)
    for i in range(len(exons_sorted) - 1):
        a = exons_sorted[i][1]
        b = exons_sorted[i + 1][0]
        if b - a > span * 0.02:
            for frac in (0.35, 0.65):
                x = a + (b - a) * frac
                ax.plot([x], [y], marker='>' if strand == '+' else '<', markersize=4.2,
                        color='#555555', markeredgewidth=0.6, zorder=2)
    # exons: draw UTR/thin exon parts then CDS thick
    cds_sorted = sorted(cds_blocks)
    cds_s = min((s for s, e in cds_sorted), default=None)
    cds_e = max((e for s, e in cds_sorted), default=None)
    for s, e in exons_sorted:
        w = max(e - s, 0.003 * span)
        if cds_s is None:
            ax.add_patch(Rectangle((s, y - 0.16), w, 0.32, facecolor=color, edgecolor=edge, lw=0.7, zorder=3))
        else:
            # UTR part(s)
            if s < cds_s:
                ue = min(e, cds_s)
                ax.add_patch(Rectangle((s, y - 0.13), max(ue - s, 0.003 * span), 0.26,
                                       facecolor='#dfe5ee', edgecolor='#7d8ba3', lw=0.5, alpha=0.95, zorder=2))
            if e > cds_e:
                us = max(s, cds_e)
                ax.add_patch(Rectangle((us, y - 0.13), max(e - us, 0.003 * span), 0.26,
                                       facecolor='#dfe5ee', edgecolor='#7d8ba3', lw=0.5, alpha=0.95, zorder=2))
    for s, e in cds_sorted:
        w = max(e - s, 0.004 * span)
        ax.add_patch(Rectangle((s, y - 0.28), w, 0.56, facecolor=color, edgecolor=edge, linewidth=0.9, alpha=alpha, zorder=4))
    # labels
    ax.text(-0.012, 0.5, label_left, transform=ax.transAxes, ha='right', va='center',
            fontsize=7.4, fontweight='bold' if not is_ref else 'normal', color='#222222', clip_on=False)
    ax.text(1.012, 0.5, label_right, transform=ax.transAxes, ha='left', va='center',
            fontsize=6.6, color='#555555', clip_on=False)


def _draw_gene_page(pdf, query_name, res, gene_key, ref_name, show_all_isoforms=True):
    matplotlib, plt, Rectangle, FancyBboxPatch, Polygon, Line2D, PdfPages = _import_mpl()
    gene = res['genes'].get(gene_key, {})
    projs = [p for p in res['projections'] if p['ref_gene'] == gene_key]
    # group projections by ref transcript; include reference transcripts that are missing
    ref_txs = list(gene.get('transcripts') or [])
    proj_by_ref = {}
    for p in projs:
        proj_by_ref.setdefault(p['ref_tx'], []).append(p)
    for rtx in proj_by_ref:
        if rtx not in ref_txs and rtx:
            ref_txs.append(rtx)
    # reference models
    ref_models = res.get('ref_models', {})
    # query coordinate spans per query chromosome (a gene may hit multiple loci / paralog chromosomes)
    q_spans_by_chrom = {}
    q_tx_set = set()
    for p in projs:
        if p.get('query_tx'):
            q_tx_set.add(p['query_tx']); q_tx_set.add(p.get('base_tx', p['query_tx']))
    for p in projs:
        if p.get('has_query') and p.get('query_start0') is not None:
            ch = p['query_chrom']
            a, b = q_spans_by_chrom.get(ch, (p['query_start0'], p['query_end0']))
            q_spans_by_chrom[ch] = (min(a, p['query_start0']), max(b, p['query_end0']))
    for e in res.get('exon_meta', []):
        if e.get('projection') in q_tx_set and e.get('start') is not None and e.get('chrom') in q_spans_by_chrom:
            ch = e['chrom']; a, b = q_spans_by_chrom[ch]
            q_spans_by_chrom[ch] = (min(a, e['start']), max(b, e['end'] if e['end'] is not None else e['start'] + 1))
    for m in res.get('mutations', []):
        if m.get('projection') in q_tx_set and m.get('start') is not None and m.get('chrom') in q_spans_by_chrom:
            ch = m['chrom']; a, b = q_spans_by_chrom[ch]
            q_spans_by_chrom[ch] = (min(a, m['start']), max(b, m.get('end') if m.get('end') is not None else m['start'] + 1))
    q_ranges = {}
    for ch, (a, b) in q_spans_by_chrom.items():
        pad = max(500, int((b - a) * 0.06))
        q_ranges[ch] = (max(0, a - pad), b + pad)
    if q_spans_by_chrom:
        q_chrom = Counter(p['query_chrom'] for p in projs if p.get('has_query')).most_common(1)[0][0]
        q_start, q_end = q_ranges[q_chrom]
    else:
        q_chrom, q_start, q_end = '', 0, 1
    n_ref_tracks = max(1, len(ref_txs))
    # count query rows: each non-missing projection + one summary row if gene lost
    q_projs = [p for p in projs if p.get('has_query')]
    n_q_tracks = max(1, len(q_projs))
    n_tracks = n_ref_tracks + n_q_tracks
    page_h = max(3.8, 1.55 + 0.72 * n_tracks + 1.55)
    fig = plt.figure(figsize=(10.5, page_h), dpi=300)
    fig.patch.set_facecolor('white')
    # ---- header ----
    gene_status = gene.get('status') or (q_projs[0]['loss_status'] if q_projs else 'N')
    status_col = STATUS_COLOR.get(gene_status, '#666666')
    fig.text(0.055, 0.965, '%s' % gene_key, fontsize=16, fontweight='bold', color='#111111', va='top', ha='left')
    fig.text(0.055 + 0.012 * max(len(gene_key), 1) + 0.055, 0.965,
             'projection in %s' % query_name, fontsize=10.5, color='#444444', va='top', ha='left')
    # status badge
    bx, by, bw, bh = 0.80, 0.935, 0.17, 0.045
    fig.add_artist(FancyBboxPatch((bx, by), bw, bh, boxstyle='round,pad=0.004,rounding_size=0.012',
                                  facecolor=status_col, edgecolor='none', transform=fig.transFigure, zorder=10))
    fig.text(bx + bw / 2, by + bh / 2, '%s  %s' % (gene_status, STATUS_NAME.get(gene_status, '')), color='white',
             fontsize=9, fontweight='bold', ha='center', va='center', zorder=11)
    # subtitle: prefer the non-paralog (ortholog candidate) projection with the best score
    _sub = [p for p in q_projs if not p.get('is_paralog') and p.get('orthology_class') != 'paralog']
    if not _sub:
        _sub = q_projs
    def _fscore(x):
        try:
            return float(x.get('orthology_score') or 0)
        except Exception:
            return 0.0
    _best = sorted(_sub, key=_fscore, reverse=True)[0] if _sub else {}
    best_orth = _best.get('orthology_class', '') if q_projs else 'one2zero'
    score = _best.get('orthology_score', '') if q_projs else ''
    _pnames = set()
    for p in q_projs:
        _pnames.add(p['query_tx']); _pnames.add(p.get('base_tx', p['query_tx']))
    _muts_all = [m for m in res['mutations'] if m['projection'] in _pnames]
    n_mut = sum(1 for m in _muts_all if str(m.get('is_masked', '')).upper() in ('NOT_MASKED', 'FALSE', '0', ''))
    n_mut_masked = len(_muts_all) - n_mut
    sub = 'Reference: %s' % ref_name
    if gene.get('chrom'):
        sub += '  |  Ref locus: %s:%s-%s (%s)' % (gene.get('chrom'), gene.get('start'), gene.get('end'), gene.get('strand'))
    sub += '  |  Orthology: %s' % (best_orth or 'NA')
    if score:
        try:
            sub += '  |  Score: %.3f' % float(score)
        except Exception:
            pass
    sub += '  |  Inactivating variants: %d unmasked' % n_mut + ((' / %d masked' % n_mut_masked) if n_mut_masked else '')
    fig.text(0.055, 0.915, sub, fontsize=7.6, color='#555555', va='top', ha='left')
    # separator line
    fig.add_artist(Line2D([0.055, 0.945], [0.895, 0.895], transform=fig.transFigure, color='#333333', lw=0.7))

    # track region layout: tracks occupy everything above the legend axes
    top = 0.86
    legend_h = 1.55 / page_h
    legend_bottom = 0.012
    legend_top = legend_bottom + legend_h
    row_h = (top - legend_top - 0.02) / max(1, n_tracks)
    # ---- reference tracks ----
    for i, rtx in enumerate(ref_txs):
        y_center = top - (i + 0.5) * row_h
        ax = fig.add_axes([0.18, y_center - row_h * 0.36, 0.70, row_h * 0.72])
        m = ref_models.get(rtx)
        if m:
            span = max(1, m['end'] - m['start'])
            _draw_track(ax, m['start'] - span * 0.02, m['end'] + span * 0.02, m['exons'], m['cds_blocks'], m['strand'],
                        '#1f3b73', '#16294f', 'Ref\n%s' % rtx.split('#')[0], '%s:%d-%d (%s)' % (
                            m['chrom'], m['start'] + 1, m['end'], m['strand']), is_ref=True)
            # stimulator: reference status label
        else:
            ax.axis('off')
            ax.text(0.5, 0.5, 'Reference model unavailable', ha='center', va='center', fontsize=8, color='#888888')
    # ---- query tracks ----
    q_rows = q_projs if q_projs else [None]
    for j, p in enumerate(q_rows):
        y_center = top - (n_ref_tracks + j + 0.5) * row_h
        ax = fig.add_axes([0.18, y_center - row_h * 0.36, 0.70, row_h * 0.72])
        if p is None:
            ax.set_xlim(0, 1); ax.set_ylim(-0.6, 1.2); ax.axis('off')
            lost = [x for x in projs if not x.get('has_query')]
            st = gene_status
            msg = 'No orthologous projection in %s  (status %s: %s)' % (query_name, st, STATUS_NAME.get(st, st))
            ax.text(0.5, 0.68, msg, ha='center', va='center', fontsize=10, color=MUT_COLOR['exon_loss'] if st in ('L', 'M') else '#555555',
                    fontweight='bold', bbox=dict(boxstyle='round,pad=0.45', facecolor='#fff3f3' if st in ('L', 'M') else '#f5f5f5',
                                                 edgecolor=MUT_COLOR['exon_loss'] if st in ('L', 'M') else '#999999', lw=0.8))
            ax.text(0.5, 0.16, 'Gene loss class: %s - %s (reference transcripts: %d)' % (
                st, STATUS_NAME.get(st, st), len(ref_txs)), ha='center', va='center', fontsize=7.5, color='#666666')
            continue
        st = p.get('loss_status') or 'N'
        scol = STATUS_COLOR.get(st, '#666666')
        if p.get('has_query'):
            strand = p.get('strand', '+')
            exons = p['query_exons']
            cds = p['query_cds_blocks']
            p_qchrom = p.get('query_chrom')
            p_qstart, p_qend = q_ranges.get(p_qchrom, (p.get('query_start0', 0), p.get('query_end0', 1)))
            label_l = 'Query\n%s\n%s' % (p['query_tx'].split('#')[0], st)
            label_r = '%s:%d-%d (%s)' % (p_qchrom or '', p.get('query_start1', 0), p.get('query_end', 0), strand)
            _draw_track(ax, p_qstart, p_qend, exons, cds, strand, str(scol), str(scol), label_l, label_r, alpha=0.45)
            # exon loss/missing from exon_meta
            em = exon_meta_for_projection(res, p['query_tx'])
            exon_boxes = 0
            em_p = [e for e in em if e.get('chrom') == p_qchrom]
            n_em_loss = sum(1 for e in em_p if ((e.get('exon_presence') or '').upper() in ('D', 'M')
                                              or (e.get('was_aligned') or '').upper() == 'UNALIGNED')
                            and e.get('start') is not None and e.get('end') is not None)
            for e in sorted(em_p, key=lambda x: (x.get('start') or 0)):
                pres = (e.get('exon_presence') or '').upper()
                if pres in ('D', 'M') or (e.get('was_aligned') or '').upper() == 'UNALIGNED':
                    if e.get('start') is not None and e.get('end') is not None:
                        s = e['start']; en = max(e['end'], s + 1)
                        w = max(en - s, (p_qend - p_qstart) * 0.006)
                        hatch = '////' if pres == 'D' else 'xxxx'
                        edge = MUT_COLOR['exon_loss'] if pres == 'D' else MUT_COLOR['exon_missing']
                        ax.add_patch(Rectangle((s, 0.0 - 0.28), w, 0.56, facecolor='none', edgecolor=edge,
                                               hatch=hatch, linewidth=0.9, zorder=5))
                        lbl = 'Exon %s %s' % (e.get('exon'), 'loss' if pres == 'D' else 'missing')
                        ax.text(s + w / 2, 0.36, lbl, fontsize=5.4, ha='center', va='bottom', color=edge,
                                fontweight='bold', rotation=90 if n_em_loss > 1 else 0, zorder=7,
                                bbox=dict(boxstyle='round,pad=0.10', facecolor='white', edgecolor=edge, lw=0.3, alpha=0.9))
                        exon_boxes += 1
            # mutations
            muts = [m for m in res['mutations'] if m['projection'] in set([p['query_tx'], p.get('base_tx', p['query_tx'])])]
            # exon_meta already draws hatched exon loss/missing boxes; skip duplicate deletion markers there
            em_loss_exons = set(str(e.get('exon')) for e in em
                                if (e.get('exon_presence') or '').upper() in ('D', 'M')
                                or (e.get('was_aligned') or '').upper() == 'UNALIGNED')
            mx = []
            seen_sig = set()
            for m in muts:
                cat = m.get('category', 'other')
                masked = str(m.get('is_masked', '')).upper() not in ('NOT_MASKED', 'FALSE', '0', '')
                if cat in ('exon_loss', 'exon_missing') and str(m.get('exon', '')) in em_loss_exons:
                    continue
                if masked and str(m.get('exon', '')) in em_loss_exons:
                    continue
                if masked and cat in ('exon_loss', 'exon_missing', 'deletion', 'indel', 'compensation') and n_em_loss > 0:
                    continue
                if m.get('start') is None or m.get('chrom') != p.get('query_chrom'):
                    continue
                pos = (m['start'] + (m['end'] if m.get('end') is not None else m['start'])) / 2.0
                sig = (cat, int(pos // 25), masked)
                if sig in seen_sig:
                    continue
                seen_sig.add(sig)
                mx.append((pos, m, masked))
            mx.sort(key=lambda x: (x[0], x[2]))
            rot = 90 if (len(mx) + n_em_loss) > 2 else 0
            for k, (pos, m, masked) in enumerate(mx):
                cat = m.get('category', 'other')
                col = MUT_COLOR.get(cat, '#555555')
                marker = MUT_MARKER.get(cat, 'o')
                yy = 0.46
                alpha = 0.42 if masked else 1.0
                ax.scatter([pos], [yy], marker=marker, s=34 if not masked else 24, color=col, edgecolors='white',
                           linewidths=0.4, alpha=alpha, zorder=8)
                base_y = 0.36 if rot else 0.72
                ly = base_y + (0.06 * (k % 3) if rot else 0.16 * (k % 2))
                ax.plot([pos, pos], [yy + 0.05, ly - 0.02], color=col, lw=0.4, alpha=alpha, zorder=6)
                short = (MUT_SHORT if rot else MUT_LABEL).get(cat, cat)
                if m.get('exon') not in (None, '', '-'):
                    short += (' E%s' if rot else ' (exon %s)') % str(m['exon']).split('_')[0]
                if masked:
                    short += ' [m]'
                elif not rot and m.get('triplet') and m.get('triplet') != '-':
                    short += ' %s' % m['triplet']
                ax.text(pos, ly, short, fontsize=5.4 if rot else 5.7, color=col, ha='center', va='bottom', zorder=9,
                        alpha=0.65 if masked else 1.0, rotation=rot,
                        bbox=dict(boxstyle='round,pad=0.10', facecolor='white', edgecolor=col, lw=0.3, alpha=0.88))
            # non-canonical splice sites without mutation records
            mut_exons = set(str(m.get('exon', '')) for m in muts if m.get('category') == 'splice_site')
            for sissue in splice_issues_for_projection(res, p['query_tx']):
                exnum = str(sissue.get('exon', ''))
                if exnum in mut_exons:
                    continue
                emrow = next((ee for ee in em if str(ee.get('exon')) == exnum), None)
                if not emrow or emrow.get('start') is None:
                    continue
                if sissue.get('site') == 'donor':
                    pos = emrow['end'] if strand == '+' else emrow['start']
                else:
                    pos = emrow['start'] if strand == '+' else emrow['end']
                col = MUT_COLOR['splice_site']
                ax.scatter([pos], [0.46], marker='D', s=30, color=col, edgecolors='white', linewidths=0.4, zorder=8)
                ax.text(pos, 0.98, 'Splice site %s (%s)' % (sissue.get('site', ''), sissue.get('dinucleotide', '')),
                        fontsize=5.9, color=col, ha='center', va='bottom',
                        bbox=dict(boxstyle='round,pad=0.14', facecolor='white', edgecolor=col, lw=0.35, alpha=0.92), zorder=9)
            # exon count difference note
            ref_m = ref_models.get(p.get('ref_tx'))
            if ref_m and len(cds) < len(ref_m['cds_blocks']) and exon_boxes == 0 and st not in ('FI', 'I'):
                ax.text(0.5, 1.12, 'CDS exon count: reference %d -> query %d (exon loss/shortening)' % (
                    len(ref_m['cds_blocks']), len(cds)), transform=ax.transAxes, fontsize=6.4, color='#c0392b',
                    ha='center', va='bottom')
        else:
            ax.axis('off')
            ax.text(0.5, 0.5, 'Isoform %s: %s (%s)' % (p.get('ref_tx', ''), st, STATUS_NAME.get(st, st)),
                    ha='center', va='center', fontsize=8, color='#666666')
    # ---- legend (separate bottom axes) ----
    lax = fig.add_axes([0.055, legend_bottom, 0.89, legend_h])
    lax.set_xlim(0, 1); lax.set_ylim(0, 1); lax.axis('off')
    lax.plot([0, 1], [1.0, 1.0], color='#dddddd', lw=0.6)
    lax.text(0.0, 0.86, 'Loss status:', fontsize=7.4, fontweight='bold', color='#333333', va='center')
    lx = 0.085
    for st in ['FI', 'I', 'PI', 'UL', 'L', 'M', 'PG', 'PP']:
        col = STATUS_COLOR[st]
        lax.add_patch(Rectangle((lx, 0.76), 0.013, 0.20, facecolor=col, edgecolor='none', transform=lax.transAxes))
        lax.text(lx + 0.017, 0.86, st, fontsize=6.8, color='#333333', va='center')
        lx += 0.043
    lax.text(0.0, 0.58, 'Structure:', fontsize=7.4, fontweight='bold', color='#333333', va='center')
    lx = 0.085
    lax.add_patch(Rectangle((lx, 0.46), 0.026, 0.24, facecolor='#1f3b73', edgecolor='none', transform=lax.transAxes))
    lax.text(lx + 0.031, 0.58, 'CDS exon', fontsize=6.8, va='center')
    lx += 0.115
    lax.add_patch(Rectangle((lx, 0.51), 0.026, 0.14, facecolor='#dfe5ee', edgecolor='#888888', lw=0.4, transform=lax.transAxes))
    lax.text(lx + 0.031, 0.58, 'UTR', fontsize=6.8, va='center')
    lx += 0.065
    lax.plot([lx, lx + 0.035], [0.58, 0.58], color='#555555', lw=0.9)
    lax.text(lx + 0.018, 0.58, '>', fontsize=7.5, ha='center', va='center', color='#555555')
    lax.text(lx + 0.040, 0.58, 'Intron (strand)', fontsize=6.8, va='center')
    lax.text(0.0, 0.34, 'Variants:', fontsize=7.4, fontweight='bold', color='#333333', va='center')
    cats_row1 = ['premature_stop', 'frameshift', 'splice_site', 'exon_loss']
    cats_row2 = ['exon_missing', 'indel', 'start_loss', 'stop_loss']
    for row_i, cats in enumerate((cats_row1, cats_row2)):
        yy = 0.33 - row_i * 0.20
        lx = 0.085
        for cat in cats:
            lax.plot([lx], [yy], marker=MUT_MARKER[cat], markersize=5.5, color=MUT_COLOR[cat], linestyle='none')
            lbl = MUT_LABEL[cat]
            lax.text(lx + 0.013, yy, lbl, fontsize=6.6, va='center', color='#333333')
            lx += 0.032 + 0.0098 * len(lbl)
    fig.text(0.055, 0.002, 'Quickmap v3.1 - TOGA2 directed projection | vector figure', fontsize=6.0, color='#999999')
    pdf.savefig(fig, bbox_inches='tight')
    plt.close(fig)


def create_figures(out_root, results, gene_info_all=None):
    """Create per-query per-gene PDFs and one combined multi-page projection_figure.pdf."""
    import traceback
    fig_dir = os.path.join(out_root, 'figures')
    os.makedirs(fig_dir, exist_ok=True)
    matplotlib, plt, Rectangle, FancyBboxPatch, Polygon, Line2D, PdfPages = _import_mpl()
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams['ps.fonttype'] = 42
    combined_path = os.path.join(fig_dir, 'projection_figure.pdf')
    created = []
    try:
        with PdfPages(combined_path) as pdf:
            for query_name, res in results:
                for gkey in res['genes'].keys():
                    try:
                        per = os.path.join(fig_dir, '%s_%s_projection.pdf' % (query_name, gkey))
                        with PdfPages(per) as ppdf:
                            _draw_gene_page(ppdf, query_name, res, gkey, res.get('ref_name', 'ref'))
                        # append same figure to combined
                        _draw_gene_page(pdf, query_name, res, gkey, res.get('ref_name', 'ref'))
                        created.append(per)
                    except Exception as exc:
                        sys.stderr.write('[figure] failed for %s %s: %s\n' % (query_name, gkey, exc))
                        traceback.print_exc(file=sys.stderr)
        if created:
            created.append(combined_path)
    except Exception as exc:
        sys.stderr.write('[figure] failed: %s\n' % exc)
        traceback.print_exc(file=sys.stderr)
    return created
