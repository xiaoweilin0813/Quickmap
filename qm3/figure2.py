# -*- coding: utf-8 -*-
"""Publication-grade figures for Quickmap v3.5.3 (180 mm double-column width, parallel export).

Layout follows comparative-genomics journal conventions: italic gene title,
low-saturation status text, true-coordinate gene models with fine open intron
arrows, shared coordinate axes/scale bars, context-aware legends, and dedicated
no-projection pages (reference structure / orthology assessment / paralog dot
plot). Each page uses one fixed canvas for PDF, SVG and PNG exports.
"""
import math
import os
import re
import shutil
import sys
from functools import lru_cache
from .figure_style import (FIG_WIDTH_MM, FIG_WIDTH_IN, FONT_FAMILY, FS_TITLE, FS_PANEL,
                           FS_SECTION, FS_BODY, FS_TRACK, FS_SMALL, FS_COORD, FS_LEGEND,
                           measure_text, wrap_text, figure_legend, save_figure)

EXPORT_SVG = True
EXPORT_PNG = True
PNG_DPI = 600

C_TEXT = '#20262D'
C_SECONDARY = '#4D5966'
C_MUTED = '#65717E'
C_RULE = '#CDD4DB'
C_GRID = '#E2E7EC'
C_WHITE = '#FFFFFF'

REF_FILL = '#294C70'
REF_EDGE = '#203F5D'
REF_UTR_FILL = '#A8BED3'
REF_UTR_EDGE = '#7894AF'
INTRON_COL = '#52677B'

C_LOSS = '#B53B32'
C_INTACT = '#28735B'
C_UNCERTAIN = '#AD731F'
C_MISSING = '#697581'
C_PARALOG = '#276B8E'
C_TARGET = '#A45B32'
C_TARGET_BG = '#FBF4E4'

STATUS_NAME = {'FI': 'Fully intact', 'I': 'Intact', 'PI': 'Partially intact', 'UL': 'Uncertain loss',
               'L': 'Gene loss', 'M': 'Missing', 'PM': 'Partially missing', 'PG': 'Paralogous projection',
               'PP': 'Processed pseudogene', 'N': 'Not determined'}
STATUS_COLOR = {'FI': '#386D96', 'I': '#357D63', 'PI': '#448D9E', 'UL': '#9B6A1E', 'L': '#AD4840',
                'M': '#87929F', 'PM': '#87929F', 'PG': '#876345', 'PP': '#984D82', 'N': '#87929F'}
STATUS_FILL = {'FI': '#6395BC', 'I': '#65A68D', 'PI': '#82BECD', 'UL': '#F2E2C4', 'L': '#DFA09A',
               'M': '#D0D5DB', 'PM': '#D0D5DB', 'PG': '#D9C3A8', 'PP': '#E3C2D8', 'N': '#E3E7EB'}

RIBBON_COLOR = '#B4C9DC'
RIBBON_ALPHA = 0.32
TARGET_GENE_COLOR = '#B74941'

MUT_COLOR = {'premature_stop': '#B53B32', 'frameshift': '#C46A12', 'splice_site': '#6E4AA0',
             'exon_loss': '#B53B32', 'exon_missing': '#8E4A9E', 'start_loss': '#8C564B',
             'stop_loss': '#B03663', 'indel': '#0E7C8C', 'deletion': '#B53B32', 'compensation': '#28735B'}
MUT_LABEL = {'premature_stop': 'Premature stop', 'frameshift': 'Frameshift', 'splice_site': 'Splice-site',
             'exon_loss': 'Exon loss', 'exon_missing': 'Exon missing', 'start_loss': 'Start loss',
             'stop_loss': 'Stop loss', 'indel': 'In-frame indel', 'deletion': 'Deletion',
             'compensation': 'Compensated FS'}
MUT_SHORT = {'premature_stop': 'PTC', 'frameshift': 'FS', 'splice_site': 'Splice', 'exon_loss': 'Exon loss',
             'exon_missing': 'Exon missing', 'start_loss': 'Start loss', 'stop_loss': 'Stop loss',
             'indel': 'Indel', 'deletion': 'Del', 'compensation': 'Comp FS'}
MUT_MARKER = {'premature_stop': 'X', 'frameshift': '^', 'splice_site': 'D', 'start_loss': 'v',
              'stop_loss': 's', 'indel': 'o', 'deletion': 'v'}

# Only confirmed scientific names; query names are shown as-is.
SPECIES_DISPLAY = {
    'zebrafish': 'Danio rerio', 'danio_rerio': 'Danio rerio', 'danio rerio': 'Danio rerio',
    'human': 'Homo sapiens', 'mouse': 'Mus musculus', 'chicken': 'Gallus gallus',
    'celegans': 'Caenorhabditis elegans', 'drosophila': 'Drosophila melanogaster',
    'anolis': 'Anolis carolinensis', 'oyster': 'Magallana gigas', 'urchin': 'Strongylocentrotus purpuratus',
    'ciona': 'Ciona robusta', 'skate': 'Leucoraja erinacea', 'lancelet': 'Branchiostoma floridae',
    'hemichordate': 'Saccoglossus kowalevskii', 'anemone': 'Nematostella vectensis',
}


@lru_cache(maxsize=None)
def _mpl():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, FancyBboxPatch
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D
    return plt, Rectangle, FancyBboxPatch, PdfPages, Line2D


def _species_display(name):
    return SPECIES_DISPLAY.get(str(name or '').lower(), str(name or 'Unknown'))


def _status_color(s):
    return STATUS_COLOR.get(str(s).upper(), C_MISSING)


def _status_name(s):
    return STATUS_NAME.get(str(s).upper(), str(s))


def _format_bp(bp):
    bp = float(bp)
    if bp >= 1_000_000:
        return '%g Mb' % (bp / 1_000_000.0)
    if bp >= 1000:
        return '%g kb' % (bp / 1000.0)
    return '%g bp' % bp


def _format_coord(x):
    return format(int(round(x)), ',')


def _nice_scale(span, fraction=0.20):
    target = max(1.0, float(span) * fraction)
    power = 10 ** math.floor(math.log10(target))
    cands = [power, 2 * power, 5 * power, 10 * power]
    valid = [x for x in cands if x <= target]
    return max(valid) if valid else 1


def _pair_blocks(triples):
    out = []
    for b in triples or []:
        if not isinstance(b, (list, tuple)):
            continue
        try:
            if len(b) >= 3:
                s, e = int(b[1]), int(b[2])
            elif len(b) == 2:
                s, e = int(b[0]), int(b[1])
            else:
                continue
        except (TypeError, ValueError):
            continue
        if e < s:
            s, e = e, s
        if e > s:
            out.append((s, e))
    return out


def _dedup_blocks(blocks):
    return sorted(set((int(s), int(e)) for s, e in blocks if e > s))


def _draw_gene_model(ax, exons, cds_blocks, x_start, x_end, strand, y=0.0,
                     fill=REF_FILL, edge=REF_EDGE, utr_fill=REF_UTR_FILL, utr_edge=REF_UTR_EDGE,
                     cds_h=0.22, utr_h=0.12, lw=0.65, alpha=1.0, show_backbone=True):
    """Draw a gene model at true genomic coordinates (no width inflation).

    Tiny exons keep their exact genomic interval; a fine vertical stroke guarantees
    visibility and adjacent exons never fuse visually.
    """
    Rectangle = _mpl()[1]
    span = max(1.0, float(x_end - x_start))
    exons = _dedup_blocks(exons)
    cds = _dedup_blocks(cds_blocks)
    if not exons and not cds:
        return
    if not exons:
        exons = cds
    row_s = min(s for s, _ in exons)
    row_e = max(e for _, e in exons)
    if show_backbone and row_e > row_s:
        ax.plot([row_s, row_e], [y, y], color=INTRON_COL, lw=0.65, zorder=1, solid_capstyle='butt', alpha=alpha)
        # open chevron arrows along introns
        minus = (strand == '-')
        min_gap = span * 0.018
        for i in range(len(exons) - 1):
            a, b = exons[i][1], exons[i + 1][0]
            if b - a <= min_gap:
                continue
            n_arr = max(1, min(4, int((b - a) / (span * 0.16))))
            seg = (b - a) / n_arr
            arm = min(seg * 0.32, span * 0.012)
            ht = 0.075
            for j in range(n_arr):
                cx = a + seg * (j + 0.5)
                if not minus:
                    xs = [cx - arm, cx + arm, cx - arm]; ys = [y + ht, y, y - ht]
                else:
                    xs = [cx + arm, cx - arm, cx + arm]; ys = [y + ht, y, y - ht]
                ax.plot(xs, ys, color=INTRON_COL, lw=0.55, zorder=2, alpha=alpha, solid_capstyle='round')
    cds_s = min((s for s, _ in cds), default=None)
    cds_e = max((e for _, e in cds), default=None)
    tiny = span * 0.00075

    def _rect(s, e, hh, fc, ec, lw_, z, a, hatch=None):
        w = max(0.0, e - s)
        if w <= 0:
            return
        if w < tiny:
            # exact coordinate kept; draw a fine vertical stroke for visibility
            ax.plot([s, s], [y - hh, y + hh], color=ec if ec else fc, lw=max(0.8, lw_ * 1.4),
                    zorder=z, alpha=a, solid_capstyle='butt')
        else:
            ax.add_patch(Rectangle((s, y - hh), w, 2 * hh, facecolor=fc, edgecolor=ec, lw=lw_,
                                   alpha=a, zorder=z, hatch=hatch))

    for s, e in exons:
        if cds_s is None:
            _rect(s, e, cds_h, fill, edge, lw, 4, alpha)
            continue
        if s < cds_s:
            ue = min(e, cds_s)
            _rect(s, ue, utr_h, utr_fill, utr_edge, max(0.35, lw * 0.7), 3, alpha)
        if e > cds_e:
            us = max(s, cds_e)
            _rect(us, e, utr_h, utr_fill, utr_edge, max(0.35, lw * 0.7), 3, alpha)
    for s, e in cds:
        _rect(s, e, cds_h, fill, edge, lw, 5, alpha)


def _has_utr(txs):
    for t in txs:
        ex = _dedup_blocks(_pair_blocks(t.get('ref_exons')))
        cd = _dedup_blocks(_pair_blocks(t.get('ref_cds_blocks')))
        if ex and cd:
            if min(s for s, _ in ex) < min(s for s, _ in cd) or max(e for _, e in ex) > max(e for _, e in cd):
                return True
    return False


def _pack_labels(events, x0, x1, width_in=5.2, fontsize=FS_SMALL):
    """Pack measured label intervals; constrain each candidate before collision checks."""
    span = max(1.0, float(x1 - x0))
    items = sorted((dict(ev) for ev in events), key=lambda ev: ev['pos'])
    last_end = []
    gap = span * 0.055 / width_in
    for ev in items:
        lines = wrap_text(ev.get('display_label', ev.get('label', '')), width_in - 0.12, fontsize)
        ev['display_label'] = '\n'.join(lines)
        half = (max(measure_text(line, fontsize) for line in lines) + 0.075) * span / width_in / 2.0
        lo, hi = x0 + half, x1 - half
        desired = min(max(ev['pos'], lo), hi)
        for level in range(len(last_end) + 1):
            candidate = desired if level == len(last_end) else max(desired, last_end[level] + gap + half)
            if candidate > hi or abs(candidate - desired) > span * 0.14:
                continue
            ev['label_x'] = candidate
            ev['label_halfwidth'] = half
            ev['level'] = level
            if level == len(last_end):
                last_end.append(candidate + half)
            else:
                last_end[level] = candidate + half
            break
    if items and items[0].get('numbered'):
        # Spread crowded callouts to both sides. Only the label moves, never the locus.
        pitch = 2 * max(ev['label_halfwidth'] for ev in items) + gap
        if len(items) * pitch <= span:
            groups = []
            for i, ev in enumerate(items):
                groups.append((ev['pos'] - i * pitch, 1))
                while len(groups) > 1 and groups[-2][0] > groups[-1][0]:
                    right, n = groups.pop()
                    left, m = groups.pop()
                    groups.append(((left * m + right * n) / (m + n), m + n))
            i = 0
            for center, count in groups:
                origin = min(max(center, x0 + pitch / 2), x1 - (len(items) - 0.5) * pitch)
                for _ in range(count):
                    items[i].update(label_x=origin + i * pitch, level=0)
                    i += 1
            return items, 1
    return items, len(last_end)

def _collect_events(t):
    """Collect display events without dropping mutations; distinguishes observed vs inferred positions.

    Exon loss events with coordinate_type reference_only/query_inferred are drawn as dashed
    inferred-position markers, never as a hatched box covering a neighbouring observed exon.
    """
    events = []
    exon_done = set()
    reverse = t.get('strand') == '-'
    exons = t.get('exons') or []
    present = [(i, e) for i, e in enumerate(exons)
               if str(e.get('exon_presence') or e.get('presence') or 'I').upper() in ('I', 'P')
               and e.get('start') is not None and e.get('end') is not None]
    for idx, e in enumerate(exons):
        pres = str(e.get('exon_presence') or e.get('presence') or 'I').upper()
        if pres not in ('D', 'M'):
            continue
        cat = 'exon_loss' if pres == 'D' else 'exon_missing'
        exn = str(e.get('exon', '?'))
        ctype = str(e.get('coordinate_type') or 'query_observed')
        source_ctype = ctype
        s = e.get('start'); en = e.get('end')
        # boundary-lost inferred interval may reuse an overlapping observed exon block;
        # if it covers a neighbouring present exon, treat position as unresolved/inferred
        if ctype == 'query_inferred' and s is not None and en is not None:
            for j, pe in present:
                if j == idx:
                    continue
                ps = int(pe['start']); pn = int(pe.get('end') or ps + 1)
                ov = max(0, min(int(en), pn) - max(int(s), ps))
                if ov > 0:
                    ctype = 'reference_only'; s = None; en = None
                    break
        if ctype in ('reference_only', 'unresolved') or s is None or en is None:
            prev = [p for j, p in present if j < idx]
            nxt = [p for j, p in present if j > idx]
            if prev and nxt:
                ps = int(prev[-1]['start']); pe = int(prev[-1].get('end') or ps + 1)
                ns = int(nxt[0]['start']); ne = int(nxt[0].get('end') or ns + 1)
                # Transcript order reverses on the minus strand. Use the facing edges.
                left, right = (ne, ps) if reverse else (pe, ns)
                pos = (left + right) // 2
                s = pos - 1; en = pos + 1
            elif prev or nxt:
                neighbour = prev[-1] if prev else nxt[0]
                on_right = bool(prev) != reverse
                s = int(neighbour['end']) + 1 if on_right else int(neighbour['start']) - 2
                en = s + 1
            else:
                qs = int(t.get('query_start0') or 1); qe = int(t.get('query_end0') or qs + 1)
                s = (qs + qe) // 2; en = s + 1
            ctype = 'query_inferred'
        inferred = ctype != 'query_observed'
        lbl = 'Exon %s %s' % (exn, 'loss' if pres == 'D' else 'missing')
        if inferred:
            lbl += ' (inferred)'
        events.append({'pos': 0.5 * (s + en), 'start': int(s), 'end': max(int(en), int(s) + 1),
                       'cat': cat, 'label': lbl, 'box': (not inferred), 'inferred': inferred,
                       'coordinate_type': source_ctype, 'masked': False, 'exon': exn,
                       'ref_start0': e.get('ref_start0'), 'ref_end0': e.get('ref_end0')})
        if exn not in ('', '-', '?'):
            exon_done.add(exn)
    for m in t.get('mutations') or []:
        cat = m.get('category', 'other')
        exn = str(m.get('exon', '')).split('_')[0]
        # Terminal deletions are recorded as D and exon_missing by project.rs.
        if cat in ('exon_loss', 'exon_missing') and exn in exon_done:
            continue
        positioned = m.get('start') is not None
        s = int(m['start']) if positioned else int(0.5 * (int(t.get('query_start0') or 0) + int(t.get('query_end0') or 1)))
        en = max(int(m.get('end') or s + 1), s + 1)
        masked = str(m.get('is_masked', '')).upper() not in ('NOT_MASKED', 'FALSE', '0', '')
        ctype = str(m.get('coordinate_type') or ('query_observed' if positioned else 'unresolved'))
        inferred = not positioned or ctype != 'query_observed'
        if inferred and ctype in ('reference_only', 'unresolved'):
            s = int(0.5 * (int(t.get('query_start0') or 0) + int(t.get('query_end0') or 1)))
            en = s + 1
        lbl = MUT_SHORT.get(cat, cat)
        if exn and exn not in ('-', '?'):
            lbl += ' E%s' % exn
        if inferred:
            lbl += ' (inferred)'
        if masked:
            lbl += ' (masked)'
        events.append({'pos': 0.5 * (s + en), 'start': s, 'end': en, 'cat': cat, 'label': lbl,
                       'box': cat in ('exon_loss', 'exon_missing') and not inferred,
                       'inferred': inferred, 'coordinate_type': ctype,
                       'ref_start0': m.get('ref_start0'), 'ref_end0': m.get('ref_end0'),
                       'masked': masked, 'exon': exn, 'positioned': positioned, 'description': str(m.get('description') or ''),
                       'mut_id': str(m.get('mut_id') or ''), 'type': str(m.get('type') or '')})
    return events


def _draw_events_ax(ax, items, x0, x1, col_default='#AD4840'):
    """Draw mutation/exon-loss markers and repel labels on a gene-model axis."""
    Rectangle = _mpl()[1]
    span = max(1.0, float(x1 - x0))
    for ev in items:
        cat = ev['cat']
        ecol = MUT_COLOR.get(cat, col_default)
        masked = bool(ev.get('masked'))
        inferred = bool(ev.get('inferred'))
        pos = ev['pos']
        numbered = ev.get('numbered', False)
        lx = ev.get('label_x', pos)
        ly = (1.06 if numbered else 0.88) + 0.52 * int(ev.get('level', 0))
        marker_on_callout = numbered and not inferred and not ev.get('box')
        if inferred:
            ax.plot([pos, pos], [0.30, 0.66], color=ecol, lw=0.85, ls=(0, (2.2, 1.4)),
                    zorder=8, alpha=0.95)
            ax.scatter([pos], [0.48], marker='x', s=24, color=ecol, zorder=9, linewidths=0.9)
        elif ev.get('box'):
            s = ev['start']; en = max(ev['end'], s + 1)
            w = en - s
            hatch = '////' if cat == 'exon_loss' else 'xxxx'
            if w < span * 0.0008:
                ax.plot([s, s], [-0.25, 0.25], color=ecol, lw=1.1, zorder=8)
            else:
                ax.add_patch(Rectangle((s, -0.24), w, 0.48, facecolor='white', edgecolor=ecol,
                                       hatch=hatch, lw=0.7, zorder=7))
        else:
            marker = MUT_MARKER.get(cat, 'o')
            alpha = 0.45 if masked else 1.0
            mx, my = (lx, ly - 0.23) if marker_on_callout else (pos, 0.28)
            ax.scatter([mx], [my], marker=marker, s=16 if masked else 22,
                       color=ecol, edgecolors='white', linewidths=0.3, alpha=alpha, zorder=9)
        start_y = 0.69 if inferred else (0.23 if marker_on_callout else 0.34)
        ax.plot([pos, lx], [start_y, ly - (0.23 if marker_on_callout else 0.07)],
                marker='|' if marker_on_callout else None, markevery=[0], markersize=2.0,
                markeredgewidth=0.45, color=ecol, lw=0.45,
                alpha=0.5 if masked else 0.9, zorder=6)
        ax.text(lx, ly, ev.get('display_label', ev['label']), fontsize=FS_SMALL, color=ecol, ha='center', va='bottom', zorder=10,
                alpha=0.62 if masked else 1.0,
                bbox=dict(boxstyle='round,pad=0.20,rounding_size=0.10', facecolor='white',
                          edgecolor=ecol, lw=0.45, alpha=0.98))


def _track_layout(labels):
    # Metadata never contributes to the plot margin. Long IDs wrap within this column.
    label_w = max([measure_text(str(label), FS_TRACK) for label in labels] or [0.0])
    left = max(0.17, min(0.255, label_w / FIG_WIDTH_IN + 0.055))
    return left, 0.955 - left


def _track_text(label, left):
    return '\n'.join(wrap_text(str(label), (left - 0.055) * FIG_WIDTH_IN, FS_TRACK))


def _page_header(fig, total_h, gkey, status, sub):
    title = wrap_text(gkey, FIG_WIDTH_IN * 0.61, FS_TITLE)
    status_lines = wrap_text('Projection: %s (%s)' % (_status_name(status), status), FIG_WIDTH_IN * 0.30, FS_SECTION)
    title_h = max(0.19 * len(title), 0.14 * len(status_lines))
    subtitles = wrap_text(sub, FIG_WIDTH_IN * 0.92, FS_SMALL)
    sub_y = 0.23 + title_h + 0.09
    rule_y = sub_y + 0.125 * len(subtitles) + 0.08
    if fig is not None:
        fig.text(0.035, yf(total_h, 0.22), '\n'.join(title), fontsize=FS_TITLE, fontstyle='italic',
                 color=C_TEXT, va='top', linespacing=1.15)
        fig.text(0.955, yf(total_h, 0.23), '\n'.join(status_lines), fontsize=FS_SECTION,
                 color=_status_color(status), va='top', ha='right', linespacing=1.15)
        fig.text(0.035, yf(total_h, sub_y), '\n'.join(subtitles), fontsize=FS_SMALL,
                 color=C_SECONDARY, va='top', linespacing=1.2)
        fig.add_artist(_mpl()[4]([0.035, 0.955], [yf(total_h, rule_y)] * 2,
                                transform=fig.transFigure, color=C_RULE, lw=0.6))
    return rule_y + 0.12


def _reference_layout(txs, ref_name, ref_chrom, left, width):
    blocks = [block for t in txs for block in _pair_blocks(t.get('ref_exons'))]
    a = min((s for s, _ in blocks), default=0)
    b = max((e for _, e in blocks), default=1)
    pad = max(20, int((b - a) * 0.015)) if blocks else 0
    strand = txs[0].get('ref_strand', '+') if txs else '+'
    meta = '%s  ·  %s:%s–%s (%s strand)' % (
        _species_display(ref_name), ref_chrom, _format_coord(a), _format_coord(b), strand)
    meta_lines = wrap_text(meta, width * FIG_WIDTH_IN, FS_COORD)
    heading_h = 0.27 + 0.115 * len(meta_lines) + 0.07
    row_heights = [max(0.30, 0.13 * len(_track_text(str(t.get('tx_name', '')).split('#')[0], left).split('\n')) + 0.08)
                   for t in txs] or [0.30]
    return max(0, a - pad), b + pad, meta_lines, heading_h, row_heights


def _render_reference_panel(fig, y_top, total_h, txs, ref_name, ref_chrom, show_scale=True, left=0.195, width=0.760):
    """True-coordinate rows with a separate metadata line and shared genomic axis."""
    from . import fig_utils
    rs, re_, meta_lines, heading_h, row_heights = _reference_layout(txs, ref_name, ref_chrom, left, width)
    fig.text(0.035, yf(total_h, y_top + 0.10), 'a', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.075, yf(total_h, y_top + 0.10), 'Reference gene structure', fontsize=FS_SECTION, color=C_TEXT, va='center')
    fig.text(left, yf(total_h, y_top + 0.25), '\n'.join(meta_lines), fontsize=FS_COORD,
             color=C_MUTED, va='top', linespacing=1.15)
    y = y_top + heading_h
    for i, t in enumerate(txs):
        row_h = row_heights[i]
        ax = fig.add_axes([left, yf(total_h, y + row_h), width, row_h / total_h])
        ax.set_xlim(rs, re_); ax.set_ylim(-0.65, 0.65); ax.axis('off')
        _draw_gene_model(ax, _pair_blocks(t.get('ref_exons')), _pair_blocks(t.get('ref_cds_blocks')),
                         rs, re_, t.get('ref_strand', '+'), cds_h=0.23, utr_h=0.12)
        fig.text(left - 0.015, yf(total_h, y + row_h / 2),
                 _track_text(str(t.get('tx_name', '')).split('#')[0], left), fontsize=FS_TRACK,
                 color=C_TEXT, ha='right', va='center', linespacing=1.15)
        y += row_h
    if not txs:
        fig.text(left, yf(total_h, y + 0.15), 'Reference structure unavailable', fontsize=FS_SMALL,
                 color=C_MUTED, va='center')
        y += row_heights[0]
    ax_axis = fig.add_axes([left, yf(total_h, y + 0.27), width, 0.24 / total_h])
    ax_axis.set_ylim(0, 1); ax_axis.set_yticks([])
    for sp in ('top', 'left', 'right'):
        ax_axis.spines[sp].set_visible(False)
    fig_utils.format_genomic_axis(ax_axis, rs, re_, relative=((re_ - rs) < 100000),
                                  label=('Reference position (kb)' if (re_ - rs) < 100000 else 'Genomic position (Mb)'))
    if show_scale:
        fig_utils.draw_scale_bar(ax_axis, rs, re_, y_frac=0.68, label_size=FS_COORD)
    return y + 0.58

def yf(total_h, inches):
    return 1.0 - inches / float(total_h)


def _model_key_handles(show_utr=True, extra=None):
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [Patch(facecolor=REF_FILL, edgecolor=REF_EDGE, label='CDS exon')]
    if show_utr:
        handles.append(Patch(facecolor=REF_UTR_FILL, edgecolor=REF_UTR_EDGE, label='UTR'))
    handles.append(Line2D([], [], color=INTRON_COL, lw=0.65, marker='>', markersize=3.5,
                          markerfacecolor='white', markeredgewidth=0.55, label='Intron (strand)'))
    for item in extra or []:
        kind, label, color = item[:3]
        if kind in ('box', 'box_missing'):
            handle = Patch(facecolor='white', edgecolor=color,
                           hatch='xxxx' if kind == 'box_missing' else '////', label=label)
        elif kind == 'ribbon':
            handle = Patch(facecolor=color, edgecolor='none', alpha=RIBBON_ALPHA, label=label)
        elif kind == 'inferred':
            handle = Line2D([], [], color=color, ls=(0, (2.2, 1.4)), lw=0.8,
                            marker='x', markersize=4.5, label=label)
        else:
            marker = item[3] if len(item) > 3 else 'o'
            handle = Line2D([], [], ls='none', color=color, marker=marker, markersize=4.5,
                            markerfacecolor='white' if kind == 'dot_open' else color,
                            markeredgewidth=0.7, label=label)
        if kind == 'masked':
            handle.set_alpha(0.45)
        handles.append(handle)
    return handles


def _model_key_height(show_utr=True, extra=None):
    used = 0.0; rows = 1
    for handle in _model_key_handles(show_utr, extra):
        item_w = measure_text(handle.get_label(), FS_LEGEND) + 0.30
        if used and used + item_w > 0.93 * FIG_WIDTH_IN:
            rows += 1; used = 0.0
        used += item_w
    return rows * 0.18 + 0.10


def _draw_model_key(fig, y, total_h, show_utr=True, extra=None):
    """Measured wrapped legend with the same glyphs as the plotted evidence."""
    return figure_legend(fig, _model_key_handles(show_utr, extra), y, fontsize=FS_LEGEND) + 0.10

def _build_no_projection_page(plt, PdfPages, j, gene):
    Rectangle, FancyBboxPatch = _mpl()[1], _mpl()[2]
    from . import fig_utils
    gkey = str(gene.get('gene_key', '?'))
    status = str(gene.get('status', 'N')).upper()
    txs = gene.get('transcripts') or []
    ref_name = j.get('ref_species', 'reference')
    qname = j.get('query_name', 'query')
    ref_chrom = txs[0].get('ref_chrom', '') if txs else ''
    paralogs = (gene.get('paralog_hits') or [])
    lv = gene.get('locus_validation') or {}
    syn = lv.get('synteny') or {}
    m = lv.get('metrics') or syn.get('metrics') or {}
    n_tx = len(txs)
    # --- orthology assessment lines (separated evidence metrics) ---
    lines = []
    proj_n = sum(1 for t in txs if t.get('has_query') and not t.get('is_paralog'))
    if proj_n == 0:
        lines.append(('Orthologous projection', 'Not detected (0 / %d %s)' % (
            n_tx, 'isoform' if n_tx == 1 else 'isoforms'), _status_color(status)))
    else:
        lines.append(('Orthologous projection', '%d / %d %s classified %s' % (
            proj_n, n_tx, 'isoform' if n_tx == 1 else 'isoforms', status), _status_color(status)))
    if m:
        lines.append(('Anchor recovery', str(m.get('anchor_recovery', '—')), C_TEXT))
        reg = str(m.get('regional_collinearity') or syn.get('status') or 'UNRESOLVED')
        reg_name = {'CONSERVED': 'Conserved', 'REVERSED': 'Reversed order', 'PARTIAL': 'Partial', 'UNRESOLVED': 'Unresolved'}.get(reg, reg.title())
        extra = ''
        tau = m.get('regional_kendall_tau', m.get('kendall_tau'))
        if tau is not None:
            n_anc = len(syn.get('anchors') or [])
            extra = '  (Kendall τ = %.2f; largest collinear block %s / %d)' % (
                float(tau), m.get('largest_collinear_block', '—'), n_anc)
        lines.append(('Regional collinearity', reg_name + extra, C_TEXT))
        qo = str(m.get('query_orientation') or '')
        if qo:
            qo_txt = qo.title() + ' (orientation-normalized for comparison/plotting; raw preserved)'
            lines.append(('Query orientation', qo_txt, C_TEXT))
        core = str(m.get('core_collinearity') or 'UNRESOLVED')
        core_genes = ', '.join(m.get('core_anchors') or [])
        if core_genes:
            ct = m.get('core_kendall_tau')
            core_txt = '%s (%s; τ = %s; order %s; strand %s)' % (
                core.title(), core_genes, ('%.2f' % float(ct)) if ct is not None else 'NA',
                m.get('core_order_pairs', '—'), m.get('core_strand_consistency', '—'))
            lines.append(('Core collinearity', core_txt, C_TEXT if core == 'CONSERVED' else C_SECONDARY))
        left_im = m.get('immediate_left'); right_im = m.get('immediate_right')
        if left_im and right_im:
            if m.get('query_orientation') == 'REVERSE':
                txt = '%s — %s (reference; reverse-oriented query normalized to bracket target)' % (left_im, right_im)
            else:
                txt = '%s — %s (reference and query)' % (left_im, right_im)
            lines.append(('Immediate flanking anchors', txt, C_TEXT))
        loc = str(m.get('local_bracketing') or 'NOT_SUPPORTED')
        loc_txt = 'Supported' if loc == 'SUPPORTED' else loc.replace('_', ' ').title()
        if m.get('local_orientation'):
            loc_txt += ' (%s query orientation)' % m.get('local_orientation')
        li = m.get('local_inversion')
        if li is True:
            loc_txt += '; local inversion previously inferred'
        elif isinstance(li, str):
            loc_txt += '; local inversion: %s' % li
        lines.append(('Local bracketing', loc_txt, C_TEXT if loc == 'SUPPORTED' else C_SECONDARY))
        disc = m.get('discordant_anchors') or []
        if isinstance(disc, list) and disc:
            bits = []
            for d in disc:
                if isinstance(d, dict):
                    fl = []
                    if d.get('position_discordance'): fl.append('position')
                    if d.get('strand_discordance'): fl.append('strand')
                    bits.append('%s (%s discordant)' % (d.get('gene', '?'), ' & '.join(fl) if fl else 'discordant'))
                else:
                    bits.append(str(d))
            lines.append(('Discordant anchors', '; '.join(bits), C_SECONDARY))
        orth = str(m.get('anchor_orthology') or 'LOW')
        orth_txt = orth.title()
        if m.get('min_anchor_identity') is not None:
            orth_txt += ' (min identity %.1f%%, coverage %.1f%%)' % (
                100.0 * float(m.get('min_anchor_identity') or 0), 100.0 * float(m.get('min_anchor_coverage') or 0))
        lines.append(('Anchor orthology', orth_txt, C_TEXT if orth in ('HIGH', 'MODERATE') else C_SECONDARY))
        integ = str(m.get('interval_integrity') or 'NOT_EVALUATED')
        lines.append(('Assembly continuity', 'Gap present in expected region' if integ == 'GAP_PRESENT' else
                      ('Supported (no gap)' if integ == 'SUPPORTED' else 'Not evaluated'), C_TEXT))
        cons_d = lv.get('conservation') or {}
        tcov = m.get('target_cds_coverage', cons_d.get('target_cds_coverage'))
        tmatch = m.get('target_cds_match_pct', cons_d.get('target_cds_match_pct'))
        tident = m.get('target_cds_identity', cons_d.get('target_cds_identity'))
        tlegacy = m.get('target_cds_alignment_pct', cons_d.get('target_cds_alignment_pct'))
        if tmatch is None:
            tmatch = tlegacy
        if any(value is not None for value in (tcov, tmatch, tident)):
            values = ['%.1f%%' % float(v) if v is not None else 'n/a' for v in (tcov, tmatch, tident)]
            lines.append(('Target CDS', 'Coverage %s · match %s · identity %s' % tuple(values), C_TEXT))
    elif syn:
        n_cons = int(syn.get('total_anchors') or 0); n_exp = int(syn.get('expected_anchors') or 0)
        lines.append(('Flanking gene synteny', '%s (%d / %d anchors)' % (syn.get('status'), n_cons, n_exp), C_TEXT))
    if 'validation_status' in lv:
        from .locus import VALIDATION_NAMES
        vs = lv.get('validation_status')
        lines.append(('Secondary assessment', VALIDATION_NAMES.get(vs, str(vs)),
                      _status_color(status) if vs in ('STRONG_LOSS_SUPPORT', 'POSSIBLE_PSEUDOGENIZATION', 'TARGET_CODING_DISRUPTION') else C_SECONDARY))
    exp = syn.get('expected_target_region') if syn else None
    if exp:
        lines.append(('Expected target interval', '%s:%s-%s%s' % (
            exp.get('chrom', ''), _format_coord(exp.get('start', 0)), _format_coord(exp.get('end', 0)),
            ' (inferred bracket)' if exp.get('orientation') else ''), C_TEXT))
    if not lines:
        reason = gene.get('status_reason') or ''
        if reason:
            lines.append(('Status note', reason, C_SECONDARY))
    # Lay out each evidence row in inches using the same font as the export.
    lx, vx = 0.075, 0.335
    prepared_rows = []
    for key, value, color in lines:
        keys = wrap_text(key, (vx - lx) * FIG_WIDTH_IN - 0.12, FS_BODY)
        values = wrap_text(value, (0.955 - vx) * FIG_WIDTH_IN - 0.08, FS_BODY)
        row_h = 0.13 * max(len(keys), len(values)) + 0.075
        prepared_rows.append((keys, values, color, row_h))
    reason = str(gene.get('status_reason') or '')
    reason_lines = wrap_text(reason, (0.955 - lx) * FIG_WIDTH_IN, FS_SMALL) if reason else []
    reason_h = 0.12 + 0.125 * len(reason_lines) if reason_lines else 0.0
    labels = [str(t.get('tx_name', '')).split('#')[0] for t in txs]
    left, width = _track_layout(labels)
    _, _, _, ref_heading_h, ref_rows = _reference_layout(txs, ref_name, ref_chrom, left, width)
    sub = '%s  ·  reference %s' % (qname, _species_display(ref_name))
    header_h = _page_header(None, 1, gkey, status, sub)
    paralog_rows = []
    for hit in sorted(paralogs, key=lambda hit: -float(hit.get('best_gene_identity') or 0)):
        name = wrap_text(str(hit.get('gene', '?')), 0.245 * FIG_WIDTH_IN, FS_TRACK)
        locus = wrap_text(str(hit.get('chrom', '?')), 0.245 * FIG_WIDTH_IN, FS_COORD)
        row_h = max(0.34, 0.12 * len(name) + 0.11 * len(locus) + 0.10)
        paralog_rows.append((hit, name, locus, row_h))
    extra = [('dot_filled', 'Best gene identity', C_PARALOG), ('dot_open', 'Target match', C_TARGET)] if paralogs else []
    ref_h = ref_heading_h + sum(ref_rows) + 0.58
    table_h = 0.47 + sum(row[3] for row in prepared_rows) + reason_h
    paralog_h = 0.68 + sum(row[3] for row in paralog_rows) if paralog_rows else 0.0
    total_h = header_h + ref_h + table_h + paralog_h + _model_key_height(_has_utr(txs), extra) + 0.16
    fig = plt.figure(figsize=(FIG_WIDTH_IN, total_h), dpi=300)
    fig.patch.set_facecolor('white')
    _page_header(fig, total_h, gkey, status, sub)
    y = _render_reference_panel(fig, header_h, total_h, txs, ref_name, ref_chrom, left=left, width=width)
    fig.text(0.035, yf(total_h, y + 0.10), 'b', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.075, yf(total_h, y + 0.10), 'Orthology assessment', fontsize=FS_SECTION, color=C_TEXT, va='center')
    y += 0.30
    fig.text(lx, yf(total_h, y), 'Evidence', fontsize=FS_SMALL, color=C_SECONDARY, fontweight='bold', va='top')
    fig.text(vx, yf(total_h, y), 'Observation', fontsize=FS_SMALL, color=C_SECONDARY, fontweight='bold', va='top')
    y += 0.17
    for i, (keys, values, color, row_h) in enumerate(prepared_rows):
        if i % 2 == 0:
            fig.add_artist(Rectangle((lx - 0.008, yf(total_h, y + row_h)), 0.955 - lx + 0.008,
                                     row_h / total_h, facecolor='#F5F7F9', edgecolor='none',
                                     transform=fig.transFigure, zorder=0))
        fig.text(lx, yf(total_h, y + 0.035), '\n'.join(keys), fontsize=FS_BODY,
                 color=C_SECONDARY, va='top', linespacing=1.25)
        fig.text(vx, yf(total_h, y + 0.035), '\n'.join(values), fontsize=FS_BODY,
                 color=color, va='top', linespacing=1.25)
        y += row_h
    if reason_lines:
        fig.text(lx, yf(total_h, y + 0.09), '\n'.join(reason_lines), fontsize=FS_SMALL,
                 color=C_SECONDARY, va='top', linespacing=1.2)
        y += reason_h
    if paralog_rows:
        y += 0.12
        fig.text(0.035, yf(total_h, y + 0.10), 'c', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
        fig.text(0.075, yf(total_h, y + 0.10), 'Paralogous alignments', fontsize=FS_SECTION, color=C_TEXT, va='center')
        y += 0.46
        ax_left, ax_w = 0.325, 0.36
        ax_h = sum(row[3] for row in paralog_rows)
        ax = fig.add_axes([ax_left, yf(total_h, y + ax_h), ax_w, ax_h / total_h])
        ax.set_xlim(-2, 102); ax.set_ylim(0, ax_h)
        ax.spines['top'].set_color(C_RULE); ax.spines['top'].set_linewidth(0.6)
        for sp in ('left', 'right', 'bottom'):
            ax.spines[sp].set_visible(False)
        ax.xaxis.tick_top(); ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.set_xticklabels(['0', '20', '40', '60', '80', '100'], fontsize=FS_COORD, color=C_MUTED)
        ax.tick_params(axis='x', length=2.0, width=0.45, pad=1.5, colors=C_MUTED)
        ax.set_yticks([]); ax.grid(axis='x', color=C_GRID, lw=0.45, zorder=0)
        hy = yf(total_h, y - 0.22)
        for x, label, color, align in [(0.055, 'Gene / locus', C_SECONDARY, 'left'),
                (ax_left + ax_w / 2, 'Sequence identity (%)', C_SECONDARY, 'center'),
                (0.785, 'Best', C_PARALOG, 'right'), (0.865, 'Target', C_TARGET, 'right'),
                (0.948, 'Δ (pp)', C_SECONDARY, 'right')]:
            fig.text(x, hy, label, fontsize=FS_SMALL, color=color, ha=align, va='center')
        def pct(value):
            try:
                value = float(value)
            except (TypeError, ValueError):
                return None
            return value * 100.0 if value <= 1.0 else value
        offset = 0.0
        for hit, name, locus, row_h in paralog_rows:
            yy = ax_h - offset - row_h / 2
            yc = yf(total_h, y + offset + row_h / 2)
            fig.text(0.055, yf(total_h, y + offset + 0.04), '\n'.join(name), fontsize=FS_TRACK,
                     fontstyle='italic', color=C_TEXT, va='top', linespacing=1.15)
            fig.text(0.055, yf(total_h, y + offset + 0.04 + 0.12 * len(name)), '\n'.join(locus),
                     fontsize=FS_COORD, color=C_MUTED, va='top', linespacing=1.15)
            best, target = pct(hit.get('best_gene_identity')), pct(hit.get('target_gene_identity'))
            for x, value, color in [(0.785, best, C_PARALOG), (0.865, target, C_TARGET)]:
                fig.text(x, yc, '%.1f%%' % value if value is not None else '—', fontsize=FS_SMALL,
                         color=color, va='center', ha='right')
            delta = '%.1f' % (best - target) if best is not None and target is not None else '—'
            fig.text(0.948, yc, delta, fontsize=FS_SMALL, color=C_SECONDARY, va='center', ha='right')
            if best is not None and target is not None:
                ax.plot([min(best, target), max(best, target)], [yy, yy], color='#9AA9B5', lw=0.8, zorder=2)
            if target is not None:
                ax.scatter([target], [yy], s=20, facecolors='white', edgecolors=C_TARGET, linewidths=0.9, zorder=4)
            if best is not None:
                ax.scatter([best], [yy], s=24, facecolors=C_PARALOG, edgecolors='white', linewidths=0.5, zorder=5)
            offset += row_h
        y += ax_h + 0.10
    _draw_model_key(fig, y + 0.08, total_h, show_utr=_has_utr(txs), extra=extra)
    return fig, total_h


def _build_ribbon_page(plt, PdfPages, j, gene, t):
    """Exon-index correspondence in a clear corridor between two genomic models."""
    from matplotlib.patches import Polygon
    from . import fig_utils
    gkey = str(gene.get('gene_key', '?')); status = str(gene.get('status', 'N')).upper()
    ref_name = j.get('ref_species', 'reference'); qname = j.get('query_name', 'query')
    tx_short = str(t.get('tx_name', '')).split('#')[0]
    q_short = str(t.get('query_tx') or t.get('tx_name') or '').split('#')[0]
    rex = _pair_blocks(t.get('ref_exons')); rcd = _pair_blocks(t.get('ref_cds_blocks'))
    qex = _pair_blocks(t.get('query_exons')); qcd = _pair_blocks(t.get('query_cds_blocks'))
    if not rex or not qex:
        return None
    r0 = min(s for s, _ in rex); r1 = max(e for _, e in rex)
    q0 = min(s for s, _ in qex); q1 = max(e for _, e in qex)
    rpad = max(20, int((r1 - r0) * 0.06)); rs, re_ = max(0, r0 - rpad), r1 + rpad
    qpad = max(20, int((q1 - q0) * 0.06)); qs, qe = max(0, q0 - qpad), q1 + qpad
    left, width = _track_layout([tx_short, q_short])
    sub = '%s  ·  reference %s  ·  identity %.1f%%' % (qname, _species_display(ref_name), 100.0 * float(t.get('identity') or 0))
    header_h = _page_header(None, 1, gkey, status, sub)
    rmeta = wrap_text('%s · %s:%s–%s (%s)' % (_species_display(ref_name), t.get('ref_chrom', ''),
                      _format_coord(r0), _format_coord(r1), t.get('ref_strand', '+')), width * FIG_WIDTH_IN, FS_COORD)
    qmeta = wrap_text('%s:%s–%s (%s)' % (t.get('query_chrom', ''), _format_coord(q0),
                      _format_coord(q1), t.get('strand', '+')), width * FIG_WIDTH_IN, FS_COORD)
    ref_top = header_h + 0.94 + 0.12 * len(rmeta)
    ref_h = max(0.42, 0.14 * len(_track_text(tx_short, left).split('\n')) + 0.10)
    qry_top = ref_top + ref_h + 0.68
    qry_h = max(0.42, 0.14 * len(_track_text(q_short, left).split('\n')) + 0.20)
    query_heading = qry_top + qry_h + 0.12
    query_axis = query_heading + 0.29 + 0.12 * len(qmeta) + 0.31
    extra = [('ribbon', 'Exon correspondence', RIBBON_COLOR)]
    key_y = query_axis + 0.34
    total_h = key_y + _model_key_height(_has_utr([t]), extra) + 0.14
    fig = plt.figure(figsize=(FIG_WIDTH_IN, total_h), dpi=300)
    fig.patch.set_facecolor('white'); _page_header(fig, total_h, gkey, status, sub)
    fig.text(0.035, yf(total_h, header_h + 0.10), 'a', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.075, yf(total_h, header_h + 0.10), 'Reference gene structure', fontsize=FS_SECTION, color=C_TEXT, va='center')
    fig.text(left, yf(total_h, header_h + 0.25), '\n'.join(rmeta), fontsize=FS_COORD,
             color=C_MUTED, va='top', linespacing=1.15)
    # The reference axis lies ABOVE the model, outside the correspondence corridor.
    ref_axis_y = ref_top - 0.42
    axra = fig.add_axes([left, yf(total_h, ref_axis_y), width, 0.24 / total_h])
    axqa = fig.add_axes([left, yf(total_h, query_axis), width, 0.24 / total_h])
    for ax, start, end, role in [(axra, rs, re_, 'Reference'), (axqa, qs, qe, 'Query')]:
        ax.set_ylim(0, 1); ax.set_yticks([])
        for sp in ('top', 'left', 'right'):
            ax.spines[sp].set_visible(False)
        fig_utils.format_genomic_axis(ax, start, end, relative=((end - start) < 100000),
            label=(role + ' position (kb)' if (end - start) < 100000 else 'Genomic position (Mb)'))
        fig_utils.draw_scale_bar(ax, start, end, y_frac=0.68, label_size=FS_COORD)
    axr = fig.add_axes([left, yf(total_h, ref_top + ref_h), width, ref_h / total_h])
    axq = fig.add_axes([left, yf(total_h, qry_top + qry_h), width, qry_h / total_h])
    for ax, start, end in [(axr, rs, re_), (axq, qs, qe)]:
        ax.set_xlim(start, end); ax.set_ylim(-0.65, 0.65); ax.axis('off')
        ax.set_zorder(5); ax.patch.set_visible(False)
    _draw_gene_model(axr, rex, rcd, rs, re_, t.get('ref_strand', '+'), cds_h=0.23, utr_h=0.12)
    fill = STATUS_FILL.get(status, '#DCE8F3'); color = _status_color(status)
    _draw_gene_model(axq, qex, qcd, qs, qe, t.get('strand', '+'), fill=fill, edge=color,
                     utr_fill=fill, utr_edge=color, cds_h=0.23, utr_h=0.12)
    fig.text(left - 0.015, yf(total_h, ref_top + ref_h / 2), _track_text(tx_short, left),
             fontsize=FS_TRACK, color=C_TEXT, ha='right', va='center', linespacing=1.15)
    query_label = _track_text(q_short, left)
    label_h = 0.12 * len(query_label.split('\n'))
    label_y = max(qry_top + 0.035, qry_top + qry_h / 2 - 0.03 - label_h)
    fig.text(left - 0.015, yf(total_h, label_y), query_label,
             fontsize=FS_TRACK, color=C_TEXT, ha='right', va='top', linespacing=1.15)
    fig.text(left - 0.015, yf(total_h, label_y + label_h + 0.035), status,
             fontsize=FS_SMALL, color=color, ha='right', va='top', fontweight='bold')
    fig.text(0.035, yf(total_h, query_heading + 0.10), 'b', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.075, yf(total_h, query_heading + 0.10), 'Query projection', fontsize=FS_SECTION, color=C_TEXT, va='center')
    fig.text(left, yf(total_h, query_heading + 0.25), '\n'.join(qmeta), fontsize=FS_COORD,
             color=C_MUTED, va='top', linespacing=1.15)
    blocks = sorted(rcd)
    if t.get('ref_strand', '+') == '-':
        blocks.reverse()
    emap = []
    for exon in t.get('exons') or []:
        if str(exon.get('exon_presence') or exon.get('presence') or 'I').upper() != 'I':
            continue
        if str(exon.get('coordinate_type') or 'query_observed') != 'query_observed':
            continue
        if exon.get('ref_start0') is not None and exon.get('ref_end0') is not None:
            aa, bb = int(exon['ref_start0']), int(exon['ref_end0'])
        else:
            try:
                index = int(str(exon.get('exon', '')).split('_')[0]) - 1
            except (TypeError, ValueError):
                continue
            if not 0 <= index < len(blocks):
                continue
            aa, bb = blocks[index]
        qa, qb = exon.get('start'), exon.get('end')
        if qa is not None and qb is not None and int(qb) > int(qa) and bb > aa:
            emap.append((aa, bb, int(qa), int(qb)))
    yr = yf(total_h, ref_top + ref_h / 2); yq = yf(total_h, qry_top + qry_h / 2)
    for aa, bb, qa, qb in emap:
        rr0 = left + (max(rs, aa) - rs) / float(re_ - rs) * width
        rr1 = left + (min(re_, bb) - rs) / float(re_ - rs) * width
        qq0 = left + (max(qs, qa) - qs) / float(qe - qs) * width
        qq1 = left + (min(qe, qb) - qs) / float(qe - qs) * width
        if rr1 > rr0 and qq1 > qq0:
            fig.add_artist(Polygon([(rr0, yr), (rr1, yr), (qq1, yq), (qq0, yq)], closed=True,
                facecolor=RIBBON_COLOR, alpha=RIBBON_ALPHA, edgecolor='none', zorder=1, transform=fig.transFigure))
    _draw_model_key(fig, key_y, total_h, show_utr=_has_utr([t]), extra=extra)
    return fig, total_h


def _build_projected_page(plt, PdfPages, j, gene):
    Rectangle = _mpl()[1]
    from . import fig_utils
    gkey = str(gene.get('gene_key', '?'))
    status = str(gene.get('status', 'N')).upper()
    txs = gene.get('transcripts') or []
    ref_name = j.get('ref_species', 'reference')
    qname = j.get('query_name', 'query')
    ref_chrom = txs[0].get('ref_chrom', '') if txs else ''
    # Only query/display coordinates set the axis; reference-only intervals never stretch it.
    ranges = {}
    for t in txs:
        if not t.get('has_query'):
            continue
        chrom = t.get('query_chrom') or ''
        blocks = _pair_blocks(t.get('query_exons')) + _pair_blocks(t.get('query_cds_blocks'))
        if t.get('query_start0') is not None and t.get('query_end0') is not None:
            blocks.append((int(t['query_start0']), int(t['query_end0'])))
        blocks += [(ev['start'], ev['end']) for ev in _collect_events(t)]
        if not blocks:
            blocks = [(0, 1)]
        a = min(s for s, _ in blocks); b = max(e for _, e in blocks)
        lo, hi = ranges.get(chrom, (a, b)); ranges[chrom] = min(lo, a), max(hi, b)
    for chrom, (a, b) in list(ranges.items()):
        pad = max(150, int((b - a) * 0.05))
        ranges[chrom] = max(0, a - pad), b + pad
    # single complete isoform without events -> ribbon layout
    q_txs_only = [t for t in txs if t.get('has_query')]
    all_events = any(_collect_events(t) for t in txs if t.get('has_query'))
    if len(txs) == 1 and len(q_txs_only) == 1 and not all_events and status in ('FI', 'I', 'PI'):
        rb = _build_ribbon_page(plt, PdfPages, j, gene, txs[0])
        if rb is not None:
            return rb
    labels = [str(t.get('tx_name', '')).split('#')[0] for t in txs]
    labels += [str(t.get('query_tx') or t.get('tx_name') or '').split('#')[0] for t in q_txs_only]
    left, width = _track_layout(labels)
    plot_width = width * FIG_WIDTH_IN
    row_info = []
    box_cats = set(); inferred_cats = set(); marker_cats = set(); any_masked = False
    for t in txs:
        chrom = t.get('query_chrom') or ''
        x0, x1 = ranges.get(chrom, (int(t.get('query_start0') or 0), int(t.get('query_end0') or 1)))
        evs = _collect_events(t) if t.get('has_query') else []
        items, levels = _pack_labels(evs, x0, x1, plot_width) if evs else ([], 0)
        details = []
        # Dense tracks use numbered labels plus an unabridged list; no mutation is merged.
        if len(items) > 6 or levels > 4 or any('\n' in ev.get('display_label', '') or not ev.get('positioned', True) for ev in items):
            for number, ev in enumerate(items, 1):
                if ev['inferred']:
                    rs, re_ = ev.get('ref_start0'), ev.get('ref_end0')
                    locus = ('ref %s:%s–%s' % (t.get('ref_chrom') or ref_chrom, _format_coord(rs), _format_coord(re_))
                             if rs is not None and re_ is not None else 'query coordinate unresolved')
                else:
                    locus = '%s:%s–%s' % (chrom, _format_coord(ev['start']), _format_coord(ev['end']))
                detail = '%d. %s · %s · %s' % (number, ev['label'], locus, ev['coordinate_type'])
                for field in ('type', 'description', 'mut_id'):
                    if ev.get(field):
                        detail += ' · ' + str(ev[field])
                details.append((wrap_text(detail, plot_width - 0.06, FS_SMALL), MUT_COLOR.get(ev['cat'], C_SECONDARY)))
                ev.update(display_label=str(number), numbered=True)
            items, levels = _pack_labels(items, x0, x1, plot_width)
        for ev in items:
            if ev.get('box'):
                box_cats.add(ev['cat'])
            if ev.get('inferred'):
                inferred_cats.add(ev['cat'])
            elif not ev.get('box'):
                marker_cats.add(ev['cat'])
            any_masked = any_masked or ev.get('masked', False)
        label = str(t.get('query_tx') or t.get('tx_name') or '').split('#')[0]
        label_lines = _track_text(label, left)
        ymax = 1.68 + 0.52 * max(0, levels - 1) if levels else 0.55
        # A fixed physical scale keeps exon strokes and label spacing stable at 180 mm.
        axis_h = max((ymax + 0.55) * 0.40, 0.14 * len(label_lines.split('\n')) + 0.18)
        coord = '%s:%s–%s (%s)' % (chrom, _format_coord(t.get('query_start0') or 0),
                _format_coord(t.get('query_end0') or 0), t.get('strand', '+'))
        coords = wrap_text(coord, plot_width, FS_COORD) if t.get('has_query') else []
        detail_h = sum(0.125 * len(lines) + 0.045 for lines, _ in details)
        row_h = axis_h + 0.12 * len(coords) + detail_h + (0.16 if details else 0.12)
        row_info.append(dict(t=t, events=items, levels=levels, x0=x0, x1=max(x0 + 1, x1),
                             ymax=ymax, axis_h=axis_h, coords=coords, details=details,
                             label=label_lines, height=row_h))
    extra = []
    for cat in sorted(box_cats):
        extra.append(('box_missing' if cat == 'exon_missing' else 'box', MUT_LABEL.get(cat, cat), MUT_COLOR.get(cat, C_LOSS)))
    for cat in sorted(inferred_cats):
        extra.append(('inferred', MUT_LABEL.get(cat, cat) + ' (inferred)', MUT_COLOR.get(cat, C_LOSS)))
    for cat in sorted(marker_cats):
        extra.append(('marker', MUT_LABEL.get(cat, cat), MUT_COLOR.get(cat, C_SECONDARY), MUT_MARKER.get(cat, 'o')))
    if any_masked:
        extra.append(('masked', 'Masked event (faded)', C_MUTED))
    sub = '%s  ·  reference %s  ·  %d / %d %s projected' % (
        qname, _species_display(ref_name), len(q_txs_only), len(txs), 'isoform' if len(txs) == 1 else 'isoforms')
    best = sorted([t for t in q_txs_only if not t.get('is_paralog')],
                  key=lambda t: float(t.get('orthology_score') or 0), reverse=True)
    if best:
        sub += '  ·  identity %.1f%%' % (100.0 * float(best[0].get('identity') or 0))
    lv = gene.get('locus_validation') or {}
    if lv.get('validation_name'):
        sub += '\nSecondary assessment: ' + str(lv['validation_name'])
    header_h = _page_header(None, 1, gkey, status, sub)
    _, _, _, ref_heading, ref_rows = _reference_layout(txs, ref_name, ref_chrom, left, width)
    q_chroms = sorted({t.get('query_chrom') for t in q_txs_only if t.get('query_chrom')})
    add_q_axis = len(q_chroms) == 1
    total_h = (header_h + ref_heading + sum(ref_rows) + 0.58 + 0.30 +
               sum(ri['height'] for ri in row_info) + (0.58 if add_q_axis else 0.0) +
               _model_key_height(True, extra) + 0.20)
    fig = plt.figure(figsize=(FIG_WIDTH_IN, total_h), dpi=300)
    fig.patch.set_facecolor('white')
    _page_header(fig, total_h, gkey, status, sub)
    y = _render_reference_panel(fig, header_h, total_h, txs, ref_name, ref_chrom, left=left, width=width)
    fig.text(0.035, yf(total_h, y + 0.10), 'b', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.075, yf(total_h, y + 0.10), 'Query projection' if len(txs) == 1 else 'Query projections',
             fontsize=FS_SECTION, color=C_TEXT, va='center')
    y += 0.30
    for ri in row_info:
        t = ri['t']; axis_h = ri['axis_h']
        ax = fig.add_axes([left, yf(total_h, y + axis_h), width, axis_h / total_h])
        ax.set_xlim(ri['x0'], ri['x1']); ax.set_ylim(-0.55, ri['ymax']); ax.axis('off')
        status_tx = 'PG' if t.get('is_paralog') else str(t.get('loss_status', 'N')).upper()
        color = _status_color(status_tx)
        center = y + axis_h * ri['ymax'] / (ri['ymax'] + 0.55)
        label_h = 0.12 * len(ri['label'].split('\n'))
        label_y = max(y + 0.035, center - 0.035 - label_h)
        fig.text(left - 0.015, yf(total_h, label_y), ri['label'], fontsize=FS_TRACK,
                 color=C_TEXT if t.get('has_query') else C_MUTED, ha='right', va='top', linespacing=1.15)
        fig.text(left - 0.015, yf(total_h, label_y + label_h + 0.035), status_tx, fontsize=FS_SMALL,
                 color=color, ha='right', va='top', fontweight='bold')
        if t.get('has_query'):
            fill = STATUS_FILL.get(status_tx, '#E3E7EB')
            _draw_gene_model(ax, _pair_blocks(t.get('query_exons')), _pair_blocks(t.get('query_cds_blocks')),
                             ri['x0'], ri['x1'], t.get('strand', '+'), fill=fill, edge=color,
                             utr_fill=fill, utr_edge=color, cds_h=0.20, utr_h=0.12, lw=0.7)
            _draw_events_ax(ax, ri['events'], ri['x0'], ri['x1'], col_default=color)
        else:
            ax.text(ri['x0'], 0, 'No orthologous projection', fontsize=FS_SMALL, color=C_MUTED, va='center')
        cy = y + axis_h + 0.025
        if ri['coords']:
            fig.text(left, yf(total_h, cy), '\n'.join(ri['coords']), fontsize=FS_COORD,
                     color=C_MUTED, va='top', linespacing=1.15)
            cy += 0.12 * len(ri['coords'])
        if ri['details']:
            cy += 0.08
            for detail, color in ri['details']:
                fig.text(left, yf(total_h, cy), '\n'.join(detail), fontsize=FS_SMALL,
                         color=color, va='top', linespacing=1.2)
                cy += 0.125 * len(detail) + 0.045
        y += ri['height']
    if add_q_axis:
        qx0, qx1 = ranges.get(q_chroms[0], (0, 1))
        axqa = fig.add_axes([left, yf(total_h, y + 0.27), width, 0.24 / total_h])
        axqa.set_ylim(0, 1); axqa.set_yticks([])
        for sp in ('top', 'left', 'right'):
            axqa.spines[sp].set_visible(False)
        fig_utils.format_genomic_axis(axqa, qx0, qx1, relative=((qx1 - qx0) < 100000),
                                      label=('Query position (kb)' if (qx1 - qx0) < 100000 else 'Genomic position (Mb)'))
        fig_utils.draw_scale_bar(axqa, qx0, qx1, y_frac=0.68, label_size=FS_COORD)
        y += 0.58
    _draw_model_key(fig, y + 0.08, total_h, show_utr=True, extra=extra)
    return fig, total_h


def _default_jobs():
    """Parallel figure workers: QUICKMAP_JOBS overrides; otherwise modest auto=min(4, cpus)."""
    raw = os.environ.get('QUICKMAP_JOBS', '').strip()
    if raw:
        try:
            n = int(raw)
            if n > 0:
                return n
        except ValueError:
            pass
    return max(1, min(4, os.cpu_count() or 1))


def _figure_rc():
    return {'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'font.family': FONT_FAMILY,
            'font.size': FS_BODY, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
            'savefig.bbox': None, 'axes.linewidth': 0.6, 'hatch.linewidth': 0.5}


def _render_task(task):
    """Process-safe worker for one independent figure unit."""
    kind, payload = task
    try:
        import matplotlib as mpl
        with mpl.rc_context(_figure_rc()):
            if kind == 'projection':
                outdir, j, gene_index, qname = payload
                plt, _rect, _fbox, PdfPages, _line = _mpl()
                gene = j['genes'][gene_index]
                gkey = gene.get('gene_key', 'gene')
                fdir = os.path.join(outdir, 'figures')
                os.makedirs(fdir, exist_ok=True)
                safe = lambda v: re.sub(r'[^A-Za-z0-9_.-]+', '_', str(v)).strip('._') or 'gene'
                base = os.path.join(fdir, '%s_%s_projection' % (safe(qname), safe(gkey)))
                any_q = any(t.get('has_query') for t in (gene.get('transcripts') or []))
                if any_q:
                    fig, _h = _build_projected_page(plt, PdfPages, j, gene)
                else:
                    fig, _h = _build_no_projection_page(plt, PdfPages, j, gene)
                from .figure_style import source_note
                source_note(fig, j)
                files = save_figure(fig, base, '%s gene projection' % gkey)
                plt.close(fig)
                return {'files': files, 'pdf': files[0] if files else None, 'error': None}
            if kind == 'vista':
                outdir, j1, style = payload
                from . import figure_vista
                files = figure_vista.create_vista_figures(outdir, j1, style=style)
                return {'files': files, 'pdf': None, 'error': None}
            if kind == 'synteny':
                outdir, j1, layout, orientation = payload
                from . import figure_synteny
                files = figure_synteny.create_synteny_figures(outdir, j1, layout=layout, orientation=orientation)
                return {'files': files, 'pdf': None, 'error': None}
            return {'files': [], 'pdf': None, 'error': 'unknown figure task %r' % (kind,)}
    except Exception as exc:
        try:
            _mpl()[0].close('all')
        except Exception:
            pass
        return {'files': [], 'pdf': None, 'error': '%s: %s' % (type(exc).__name__, exc)}


def _create_figures_parallel(outdir, j, genes, qname, synteny_layout, vista_style,
                             synteny_orientation, jobs, pdfunite):
    import shutil
    import subprocess
    from concurrent.futures import ProcessPoolExecutor, as_completed
    fdir = os.path.join(outdir, 'figures')
    os.makedirs(fdir, exist_ok=True)
    layouts = ['schematic', 'genomic'] if synteny_layout == 'both' else [synteny_layout]
    tasks = []
    meta = []
    for gi, gene in enumerate(genes):
        tasks.append(('projection', (outdir, j, gi, qname)))
        meta.append(('projection', gi, gene.get('gene_key', 'gene')))
    for gi, gene in enumerate(genes):
        lv = gene.get('locus_validation') or {}
        if not (lv.get('conservation') or {}).get('profile_file'):
            continue
        j1 = dict(j)
        j1['genes'] = [gene]
        tasks.append(('vista', (outdir, j1, vista_style)))
        meta.append(('vista', gi, gene.get('gene_key', 'gene')))
    for gi, gene in enumerate(genes):
        lv = gene.get('locus_validation') or {}
        if not (lv.get('synteny') or {}).get('anchors'):
            continue
        j1 = dict(j)
        j1['genes'] = [gene]
        for layout in layouts:
            tasks.append(('synteny', (outdir, j1, layout, synteny_orientation)))
            meta.append(('synteny', gi, gene.get('gene_key', 'gene')))
    if not tasks:
        return []
    workers = max(1, min(int(jobs), len(tasks)))
    results = [None] * len(tasks)
    if workers == 1:
        for i, task in enumerate(tasks):
            results[i] = _render_task(task)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(_render_task, task): i for i, task in enumerate(tasks)}
            for fut in as_completed(futs):
                i = futs[fut]
                try:
                    results[i] = fut.result()
                except Exception as exc:
                    results[i] = {'files': [], 'pdf': None, 'error': '%s: %s' % (type(exc).__name__, exc)}
    proj_files = []
    proj_pdfs = []
    vista_files = []
    synt_files = []
    for i, (kind, _gi, gkey) in enumerate(meta):
        res = results[i] or {}
        files = res.get('files') or []
        err = res.get('error')
        if err:
            if kind == 'projection':
                sys.stderr.write('[figure2] failed for %s %s: %s\n' % (qname, gkey, err))
            elif kind == 'vista':
                sys.stderr.write('[figure2] vista figures failed for %s: %s\n' % (gkey, err))
            else:
                sys.stderr.write('[figure2] synteny figures failed for %s: %s\n' % (gkey, err))
        if kind == 'projection':
            proj_files.extend(files)
            if res.get('pdf'):
                proj_pdfs.append(res['pdf'])
        elif kind == 'vista':
            vista_files.extend(files)
        else:
            synt_files.extend(files)
    created = list(proj_files)
    if proj_pdfs:
        combined = os.path.join(fdir, 'projection_figure.pdf')
        if len(proj_pdfs) == 1:
            shutil.copyfile(proj_pdfs[0], combined)
        else:
            proc = subprocess.run([pdfunite] + proj_pdfs + [combined], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if proc.returncode != 0:
                raise RuntimeError('pdfunite failed: ' + proc.stderr.decode('utf-8', 'replace')[-300:])
        created.append(combined)
    created.extend(vista_files)
    created.extend(synt_files)
    return created


def create_figures(outdir, j, res=None, synteny_layout='schematic', vista_style='publication', synteny_orientation='normalized', jobs=1):
    qname = str(j.get('query_name') or 'query')
    genes = j.get('genes') or []
    fdir = os.path.join(outdir, 'figures')
    os.makedirs(fdir, exist_ok=True)
    if jobs == 0:
        jobs = _default_jobs()
    jobs = int(jobs or 1)
    if jobs > 1 and shutil.which('pdfunite'):
        try:
            return _create_figures_parallel(outdir, j, genes, qname, synteny_layout, vista_style,
                                            synteny_orientation, jobs, shutil.which('pdfunite'))
        except Exception as exc:
            import traceback
            sys.stderr.write('[figure2] parallel export failed, falling back to sequential: %s\n' % exc)
            traceback.print_exc(file=sys.stderr)
            try:
                _mpl()[0].close('all')
            except Exception:
                pass
    plt, Rectangle, FancyBboxPatch, PdfPages, Line2D = _mpl()
    import matplotlib as mpl
    import traceback
    created = []
    combined = os.path.join(fdir, 'projection_figure.pdf')
    def safe(v):
        v = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(v)).strip('._')
        return v or 'gene'
    rc = _figure_rc()
    with mpl.rc_context(rc):
        from .version import VERSION
        with PdfPages(combined, metadata={'Title': 'Quickmap gene projections', 'Creator': 'Quickmap v' + VERSION}) as cpdf:
            for gene in genes:
                gkey = gene.get('gene_key', 'gene')
                base = os.path.join(fdir, '%s_%s_projection' % (safe(qname), safe(gkey)))
                try:
                    any_q = any(t.get('has_query') for t in (gene.get('transcripts') or []))
                    if any_q:
                        fig, _h = _build_projected_page(plt, PdfPages, j, gene)
                    else:
                        fig, _h = _build_no_projection_page(plt, PdfPages, j, gene)
                    from .figure_style import source_note
                    source_note(fig, j)
                    created.extend(save_figure(fig, base, '%s gene projection' % gkey))
                    cpdf.savefig(fig)
                    plt.close(fig)
                except Exception as exc:
                    sys.stderr.write('[figure2] failed for %s %s: %s\n' % (qname, gkey, exc))
                    traceback.print_exc(file=sys.stderr)
                    try:
                        plt.close('all')
                    except Exception:
                        pass
    if created:
        created.append(combined)
    # VISTA conservation figures for genes with locus_validation profiles
    try:
        from . import figure_vista
        created.extend(figure_vista.create_vista_figures(outdir, j, style=vista_style))
    except Exception as exc:
        sys.stderr.write('[figure2] vista figures failed: %s\n' % exc)
    # microsynteny ribbon figures
    try:
        from . import figure_synteny
        created.extend(figure_synteny.create_synteny_figures(outdir, j, layout=synteny_layout, orientation=synteny_orientation))
    except Exception as exc:
        sys.stderr.write('[figure2] synteny figures failed: %s\n' % exc)
    return created
