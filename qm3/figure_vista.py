# -*- coding: utf-8 -*-
"""Reference-normalized conservation for single and stacked query tracks.

Publication and report use the saved threshold, classic fills from 50%.
Sparse single-query plates show matched-scale flank details. Report also retains
the stored target view. All coordinates refer to the original profile centers.
"""
import math
import os
import re
import sys

import numpy as np

from .figure2 import (FIG_WIDTH_IN, FONT_FAMILY, FS_TITLE, FS_PANEL, FS_SECTION, FS_BODY, FS_TRACK, FS_SMALL,
                      FS_COORD, FS_LEGEND, C_TEXT, C_SECONDARY, C_MUTED, C_RULE, C_GRID,
                      REF_FILL, REF_EDGE, REF_UTR_FILL, REF_UTR_EDGE, INTRON_COL, C_TARGET, C_TARGET_BG,
                      _format_bp, _format_coord, _mpl, _nice_scale, _species_display, yf)

VISTA_CDS = '#6667B2'
VISTA_UTR = '#58B2BB'
VISTA_CNE = '#E56C7B'
VISTA_CURVE = '#45464C'
VISTA_GRID = '#DDE2E8'
VISTA_TARGET = '#F7EED8'
VISTA_GAP = '#C7CED6'
VISTA_LOW = '#F1E4C9'
VISTA_NOALN = '#E6EAEF'
VISTA_CURVE_LW = 0.18
VISTA_FILL_ALPHA = 0.92

METRIC_LABELS = {
    'identity': 'Aligned nucleotide identity (%)',
    'coverage': 'Reference alignment coverage (%)',
    'score': 'Reference-normalized conservation (%)',
}


def _vista_curve_width(span_bp, plot_width_mm=150.0, feature_bp=100.0):
    feature_width_pt = plot_width_mm * 72.0 / 25.4 * feature_bp / max(1.0, float(span_bp))
    return max(0.10, min(0.35, feature_width_pt * 0.55))


def _feature_arrays(genes, x0, x1):
    n = max(1, int(x1 - x0))
    cds = np.zeros(n, dtype=bool)
    exon = np.zeros(n, dtype=bool)
    for g in genes:
        for s, e in (g.get('cds') or []):
            a = max(0, int(s) - x0); b = min(n, int(e) - x0)
            if b > a: cds[a:b] = True
        for s, e in (g.get('exons') or []):
            a = max(0, int(s) - x0); b = min(n, int(e) - x0)
            if b > a: exon[a:b] = True
    utr = exon & (~cds)
    return cds, utr


def _draw_simple_model(ax, g, x0, x1, y=0.0, fill=REF_FILL, edge=REF_EDGE, utr_fill=REF_UTR_FILL,
                       utr_edge=REF_UTR_EDGE, lw=0.55, height=0.34, alpha=1.0):
    from matplotlib.patches import Rectangle
    ex = sorted(set((int(s), int(e)) for s, e in (g.get('exons') or []) if e > s))
    cd = sorted(set((int(s), int(e)) for s, e in (g.get('cds') or []) if e > s))
    if not ex:
        ex = [(max(x0, int(g.get('start', 0))), min(x1, int(g.get('end', 1))))]
    if not ex:
        return
    span = max(1.0, float(x1 - x0))
    ax.plot([ex[0][0], ex[-1][1]], [y, y], color=INTRON_COL, lw=0.45, zorder=1,
            solid_capstyle='butt', alpha=alpha)
    cds_s = min((s for s, _ in cd), default=None); cds_e = max((e for _, e in cd), default=None)
    tiny = span * 0.0006
    def rect(s, e, hh, fc, ec, lw_):
        w = max(0.0, e - s)
        if w <= 0: return
        if w < tiny:
            ax.plot([s, s], [y - hh, y + hh], color=ec, lw=max(0.7, lw_ * 1.3), zorder=4, alpha=alpha)
        else:
            ax.add_patch(Rectangle((s, y - hh), w, 2 * hh, facecolor=fc, edgecolor=ec, lw=lw_,
                                   zorder=4, alpha=alpha))
    for s, e in ex:
        if cds_s is None:
            rect(s, e, height / 2.0, fill, edge, lw); continue
        if s < cds_s:
            rect(s, min(e, cds_s), height * 0.26, utr_fill, utr_edge, lw * 0.7)
        if e > cds_e:
            rect(max(s, cds_e), e, height * 0.26, utr_fill, utr_edge, lw * 0.7)
    for s, e in cd:
        rect(s, e, height / 2.0, fill, edge, lw)


def _model_labels(genes, rs, re_, width_in, size):
    from .figure_style import measure_text
    levels, labels = [], []
    for gene in sorted(genes, key=lambda g: g['start']):
        s, e = max(rs, gene['start']), min(re_, gene['end'])
        if s >= e:
            continue
        name = str(gene.get('gene_key', '?'))
        half = (measure_text(name, size, 'italic') + .09) * (re_ - rs) / (2 * width_in)
        cx = min(re_ - half, max(rs + half, (s + e) / 2.))
        level = 0
        while level < len(levels) and cx - half < levels[level]:
            level += 1
        if level == len(levels):
            levels.append(cx + half)
        else:
            levels[level] = cx + half
        labels.append((cx, level, name, gene))
    return labels, max(0, len(levels) - 1)


def _draw_locus_models(fig, ax, genes, target, rs, re_, label_y=0.0, show_scale=True, label_size=FS_SMALL):
    """Draw gene models in an existing axes and return label levels used."""
    from matplotlib.patches import Rectangle
    ts = int(target.get('start', 0)); te = int(target.get('end', 1))
    ax.add_patch(Rectangle((ts, -1.2), max(1, te - ts), 4.4, facecolor=VISTA_TARGET, edgecolor='none', zorder=0))
    for g in genes:
        s = max(rs, int(g['start'])); e = min(re_, int(g['end']))
        if e <= s: continue
        is_t = bool(g.get('is_target'))
        _draw_simple_model(ax, g, rs, re_, y=label_y, fill=(REF_FILL if not is_t else '#223E5C'),
                           edge=REF_EDGE, lw=0.55, height=0.34)
    labels, max_lvl = _model_labels(genes, rs, re_, ax.get_position().width * fig.get_figwidth(), label_size)
    for cx, lvl, nm, g in labels:
        is_t = bool(g.get('is_target'))
        ax.text(cx, label_y + .39 + .56 * lvl, nm, fontsize=label_size,
                style='italic', color=C_TEXT if is_t else C_SECONDARY,
                ha='center', va='bottom', fontweight='bold' if is_t else 'normal')
    top = label_y + .96 + .56 * max_lvl
    if show_scale:
        sc = _nice_scale(re_ - rs, 0.18)
        x1 = re_ - (re_ - rs) * 0.015; x0 = max(rs, x1 - sc)
        ys = top + .17
        ax.plot([x0, x1], [ys, ys], color=C_TEXT, lw=0.75, solid_capstyle='butt', clip_on=False)
        ax.plot([x0, x0], [ys - 0.09, ys + 0.09], color=C_TEXT, lw=0.55, clip_on=False)
        ax.plot([x1, x1], [ys - 0.09, ys + 0.09], color=C_TEXT, lw=0.55, clip_on=False)
        ax.text((x0 + x1) / 2.0, ys + 0.11, _format_bp(sc), fontsize=FS_SMALL, color=C_TEXT,
                ha='center', va='bottom', clip_on=False)
        top = ys + .72
    ax.set_xlim(rs, re_)
    ax.set_ylim(-.40, top)
    ax.axis('off')
    return top


def _status_segments(x_abs, score, coverage, window, x0, x1, threshold, gap_ranges, feature_cat):
    """Return lists of segment dicts for no-alignment / low-conservation / gap strip."""
    valid = np.isfinite(score)
    low = valid & (coverage < 25.0) & (score < threshold)  # partially aligned low conservation
    noaln = (~valid) | (coverage <= 1e-6)
    gaps = np.zeros(len(x_abs), dtype=bool)
    for gs, ge in gap_ranges or []:
        gaps |= ((x_abs + window >= gs) & (x_abs <= ge))
    return {'noaln': noaln, 'low': low & (~noaln) & (~gaps), 'gap': gaps}


def _segments(mask):
    segs = []
    if len(mask) == 0: return segs
    s = None
    for i, m in enumerate(mask):
        if m and s is None:
            s = i
        elif (not m) and s is not None:
            segs.append((s, i)); s = None
    if s is not None:
        segs.append((s, len(mask)))
    return segs


def _draw_conservation_ax(ax, x_abs, score, coverage, window, x0, x1, genes, target, lr,
                          threshold=70.0, ymin=50.0, ymax=100.0, gap_ranges=None,
                          show_ylabel=True, show_xlabel=True, plot_width_in=None, show_xticks=True):
    # Use the same center-coordinate geometry in all VISTA modes.
    info = _draw_pub_track(ax, np.asarray(x_abs) + window / 2., score, coverage,
        window, x0, x1, genes, target, threshold=threshold, gap_ranges=gap_ranges,
        show_xticks=show_xticks, show_xlabel=show_xlabel,
        sample_step=((lr or {}).get('conservation') or {}).get('step'), fill_alpha=.70)
    if show_ylabel:
        box = ax.get_position()
        ax.figure.text(box.x0, box.y1 + .055 / ax.figure.get_figheight(), METRIC_LABELS['score'],
                       fontsize=FS_SMALL, color=C_SECONDARY, va='bottom')
    info.update(has_cds=info['has_exon'], has_utr=False, has_cne=info['has_non'])
    return info


def _draw_vista_page(plt, j, gene, lv):
    profile = (lv.get('conservation') or {}).get('profile_file')
    if not lv.get('reference') or not profile or not os.path.isfile(profile):
        return None
    track = {'label': str(j.get('query_name', 'query')), 'lv': lv, 'profile_file': profile}
    fig = _vista_plate(plt, j.get('ref_species', 'reference'), gene.get('gene_key', '?'),
                       lv, [track], 'report')
    return fig, fig.get_figheight()


def _create_vista_figures_report(outdir, j):
    plt, Rectangle, FancyBboxPatch, PdfPages, Line2D = _mpl()
    import matplotlib as mpl
    import traceback
    fdir = os.path.join(outdir, 'figures'); os.makedirs(fdir, exist_ok=True)
    qname = str(j.get('query_name') or 'query')
    created = []
    def safe(v):
        v = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(v)).strip('._')
        return v or 'gene'
    rc = {'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'font.family': FONT_FAMILY,
          'font.size': FS_BODY, 'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'hatch.linewidth': 0.5}
    with mpl.rc_context(rc):
        for gene in (j.get('genes') or []):
            lv = gene.get('locus_validation') or {}
            if not (lv.get('conservation') or {}).get('profile_file'):
                continue
            gkey = gene.get('gene_key', 'gene')
            base = os.path.join(fdir, '%s_%s_vista' % (safe(qname), safe(gkey)))
            try:
                res = _draw_vista_page(plt, j, gene, lv)
                if res is None:
                    continue
                fig, _h = res
                from .figure_style import save_figure, source_note
                source_note(fig, j)
                created.extend(save_figure(fig, base, '%s VISTA conservation' % gkey))
                plt.close(fig)
            except Exception as exc:
                sys.stderr.write('[vista] failed for %s: %s\n' % (gkey, exc))
                traceback.print_exc(file=sys.stderr)
                try: plt.close('all')
                except Exception: pass
    return created


def _create_multi_vista_report(outdir, ref_species, gene_key, lv_reference, tracks, query_order=None, stem=None):
    """Stacked multi-query VISTA-style figure sharing one reference interval.

    tracks: list of dicts {label, species, profile_file, validation_name, validation_status, lv}
    """
    plt, Rectangle, FancyBboxPatch, PdfPages, Line2D = _mpl()
    from . import fig_utils
    import matplotlib as mpl
    import traceback
    fdir = os.path.join(outdir, 'figures'); os.makedirs(fdir, exist_ok=True)
    ref = lv_reference.get('reference') or {}
    cons_ref = lv_reference.get('conservation') or {}
    target = ref.get('target') or {}
    tkey = target.get('gene_key') or gene_key
    plot_keys = set(ref.get('plot_genes') or [tkey])
    plot_start = int(ref.get('plot_start', ref.get('start', 0)))
    plot_end = int(ref.get('plot_end', ref.get('end', 1)))
    region_start = int(ref.get('start', 0))
    genes = [g for g in (ref.get('genes') or []) if g.get('gene_key') in plot_keys and g.get('end', 0) > plot_start and g.get('start', 1) < plot_end]
    tracks = list(tracks)
    if query_order:
        idx = {q: i for i, q in enumerate(query_order)}
        tracks.sort(key=lambda t: idx.get(t.get('label'), 999))
    window = int(cons_ref.get('window', 100) or 100)
    threshold = float(cons_ref.get('threshold', 70.0) or 70.0)
    labels = [str(t.get('label', t.get('species', 'query'))) for t in tracks]
    from .figure_style import wrap_text
    left = max(.21, min(.30, max([fig_utils.measure_text_frac(s, FS_TRACK) for s in labels] + [.10]) + .10))
    width = .955 - left
    header_h = .55; title_h = .21
    model_h = .55 + .14 * _model_labels(genes, plot_start, plot_end, width * FIG_WIDTH_IN, FS_SMALL)[1]
    rows = []
    for label, tr in zip(labels, tracks):
        name = wrap_text(label, (left - .10) * FIG_WIDTH_IN, FS_TRACK)
        status = wrap_text(tr['validation_name'], (left - .10) * FIG_WIDTH_IN, FS_SMALL) if tr.get('validation_name') else []
        text_h = .13 * len(name) + .12 * len(status)
        height = max(.76 if tr.get('profile_file') else .43, text_h + .18)
        rows.append((name, status, text_h, height))
    total_h = header_h + title_h + model_h + .34 + sum(row[-1] for row in rows) + .79
    fig_w = FIG_WIDTH_IN
    rc = {'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'font.family': FONT_FAMILY,
          'font.size': FS_BODY, 'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'hatch.linewidth': 0.5}
    with mpl.rc_context(rc):
        fig = plt.figure(figsize=(fig_w, total_h), dpi=300)
        fig.patch.set_facecolor('white')
        fig.text(0.035, yf(total_h, 0.12), gene_key, fontsize=FS_TITLE, fontstyle='italic', color=C_TEXT, va='top', ha='left')
        fig.text(0.955, yf(total_h, 0.15), 'Multi-species local conservation', fontsize=FS_SECTION, color=C_TEXT, va='top', ha='right')
        sub = '%d queries  ·  reference %s  ·  window %d bp, step %d bp, threshold %.0f%%' % (
            len(tracks), _species_display(ref_species), window, int(cons_ref.get('step', 5) or 5), threshold)
        fig.text(0.035, yf(total_h, 0.35), sub, fontsize=FS_SMALL, color=C_SECONDARY, va='top', ha='left')
        y = header_h
        fig.text(0.035, yf(total_h, y + 0.10), 'a', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
        fig.text(0.075, yf(total_h, y + 0.10), 'Reference locus', fontsize=FS_SECTION, color=C_TEXT, va='center')
        fig.text(0.955, yf(total_h, y + 0.10), '%s   %s (%s)' % (
            _species_display(ref_species), ref.get('chrom', ''), target.get('strand', '+')),
            fontsize=FS_SMALL, color=C_SECONDARY, va='center', ha='right')
        y += title_h
        axm = fig.add_axes([left, yf(total_h, y + model_h), width, model_h / total_h])
        _draw_locus_models(fig, axm, genes, target, plot_start, plot_end, label_y=0.0, show_scale=True)
        y += model_h + 0.05
        fig.text(0.035, yf(total_h, y + 0.10), 'b', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
        fig.text(0.075, yf(total_h, y + 0.10), METRIC_LABELS['score'], fontsize=FS_SECTION, color=C_TEXT, va='center')
        y += .29
        legend_info = {'has_cds': False, 'has_utr': False}
        for ti, tr in enumerate(tracks):
            label = str(tr.get('label', tr.get('species', 'query')))
            name, status, text_h, track_h = rows[ti]
            ax = fig.add_axes([left, yf(total_h, y + track_h - .13), width, (track_h - .16) / total_h])
            pf = tr.get('profile_file')
            lv = tr.get('lv') or {}
            tr_ref = lv.get('reference') or ref
            tr_cons = lv.get('conservation') or cons_ref
            tr_target = tr_ref.get('target') or {}
            if tr_target and target and (tr_target.get('start'), tr_target.get('end')) != (target.get('start'), target.get('end')):
                raise ValueError('track reference target interval differs: ' + label)
            if tr_ref.get('chrom') and ref.get('chrom') and tr_ref['chrom'] != ref['chrom']:
                raise ValueError('track reference chromosome differs: ' + label)
            if pf and tr_cons.get('step') != cons_ref.get('step'):
                raise ValueError('track conservation step differs: ' + label)
            if float(tr_cons.get('threshold', threshold)) != threshold or int(tr_cons.get('window', window)) != window:
                raise ValueError('track conservation parameters differ: ' + label)
            if pf and os.path.isfile(pf):
                try:
                    with np.load(pf, allow_pickle=False) as data:
                        x = data['x'].astype(np.float64)
                        score = data['score'].astype(np.float64)
                        coverage = data['coverage'].astype(np.float64) if 'coverage' in data else np.full_like(score, np.nan)
                    x_abs = x + int(tr_ref.get('start', region_start))
                    keep = (x_abs + window >= plot_start) & (x_abs <= plot_end)
                    lv = tr.get('lv') or {}
                    asm = lv.get('assembly') or {}
                    gaps = []
                    for gr in (asm.get('gap_ref_ranges') or []):
                        try:
                            gaps.append((float(gr[0]), float(gr[1])))
                        except Exception:
                            pass
                    info = _draw_conservation_ax(ax, x_abs[keep], score[keep], coverage[keep], window,
                                                 plot_start, plot_end, genes, target, lv, threshold=threshold,
                                                 gap_ranges=gaps, show_ylabel=False,
                                                 show_xlabel=(ti == len(tracks) - 1),
                                                 show_xticks=(ti == len(tracks) - 1),
                                                 plot_width_in=width * fig_w)
                    legend_info['has_target'] = legend_info.get('has_target') or info.get('has_target')
                    legend_info['fill_alpha'] = info['fill_alpha']
                    legend_info['has_cds'] = legend_info['has_cds'] or info.get('has_cds')
                    legend_info['has_utr'] = legend_info['has_utr'] or info.get('has_utr')
                    legend_info['has_low'] = legend_info.get('has_low') or info.get('has_low')
                    legend_info['has_noaln'] = legend_info.get('has_noaln') or info.get('has_noaln')
                    legend_info['has_gap'] = legend_info.get('has_gap') or info.get('has_gap')
                    legend_info['has_non'] = legend_info.get('has_non') or info.get('has_non')
                    legend_info['has_unknown'] = legend_info.get('has_unknown') or info.get('has_unknown')
                except Exception:
                    ax.axis('off'); ax.text(0.5, 0.5, 'profile unavailable', ha='center', va='center', transform=ax.transAxes, color=C_MUTED, fontsize=FS_SMALL)
            else:
                ax.set_xlim(plot_start, plot_end); ax.set_ylim(50, 100); ax.axis('off')
                ax.text(0.5, 0.5, 'unavailable (no orthologous query interval)', ha='center', va='center',
                        transform=ax.transAxes, color=C_MUTED, fontsize=FS_SMALL)
            if ti == len(tracks) - 1 and not ax.axison:
                ax.set_axis_on()
                ax.set_yticks([])
                for sp in ('left', 'right', 'top'):
                    ax.spines[sp].set_visible(False)
                relative = plot_end - plot_start < 500000
                fig_utils.format_genomic_axis(ax, plot_start, plot_end, relative=relative,
                    label='Reference position (kb)' if relative else 'Reference position (Mb)')
            label_top = y + (track_h - text_h) / 2 - .04
            fig.text(.035, yf(total_h, label_top), '\n'.join(name), fontsize=FS_TRACK,
                     color=C_TEXT, va='top', linespacing=1.2)
            if status:
                fig.text(.035, yf(total_h, label_top + .13 * len(name)), '\n'.join(status),
                         fontsize=FS_SMALL, color=C_SECONDARY, va='top')
            y += track_h
        y += .33
        _report_legend(fig, legend_info, y + .04, threshold)
        stem = stem or ('multi_%s_vista' % re.sub(r'[^A-Za-z0-9_.-]+', '_', str(gene_key)))
        base = os.path.join(fdir, stem)
        created = []
        try:
            from .figure_style import save_figure, source_note
            source_note(fig, lv_reference)
            created.extend(save_figure(fig, base, '%s multi-species conservation' % gene_key))
        finally:
            plt.close(fig)
        return created


# =====================================================================
# v3.5 publication / classic VISTA style (compact paper figure)
# =====================================================================
PUB_STYLE = {
    'exon': '#2766A2', 'non_exon': '#DA7861', 'curve': '#183D56',
    'no_alignment': '#A9BACA', 'assembly_gap': '#485968', 'low': '#D8AF60',
    'target_line': '#A86340', 'threshold_line': '#839CB1',
    'curve_width': 0.20, 'fill_alpha': 0.93, 'target': '#FAECD8', 'unknown': '#E5E8EB',
    'font_size': 7.0, 'gene_font_size': 8.0,
    'ymin': 50.0, 'ymax': 100.0, 'threshold': 70.0,
}
JOURNAL = dict(PUB_STYLE, exon='#316CB2', non_exon='#D95E77', curve='#36414B',
               threshold_line='#9B9FA4', target_line='#8D949B', low='#B8A881',
               no_alignment='#C0CBD2', assembly_gap='#78848E', unknown='#E9E9E9')
CLASSIC_COLORS = {'exon': '#6667B2', 'non_exon': '#E56C7B'}


def _fill_publication_peaks(ax, xs, ys, is_exon, thr, colors, alpha,
                            exon_intervals=None, baseline=50.0):
    """Threshold-select peaks, then fill to display baseline at exact feature cuts.

    Interpolation is restricted to adjacent samples in one validated data block.
    It locates threshold/annotation crossings; it never bridges absent data.
    """
    xs = np.asarray(xs, dtype=float); ys = np.asarray(ys, dtype=float)
    if len(xs) < 2:
        return
    cuts = list(xs)
    for i in np.flatnonzero((ys[:-1] < thr) != (ys[1:] < thr)):
        cuts.append(xs[i] + (thr - ys[i]) * (xs[i + 1] - xs[i]) / (ys[i + 1] - ys[i]))
    intervals = exon_intervals
    if intervals is None:
        # Compatibility for callers with only per-sample feature classes.
        intervals = []
        for a, b in _segments(np.asarray(is_exon, dtype=bool)):
            intervals.append((xs[a], xs[b] if b < len(xs) else xs[-1]))
    for s, e in intervals:
        if xs[0] < s < xs[-1]: cuts.append(float(s))
        if xs[0] < e < xs[-1]: cuts.append(float(e))
    px = np.unique(cuts); py = np.interp(px, xs, ys)
    mid = (px[:-1] + px[1:]) / 2.
    high = (py[:-1] + py[1:]) / 2. >= thr
    exon = np.zeros(len(mid), dtype=bool)
    for s, e in intervals:
        exon |= (mid >= s) & (mid < e)
    i = 0
    while i < len(mid):
        if not high[i]:
            i += 1
            continue
        j = i + 1
        while j < len(mid) and high[j] and exon[j] == exon[i]:
            j += 1
        ax.fill_between(px[i:j + 1], baseline, py[i:j + 1],
                        color=colors['exon'] if exon[i] else colors['non'],
                        linewidth=0, alpha=alpha, zorder=2)
        i = j


def _fill_threshold(style, threshold):
    return 50.0 if style == 'classic' else float(threshold)


def _draw_pub_track(ax, xc, score, coverage, window, x0, x1, genes, target,
                    threshold=70.0, gap_ranges=None, style='publication',
                    show_xticks=False, show_xlabel=False, sample_step=None, fill_alpha=None, ymin=50., filtered=False):
    from . import fig_utils
    from matplotlib.patches import Rectangle
    xc = np.asarray(xc, dtype=float); score = np.asarray(score, dtype=float)
    coverage = np.asarray(coverage, dtype=float)
    if xc.ndim != 1 or score.shape != xc.shape or coverage.shape != xc.shape:
        raise ValueError('x, score and coverage must be equal-length 1D arrays')
    if np.any(~np.isfinite(xc)) or np.any(np.diff(xc) <= 0):
        raise ValueError('profile coordinates must be finite and strictly increasing')
    diffs = np.diff(xc)
    if style == 'journal' and (sample_step is None or not np.isfinite(sample_step) or sample_step <= 0):
        raise ValueError('journal tracks require a positive saved sampling step')
    step = float(sample_step or (np.median(diffs) if len(diffs) else window))
    if step <= 0: raise ValueError('profile step must be positive')
    # A status cell spans half a step on each side. Curves use only centers
    # inside the viewport, even if an outside cell contributes to the strip.
    keep = (xc + step / 2. > x0) & (xc - step / 2. < x1)
    xs = xc[keep]; ys = score[keep]; cov = coverage[keep]
    gaps = sorted((max(x0, float(g[0])), min(x1, float(g[1]))) for g in (gap_ranges or [])
                  if float(g[1]) > x0 and float(g[0]) < x1 and float(g[1]) > float(g[0]))
    gapmask = np.zeros(len(xs), dtype=bool)
    for gs, ge in gaps: gapmask |= (xs >= gs) & (xs < ge)
    valid = np.isfinite(ys) & np.isfinite(cov) & (cov > 0) & (~gapmask)
    # locus._profile_from_dense emits NaN score with zero coverage for all-N reference windows.
    noaln = np.isfinite(ys) & (cov == 0) & (~gapmask)
    unknown = (~valid) & (~noaln) & (~gapmask)
    low = valid & (ys < threshold)
    intervals = sorted((float(s), float(e)) for g in genes for s, e in (g.get('exons') or []) if e > s)
    journal = style == 'journal'
    ink = JOURNAL if journal else PUB_STYLE
    if filtered: ink = dict(ink,unknown='#A69ABB')
    colors = CLASSIC_COLORS if style == 'classic' else ink
    fill_thr = _fill_threshold(style, threshold)
    blocks = []
    visible = (xs >= x0) & (xs <= x1)
    for a, b in _segments(valid & visible):
        cuts = [a]
        for i in range(a + 1, b):
            crosses_gap = any(xs[i - 1] < ge and xs[i] > gs for gs, ge in gaps)
            if xs[i] - xs[i - 1] > step or crosses_gap: cuts.append(i)
        cuts.append(b)
        blocks.extend(zip(cuts[:-1], cuts[1:]))
    lw = _vista_curve_width(x1 - x0, ax.get_position().width * FIG_WIDTH_IN * 25.4, window)
    if fill_alpha is None:
        dense = np.count_nonzero(visible & valid & (ys >= fill_thr)) > .55 * visible.sum()
        fill_alpha = .57 if dense and style != 'classic' else PUB_STYLE['fill_alpha']
    has_target = False
    if journal:
        lw = max(.14, min(.32, lw))
        ax.set_facecolor('white')
    elif style != 'classic':
        lw = max(.22, min(.68, lw * 1.8))
        ax.set_facecolor('#F7FAFC')
        ts, te = target.get('start'), target.get('end')
        if ts is not None and te is not None and te > x0 and ts < x1:
            ax.axvspan(max(ts, x0), min(te, x1), facecolor=PUB_STYLE['target'], lw=0, zorder=0)
            has_target = True
    for a, b in blocks:
        ax.plot(xs[a:b], ys[a:b], color=ink['curve'], linewidth=lw,
                marker='o' if b - a == 1 else 'None', markersize=1.5, markeredgewidth=0,
                alpha=.92, solid_capstyle='butt', zorder=4)
        _fill_publication_peaks(ax, xs[a:b], ys[a:b], np.zeros(b - a, bool), fill_thr,
                                {'exon': colors['exon'], 'non': colors['non_exon']},
                                fill_alpha,
                                exon_intervals=intervals, baseline=ymin)
    if style != 'classic':
        ax.axhline(threshold, color=ink['threshold_line'], ls=(0, (2, 3) if journal else (3, 3)), lw=.35 if journal else .42, zorder=2.5, alpha=.8)
    for xv in (target.get('start'), target.get('end')):
        if xv is not None and x0 <= xv <= x1:
            ax.axvline(xv, color=ink['target_line'], ls=(0, (1.5, 2.3)), lw=.35 if journal else .5, zorder=3)
    # Physical points below the baseline, independent of the track height.
    height_pt = ax.get_position().height * ax.figure.get_figheight() * 72.
    def strip(start, end, color, hatch=None):
        # Subtract precisely mapped gaps from the sampled status intervals.
        parts = [(max(x0, start), min(x1, end))]
        if not hatch:
            for gs, ge in gaps:
                parts = [(u, v) for a, b in parts for u, v in
                         ((a, min(b, gs)), (max(a, ge), b)) if v > u]
        for a, b in parts:
            if b > a:
                ax.add_patch(Rectangle((a, -4. / height_pt), b - a, 2.2 / height_pt,
                    transform=ax.get_xaxis_transform(), facecolor='none' if hatch else color,
                    edgecolor=color if hatch else 'none', hatch=hatch,
                    lw=.25 if hatch and journal else 0., clip_on=False, zorder=5))
        return any(b > a for a, b in parts)
    shown = set()
    for key, mask in [('low', low), ('no_alignment', noaln), ('unknown', unknown)]:
        if style == 'classic' and key == 'low': continue
        for a, b in _segments(mask):
            cuts = [a] + [i for i in range(a + 1, b) if xs[i] - xs[i - 1] > step] + [b]
            for u, v in zip(cuts[:-1], cuts[1:]):
                if strip(xs[u] - step / 2., xs[v - 1] + step / 2., ink[key]):
                    shown.add(key)
    # Only portions left after subtracting mapped gaps count as unknown.
    holes = [(x0, x1)] if not len(xs) else [(x0, xs[0] - step/2), (xs[-1] + step/2, x1)]
    for i in np.flatnonzero(np.diff(xs) > step):
        holes.append((xs[i] + step/2, xs[i+1] - step/2))
    for a, b in holes:
        if b > a and strip(a, b, ink['unknown']):
            shown.add('unknown')
    for gs, ge in gaps: strip(gs, ge, ink['assembly_gap'], '////')
    ax.set_xlim(x0, x1); ax.set_ylim(ymin, 100)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'):
        ax.spines[sp].set_color('#66717B'); ax.spines[sp].set_linewidth(.45)
    ticks = [50, 60, 70, 80, 90, 100] if style == 'classic' else [50, threshold, 100]
    if journal:
        ticks = [ymin, 100] + ([threshold] if ymin + 8 <= threshold <= 92 else [])
        if ymin == 0 and abs(threshold-50) >= 15: ticks.append(50)
    ticks = sorted(set(v for v in ticks if ymin <= v <= 100))
    ax.set_yticks(ticks); ax.set_yticklabels(['%g' % v for v in ticks], fontsize=6.2, color=C_MUTED)
    ax.tick_params(axis='y', length=2., width=.4, pad=2., colors=C_MUTED)
    if show_xticks:
        fig_utils.format_genomic_axis(ax, x0, x1, relative=(x1 - x0 < 500000),
            label=('Reference position (kb)' if x1 - x0 < 500000 else 'Reference position (Mb)'))
        ax.tick_params(axis='x', pad=5.5)
        if not show_xlabel: ax.set_xlabel('')
    else:
        ax.set_xticks([])
    # Exact narrow feature segments can occur between samples, so inspect fill colors.
    from matplotlib.colors import to_rgba
    filled = [c.get_facecolor()[0, :3] for c in ax.collections if len(c.get_facecolor())]
    return {'has_exon': any(np.allclose(c, to_rgba(colors['exon'])[:3]) for c in filled),
            'has_non': any(np.allclose(c, to_rgba(colors['non_exon'])[:3]) for c in filled),
            'has_low': 'low' in shown, 'has_noaln': 'no_alignment' in shown,
            'has_gap': bool(gaps), 'has_unknown': 'unknown' in shown,
            'has_target': has_target, 'fill_alpha': fill_alpha}


def _profile(track, ref, cons):
    """Load each track on its own reference origin, after checking comparability."""
    label = track.get('label', 'query')
    lv = track.get('lv') or {}
    tr = lv.get('reference') or ref
    c = lv.get('conservation') or cons
    pf = track.get('profile_file')
    if not pf or not os.path.isfile(pf):
        return None
    if tr.get('chrom') and ref.get('chrom') and tr['chrom'] != ref['chrom']:
        raise ValueError('track reference chromosome differs: ' + label)
    if tr.get('target') and ref.get('target') and any(
            tr['target'].get(k) != ref['target'].get(k) for k in ('start', 'end')):
        raise ValueError('track reference target interval differs: ' + label)
    for field, default in [('step', None), ('window', 100), ('threshold', 70.)]:
        if c.get(field, default) != cons.get(field, default):
            raise ValueError('track conservation %s differs: %s' % (field, label))
    with np.load(pf, allow_pickle=False) as data:
        xc = data['x'].astype(float) + int(tr.get('start', 0)) + int(c.get('window', 100)) / 2.
        score = data['score'].astype(float)
        cov = data['coverage'].astype(float) if 'coverage' in data else np.full_like(score, np.nan)
    return xc, score, cov, (lv.get('assembly') or {}).get('gap_ref_ranges') or []


def _focus_views(profile, target, lo, hi, window, step, threshold, report):
    """Describe center counts and pick annotation-only views, never resample scores."""
    ts, te = target.get('start'), target.get('end')
    if profile is None or ts is None or te is None or not lo <= ts < te <= hi:
        return '', []
    x, score, cov, gaps = profile
    in_plot = (x >= lo) & (x <= hi)
    inside = (x >= ts) & (x < te)
    known = np.isfinite(score) & np.isfinite(cov) & (cov >= 0)
    for a, b in gaps:
        known &= ~((x >= a) & (x < b))
    aligned = known & (cov > 0)
    high = in_plot & aligned & (score >= threshold)
    centers = x[inside]
    complete = (len(centers) and step and np.all(known[inside]) and
                centers[0] - ts < step and te - centers[-1] <= step and
                np.all(np.diff(centers) <= step) and
                not any(a < te and b > ts and b > a for a, b in gaps))
    summary = ('{:,} / {:,} target windows aligned'.format(int(aligned[inside].sum()), len(centers))
               if complete else 'Target sampling incomplete')
    details = []
    if not step or not np.any(in_plot):
        return summary, details
    # Same physical and genomic width on both sides. Select the most threshold-
    # passing centers per interval, resolving ties by distance to the target.
    width = int(max(40 * window, 40 * step))
    if hi - lo >= 8 * width and 0 < high.sum() <= .08 * in_plot.sum():
        for name, a, b in [('Left flank', lo, ts), ('Right flank', te, hi)]:
            pos = x[high & (x >= a) & (x < b)]
            if b - a < width or len(pos) < 2:
                continue
            ends = np.searchsorted(pos, pos + width * .9, side='right')
            counts = ends - np.arange(len(pos))
            best = np.flatnonzero(counts == counts.max())
            i = best[-1] if a == lo else best[0]
            if counts[i] < 2:
                continue
            mid = (pos[i] + pos[ends[i] - 1]) / 2
            start = max(a, min(b - width, int(round(mid - width/2))))
            details.append((name, start, start + width))
    elif report and high.sum() > .55 * in_plot.sum():
        # A short internal interval of zero coverage can disappear at page scale.
        # Only select sampled runs with mapped sequence on both sides.
        runs = [(i, j) for i, j in _segments(inside & known & (cov == 0))
                if i and j < len(x) and aligned[i-1] and aligned[j]
                and np.all(np.diff(x[i-1:j+1]) <= step)
                and not any(a < x[j] and b > x[i-1] for a, b in gaps)]
        if runs:
            i, j = max(runs, key=lambda pair: pair[1] - pair[0])
            width = int(max(10 * window, 6 * (x[j-1] - x[i] + step)))
            if width < (hi - lo) / 3:
                start = max(lo, min(hi - width, int((x[i] + x[j-1] - width)/2)))
                details.append(('Local alignment break', start, start + width))
    return summary, details


def _draw_pub_reference(ax, genes, target, x0, x1):
    from .figure2 import _draw_gene_model
    ax.set_xlim(x0, x1)
    ax.axis('off')
    width_in = ax.get_position().width * ax.figure.get_figwidth()
    labels, level = _model_labels(genes, x0, x1, width_in, 7.)
    for cx, row, key, g in labels:
        selected = g.get('is_target') or key == target.get('gene_key')
        ink = '#A24826' if selected else '#28495F'
        _draw_gene_model(ax, g.get('exons') or [(g['start'], g['end'])], g.get('cds') or [],
                         x0, x1, g.get('strand', '+'), fill=ink, edge=ink,
                         utr_fill='white', utr_edge=ink, cds_h=.155, utr_h=.09, lw=.45)
        ax.text(cx, .28 + .47 * row, key, fontsize=7., style='italic', color=ink,
                ha='center', va='bottom', fontweight='bold' if selected else 'normal')
    ax.set_ylim(-.31, .82 + .47 * level)


def _vista_plate(plt, ref_species, gene_key, lv, tracks, style, qc=False):
    """One layout engine for VISTA overview, stored zoom and local details."""
    if style in ('journal', 'journal-full'):
        from .journal import plate
        return plate(plt, ref_species, gene_key, lv, tracks, qc, full=style == 'journal-full')
    from .figure_style import measure_text, wrap_text
    from .figure2 import SPECIES_DISPLAY
    from .fig_utils import format_genomic_axis
    from matplotlib.lines import Line2D
    ref, c = lv.get('reference') or {}, lv.get('conservation') or {}
    target = ref.get('target') or {}
    lo = int(ref.get('plot_start', ref.get('start', 0)))
    hi = int(ref.get('plot_end', ref.get('end', 1)))
    if hi <= lo:
        raise ValueError('reference plot interval must have positive length')
    keys = set(ref.get('plot_genes') or [target.get('gene_key') or gene_key])
    genes = [g for g in ref.get('genes', []) if g.get('gene_key') in keys]
    window, step, threshold = int(c.get('window', 100)), c.get('step'), float(c.get('threshold', 70.))
    profiles = [_profile(t, ref, c) for t in tracks]
    names = [str(t.get('label', t.get('species', 'query'))) for t in tracks]
    report = style == 'report'
    note, focus = '', []
    if len(tracks) == 1 and style != 'classic':
        note, focus = _focus_views(profiles[0], target, lo, hi, window, step, threshold, report)
    # Keep full horizontal extent on single-query plates. The query name moves
    # to the heading, freeing the left margin for genomic signal.
    multiple = len(names) > 1
    left = .085 if not multiple else max(.19, min(.30, max(measure_text(n, 7.) for n in names) / FIG_WIDTH_IN + .095))
    width = .957 - left
    label_lines = [wrap_text(n, (left - .083) * FIG_WIDTH_IN, 7.) if multiple else [] for n in names]
    row_h = max(.68 if multiple else .77, .14 * max(map(len, label_lines)) + .10)
    query = '%d queries' % len(names) if multiple else names[0]
    heading = wrap_text(query, FIG_WIDTH_IN * .52, 8.)
    title = wrap_text(str(gene_key), .28 * FIG_WIDTH_IN, 12.)
    header = .57 + .19 * (max(len(heading), len(title)) - 1)
    sections = [[('Regional overview', lo, hi)]]
    if report and not multiple:
        za, zb = int(ref.get('zoom_start', lo)), int(ref.get('zoom_end', hi))
        if 0 < zb - za < .95 * (hi - lo):
            sections.append([('Target locus', za, zb)])
    if focus:
        sections.append(focus)
    panels = []
    top = header + .06
    for views in sections:
        split = len(views) == 2
        w = (width - .071) / 2 if split else width
        depth = max(_model_labels(genes, a, b, w * FIG_WIDTH_IN, 7.)[1] for _, a, b in views)
        model_h = .36 + .16 * depth
        for i, (name, a, b) in enumerate(views):
            panels.append((top, left + i*(w + .071), w, model_h, name, a, b))
        top += .20 + model_h + row_h * len(tracks) + .21 * (len(tracks)-1) + .42
    footer = top
    source = c.get('source_label') or 'Projection exons + minimap2 (%s)' % (c.get('alignment_mode') or 'fast')
    source += '  ·  colored peaks ≥%g%%  ·  display baseline 50%%' % _fill_threshold(style, threshold)
    if style == 'classic':
        source += '  ·  analysis threshold %g%%' % threshold
    lines = wrap_text(source, FIG_WIDTH_IN * .925, 6.2)
    height = footer + .71 + .12 * len(lines)
    fig = plt.figure(figsize=(FIG_WIDTH_IN, height), dpi=180)
    def text(x, y, value, size=7., color=C_TEXT, **kw):
        return fig.text(x, 1-y/height, value, va='top', fontsize=size, color=color, **kw)
    def rule(y):
        fig.add_artist(Line2D([.035, .965], [1-y/height]*2, color='#C8D4DD', lw=.55,
                              transform=fig.transFigure))
    text(.035, .115, '\n'.join(title), 12., '#16384C', style='italic', fontweight='bold')
    text(.965, .155, '\n'.join(heading), 8., '#234C61', ha='right', fontweight='bold',
         style='italic' if query.lower() in SPECIES_DISPLAY else 'normal')
    text(.035, header-.19, '%s   ·   %s' % (_species_display(ref_species), ref.get('chrom', '')), 6.8, C_SECONDARY)
    setting = '%d bp window' % window + ('   /   %g bp step' % step if step else '')
    text(.965, header-.19, ('QC   ·   ' if qc else '') + setting, 6.8, C_SECONDARY, ha='right')
    rule(header)
    flags = {'fill_alpha': .70 if multiple and style != 'classic' else None}
    for index, (y, x, w, mh, name, a, b) in enumerate(panels):
        split = w < width * .8
        letter = chr(65 + index)
        accent = '#147472' if name.startswith('Left') else '#684C89' if name.startswith('Right') else '#264F69'
        text(x-.043, y+.008, letter, 8.3, accent, fontweight='bold')
        text(x, y+.014, name, 7.6, accent, fontweight='bold')
        location = '{:,}–{:,}'.format(a, b)
        text(x+w, y+.024, location, 6.2, C_MUTED, ha='right')
        y += .20
        model = fig.add_axes([x, 1-(y+mh)/height, w, mh/height])
        displayed = [g for g in genes if g.get('end', 0) > a and g.get('start', 0) < b]
        _draw_pub_reference(model, displayed, target, a, b)
        y += mh
        for i, (profile, label) in enumerate(zip(profiles, label_lines)):
            ax = fig.add_axes([x, 1-(y+row_h)/height, w, row_h/height])
            last = i == len(tracks)-1
            if multiple:
                text(.035, y + row_h/2 - .067*len(label), '\n'.join(label), 7.,
                     style='italic' if names[i].lower() in SPECIES_DISPLAY else 'normal')
            if profile is None:
                ax.set_xlim(a, b); ax.set_ylim(50, 100); ax.set_yticks([]); ax.set_xticks([])
                for side in ('top', 'left', 'right'): ax.spines[side].set_visible(False)
                ax.text(.5, .5, 'No usable conservation profile', transform=ax.transAxes,
                        color=C_MUTED, ha='center', va='center')
                if last:
                    format_genomic_axis(ax, a, b, relative=b-a < 500000, label='')
            else:
                xc, score, cov, gaps = profile
                info = _draw_pub_track(ax, xc, score, cov, window, a, b, displayed, target,
                    threshold=threshold, gap_ranges=gaps, style=style, show_xticks=last,
                    sample_step=step, fill_alpha=flags['fill_alpha'])
                for k, val in info.items(): flags[k] = flags.get(k, False) or val
            if last:
                # Use a common origin across overview, zoom and details.
                from matplotlib.ticker import MaxNLocator, FuncFormatter
                unit = 1000. if hi-lo < 500000 else 1e6
                ticks = MaxNLocator(nbins=4 if split else 7, steps=[1, 2, 2.5, 5, 10]).tick_values(a-lo, b-lo)
                ax.set_xticks([lo + tick for tick in ticks if a <= lo + tick <= b])
                ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: ('%.6f' % ((v-lo)/unit)).rstrip('0').rstrip('.')))
                ax.tick_params(axis='x', length=0, pad=6.2, labelsize=6.4)
            if index == 0:
                for n, (side, u, v) in enumerate(focus):
                    color = '#147472' if side.startswith('Left') else '#684C89' if side.startswith('Right') else '#264F69'
                    # The thin brackets map the exact interval to the overview.
                    ax.plot([u,u,v,v],[1.015,1.055,1.055,1.015], transform=ax.get_xaxis_transform(),
                            lw=.9, color=color, clip_on=False, zorder=6)
            y += row_h + .21
    rule(footer-.08)
    text(.035, footer, METRIC_LABELS['score'], 6.5, '#264F69', fontweight='bold')
    if note:
        text(.965, footer, note, 6.5, '#904724', ha='right', fontweight='bold')
    unit_name = 'kb' if hi-lo < 500000 else 'Mb'
    text(.035, footer+.155, 'Reference offset (%s) from %s' % (unit_name, _format_coord(lo)), 6.3, C_SECONDARY)
    if focus:
        text(.965, footer+.155, 'Brackets mark detail intervals', 6.3, C_SECONDARY, ha='right')
    caption_y = _report_legend(fig, flags, footer+.315, threshold, style)
    text(.035, caption_y, '\n'.join(lines), 6.2, C_MUTED)
    return fig


def draw_publication_vista(outdir, ref_species, gene_key, lv_reference, tracks,
                           stem, style='publication'):
    from .figure_style import RC, save_figure
    import matplotlib as mpl
    tracks = list(tracks)
    if not tracks:
        return []
    plt = _mpl()[0]
    with mpl.rc_context(RC):
        fig = _vista_plate(plt, ref_species, gene_key, lv_reference, tracks, style, stem.endswith('_qc'))
        try:
            return save_figure(fig, os.path.join(outdir, 'figures', stem), '%s conservation (%s)' % (gene_key, style))
        finally:
            plt.close(fig)


def create_vista_figures(outdir, j, style='publication'):
    if style == 'report':
        return _create_vista_figures_report(outdir, j)
    plt, Rectangle, FancyBboxPatch, PdfPages, Line2D = _mpl()
    import traceback
    fdir = os.path.join(outdir, 'figures'); os.makedirs(fdir, exist_ok=True)
    qname = str(j.get('query_name') or 'query')
    def safe(v):
        v = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(v)).strip('._')
        return v or 'gene'
    created = []
    for gene in (j.get('genes') or []):
        lv = gene.get('locus_validation') or {}
        if not (lv.get('conservation') or {}).get('profile_file'):
            continue
        gkey = gene.get('gene_key', 'gene')
        pf = (lv.get('conservation') or {}).get('profile_file')
        try:
            files = draw_publication_vista(
                outdir, str(j.get('ref_species') or 'reference'), gkey, lv,
                [{'label': qname, 'profile_file': pf, 'lv': lv}],
                '%s_%s_vista' % (safe(qname), safe(gkey)), style=style)
            created.extend(files)
        except Exception as exc:
            sys.stderr.write('[vista-pub] failed for %s: %s\n' % (gkey, exc))
            traceback.print_exc(file=sys.stderr)
    return created


def create_multi_vista_figure(outdir, ref_species, gene_key, lv_reference, tracks,
                              query_order=None, stem=None, style='publication'):
    if style == 'report':
        return _create_multi_vista_report(outdir, ref_species, gene_key, lv_reference, tracks,
                                          query_order=query_order, stem=stem)
    tracks = list(tracks)
    if query_order:
        idx = {q: i for i, q in enumerate(query_order)}
        tracks.sort(key=lambda t: idx.get(t.get('label'), 999))
    stem = stem or ('multi_%s_vista' % re.sub(r'[^A-Za-z0-9_.-]+', '_', str(gene_key)))
    return draw_publication_vista(outdir, ref_species, gene_key, lv_reference, tracks, stem, style=style)


def _report_legend(fig, flags, y, threshold, style='report'):
    from .figure_style import figure_legend
    from matplotlib.patches import Patch
    handles = []
    ink = JOURNAL if style == 'journal' else PUB_STYLE
    palette = CLASSIC_COLORS if style == 'classic' else ink
    if flags.get('has_dust'):
        label = 'Mask-sensitive' if flags.get('paper') else 'sdust-sensitive'
        handles.append(Patch(facecolor='#8C62A3',edgecolor='none',label=label))
    if flags.get('has_filtered'):
        handles.append(Patch(facecolor='#A69ABB',edgecolor='none',label='Excluded by sdust'))
    for flag, color, label in [('has_exon', palette['exon'], 'Exonic'),
                               ('has_non', palette['non_exon'], 'Non-exonic'),
                               ('has_target', PUB_STYLE['target'], 'Target interval'),
                               ('has_low', ink['low'], 'Below %g%%' % threshold),
                               ('has_noaln', ink['no_alignment'], 'No alignment'),
                               ('has_unknown', ink['unknown'], 'Not sampled / unknown')]:
        if flags.get(flag) or (flag == 'has_exon' and flags.get('has_cds')) or (flag == 'has_non' and flags.get('has_cne')):
            alpha = flags.get('fill_alpha') if flag in ('has_exon', 'has_non') else None
            handles.append(Patch(facecolor=color, edgecolor='none', alpha=alpha, label=label))
    if flags.get('has_gap'):
        handles.append(Patch(facecolor='white', edgecolor=ink['assembly_gap'], hatch='////', label='Assembly gap'))
    if flags.get('paper'):
        return figure_legend(fig, handles, y, left=.018, right=.815, fontsize=6.6, row_step=.15)
    if style == 'journal' and handles:
        from .figure_style import measure_text
        width = sum(measure_text(h.get_label(), 6.8) + .31 for h in handles)
        if width < FIG_WIDTH_IN * .94:
            fig.legend(handles=handles, loc='upper center', ncol=len(handles), frameon=False,
                       bbox_to_anchor=(.5, 1-y/fig.get_figheight()), fontsize=6.8,
                       borderaxespad=0., borderpad=0., handlelength=1.55, handletextpad=.55,
                       columnspacing=1.7)
            return y+.18
    return figure_legend(fig, handles, y)
