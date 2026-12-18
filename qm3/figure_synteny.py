# -*- coding: utf-8 -*-
"""Compact microsynteny figures for Quickmap v3.5.3 (normalized or raw display)."""
import os
import re
import sys

from .figure2 import (C_TEXT, C_SECONDARY, C_MUTED, C_RULE,
                      _format_bp, _format_coord, _mpl, _nice_scale, _species_display, yf)
from .figure_style import (FIG_WIDTH_IN, FONT_FAMILY, FS_TITLE, FS_PANEL, FS_SECTION, FS_BODY,
                           FS_TRACK, FS_SMALL, FS_COORD, FS_LEGEND)

SYN_REF = '#365B7D'
SYN_QUERY = '#729BB6'
SYN_TARGET = '#B74941'
SYN_RIBBON = '#91B6CC'
SYN_REARR = '#B87623'
SYN_UNRES = '#A7ADB5'
SYN_GAP = '#C7CED6'


def _gene_arrow(ax, x0, x1, y, strand, color, height=0.075, lw=0.45, alpha=1.0):
    from matplotlib.patches import Polygon
    if x1 <= x0:
        x1 = x0 + 1e-6
    h = height / 2.0
    tip = min((x1 - x0) * 0.35, 0.012)
    if strand != '-':
        pts = [(x0, y - h), (x1 - tip, y - h), (x1, y), (x1 - tip, y + h), (x0, y + h)]
    else:
        pts = [(x1, y - h), (x0 + tip, y - h), (x0, y), (x0 + tip, y + h), (x1, y + h)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor='white', lw=lw, alpha=alpha, zorder=5))


def _ribbon_quad(ax, xr0, xr1, y_ref, xq0, xq1, y_qry, color, alpha=0.42, expected=False):
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    midy = 0.5 * (y_ref + y_qry)
    vertices = [(xr0, y_ref), (xr0, midy), (xq0, midy), (xq0, y_qry),
                (xq1, y_qry), (xq1, midy), (xr1, midy), (xr1, y_ref), (xr0, y_ref)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(vertices, codes), facecolor='none' if expected else color,
                           edgecolor=color, lw=0.55 if expected else 0.25,
                           linestyle=(0, (3, 2)) if expected else 'solid',
                           alpha=0.55 if expected else alpha,
                           zorder=2 if expected or color == SYN_REARR else 1))


def _wrap_measured(text, width_in, renderer, prop):
    """Wrap using the actual font, including italic/bold gene identifiers."""
    lines = []
    for paragraph in str(text).split('\n'):
        line = ''
        for word in paragraph.split():
            candidate = (line + ' ' + word).strip()
            if renderer.get_text_width_height_descent(candidate, prop, False)[0] / 72.0 <= width_in:
                line = candidate
                continue
            if line:
                lines.append(line)
            line = ''
            for char in word:
                if line and renderer.get_text_width_height_descent(line + char, prop, False)[0] / 72.0 > width_in:
                    lines.append(line)
                    line = ''
                line += char
        lines.append(line)
    return lines or ['']


def _label_layout(items, width_in, renderer):
    """Pack measured labels into lanes; positions remain tied to gene midpoints."""
    from matplotlib.font_manager import FontProperties
    lane_ends, lane_heights, placed = [], [], []
    for x0, x1, name, is_target, color in sorted(items, key=lambda z: (z[0] + z[1]) / 2.0):
        prop = FontProperties(family=FONT_FAMILY, size=FS_SMALL, style='italic',
                              weight='bold' if is_target else 'normal')
        lines = _wrap_measured(name, width_in - 0.04, renderer, prop)
        text_width = max(renderer.get_text_width_height_descent(line, prop, False)[0] for line in lines) / 72.0 + 0.035
        text_height = len(lines) * FS_SMALL / 72.0 * 1.3
        cx = min(max((x0 + x1) * width_in / 2.0, text_width / 2.0), width_in - text_width / 2.0)
        lane = 0
        while lane < len(lane_ends) and cx - text_width / 2.0 < lane_ends[lane]:
            lane += 1
        if lane == len(lane_ends):
            lane_ends.append(0.0)
            lane_heights.append(0.0)
        lane_ends[lane] = cx + text_width / 2.0 + 0.055
        lane_heights[lane] = max(lane_heights[lane], text_height)
        placed.append((cx / width_in, (x0 + x1) / 2.0, '\n'.join(lines), is_target, color, lane))
    offsets = [sum(lane_heights[:i]) + i * 0.035 for i in range(len(lane_heights))]
    return [(cx, anchor, name, target, color, offsets[lane])
            for cx, anchor, name, target, color, lane in placed], sum(lane_heights) + max(0, len(lane_heights) - 1) * 0.035


def _draw_synteny_figure(plt, PdfPages, j, gene, lv, layout='schematic', orientation='normalized'):
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.font_manager import FontProperties
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    from .figure_style import figure_legend, wrap_text

    gkey = str(gene.get('gene_key', '?'))
    qname = str(j.get('query_name', 'query'))
    ref_name = str(j.get('ref_species', 'reference'))
    ref = lv.get('reference') or {}
    syn = lv.get('synteny') or {}
    metrics = lv.get('metrics') or syn.get('metrics') or {}
    all_anchors = syn.get('anchors') or []
    if not all_anchors:
        return None
    anchors = list(all_anchors)
    qorient = str(metrics.get('query_orientation') or 'UNRESOLVED')
    use_norm = (orientation == 'normalized')
    expected = syn.get('expected_target_region')
    projected = (expected or {}).get('source') == 'target_projection'
    qreg = syn.get('query_context_region') or {}
    C_const = (int(qreg.get('start', 0)) + int(qreg.get('end', 0))) if qreg else 0
    target = ref.get('target') or {}
    target_key = target.get('gene_key') or gkey
    asm = lv.get('assembly') or {}
    query_gaps = asm.get('query_gaps') or []
    ref_genes = {g['gene_key']: g for g in (ref.get('genes') or [])}
    # Keep the synteny view readable: show the target and its immediate left/right
    # flanking genes only. Distal anchors are still used for validation metrics.
    target_geo = ref_genes.get(target_key) or target
    try:
        t_start = int(target_geo.get('start', 0) or 0)
    except (TypeError, ValueError):
        t_start = 0
    try:
        t_end = int(target_geo.get('end', t_start) or t_start)
    except (TypeError, ValueError):
        t_end = t_start
    anchor_names = {a.get('gene') for a in all_anchors}
    left_key = metrics.get('immediate_left')
    right_key = metrics.get('immediate_right')
    if left_key == target_key or left_key not in anchor_names:
        left_key = None
    if right_key == target_key or right_key not in anchor_names:
        right_key = None
    if not left_key or not right_key:
        def _anchor_bounds(a):
            g = ref_genes.get(a.get('gene')) or {}
            s = a.get('ref_start', g.get('start'))
            e = a.get('ref_end', g.get('end'))
            try:
                s = int(s)
            except (TypeError, ValueError):
                s = 0
            try:
                e = int(e)
            except (TypeError, ValueError):
                e = s
            return s, e
        candidates = [(a.get('gene'), _anchor_bounds(a)) for a in all_anchors
                      if a.get('gene') and a.get('gene') != target_key]
        if not left_key:
            left_c = [(k, b) for k, b in candidates if b[1] <= t_start or b[0] < t_start]
            if left_c:
                left_key = max(left_c, key=lambda x: x[1][1])[0]
        if not right_key:
            right_c = [(k, b) for k, b in candidates if b[0] >= t_end or b[1] > t_end]
            if right_c:
                right_key = min(right_c, key=lambda x: x[1][0])[0]
    visible_keys = {k for k in (left_key, right_key) if k and k != target_key}
    anchors = [a for a in all_anchors if a.get('gene') in visible_keys]
    ref_items = []
    for gk, g in ref_genes.items():
        if gk == target_key or any(a['gene'] == gk for a in anchors):
            ref_items.append({'key': gk, 'start': int(g['start']), 'end': int(g['end']),
                              'strand': g.get('strand', '+'), 'is_target': gk == target_key})
    ref_items.sort(key=lambda x: x['start'])
    for i, it in enumerate(ref_items):
        it['ref_slot'] = i
    q_items = []
    for a in anchors:
        if use_norm and 'norm_start0' in a:
            st = int(a['norm_start0']); en = int(a['norm_end0']); strand = a.get('norm_strand', '+')
        else:
            st = int(a['start0']); en = int(a['end0']); strand = a.get('strand', '+')
        # Discordance is an upstream normalized comparison, independent of display mode.
        q_items.append({'key': a['gene'], 'start': st, 'end': en, 'strand': strand,
                        'is_target': False, 'discordant': bool(a.get('discordant')),
                        'in_core': bool(a.get('in_core')), 'strand_consistent': bool(a.get('strand_consistent', True))})
    q_items.sort(key=lambda x: x['start'])
    target_q = None
    if expected and expected.get('chrom'):
        if use_norm and expected.get('norm_start') is not None:
            tst, ten = int(expected['norm_start']), int(expected['norm_end'])
        else:
            tst, ten = int(expected['start']), int(expected['end'])
        target_q = {'key': target_key if projected else '† ' + target_key, 'start': tst, 'end': ten,
                    'is_target': True, 'discordant': False}
        pos = 0
        while pos < len(q_items) and q_items[pos]['start'] < target_q['start']:
            pos += 1
        q_items.insert(pos, target_q)
    for i, it in enumerate(q_items):
        it['q_slot'] = i
    disp_gaps = []
    for gr in query_gaps:
        gs, ge = int(gr['start']), int(gr['end'])
        if use_norm and qorient == 'REVERSE' and C_const:
            disp_gaps.append({'start': C_const - ge, 'end': C_const - gs})
        else:
            disp_gaps.append({'start': gs, 'end': ge})

    if layout == 'schematic':
        # Preserve both orders, inserting blank slots around the shared core.
        # This keeps one displaced flank from shifting every conserved ribbon.
        shared = {a['gene'] for a in anchors if a.get('in_core') and not a.get('discordant')}
        if target_q:
            shared.add(target_key)
        def key(it):
            return target_key if it['is_target'] else it['key']
        rkeys = [key(it) for it in ref_items if key(it) in shared]
        qkeys = [key(it) for it in q_items if key(it) in shared]
        rows = (ref_items, q_items)
        slots = [[i for i in range(len(row))] for row in rows]
        if use_norm and rkeys == qkeys and len(rkeys) >= 2:
            for name in rkeys:
                indices = [next(i for i, it in enumerate(row) if key(it) == name) for row in rows]
                aligned = max(seq[i] for seq, i in zip(slots, indices))
                for seq, i in zip(slots, indices):
                    shift = aligned - seq[i]
                    seq[i:] = [v + shift for v in seq[i:]]
        count = max(seq[-1] for seq in slots if seq) + 1
        half_width = min(.046, .32 / max(1, count - 1))
        for row, seq in zip(rows, slots):
            for it, slot in zip(row, seq):
                cx = .5 if count <= 1 else .055 + .89 * slot / (count - 1)
                it['x0'], it['x1'] = cx - half_width, cx + half_width
    else:
        min_r = min(it['start'] for it in ref_items); max_r = max(it['end'] for it in ref_items)
        rpad = max(1000, int((max_r - min_r) * 0.03)); min_r -= rpad; max_r += rpad
        min_q = min(it['start'] for it in q_items); max_q = max(it['end'] for it in q_items)
        qpad = max(1000, int((max_q - min_q) * 0.03)); min_q -= qpad; max_q += qpad
        disp_gaps = [(max(min_q, g['start']), min(max_q, g['end'])) for g in disp_gaps
                     if max(min_q, g['start']) < min(max_q, g['end'])]
        def ref_x(v): return 0.02 + 0.96 * (v - min_r) / float(max(1, max_r - min_r))
        def qry_x(v): return 0.02 + 0.96 * (v - min_q) / float(max(1, max_q - min_q))
        for it in ref_items:
            it['x0'], it['x1'] = ref_x(it['start']), ref_x(it['end'])
        for it in q_items:
            it['x0'], it['x1'] = qry_x(it['start']), qry_x(it['end'])

    renderer = RendererAgg(1, 1, 72)
    ax_left = 0.035 + 1.02 / FIG_WIDTH_IN
    ax_width = 0.965 - ax_left
    width_in = ax_width * FIG_WIDTH_IN
    ref_labels = [(it['x0'], it['x1'], it['key'], it['is_target'], SYN_TARGET if it['is_target'] else C_TEXT)
                  for it in ref_items]
    q_labels = [(it['x0'], it['x1'], it['key'],
                 it['is_target'], SYN_TARGET if it['is_target'] else SYN_REARR if it['discordant'] else C_TEXT)
                for it in q_items]
    ref_placed, ref_height = _label_layout(ref_labels, width_in, renderer)
    q_placed, q_height = _label_layout(q_labels, width_in, renderer)
    title_prop = FontProperties(family=FONT_FAMILY, size=FS_TITLE, style='italic')
    title_lines = _wrap_measured(gkey, FIG_WIDTH_IN * 0.66, renderer, title_prop)
    subtitle_y = 0.18 + len(title_lines) * FS_TITLE / 72.0 * 1.2 + 0.08
    plot_top = subtitle_y + 0.36
    scale_h = 0.22 if layout != 'schematic' else 0.0
    qchrom = str((expected or {}).get('chrom') or qreg.get('chrom') or '')
    def track_depth(name, chrom):
        return (len(wrap_text(name, 0.90, FS_TRACK)) * FS_TRACK / 72.0 * 1.15
                + (len(wrap_text(chrom, 0.90, FS_COORD)) * FS_COORD / 72.0 * 1.15 if chrom else 0.0))
    y_qry = max(0.10 + scale_h + q_height + 0.085, track_depth(qname, qchrom) + 0.08)
    y_ref = y_qry + max(0.60, track_depth(_species_display(ref_name), str(ref.get('chrom') or '')) + 0.18)
    plot_h = y_ref + 0.085 + ref_height + scale_h + 0.10
    metrics_top = plot_top + plot_h + 0.07

    def status(value):
        if value is None or value == '':
            return '—'
        return str(value).replace('_', ' ').capitalize()
    def tau(value):
        return 'NA' if value is None else '%.2f' % float(value)
    def pct(value):
        # Only min_anchor_identity/min_anchor_coverage use this fraction formatter.
        return '—' if value is None else '%.1f%%' % (100.0 * float(value))
    disc = metrics.get('discordant_anchors') or []
    disc_names = [str(d.get('gene', '')) if isinstance(d, dict) else str(d) for d in disc]
    disc_flags = ['%s %s' % (label, ', '.join(str(d.get('gene', '')) for d in disc
                    if isinstance(d, dict) and d.get(key)))
                  for label, key in (('Position:', 'position_discordance'), ('Strand:', 'strand_discordance'))
                  if any(isinstance(d, dict) and d.get(key) for d in disc)]
    core_names = ', '.join(metrics.get('core_anchors') or []) or '—'
    flanks = ' / '.join(str(metrics.get(k) or '—') for k in ('immediate_left', 'immediate_right'))
    local = status(metrics.get('local_bracketing'))
    if metrics.get('local_orientation'):
        local += ' (%s)' % str(metrics['local_orientation'])
    expected_text = 'Unavailable'
    if expected and expected.get('chrom'):
        expected_text = '%s:%s–%s' % (expected['chrom'], _format_coord(expected['start']), _format_coord(expected['end']))
    columns = [
        [('Anchor recovery', str(metrics.get('anchor_recovery', '—')), False),
         ('Regional collinearity', '%s; τ = %s' % (status(metrics.get('regional_collinearity')),
            tau(metrics.get('regional_kendall_tau', metrics.get('kendall_tau')))), False),
         ('Regional order pairs', '%s/%s; largest block %s/%s' % (
            metrics.get('consistent_order_pairs', '—'), metrics.get('total_order_pairs', '—'),
            metrics.get('largest_collinear_block', '—'), len(all_anchors)), False),
         ('Core collinearity', '%s; τ = %s' % (status(metrics.get('core_collinearity')), tau(metrics.get('core_kendall_tau'))), False),
         ('Core anchors', core_names, True),
         ('Core order / strand', '%s / %s' % (metrics.get('core_order_pairs', '—'), metrics.get('core_strand_consistency', '—')), False),
         ('Discordant anchors', ', '.join(disc_names) or 'None', bool(disc_names)),
         ('Discordance type', '; '.join(disc_flags) or '—', bool(disc_flags))],
        [('Query orientation', status(metrics.get('query_orientation')), False),
         ('Orientation support', status(metrics.get('orientation_status')), False),
         ('Local bracketing', local, False),
         ('Immediate flanks', flanks, True),
         ('Anchor orthology', status(metrics.get('anchor_orthology')), False),
         ('Min. identity / coverage', '%s / %s' % (pct(metrics.get('min_anchor_identity')), pct(metrics.get('min_anchor_coverage'))), False),
         ('Projected interval (raw)' if projected else 'Expected interval (raw)', expected_text, False),
         ('Local inversion', status(metrics.get('local_inversion', syn.get('local_inversion'))), False)]
    ]
    col_width = (FIG_WIDTH_IN * 0.93 - 0.24) / 2.0
    value_width = col_width - 1.24
    metric_prop = FontProperties(family=FONT_FAMILY, size=FS_SMALL)
    gene_prop = FontProperties(family=FONT_FAMILY, size=FS_SMALL, style='italic')
    metric_columns = []
    for column in columns:
        rows, offset = [], 0.0
        for label, value, is_gene in column:
            label_lines = wrap_text(label, 1.16, FS_SMALL)
            value_lines = _wrap_measured(value, value_width, renderer, gene_prop if is_gene else metric_prop)
            rows.append((offset, '\n'.join(label_lines), '\n'.join(value_lines), is_gene))
            offset += max(len(label_lines), len(value_lines)) * FS_SMALL / 72.0 * 1.28 + 0.035
        metric_columns.append((rows, offset))
    note = ('Orientation normalization is a display transform; it does not establish a historical inversion.'
            if use_norm else 'Raw query coordinates shown; collinearity and discordance use normalized comparisons.')
    if target_q and not projected:
        note += ' † Expected interval from %s. This is not an observed query gene.' % str(expected.get('source') or 'inference').replace('_', ' ')
    notes = wrap_text(note, FIG_WIDTH_IN * 0.93, FS_SMALL)
    notes_y = metrics_top + 0.23 + max(height for _rows, height in metric_columns) + 0.045
    legend_y = notes_y + len(notes) * FS_SMALL / 72.0 * 1.3 + 0.10
    # Establish the measured legend height before placing the remaining artists.
    total_h = legend_y + 0.54 + 0.16
    fig = plt.figure(figsize=(FIG_WIDTH_IN, total_h), dpi=300)
    fig.patch.set_facecolor('white')
    handles = [Patch(facecolor=SYN_REF, edgecolor='none', label='Reference anchor'),
               Patch(facecolor=SYN_QUERY, edgecolor='none', label='Query anchor'),
               Patch(facecolor=SYN_REARR, edgecolor='none', label='Discordant anchor'),
               Patch(facecolor=SYN_TARGET, edgecolor='none', label='Reference target'),
               Patch(facecolor=SYN_RIBBON, edgecolor='none', alpha=0.6, label='Orthology ribbon')]
    if target_q and projected:
        handles.append(Patch(facecolor=SYN_TARGET, edgecolor='none', label='Projected target'))
    elif target_q:
        handles.append(Line2D([], [], color=SYN_TARGET, lw=0.8, ls='--', label='Expected interval †'))
    if disp_gaps and layout != 'schematic':
        handles.append(Patch(facecolor='none', edgecolor=SYN_GAP, hatch='////', label='Assembly gap'))
    legend_bottom = figure_legend(fig, handles, legend_y, fontsize=FS_LEGEND, row_step=0.18)
    final_h = legend_bottom + 0.14
    for legend in fig.legends:
        bounds = legend.get_bbox_to_anchor().transformed(fig.transFigure.inverted()).bounds
        legend.set_bbox_to_anchor((bounds[0], 1.0 - (1.0 - bounds[1]) * total_h / final_h), transform=fig.transFigure)
    fig.set_size_inches(FIG_WIDTH_IN, final_h)
    total_h = final_h
    fig.text(0.035, yf(total_h, 0.18), '\n'.join(title_lines), fontsize=FS_TITLE, fontstyle='italic',
             color=C_TEXT, va='top', ha='left', linespacing=1.2)
    fig.text(0.965, yf(total_h, 0.20), 'Local microsynteny', fontsize=FS_SECTION, color=C_SECONDARY, va='top', ha='right')
    description = ('Schematic gene order · not to scale' if layout == 'schematic'
                   else 'Genomic coordinates · independent track scales') + ' · target ±1 flanking genes'
    description += ' · query display: %s' % ('orientation-normalized' if use_norm else 'raw')
    fig.text(0.035, yf(total_h, subtitle_y), description, fontsize=FS_SMALL, color=C_SECONDARY, va='top')
    fig.text(0.035, yf(total_h, plot_top - 0.14), 'a', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='center')
    fig.text(0.070, yf(total_h, plot_top - 0.14), 'Local gene order', fontsize=FS_SECTION, fontweight='bold', color=C_TEXT, va='center')
    ax = fig.add_axes([ax_left, yf(total_h, plot_top + plot_h), ax_width, plot_h / total_h])
    ax.set_xlim(0, 1); ax.set_ylim(0, plot_h); ax.axis('off')
    def track_label(role, name, chrom, y):
        x = -0.10 / width_in
        ax.text(x, y + 0.09, role, fontsize=FS_SMALL, fontweight='bold', color=C_SECONDARY, ha='right', va='bottom')
        name_lines = wrap_text(name, 0.90, FS_TRACK)
        ax.text(x, y + 0.045, '\n'.join(name_lines), fontsize=FS_TRACK, fontstyle='normal',
                color=C_TEXT, ha='right', va='top', linespacing=1.15)
        if chrom:
            ax.text(x, y + 0.025 - len(name_lines) * FS_TRACK / 72.0 * 1.15,
                    '\n'.join(wrap_text(chrom, 0.90, FS_COORD)), fontsize=FS_COORD, color=C_MUTED, ha='right', va='top')
    track_label('Reference', _species_display(ref_name), str(ref.get('chrom') or ''), y_ref)
    track_label('Query', qname, qchrom, y_qry)
    for y in (y_ref, y_qry):
        ax.plot([0.02, 0.98], [y, y], color=C_RULE, lw=0.55, zorder=0)
    def place_labels(placed, y, direction):
        for cx, anchor, name, is_target, color, offset in placed:
            label_y = y + direction * (0.085 + offset)
            if offset or abs(cx - anchor) * width_in > 0.02:
                ax.plot([anchor, anchor, cx], [y + direction * 0.045, label_y - direction * 0.025, label_y - direction * 0.025],
                        color=C_RULE, lw=0.4, zorder=3)
            ax.text(cx, label_y, name, fontsize=FS_SMALL, fontstyle='italic',
                    fontweight='bold' if is_target else 'normal', color=color, ha='center',
                    va='bottom' if direction > 0 else 'top', linespacing=1.3, zorder=6)
    place_labels(ref_placed, y_ref, +1)
    place_labels(q_placed, y_qry, -1)
    for it in ref_items:
        _gene_arrow(ax, it['x0'], it['x1'], y_ref, it['strand'], SYN_TARGET if it['is_target'] else SYN_REF)
    if layout != 'schematic':
        for gs, ge in disp_gaps:
            gx0, gx1 = qry_x(gs), qry_x(ge)
            ax.add_patch(Rectangle((gx0, y_qry - 0.04), gx1 - gx0, 0.08, facecolor='none',
                                   edgecolor=SYN_GAP, hatch='////', lw=0.0, zorder=3))
    for it in q_items:
        x0, x1 = it['x0'], it['x1']
        if it['is_target'] and projected:
            # The saved interval has coordinates but no strand. Do not copy the reference arrow.
            ax.add_patch(Rectangle((x0, y_qry - 0.0375), x1 - x0, 0.075,
                                   facecolor=SYN_TARGET, edgecolor='white', lw=0.45, zorder=5))
        elif it['is_target']:
            ax.plot([x0, x1], [y_qry, y_qry], color=SYN_TARGET, lw=0.85, ls=(0, (3, 2)), zorder=4)
            for x in (x0, x1):
                ax.plot([x, x], [y_qry - 0.045, y_qry + 0.045], color=SYN_TARGET, lw=0.65, zorder=4)
        else:
            _gene_arrow(ax, x0, x1, y_qry, it['strand'], SYN_REARR if it['discordant'] else SYN_QUERY)
    for it in ref_items:
        q_it = target_q if it['is_target'] else next((x for x in q_items if x['key'] == it['key']), None)
        if q_it:
            color = SYN_TARGET if it['is_target'] else SYN_REARR if q_it['discordant'] else SYN_RIBBON
            _ribbon_quad(ax, it['x0'], it['x1'], y_ref - 0.04, q_it['x0'], q_it['x1'], y_qry + 0.04,
                         color, alpha=.20 if q_it['discordant'] else .42,
                         expected=it['is_target'] and not projected)
    if layout != 'schematic':
        def scale_bar(x_fn, mn, mx, y, direction, reverse=False):
            sc = _nice_scale(mx - mn, 0.16)
            x1v = mx - (mx - mn) * 0.015; x0v = x1v - sc
            ax.plot([x_fn(x0v), x_fn(x1v)], [y, y], color=C_TEXT, lw=0.65)
            for x in (x_fn(x0v), x_fn(x1v)):
                ax.plot([x, x], [y - 0.018, y + 0.018], color=C_TEXT, lw=0.5)
            ax.text((x_fn(x0v) + x_fn(x1v)) / 2.0, y + direction * 0.04, _format_bp(sc), fontsize=FS_COORD,
                    color=C_SECONDARY, ha='center', va='bottom' if direction > 0 else 'top')
            start, end = (C_const - mn, C_const - mx) if reverse else (mn, mx)
            ax.text(0.02, y + direction * 0.04, '%s → %s' % (_format_coord(start), _format_coord(end)),
                    fontsize=FS_COORD, color=C_MUTED, ha='left', va='bottom' if direction > 0 else 'top')
        scale_bar(ref_x, min_r, max_r, y_ref + 0.085 + ref_height + 0.06, +1)
        scale_bar(qry_x, min_q, max_q, y_qry - 0.085 - q_height - 0.06, -1,
                  reverse=use_norm and qorient == 'REVERSE' and bool(C_const))
    fig.text(0.035, yf(total_h, metrics_top), 'b', fontsize=FS_PANEL, fontweight='bold', color=C_TEXT, va='top')
    fig.text(0.070, yf(total_h, metrics_top), 'Synteny evidence', fontsize=FS_SECTION, fontweight='bold', color=C_TEXT, va='top')
    fig.add_artist(Line2D([0.035, 0.965], [yf(total_h, metrics_top + 0.17)] * 2,
                          transform=fig.transFigure, color=C_RULE, lw=0.5))
    for col, (rows, _height) in enumerate(metric_columns):
        x = 0.035 + col * (col_width + 0.24) / FIG_WIDTH_IN
        for offset, label, value, is_gene in rows:
            y = yf(total_h, metrics_top + 0.23 + offset)
            fig.text(x, y, label, fontsize=FS_SMALL, color=C_MUTED, va='top', linespacing=1.28)
            fig.text(x + 1.24 / FIG_WIDTH_IN, y, value, fontsize=FS_SMALL, color=C_TEXT,
                     fontstyle='italic' if is_gene else 'normal', va='top', linespacing=1.28)
    fig.text(0.035, yf(total_h, notes_y), '\n'.join(notes), fontsize=FS_SMALL,
             color=C_SECONDARY, va='top', linespacing=1.3)
    return fig, final_h


def create_synteny_figures(outdir, j, layout='schematic', orientation='normalized'):
    plt, Rectangle, FancyBboxPatch, PdfPages, Line2D = _mpl()
    import matplotlib as mpl
    import traceback
    from .figure_style import save_figure, source_note
    fdir = os.path.join(outdir, 'figures'); os.makedirs(fdir, exist_ok=True)
    qname = str(j.get('query_name') or 'query')
    def safe(v):
        v = re.sub(r'[^A-Za-z0-9_.-]+', '_', str(v)).strip('._')
        return v or 'gene'
    rc = {'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'font.family': FONT_FAMILY,
          'font.size': FS_BODY, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
          'savefig.bbox': None, 'hatch.linewidth': 0.45}
    layouts = ['schematic', 'genomic'] if layout == 'both' else [layout]
    created = []
    with mpl.rc_context(rc):
        for gene in (j.get('genes') or []):
            lv = gene.get('locus_validation') or {}
            if not (lv.get('synteny') or {}).get('anchors'):
                continue
            gkey = gene.get('gene_key', 'gene')
            for lay in layouts:
                suffix = '_synteny' if lay == 'schematic' else '_synteny_genomic'
                if orientation == 'raw':
                    suffix += '_raw'
                base = os.path.join(fdir, '%s_%s%s' % (safe(qname), safe(gkey), suffix))
                try:
                    res = _draw_synteny_figure(plt, PdfPages, j, gene, lv, layout=lay, orientation=orientation)
                    if res is None:
                        continue
                    fig, _h = res
                    source_note(fig, j)
                    created.extend(save_figure(fig, base, '%s microsynteny (%s)' % (gkey, lay)))
                    plt.close(fig)
                except Exception as exc:
                    sys.stderr.write('[synteny] failed for %s (%s): %s\n' % (gkey, lay, exc))
                    traceback.print_exc(file=sys.stderr)
                    try: plt.close('all')
                    except Exception: pass
    return created
