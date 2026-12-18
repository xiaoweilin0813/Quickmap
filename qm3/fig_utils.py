# -*- coding: utf-8 -*-
"""Shared publication-plot utilities for Quickmap."""
import math

from .figure2 import FIG_WIDTH_IN, FONT_FAMILY, C_TEXT, C_MUTED, C_RULE, _nice_scale, _format_bp


def measure_text_frac(text, fontsize, style='normal'):
    """Width of text in figure-fraction units for the fixed-width figure."""
    from .figure_style import measure_text
    return measure_text(str(text), fontsize, style) / FIG_WIDTH_IN


def format_genomic_axis(ax, start, end, relative=None, label=None):
    """Natural genomic axis ticks: relative kb for small panels, absolute Mb for large."""
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    span = float(max(1, end - start))
    if relative is None:
        relative = span < 100_000
    ax.set_xlim(start, end)
    locator = MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10], min_n_ticks=3)
    if relative:
        ticks = [x for x in locator.tick_values(0, span) if 0 <= x <= span]
        ax.set_xticks([start + x for x in ticks])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: '%g' % round((x - start) / 1000.0, 3)))
        if label is None:
            label = 'Position (kb)'
    else:
        ticks = [x for x in locator.tick_values(start, end) if start <= x <= end]
        ax.set_xticks(ticks)
        decimals = 3 if span >= 100_000 else 4
        if span >= 10_000_000:
            decimals = 2
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: ('%.' + str(decimals) + 'f') % (x / 1_000_000.0)))
        if label is None:
            label = 'Genomic position (Mb)'
    ax.tick_params(axis='x', labelsize=6.4, width=0.45, length=2.4, pad=1.4, colors=C_MUTED)
    ax.spines['bottom'].set_color(C_RULE)
    ax.spines['bottom'].set_linewidth(0.55)
    if label:
        ax.set_xlabel(label, fontsize=6.6, color=C_MUTED, labelpad=1.6)
    return ticks


def draw_scale_bar(ax, start, end, y_frac=0.78, label_size=6.2, fraction=0.18):
    """Draw a dynamic scale bar inside a data-coordinate x axis (axes fraction y)."""
    span = float(max(1, end - start))
    sc = _nice_scale(span, fraction)
    x1 = end - span * 0.015
    x0 = max(start, x1 - sc)
    ax.plot([x0, x1], [y_frac, y_frac], color=C_TEXT, lw=0.75, solid_capstyle='butt',
            transform=ax.get_xaxis_transform(), clip_on=False, zorder=8)
    ax.plot([x0, x0], [y_frac - 0.08, y_frac + 0.08], color=C_TEXT, lw=0.55,
            transform=ax.get_xaxis_transform(), clip_on=False, zorder=8)
    ax.plot([x1, x1], [y_frac - 0.08, y_frac + 0.08], color=C_TEXT, lw=0.55,
            transform=ax.get_xaxis_transform(), clip_on=False, zorder=8)
    ax.text((x0 + x1) / 2.0, y_frac + 0.11, _format_bp(sc), fontsize=label_size, color=C_TEXT,
            ha='center', va='bottom', transform=ax.get_xaxis_transform(), clip_on=False, zorder=8)


def compute_layout_left(labels, fontsize=6.8, min_left=0.14, max_left=0.34, pad=0.03):
    w = max([measure_text_frac(s, fontsize) for s in labels] or [0.0])
    left = max(min_left, min(max_left, w + pad))
    width = max(0.50, 0.955 - left - 0.02)
    return left, width
