# -*- coding: utf-8 -*-
"""Measured typography and consistent physical exports for Quickmap figures."""
import os
import threading
from functools import lru_cache

FIG_WIDTH_MM = 180.0
FIG_WIDTH_IN = FIG_WIDTH_MM / 25.4
FONT_FAMILY = 'DejaVu Sans'
FS_TITLE = 11.0
FS_PANEL = 9.0
FS_SECTION = 8.0
FS_BODY = 7.0
FS_TRACK = 7.0
FS_SMALL = 6.5
FS_COORD = 6.2
FS_LEGEND = 6.4

RC = {'font.family': FONT_FAMILY, 'font.size': FS_BODY,
      'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
      'figure.facecolor': 'white', 'savefig.facecolor': 'white',
      'axes.linewidth': 0.5, 'hatch.linewidth': 0.45}


@lru_cache(maxsize=None)
def _font_prop(fontsize, style):
    from matplotlib.font_manager import FontProperties
    return FontProperties(family=FONT_FAMILY, size=float(fontsize), style=style)


@lru_cache(maxsize=1)
def _text_metrics():
    from matplotlib.textpath import TextToPath
    return TextToPath()


@lru_cache(maxsize=None)
def measure_text(text, fontsize=FS_SMALL, style='normal'):
    if not str(text).strip():
        return 0.0
    prop = _font_prop(fontsize, style)
    width, _height, _descent = _text_metrics().get_text_width_height_descent(str(text), prop, ismath=False)
    return max(0., width) / 72.


def wrap_text(text, width_in, fontsize=FS_SMALL):
    """Wrap measured text, preferring spaces and identifier separators."""
    lines = []
    for paragraph in str(text).split('\n'):
        remaining = paragraph.strip()
        if not remaining:
            lines.append('')
        while remaining:
            if measure_text(remaining, fontsize) <= width_in:
                lines.append(remaining)
                break
            # Binary-search the widest fitting prefix; linear character-by-character
            # probing repeated expensive glyph measurements for every long label.
            lo, hi = 1, max(1, len(remaining) - 1)
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if measure_text(remaining[:mid], fontsize) <= width_in:
                    lo = mid
                else:
                    hi = mid - 1
            end = lo
            space = remaining.rfind(' ', 0, end + 1)
            separators = max(remaining.rfind(c, 0, end) for c in ('_', '-', '.', '/'))
            cut = space if space > 0 else (separators + 1 if separators >= 0 else end)
            lines.append(remaining[:cut].rstrip())
            remaining = remaining[cut:].lstrip()
    return lines or ['']


def figure_legend(fig, handles, y, left=.035, right=.965, fontsize=FS_LEGEND, row_step=.18):
    """Measured wrapped legend; vertical coordinates are inches from top."""
    width, height = fig.get_size_inches()
    rows = [[]]
    used = 0.
    available = (right - left) * width
    for handle in handles:
        item_w = measure_text(handle.get_label(), fontsize) + .30
        if rows[-1] and used + item_w > available:
            rows.append([])
            used = 0.
        rows[-1].append(handle)
        used += item_w
    for i, row in enumerate(rows):
        if not row:
            continue
        fig.legend(handles=row, loc='upper left', ncol=len(row), frameon=False,
                   bbox_to_anchor=(left, 1. - (y + i * row_step) / height),
                   bbox_transform=fig.transFigure, fontsize=fontsize,
                   borderaxespad=0., borderpad=0., handlelength=1.4,
                   handletextpad=.5, columnspacing=1.15, labelspacing=.4)
    return y + max(1, len(rows)) * row_step


def source_note(fig, data):
    """Show an optional short provenance line in the reserved top margin."""
    note = data.get('figure_note')
    if note and measure_text(note, FS_COORD) <= .92 * fig.get_figwidth():
        fig.text(.965, 1. - .022 / fig.get_figheight(), note, fontsize=FS_COORD,
                 color='#65717E', va='top', ha='right')


def _can_fork_export():
    if os.name != 'posix' or not hasattr(os, 'fork'):
        return False
    if os.environ.get('QUICKMAP_PARALLEL_EXPORT', '1').strip() == '0':
        return False
    try:
        import multiprocessing
        if multiprocessing.current_process().name != 'MainProcess':
            return False
    except Exception:
        return False
    return threading.active_count() == 1


def save_figure(fig, base, title):
    """Write the same fixed canvas to vector masters and 600 dpi preview."""
    from .version import VERSION
    os.makedirs(os.path.dirname(os.path.abspath(base)), exist_ok=True)
    metadata = {'Title': title, 'Creator': 'Quickmap v' + VERSION}
    paths = [base + ext for ext in ('.pdf', '.svg', '.png')]
    import matplotlib as mpl
    rc = {'savefig.bbox': None, 'pdf.fonttype': 42, 'svg.fonttype': 'none'}
    if _can_fork_export():
        specs = [
            (paths[0], {'format': 'pdf', 'metadata': metadata}),
            (paths[1], {'format': 'svg', 'metadata': metadata}),
            (paths[2], {'format': 'png', 'dpi': 600,
                        'metadata': {'Software': metadata['Creator'], 'Title': title},
                        'pil_kwargs': {'compress_level': 1}}),
        ]
        pids = []
        ok = True
        try:
            for path, kw in specs:
                pid = os.fork()
                if pid == 0:
                    code = 0
                    try:
                        with mpl.rc_context(rc):
                            fig.savefig(path, **kw)
                    except Exception:
                        code = 1
                    os._exit(code)
                pids.append(pid)
        except Exception:
            ok = False
        for pid in pids:
            try:
                _, status = os.waitpid(pid, 0)
                if not (os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0):
                    ok = False
            except Exception:
                ok = False
        if ok and all(os.path.isfile(p) and os.path.getsize(p) > 0 for p in paths):
            return paths
    with mpl.rc_context(rc):
        fig.savefig(paths[0], format='pdf', metadata=metadata)
        fig.savefig(paths[1], format='svg', metadata=metadata)
        fig.savefig(paths[2], format='png', dpi=600,
                    metadata={'Software': metadata['Creator'], 'Title': title},
                    pil_kwargs={'compress_level': 1})
    return paths
