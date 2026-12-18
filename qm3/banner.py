# -*- coding: utf-8 -*-
"""Terminal banner for the quickmap-preview launcher (restored initial art)."""
import os
import time
import unicodedata
from .version import VERSION, RELEASE_NAME, PROJECT_URL, CONTACT_EMAIL, AUTHOR

# Initial Quickmap block-letter banner art (restored for quickmap-preview).
_ART = [
    "    ██████╗ ██╗   ██╗██╗ ██████╗██╗  ██╗███╗   ███╗ █████╗ ██████╗",
    "    ██╔═══██╗██║   ██║██║██╔════╝██║ ██╔╝████╗ ████║██╔══██╗██╔══██╗",
    "    ██║   ██║██║   ██║██║██║     █████╔╝ ██╔████╔██║███████║██████╔╝",
    "    ██║▄▄ ██║██║   ██║██║██║     ██╔═██╗ ██║╚██╔╝██║██╔══██║██╔═══╝",
    "    ╚██████╔╝╚██████╔╝██║╚██████╗██║  ██╗██║ ╚═╝ ██║██║  ██║██║",
    "    ╚══▀▀═╝  ╚═════╝ ╚═╝ ╚═════╝╚═╝  ╚═╝╚═╝     ╚═╝╚═╝  ╚═╝╚═╝",
]


def _width(s):
    return sum(2 if unicodedata.east_asian_width(ch) in ('W', 'F') else 0 if unicodedata.combining(ch) else 1
               for ch in s)


def _line(text, width=75):
    pad = max(0, width - _width(text))
    return '║' + text + ' ' * pad + '║'


def _center(text, width=75):
    pad = max(0, width - _width(text))
    left = pad // 2
    return _line(' ' * left + text, width)


def banner_text():
    width = 75
    top = '╔' + '═' * width + '╗'
    mid = '╠' + '═' * width + '╣'
    bottom = '╚' + '═' * width + '╝'
    rows = [top, _line('', width)]
    for art in _ART:
        rows.append(_line(art, width))
    rows.append(_line('', width))
    rows.append(_center('快速蛋白到基因组窗口映射工具  v%s' % VERSION, width))
    rows.append(_center('%s · 预览版' % RELEASE_NAME, width))
    rows.append(_center('作者: %s    邮箱: %s' % (AUTHOR, CONTACT_EMAIL), width))
    rows.append(_center('项目: %s' % PROJECT_URL, width))
    rows.append(_line('', width))
    rows.append(bottom)
    # Match the initial launcher layout (two leading spaces).
    return '\n'.join('  ' + r for r in rows) + '\n'


def print_banner(stream=None):
    import sys
    out = stream or sys.stdout
    out.write(banner_text())
    out.write('─' * 79 + '\n')
    out.write('[%s] Working directory: %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), os.getcwd()))
    out.write('[%s] %s · %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), RELEASE_NAME, PROJECT_URL))
    out.flush()
