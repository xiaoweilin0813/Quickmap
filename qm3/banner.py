# -*- coding: utf-8 -*-
"""Terminal banner for the quickmap-preview launcher."""
import os
import time
import unicodedata
from .version import VERSION, RELEASE_NAME, PROJECT_URL, CONTACT_EMAIL, AUTHOR

_ART = [
    " _     _ _   _ ___ _  __ __  __   _    ____  ",
    "| |   | | | | |_ _| |/ /|  \\/  | / \\  |  _ \\ ",
    "| |   | | | | || || ' / | |\\/| |/ _ \\ | |_) |",
    "| |__ | | |_| || || . \\ | |  | / ___ \\|  __/ ",
    "|_____|_|\\___/|___|_|\\_\\|_|  |_/_/   \\_\\_| ",
    "                                              ",
    "                 quickmap-preview             ",
]


def _width(s):
    return sum(2 if unicodedata.east_asian_width(ch) in ('W', 'F') else 0 if unicodedata.combining(ch) else 1
               for ch in s)


def _line(text, width=78):
    pad = max(0, width - _width(text))
    return '║' + text + ' ' * pad + '║'


def banner_text():
    width = 78
    top = '╔' + '═' * width + '╗'
    mid = '╠' + '═' * width + '╣'
    bottom = '╚' + '═' * width + '╝'
    rows = [top]
    for art in _ART:
        rows.append(_line('  ' + art.rstrip().ljust(74), width))
    rows.append(mid)
    rows.append(_line('  Quickmap: rapid protein-to-genome window projection & comparative VISTA', width))
    rows.append(_line('  %s  v%s' % (RELEASE_NAME, VERSION), width))
    rows.append(_line('  Author : %s  <%s>' % (AUTHOR, CONTACT_EMAIL), width))
    rows.append(_line('  Project: %s' % PROJECT_URL, width))
    rows.append(bottom)
    return '\n'.join(rows) + '\n'


def print_banner(stream=None):
    import sys
    out = stream or sys.stdout
    out.write(banner_text())
    out.write('─' * 79 + '\n')
    out.write('[%s] Working directory: %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), os.getcwd()))
    out.write('[%s] %s · %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), RELEASE_NAME, PROJECT_URL))
    out.flush()
