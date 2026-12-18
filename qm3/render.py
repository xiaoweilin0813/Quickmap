# -*- coding: utf-8 -*-
"""Re-render saved results locally without alignment, reference libraries or Rust."""
import argparse
import copy
import hashlib
import json
import re
from pathlib import Path, PureWindowsPath
import sys


def resolve_profiles(result, result_path, *, root=None):
    """Relocate profiles only within the selected result directory."""
    result = copy.deepcopy(result)
    base = root if root is not None else Path(result_path).resolve().parent
    for gene in result.get('genes') or []:
        cons = (gene.get('locus_validation') or {}).get('conservation') or {}
        original = cons.get('profile_file')
        if not original:
            continue
        normalized = str(original).replace('\\', '/')
        basename = normalized.rsplit('/', 1)[-1]
        candidates = [base / 'locus_validation' / str(gene.get('gene_key', '')) / basename]
        if not Path(normalized).is_absolute() and not PureWindowsPath(normalized).is_absolute():
            candidates.insert(0, base / normalized)
        else:
            candidates.append(Path(normalized))
        for candidate in candidates:
            if not candidate.is_relative_to(base):
                continue
            local = candidate.resolve()
            if local.is_relative_to(base) and local.is_file():
                cons['profile_file'] = str(local)
                break
        else:
            raise FileNotFoundError('Profile for %s not found inside %s: %s' % (gene.get('gene_key'), base, original))
    return result


def _safe(value):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', str(value)).strip('._') or 'gene'


def _check_exports(target, files, stems, combined=False):
    reported = {Path(f).resolve() for f in files}
    expected = [stem + ext for stem in stems for ext in ('.pdf', '.svg', '.png')]
    if combined:
        expected.append('projection_figure.pdf')
    for name in expected:
        file = target / 'figures' / name
        if file not in reported or not file.is_file() or not file.stat().st_size:
            raise RuntimeError('missing or incomplete export: ' + str(file))


def main(argv=None):
    ap = argparse.ArgumentParser(prog='quickmap3 render', description=__doc__)
    ap.add_argument('results', nargs='+', help='result.json files or selected v3.5 queries/<label> directories; multiple inputs share VISTA')
    ap.add_argument('-o', '--out', required=True, help='new output directory')
    ap.add_argument('--vista-style', choices=['publication', 'classic', 'report', 'journal', 'journal-full'], default='publication')
    ap.add_argument('--synteny-layout', choices=['schematic', 'genomic', 'both'], default='both')
    ap.add_argument('--synteny-orientation', choices=['normalized', 'raw'], default='normalized')
    ap.add_argument('--jobs', type=int, default=0, help='parallel figure export workers (0=auto, 1=sequential)')
    args = ap.parse_args(argv)
    from . import figure2, figure_vista
    from .version import VERSION
    import numpy as np
    import matplotlib
    out = Path(args.out).resolve()
    if out.exists() and any(out.iterdir()):
        ap.error('output directory must be new or empty; existing figures are preserved')
    selected = []
    inputs = []
    for file in args.results:
        source = Path(file).resolve()
        directory = source.is_dir()
        root = source if directory else source.parent
        path = (root / 'projection' / 'result.json').resolve() if directory else source
        if not path.is_relative_to(root) or not path.is_file():
            ap.error('expected result.json or a query directory containing projection/result.json: %s' % source)
        result = json.loads(path.read_text(encoding='utf-8-sig'))
        inputs.append(path)
        if not isinstance(result.get('genes'), list) or not result['genes']:
            ap.error('result must contain a nonempty genes list: %s' % path)
        if directory:
            # v3.5 multi.py saves each target's validation beside projection/, not in result.json.
            for gene in result['genes']:
                key = str(gene.get('gene_key') or '')
                if not key or key in ('.', '..') or PureWindowsPath(key).name != key:
                    ap.error('invalid gene key in %s' % path)
                sidecar = (root / 'locus_validation' / key / 'validation.json').resolve()
                if not sidecar.is_relative_to(root):
                    ap.error('validation outside the selected directory: %s' % key)
                if not sidecar.is_file() or gene.get('locus_validation'):
                    continue
                lv = json.loads(sidecar.read_text(encoding='utf-8-sig'))
                if lv.get('gene_key') != key:
                    ap.error('validation gene does not match projection: %s' % sidecar)
                gene['locus_validation'] = lv
                inputs.append(sidecar)
        result = resolve_profiles(result, path, root=root)
        for gene in result['genes']:
            pf = ((gene.get('locus_validation') or {}).get('conservation') or {}).get('profile_file')
            if pf:
                inputs.append(Path(pf))
        selected.append((path, result))
    sources = [{'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()} for p in dict.fromkeys(inputs)]
    out.mkdir(parents=True, exist_ok=True)
    created = []
    for i, (path, result) in enumerate(selected):
        target = out if len(selected) == 1 else out / 'queries' / ('%02d' % (i + 1))
        expected = []
        for gene in result['genes']:
            lv = gene.get('locus_validation') or {}
            prefix = _safe(result.get('query_name') or 'query') + '_' + _safe(gene.get('gene_key', 'gene'))
            expected.append(prefix + '_projection')
            if (lv.get('conservation') or {}).get('profile_file'): expected.append(prefix + '_vista')
            if (lv.get('synteny') or {}).get('anchors'):
                expected.extend(prefix + suffix + ('_raw' if args.synteny_orientation == 'raw' else '')
                    for suffix in (['_synteny', '_synteny_genomic'] if args.synteny_layout == 'both' else
                                   ['_synteny_genomic' if args.synteny_layout == 'genomic' else '_synteny']))
        if len(set(map(str.casefold, expected))) != len(expected):
            raise ValueError('duplicate figure names in ' + str(path))
        files = figure2.create_figures(str(target), result, synteny_layout=args.synteny_layout,
                                     vista_style=args.vista_style, synteny_orientation=args.synteny_orientation,
                                     jobs=args.jobs)
        _check_exports(target, files, expected, combined=True)
        created.extend(files)
    if len(selected) > 1:
        from .multi import _is_self_comparison
        grouped = {}
        for path, result in selected:
            for gene in result['genes']:
                lv = gene.get('locus_validation') or {}
                if not lv.get('reference'): continue
                key = (result.get('ref_species', 'reference'), gene.get('gene_key'))
                track = {'label': result.get('query_name', path.parent.name), 'lv': lv, 'gene_obj': gene,
                         'validation_name': lv.get('validation_name'),
                         'profile_file': (lv.get('conservation') or {}).get('profile_file')}
                grouped.setdefault(key, []).append(track)
        multiple_refs = len({species for species, _ in grouped}) > 1
        stems = set()
        for (species, gene), tracks in grouped.items():
            main = [t for t in tracks if not _is_self_comparison(t, species)]
            qc = [t for t in tracks if _is_self_comparison(t, species)]
            for subset, suffix in ((main, ''), (qc, '_qc')):
                if subset:
                    prefix = _safe(species) + '_' if multiple_refs else ''
                    stem = 'multi_%s%s_vista%s' % (prefix, _safe(gene), suffix)
                    if stem.casefold() in stems:
                        raise ValueError('duplicate multi-query figure name: ' + stem)
                    stems.add(stem.casefold())
                    files = figure_vista.create_multi_vista_figure(str(out), species, gene, subset[0]['lv'], subset,
                        stem=stem, style=args.vista_style)
                    _check_exports(out, files, [stem])
                    created.extend(files)
    manifest = {'version': VERSION, 'python': sys.version, 'numpy': np.__version__, 'matplotlib': matplotlib.__version__,
                'parameters': vars(args), 'sources': sources, 'outputs': [str(Path(f).resolve()) for f in created]}
    (out / 'render_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Rendered %d files to %s' % (len(created), out))
    return 0


if __name__ == '__main__':
    sys.exit(main())
