"""Validate gallery export dimensions, vector text and source immutability."""
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / 'validation' / 'gallery'


def main():
    manifest = json.loads((OUT / 'gallery_manifest.json').read_text(encoding='utf-8'))
    files = [OUT / p for p in manifest['outputs']]
    errors = []
    for path, digest in manifest['inputs'].items():
        if hashlib.sha256((OUT / path).read_bytes()).hexdigest() != digest:
            errors.append('gallery input changed: ' + path)
    if hashlib.sha256((ROOT / manifest['generator']).read_bytes()).hexdigest() != manifest['source_sha256']:
        errors.append('gallery generator changed')
    actual = {p for folder in ('figures', 'report/figures', 'multi_report/figures')
              for p in (OUT / folder).glob('*') if p.is_file()}
    if len(files) != len(set(files)) or set(files) != actual or len(files) != 46:
        errors.append('gallery manifest and expected 46 exports differ')
    details = []
    for png in [p for p in files if p.suffix == '.png']:
        svg = png.with_suffix('.svg'); pdf = png.with_suffix('.pdf')
        if not svg.is_file() or not pdf.is_file():
            errors.append('missing companion export: ' + str(png)); continue
        node = ET.parse(svg).getroot()
        w_pt = float(node.attrib['width'].removesuffix('pt'))
        h_pt = float(node.attrib['height'].removesuffix('pt'))
        with Image.open(png) as image:
            w, h = image.size; dpi = image.info.get('dpi', (0, 0))
            if abs(w - w_pt / 72. * 600) > 2 or abs(h - h_pt / 72. * 600) > 2:
                errors.append('PNG/SVG physical size mismatch: ' + str(png))
            if abs(w_pt / 72. * 25.4 - 180.) > .01:
                errors.append('width is not 180mm: ' + str(svg))
            if abs(dpi[0] - 600) > .1:
                errors.append('PNG resolution mismatch: ' + str(png))
        raw = pdf.read_bytes()
        box = re.search(rb'/MediaBox\s*\[\s*([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)', raw)
        if not box:
            errors.append('PDF MediaBox missing: ' + str(pdf))
        else:
            x0, y0, x1, y1 = map(float, box.groups())
            if abs(x1 - x0 - w_pt) > .01 or abs(y1 - y0 - h_pt) > .01:
                errors.append('PDF/SVG physical size mismatch: ' + str(pdf))
        ns = {'s': 'http://www.w3.org/2000/svg'}
        text = node.findall('.//s:text', ns)
        if not text: errors.append('no editable SVG text: ' + str(svg))
        if not any('synthetic regression fixtures, not empirical data' in ''.join(t.itertext()).lower() for t in text):
            errors.append('synthetic fixture not marked: ' + str(svg))
        if node.findall('.//s:image', ns): errors.append('unexpected embedded raster: ' + str(svg))
        if b'/FontFile2' not in raw: errors.append('embedded TrueType font missing: ' + str(pdf))
        details.append({'file': png.relative_to(OUT).as_posix(), 'size_px': [w, h], 'size_mm': [round(w_pt / 72. * 25.4, 3), round(h_pt / 72. * 25.4, 3)],
                        'svg_text_nodes': len(text), 'pdf_embedded_font': b'/FontFile2' in raw})
    expected = ['Synthetic_query_tbx4_projection.png', 'Synthetic_query_intact_demo_projection.png',
                'Synthetic_query_mutation_demo_projection.png', 'Synthetic_query_dense_events_demo_projection.png',
                'Synthetic_query_tbx4_vista.png', 'multi_tbx4_vista.png', 'multi_tbx4_vista_qc.png',
                'sparse_tbx4.png', 'classic_tbx4.png', 'Synthetic_query_tbx4_synteny.png', 'Synthetic_query_tbx4_synteny_genomic.png',
                'Synthetic_query_tbx4_synteny_raw.png', 'Synthetic_query_tbx4_synteny_genomic_raw.png']
    for name in expected:
        if not (OUT / 'figures' / name).is_file(): errors.append('expected gallery missing: ' + name)
    if not (OUT / 'report' / 'figures' / 'Synthetic_query_tbx4_vista.png').is_file():
        errors.append('report overview/zoom export missing')
    # Preserve the earlier version digests. Each release overrides only its declared files.
    versions = [('v3.5','v35_analysis'), ('v3.5.3','v353_optimized'),
                ('v3.5.3beta','v353beta'), ('v3.5.3beta2','v353beta2'), ('v3.6','v36'), ('v3.6.1','v361'),
                ('v3.6.2','v362'), ('v3.6.3','v363')]
    expected = {}
    for version, prefix in versions:
        hashes = json.loads((ROOT/'tests'/(prefix+'_sha256.json')).read_text(encoding='utf-8'))
        if prefix=='v36':
            panel = {'qm3/'+s+'.py' for s in ('catalog','cli','clades','panel','journal','figure_vista',
                                             'multi','pipeline','version','vista_audit')}
            if set(hashes) != panel | {'catalog/model_species.tsv'}:
                errors.append('unexpected v3.6 source list')
        if prefix=='v361' and set(hashes)!={'qm3/'+s+'.py' for s in ('panel','journal','figure_vista','version')}:
            errors.append('unexpected v3.6.1 source list')
        if prefix=='v362' and set(hashes)!={'qm3/journal.py','qm3/version.py'}:
            errors.append('unexpected v3.6.2 source list')
        if prefix=='v363' and set(hashes)!={'qm3/'+s+'.py' for s in ('cli','config','figure2','figure_style','panel','pipeline','version')} | {'rust/qmfast/src/refdb.rs','rust/qmfast/src/project.rs'}:
            errors.append('unexpected v3.6.3 source list')
        for name,digest in hashes.items():
            old = ROOT.parent/version/name
            if version!=versions[-1][0] and old.is_file() and hashlib.sha256(old.read_bytes()).hexdigest()!=digest:
                errors.append(version+' baseline differs from recorded digest: '+name)
            expected[name]=(version,digest)
    checked = {}
    for name,(version,digest) in expected.items():
        if not (ROOT/name).is_file() or hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            errors.append(version+' source changed: '+name)
        else:
            checked.setdefault(version,[]).append(name)
    report = {'outputs_checked': len(details), 'errors': errors, 'exports': details,
              'checked_by_baseline': checked, 'data_kind': 'synthetic regression gallery only'}
    (OUT / 'export_checks.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2))
    return bool(errors)


if __name__ == '__main__':
    sys.exit(main())
