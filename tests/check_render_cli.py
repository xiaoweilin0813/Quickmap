"""End-to-end local rendering CLI tests using selected synthetic saved results."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(args, expected=0):
    result = subprocess.run([sys.executable, '-X', 'utf8', '-B', str(ROOT / 'qm3' / 'cli.py')] + args,
                            cwd=ROOT, capture_output=True, text=True, encoding='utf-8')
    print(result.stdout)
    if result.stderr: print(result.stderr, file=sys.stderr)
    if result.returncode != expected:
        raise AssertionError('unexpected CLI exit %s, expected %s' % (result.returncode, expected))
    return result


def main():
    base = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / 'validation' / 'final'
    out = base / 'cli_multi'
    if any((base / name).exists() for name in ('cli_multi', 'control_result.json', 'relocated_result.json', 'cli_checks.json')):
        raise AssertionError('Use a fresh synthetic gallery for CLI tests')
    result = json.loads((base / 'result.json').read_text(encoding='utf-8'))
    # Keep selected files together; stale remote NPZ path must relocate inside this tree.
    control = copy.deepcopy(result)
    control['query_name'] = 'Danio_rerio_synthetic_control'
    control['genes'] = control['genes'][:1]
    lv = control['genes'][0]['locus_validation']
    lv['conservation']['profile_file'] = str(base / 'positive_control.npz')
    lv['conservation']['target_cds_identity'] = 100.
    lv['conservation']['target_cds_coverage'] = 100.
    lv['metrics']['core_collinearity'] = lv['metrics']['regional_collinearity'] = 'CONSERVED'
    cp = base / 'control_result.json'
    cp.write_text(json.dumps(control, indent=2), encoding='utf-8')
    selected = copy.deepcopy(result)
    selected['genes'] = selected['genes'][:1]
    selected['genes'][0]['locus_validation']['conservation']['profile_file'] = '/old/server/locus_validation/tbx4/conservation.npz'
    sp = base / 'relocated_result.json'
    sp.write_text(json.dumps(selected, indent=2), encoding='utf-8')
    inputs = [sp, cp, base / 'positive_control.npz', base / 'locus_validation' / 'tbx4' / 'conservation.npz']
    before = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    run(['render', str(sp), str(cp), '-o', str(out)])
    for name in ['multi_tbx4_vista.pdf', 'multi_tbx4_vista_qc.pdf']:
        if not (out / 'figures' / name).is_file(): raise AssertionError(name)
    manifest = json.loads((out / 'render_manifest.json').read_text(encoding='utf-8'))
    if not manifest['sources'] or not manifest['outputs']: raise AssertionError('provenance missing')
    after = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    if before != after: raise AssertionError('selected inputs changed')
    if {item['path']: item['sha256'] for item in manifest['sources']} != before:
        raise AssertionError('manifest hashes do not match inputs')
    before_output = hashlib.sha256((out / 'figures' / 'multi_tbx4_vista.pdf').read_bytes()).hexdigest()
    run(['render', str(sp), '-o', str(out)], expected=2)
    if before_output != hashlib.sha256((out / 'figures' / 'multi_tbx4_vista.pdf').read_bytes()).hexdigest():
        raise AssertionError('existing output was overwritten')
    report = {'relocated_profiles': 'passed', 'main_qc_separation': 'passed', 'input_hashes_unchanged': before,
              'overwrite_refused': 'passed', 'manifest_sources': len(manifest['sources']), 'outputs': len(manifest['outputs'])}
    (base / 'cli_checks.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('CLI rendering, profile relocation, QC grouping and overwrite checks passed')


if __name__ == '__main__':
    main()
