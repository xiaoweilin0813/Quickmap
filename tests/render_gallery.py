"""Deterministic synthetic visual regression gallery; no empirical claims."""
import copy
import hashlib
import json
from pathlib import Path
import sys
import platform
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from qm3 import figure2, figure_vista, figure_synteny


DISCLOSURE = 'Synthetic regression fixtures, not empirical data'


def build_fixture(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    # Deliberately synthetic, with dense and sparse peaks, low scores, missing data and gaps.
    x = np.arange(0, 180000, 100, dtype=float)
    score = 52. + 6. * np.sin(x / 1700.)
    for center, sigma, height in [(13000, 1900, 37), (22000, 2800, 34), (35000, 950, 36),
        (48000, 2300, 32), (56000, 850, 39), (66000, 1800, 33), (74500, 1200, 41),
        (82000, 1300, 37), (93000, 1900, 31), (101000, 1700, 40), (114000, 1900, 37),
        (128000, 1800, 33), (135000, 1100, 36), (146000, 2500, 39), (159000, 2100, 33)]:
        score += height * np.exp(-.5 * ((x - center) / sigma) ** 2)
    score = np.minimum(score, 99.)
    coverage = np.full_like(x, 100.)
    coverage[(x > 105000) & (x < 111000)] = 0
    score[coverage == 0] = 0.  # valid reference, no aligned bases
    score[(x > 120000) & (x < 123000)] = np.nan
    coverage[(x > 120000) & (x < 123000)] = np.nan
    genes = []
    for name, start, end, strand, offsets in [
        ('bcas3', 10000, 31000, '+', [(500, 800), (4000, 4600), (11500, 12000), (18000, 18600)]),
        ('tbx2b', 45000, 62000, '-', [(500, 1100), (5500, 6100), (10500, 11400), (15800, 16300)]),
        ('tbx4', 72000, 89000, '+', [(400, 1200), (5100, 6000), (10000, 10600), (15800, 16400)]),
        ('brip1', 98000, 118000, '+', [(700, 1500), (4000, 4700), (10000, 11000), (17500, 18100)]),
        ('lhx1a', 140000, 160000, '-', [(800, 1300), (5400, 6200), (10500, 11200), (18000, 18500)])]:
        ex = [(1000000 + start + a, 1000000 + start + b) for a, b in offsets]
        genes.append({'gene_key': name, 'start': 1000000 + start, 'end': 1000000 + end,
                      'strand': strand, 'exons': ex, 'cds': [(s + 80, e - 50) for s, e in ex], 'is_target': name == 'tbx4'})
    target = next(g for g in genes if g['is_target'])
    ref = {'start': 1000000, 'end': 1180000, 'plot_start': 1000000, 'plot_end': 1180000,
           'zoom_start': 1055000, 'zoom_end': 1106000, 'chrom': 'chrSynthetic',
           'genes': genes, 'plot_genes': [g['gene_key'] for g in genes], 'target': target}
    metrics = {'anchor_recovery': '4/4', 'regional_collinearity': 'PARTIAL', 'regional_kendall_tau': 0.,
        'query_orientation': 'REVERSE', 'orientation_status': 'CONSISTENT', 'core_collinearity': 'CONSERVED',
        'core_anchors': ['bcas3', 'tbx2b', 'brip1'], 'core_kendall_tau': 1., 'core_order_pairs': '3/3',
        'core_strand_consistency': '3/3', 'largest_collinear_block': 3,
        'consistent_order_pairs': 3, 'total_order_pairs': 6,
        'immediate_left': 'tbx2b', 'immediate_right': 'brip1', 'local_bracketing': 'SUPPORTED',
        'local_orientation': 'reverse', 'local_inversion': 'UNRESOLVED', 'anchor_orthology': 'MODERATE',
        'min_anchor_identity': .64, 'min_anchor_coverage': .76, 'interval_integrity': 'SUPPORTED',
        'target_cds_coverage': 0., 'target_cds_match_pct': 0., 'target_cds_identity': None,
        'discordant_anchors': [{'gene': 'lhx1a', 'position_discordance': True, 'strand_discordance': True}]}
    anchors = []
    # q coordinates intentionally reversed; normalized core retains reference order.
    for g, ns in zip([g for g in genes if not g['is_target']], [2010000, 2045000, 2098000, 1980000]):
        ne = ns + g['end'] - g['start']; bad = g['gene_key'] == 'lhx1a'
        nstrand = ('+' if g['strand'] == '-' else '-') if bad else g['strand']
        anchors.append({'gene': g['gene_key'], 'chrom': 'scaffoldSynthetic', 'start0': 4200000 - ne,
            'end0': 4200000 - ns, 'strand': '+' if nstrand == '-' else '-',
            'norm_start0': ns, 'norm_end0': ne, 'norm_strand': nstrand,
            'discordant': bad, 'in_core': not bad, 'strand_consistent': not bad, 'identity': .7, 'coverage': .8})
    pf = out / 'locus_validation' / 'tbx4' / 'conservation.npz'
    pf.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(pf, x=x, score=score, coverage=coverage, identity=np.where(coverage > 0, score, np.nan))
    lv = {'reference': ref, 'metrics': metrics, 'gene_key': 'tbx4', 'figure_note': DISCLOSURE, 'conservation': {'profile_file': str(pf), 'window': 100,
          'step': 100, 'threshold': 70., 'alignment_mode': 'fast',
          'source_label': DISCLOSURE, 'target_cds_coverage': 0.,
          'target_cds_match_pct': 0., 'target_cds_identity': None},
          'assembly': {'gap_ref_ranges': [[1150000, 1152500]], 'query_gaps': [{'start': 2040000, 'end': 2043000}]},
          'synteny': {'anchors': anchors, 'metrics': metrics,
              'query_context_region': {'chrom': 'scaffoldSynthetic', 'start': 1950000, 'end': 2250000},
              'expected_target_region': {'chrom': 'scaffoldSynthetic', 'start': 2111000, 'end': 2128000,
                                         'norm_start': 2072000, 'norm_end': 2089000, 'orientation': 'reverse'}},
          'validation_status': 'STRONG_LOSS_SUPPORT', 'validation_name': 'Strong loss support'}
    def transcript(name, query=False):
        t = {'tx_name': name, 'ref_chrom': ref['chrom'], 'ref_strand': '+', 'ref_exons': target['exons'],
             'ref_cds_blocks': target['cds'], 'has_query': query, 'loss_status': 'FI' if query else 'L',
             'identity': .96, 'strand': '+', 'orthology_score': 1.}
        if query:
            ex = [(s + 1000000, e + 1000000) for s, e in target['exons']]
            t.update(query_exons=ex, query_cds_blocks=ex, query_chrom='scaffoldSynthetic',
                     query_start0=ex[0][0], query_end0=ex[-1][1], query_tx=name + '.query',
                     exons=[{'exon': i + 1, 'start': s, 'end': e, 'chrom': 'scaffoldSynthetic',
                             'exon_presence': 'I', 'coordinate_type': 'query_observed'} for i, (s, e) in enumerate(ex)])
        return t
    loss = {'gene_key': 'tbx4', 'status': 'L', 'transcripts': [transcript('TX_SYNTH_001')], 'locus_validation': lv,
            'status_reason': 'Synthetic fixture for layout validation; no biological conclusion.'}
    intact = {'gene_key': 'intact_demo', 'status': 'FI', 'transcripts': [transcript('TX_SYNTH_002', True)]}
    mutation_tx = transcript('TX_SYNTH_003', True)
    mutation_tx['loss_status'] = 'L'
    lost = mutation_tx['exons'][1]
    lost.update(exon_presence='D', coordinate_type='reference_only', ref_start0=target['exons'][1][0],
                ref_end0=target['exons'][1][1], start=None, end=None)
    mutation_tx['query_exons'] = [ex for i, ex in enumerate(mutation_tx['query_exons']) if i != 1]
    mutation_tx['query_cds_blocks'] = mutation_tx['query_exons']
    mutation_tx['mutations'] = [{'category': 'splice_site', 'exon': 1, 'start': 2073160, 'end': 2073162,
                                 'chrom': 'scaffoldSynthetic', 'coordinate_type': 'query_observed'},
                                {'category': 'indel', 'exon': 2, 'start': 2076100, 'end': 2076103,
                                 'chrom': 'scaffoldSynthetic', 'coordinate_type': 'query_observed'}]
    mutation = {'gene_key': 'mutation_demo', 'status': 'L', 'transcripts': [mutation_tx]}
    dense_tx = copy.deepcopy(mutation_tx)
    dense_tx['mutations'] += [{'category': cat, 'exon': (i % 4) + 1, 'start': 2080000 + i * 12,
                             'end': 2080002 + i * 12, 'chrom': 'scaffoldSynthetic',
                             'coordinate_type': 'query_observed'} for i, cat in enumerate(
                             ['premature_stop', 'start_loss', 'stop_loss', 'splice_site', 'compensation', 'deletion', 'indel'])]
    dense = {'gene_key': 'dense_events_demo', 'status': 'L', 'transcripts': [dense_tx]}
    result = {'query_name': 'Synthetic_query', 'ref_species': 'zebrafish', 'fixture_kind': 'synthetic',
              'figure_note': DISCLOSURE,
              'genes': [loss, intact, mutation, dense]}
    saved = copy.deepcopy(result)
    saved['genes'][0]['locus_validation']['conservation']['profile_file'] = pf.relative_to(out).as_posix()
    (out / 'result.json').write_text(json.dumps(saved, indent=2), encoding='utf-8')
    return result


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, default=ROOT / 'validation' / 'gallery')
    out = ap.parse_args().out.resolve()
    if out.exists():
        raise SystemExit('Synthetic output already exists; choose a fresh validation directory')
    import matplotlib
    result = build_fixture(out)
    created = figure2.create_figures(str(out), result, synteny_layout='both')
    lv = result['genes'][0]['locus_validation']
    profile = lv['conservation']['profile_file']
    with np.load(profile) as data:
        x, score, coverage = data['x'].copy(), data['score'].copy(), data['coverage'].copy()
    # Independent synthetic comparison, explicitly not empirical species curves.
    pf2 = out / 'comparison.npz'
    comparison_score = np.where(coverage > 0, np.minimum(99., score + 4.), score)
    np.savez_compressed(pf2, x=x, score=comparison_score, coverage=coverage)
    lv2 = copy.deepcopy(lv); lv2['conservation']['profile_file'] = str(pf2)
    tracks = [{'label': 'Synthetic_query', 'lv': lv, 'profile_file': profile},
              {'label': 'Synthetic_comparison_with_a_long_technical_sample_name', 'lv': lv2, 'profile_file': str(pf2)},
              {'label': 'Unavailable_fixture', 'lv': {}, 'profile_file': None}]
    created += figure_vista.create_multi_vista_figure(str(out), 'zebrafish', 'tbx4', lv, tracks)
    # Isolated samples, short blocks and a long no-alignment interval, all synthetic.
    sparse_profile = out / 'sparse.npz'
    sparse_score = np.zeros_like(x)
    for i in (105, 215, 505, 555, 987, 1080, 1455, 1580):
        sparse_score[i:i+7] = [52., 65., 76., 93., 85., 71., 55.]
    sparse_score[435] = 86.
    np.savez_compressed(sparse_profile, x=x, score=sparse_score, coverage=np.where(sparse_score > 0, 100., 0.))
    sparse = copy.deepcopy(lv)
    sparse['conservation']['profile_file'] = str(sparse_profile)
    sparse['assembly'] = {}
    sparse_track = {'label': 'Synthetic_sparse', 'lv': sparse, 'profile_file': str(sparse_profile)}
    created += figure_vista.create_multi_vista_figure(str(out), 'zebrafish', 'tbx4', sparse, [sparse_track], stem='sparse_tbx4')
    qc_profile = out / 'positive_control.npz'
    np.savez_compressed(qc_profile, x=x, score=np.full_like(x, 100.), coverage=np.full_like(x, 100.))
    qc_lv = copy.deepcopy(lv); qc_lv['assembly'] = {}; qc_lv['conservation']['profile_file'] = str(qc_profile)
    qc_track = {'label': 'Synthetic_positive_control', 'lv': qc_lv, 'profile_file': str(qc_profile)}
    created += figure_vista.create_multi_vista_figure(str(out), 'zebrafish', 'tbx4', qc_lv, [qc_track], stem='multi_tbx4_vista_qc')
    created += figure_vista.create_multi_vista_figure(str(out / 'multi_report'), 'zebrafish', 'tbx4', lv, tracks, style='report')
    created += figure_vista.create_multi_vista_figure(str(out), 'zebrafish', 'tbx4', lv, tracks[:1], stem='classic_tbx4', style='classic')
    created += figure_vista.create_vista_figures(str(out / 'report'), result, style='report')
    created += figure_synteny.create_synteny_figures(str(out), result, layout='both', orientation='raw')
    manifest = {'data_kind': 'synthetic regression fixtures, not empirical data',
        'python': platform.python_version(), 'numpy': np.__version__, 'matplotlib': matplotlib.__version__,
        'biological_n': 0, 'statistics': 'layout regression only, no inference',
        'parameters': {'width_mm': 180, 'png_dpi': 600, 'window_bp': 100, 'step_bp': 100,
                       'threshold_pct': 70, 'display_baseline_pct': 50, 'classic_fill_pct': 50},
        'inputs': {p.relative_to(out).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (out / 'result.json', Path(profile), pf2, sparse_profile, qc_profile)},
        'generator': Path(__file__).resolve().relative_to(ROOT).as_posix(),
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'outputs': [Path(f).resolve().relative_to(out).as_posix() for f in created]}
    (out / 'gallery_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    print('Created %d synthetic gallery outputs' % len(created))


if __name__ == '__main__':
    main()
