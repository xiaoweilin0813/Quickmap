# -*- coding: utf-8 -*-
"""Multi-query comparative VISTA pipeline for Quickmap v3.4.

Manifest TSV: species/label <TAB> genome.fa (header optional, relative paths
resolved against the manifest directory). All queries share one fixed reference
interval (target gene + nearest flanks in the chosen reference species).
"""
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

from .catalog import RefLibrary
from .config import Tools, default_threads, parallel_budget, prepare_scratch_env
from . import locus
from . import pipeline


def log(msg):
    pipeline.log(msg)


def _label_from_filename(name):
    if name.lower().endswith('.gz'):
        name = name[:-3]
    return os.path.splitext(name)[0]


def read_query_manifest(path):
    path = os.path.abspath(path)
    base = os.path.dirname(path)
    rows = []
    if os.path.isdir(path):
        # A folder of genome FASTA files is accepted as a multi-query manifest.
        for name in sorted(os.listdir(path)):
            if name.startswith('.') or name.startswith('~'):
                continue
            p = os.path.join(path, name)
            if not os.path.isfile(p) or not name.lower().endswith(pipeline.DNA_EXTS):
                continue
            if pipeline.classify_fasta(p) != 'dna':
                continue
            rows.append({'label': _label_from_filename(name), 'genome': os.path.abspath(p)})
        if not rows:
            raise RuntimeError('No genome FASTA files found in query folder: %s' % path)
        seen = {}
        for row in rows:
            key = row['label'].casefold()
            if key in seen:
                raise ValueError('Duplicate query label from filenames: %s and %s' % (seen[key], row['label']))
            seen[key] = row['label']
        return rows
    if not os.path.isfile(path):
        raise RuntimeError('Query manifest not found: %s' % path)
    with open(path, encoding='utf-8-sig') as fh:
        first = True
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            p = [x.strip() for x in line.split('\t')] if '\t' in line else line.split()
            if len(p) < 2:
                continue
            if first:
                first = False
                if (p[0].lower() in ('species', 'label', 'name', 'sample') and
                        p[1].lower() in ('genome', 'genome_fa', 'fasta', 'path', 'genome.fa')):
                    continue
            label = p[0]
            genome = p[1]
            if not os.path.isabs(genome):
                cand = os.path.join(base, genome)
                genome = cand if os.path.isfile(cand) else os.path.abspath(genome)
            if not os.path.isfile(genome):
                raise RuntimeError('Genome FASTA not found for %s: %s' % (label, genome))
            rows.append({'label': label, 'genome': genome})
    if not rows:
        raise RuntimeError('No query entries found in manifest: %s' % path)
    return rows


def _is_self_comparison(track, ref_species):
    lab = str(track.get('label', '')).lower().replace('_', ' ').replace('-', ' ')
    rs = str(ref_species or '').lower()
    from .figure2 import _species_display
    disp = _species_display(ref_species).lower()
    if rs and rs in lab:
        return True
    # match scientific name parts (e.g. danio rerio)
    parts = [p for p in disp.split() if len(p) > 2]
    if parts and all(p in lab for p in parts[:2]):
        return True
    lv = track.get('lv') or {}
    cons = lv.get('conservation') or {}
    m = lv.get('metrics') or {}
    tident = cons.get('target_cds_identity')
    tcov = cons.get('target_cds_coverage')
    if (tident is not None and float(tident) >= 99.0 and tcov is not None and float(tcov) >= 99.0
            and m.get('core_collinearity') == 'CONSERVED' and m.get('regional_collinearity') == 'CONSERVED'):
        return True
    return False


def run_multi_query(args):
    from . import figure_vista
    prepare_scratch_env()
    t0 = time.time()
    outdir = os.path.abspath(getattr(args, 'out', None) or 'quickmap3_multi_output')
    os.makedirs(outdir, exist_ok=True)
    workdir = os.path.join(outdir, 'work')
    os.makedirs(workdir, exist_ok=True)
    tools = Tools()
    lib = RefLibrary(getattr(args, 'ref_dir', None), tools)
    manifest_path = getattr(args, 'query_list', None) or getattr(args, 'input', None)
    if not manifest_path:
        raise RuntimeError('Multi-query mode requires --query-list or a folder of genome FASTAs')
    rows = read_query_manifest(manifest_path)
    # reference species
    if getattr(args, 'ref', None):
        row_ref = lib.resolve(args.ref)
        sp = row_ref['species']
        if not lib.installed(sp):
            if row_ref.get('custom') or not row_ref.get('genome_url'):
                raise RuntimeError('Reference %s not installed in %s' % (args.ref, lib.root))
            lib.download(sp)
        ref_method = 'user-specified'
    else:
        sp, _ = pipeline.select_reference(tools, lib, 'genome', rows[0]['genome'], outdir,
                                          os.path.join(outdir, 'logs'))
        ref_method = 'auto-selected by genome-wide Mash distance'
    log('Multi-query reference species: %s' % sp)
    tokens = pipeline.parse_gene_spec(getattr(args, 'gene', None))
    if not tokens:
        raise RuntimeError('Multi-query VISTA requires -g GENE (e.g. -g tbx4)')
    matched, warnings = lib.resolve_genes(sp, tokens)
    for w in warnings:
        log('  ! ' + w)
    if not matched:
        raise RuntimeError('None of the requested genes were found in reference species %s: %s' % (sp, ', '.join(tokens)))
    gene_keys = [r['gene_key'] for r in matched]
    refdir = lib.paths(sp)['dir']
    n_flanks = int(getattr(args, 'flanking_genes', 2) or 2)
    padding = int(getattr(args, 'flanking_padding', 5000) or 5000)
    max_dist = int(getattr(args, 'flanking_max_distance', 2000000) or 2000000)
    all_summary = []
    all_created = []
    sdir = os.path.join(outdir, 'summary'); os.makedirs(sdir, exist_ok=True)
    for gene_key in gene_keys:
        region = locus.select_locus_context(refdir, gene_key, n_flanks=n_flanks,
                                            max_distance=max_dist, padding=padding)
        if not region:
            log('  ! gene %s not found in reference gene index; skipped' % gene_key)
            continue
        gene_list = [gene_key] + [g for g in (region['left_keys'] + region['right_keys']) if g != gene_key]
        from .version import VERSION as _QM_VERSION
        query_threads = int(getattr(args, 'threads', 0) or default_threads())
        workers, per_thread = parallel_budget(len(rows), query_threads)
        qargs = SimpleNamespace(**vars(args))
        qargs.threads = per_thread if workers > 1 else query_threads

        def process_query(q):
            label = q['label']; genome = q['genome']
            qout = os.path.join(outdir, 'queries', label)
            proj_dir = os.path.join(qout, 'projection')
            os.makedirs(proj_dir, exist_ok=True)
            log('  [multi] %s -> %s (%s)' % (gene_key, label, genome))
            lv = None; gene_obj = None
            try:
                json_path = os.path.join(proj_dir, 'result.json')
                cargs = ['project', '--mode', 'genome', '--input', genome,
                         '--refdir', refdir, '--species', sp, '--outdir', proj_dir,
                         '--json', json_path, '--query-name', label,
                         '--threads', str(int(getattr(qargs, 'threads', 0) or 0)),
                         '--cache-dir', tools.cache_dir, '--gene', ','.join(gene_list)]
                pipeline._run_qmfast(tools, cargs, os.path.join(proj_dir, 'qmfast.log'))
                with open(json_path) as fh:
                    pj = json.load(fh)
                if pj.get('version') != _QM_VERSION:
                    pj['version'] = _QM_VERSION
                    with open(json_path, 'w') as fh:
                        json.dump(pj, fh)
                gmap = {g.get('gene_key'): g for g in pj.get('genes', [])}
                gene_obj = gmap.get(gene_key)
                if gene_obj is None:
                    raise RuntimeError('target gene %s missing from qmfast output' % gene_key)
                lv = locus.validate_gene(tools, lib, sp, genome, 'genome', gene_obj, qout, qargs,
                                         precomputed_flanks=gmap)
            except Exception as exc:
                log('  ! multi-query failed for %s %s: %s' % (gene_key, label, exc))
            status = (gene_obj or {}).get('status', '?')
            vstat = (lv or {}).get('validation_status', 'unavailable')
            log('    %s status=%s validation=%s' % (label, status, vstat))
            return label, gene_obj, lv

        if workers > 1:
            with ThreadPoolExecutor(max_workers=workers, thread_name_prefix='quickmap-multi') as pool:
                futures = [pool.submit(process_query, q) for q in rows]
                results = [f.result() for f in futures]
        else:
            results = [process_query(q) for q in rows]
        tracks = []
        lv_ref = None
        for label, gene_obj, lv in results:
            if lv and lv.get('reference'):
                if lv_ref is None:
                    lv_ref = lv
                pf = (lv.get('conservation') or {}).get('profile_file')
                tracks.append({'label': label, 'species': label, 'profile_file': pf,
                               'validation_name': lv.get('validation_name'),
                               'validation_status': lv.get('validation_status'),
                               'original_status': (gene_obj or {}).get('status', 'N'),
                               'query_chrom': (lv.get('synteny') or {}).get('query_context_region', {}).get('chrom', ''),
                               'lv': lv, 'gene_obj': gene_obj})
            else:
                tracks.append({'label': label, 'species': label, 'profile_file': None,
                               'validation_name': 'unavailable', 'validation_status': '', 'lv': {}, 'gene_obj': gene_obj})
        if lv_ref is None:
            log('  ! no query produced a valid reference locus for %s; skipped' % gene_key)
            continue
        vista_style = getattr(args, 'vista_style', 'publication') or 'publication'
        for tr in tracks:
            tr['self_comparison'] = _is_self_comparison(tr, sp)
        include_self = bool(getattr(args, 'include_self', False))
        main_tracks = [t for t in tracks if not t.get('self_comparison')]
        qc_tracks = [t for t in tracks if t.get('self_comparison')]
        if include_self or not main_tracks:
            main_tracks = tracks
            qc_tracks = []
        order = [r['label'] for r in rows]
        created = figure_vista.create_multi_vista_figure(outdir, sp, gene_key, lv_ref, main_tracks,
                                                         query_order=order,
                                                         stem='multi_%s_vista' % gene_key,
                                                         style=vista_style)
        all_created.extend(created)
        if qc_tracks:
            try:
                qc_files = figure_vista.create_multi_vista_figure(
                    outdir, sp, gene_key, lv_ref, qc_tracks, query_order=order,
                    stem='multi_%s_vista_qc' % gene_key, style=vista_style)
                all_created.extend(qc_files)
                log('  [QC] self-comparison track(s) written to multi_%s_vista_qc.*' % gene_key)
            except Exception as exc:
                log('  ! QC self-comparison figure failed: %s' % exc)
        for tr in tracks:
            lv = tr.get('lv') or {}
            m = lv.get('metrics') or {}
            syn = lv.get('synteny') or {}
            cons = lv.get('conservation') or {}
            all_summary.append({
                'gene_key': gene_key, 'label': tr['label'], 'query_genome': next((r['genome'] for r in rows if r['label'] == tr['label']), ''),
                'original_status': tr.get('original_status', ''),
                'validation_status': lv.get('validation_status', ''), 'validation_name': lv.get('validation_name', ''),
                'synteny': syn.get('status', ''), 'anchor_recovery': m.get('anchor_recovery', ''),
                'regional_collinearity': m.get('regional_collinearity', ''),
                'query_orientation': m.get('query_orientation', ''),
                'core_collinearity': m.get('core_collinearity', ''),
                'core_anchors': ','.join(m.get('core_anchors') or []),
                'core_kendall_tau': m.get('core_kendall_tau'),
                'core_order_pairs': m.get('core_order_pairs', ''),
                'core_strand_consistency': m.get('core_strand_consistency', ''),
                'discordant_anchors': ';'.join(d.get('gene', '') for d in (m.get('discordant_anchors') or []) if isinstance(d, dict)),
                'local_bracketing': m.get('local_bracketing', ''),
                'local_inversion': m.get('local_inversion', ''),
                'anchor_orthology': m.get('anchor_orthology', ''),
                'target_cds_coverage': m.get('target_cds_coverage', ''),
                'target_cds_match_pct': m.get('target_cds_match_pct', ''),
                'target_cds_identity': m.get('target_cds_identity', ''),
                'alignment_mode': cons.get('alignment_mode', ''),
                'self_comparison': 'yes' if tr.get('self_comparison') else 'no',
                'figure_group': ('QC' if tr.get('self_comparison') and not include_self and qc_tracks else 'main'),
                'profile_file': cons.get('profile_file', ''),
            })
    # summary tables
    with open(os.path.join(sdir, 'multi_query_summary.tsv'), 'w') as fh:
        cols = ['gene_key', 'label', 'query_genome', 'original_status', 'validation_status',
                'validation_name', 'synteny', 'anchor_recovery', 'regional_collinearity',
                'query_orientation', 'core_collinearity', 'core_anchors', 'core_kendall_tau',
                'core_order_pairs', 'core_strand_consistency', 'discordant_anchors',
                'local_bracketing', 'local_inversion', 'anchor_orthology',
                'target_cds_coverage', 'target_cds_match_pct', 'target_cds_identity',
                'alignment_mode', 'self_comparison', 'figure_group', 'profile_file']
        fh.write('\t'.join(cols) + '\n')
        for r in all_summary:
            fh.write('\t'.join(str(r.get(c, '')).replace('\t', ' ') for c in cols) + '\n')
    with open(os.path.join(sdir, 'multi_query_status_matrix.tsv'), 'w') as fh:
        labels = [r['label'] for r in rows]
        fh.write('gene_key\t' + '\t'.join(labels) + '\n')
        for gk in gene_keys:
            vals = []
            for lb in labels:
                hit = next((x for x in all_summary if x['gene_key'] == gk and x['label'] == lb), None)
                vals.append((hit.get('validation_status') or hit.get('original_status') or 'NA') if hit else 'NA')
            fh.write(gk + '\t' + '\t'.join(vals) + '\n')
    elapsed = time.time() - t0
    try:
        from . import preview_report
        payload = preview_report.multi_payload(args, outdir, sp, ref_method, rows, gene_keys,
                                               all_summary, all_created, elapsed)
        preview_report.write_preview_report(outdir, payload, tools)
        log('Report   : %s' % os.path.join(outdir, 'quickmap_report.md'))
    except Exception as exc:
        log('! detailed report generation failed: %s' % exc)
    log('Multi-query done in %.2f s. Outputs: %s' % (elapsed, outdir))
    if all_created:
        log('Figures: %s' % ', '.join(os.path.basename(f) for f in all_created))
    return 0
