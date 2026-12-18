# -*- coding: utf-8 -*-
"""Detailed quickmap-preview analysis, methods and dependency report (.md and .log)."""
import datetime
import os
import platform
import re
import shutil
import subprocess

from .version import VERSION, RELEASE_NAME, PROJECT_URL, CONTACT_EMAIL, AUTHOR

_VERSION_CACHE = {}
_SOFTWARE_CACHE = {}


def _cmd_version(cmd):
    key = tuple(cmd)
    if key in _VERSION_CACHE:
        return _VERSION_CACHE[key]
    val = ''
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, timeout=10)
        for line in (p.stdout or '').splitlines():
            s = line.strip()
            if s:
                val = s[:160]
                break
    except Exception:
        val = ''
    _VERSION_CACHE[key] = val
    return val


def _pkg_version(name):
    try:
        from importlib import metadata
        return metadata.version(name)
    except Exception:
        return ''


def software_versions(tools=None):
    if tools is None:
        from .config import Tools
        tools = Tools()
    cache_key = (getattr(tools, 'qmfast', ''), getattr(tools, 'miniprot', ''),
                 getattr(tools, 'lastz', ''), getattr(tools, 'cache_dir', ''))
    if cache_key in _SOFTWARE_CACHE:
        return dict(_SOFTWARE_CACHE[cache_key])
    qmfast_ver = 'not available'
    if tools.qmfast and os.path.exists(tools.qmfast):
        qmfast_ver = _cmd_version([tools.qmfast, 'version']) or 'qmfast (bundled with Quickmap)'
        if 'qmfast' not in qmfast_ver.lower():
            qmfast_ver = 'qmfast ' + qmfast_ver
    sdust_bin = os.environ.get('QUICKMAP3_SDUST') or shutil.which('sdust')
    sdust_ver = _cmd_version([sdust_bin, '--version']) if sdust_bin else 'not found'
    if not sdust_ver or 'usage' in sdust_ver.lower():
        sdust_ver = 'sdust (present)' if sdust_bin else 'not found'
    mm2_bin = shutil.which('minimap2')
    try:
        from .locus import _find_minimap2
        mm2_bin = _find_minimap2() or mm2_bin
    except Exception:
        pass
    result = {
        'Quickmap': VERSION + ' (' + RELEASE_NAME + ')',
        'Python': platform.python_version(),
        'Platform': platform.platform(),
        'NumPy': _pkg_version('numpy') or 'not installed',
        'Matplotlib': _pkg_version('matplotlib') or 'not installed',
        'qmfast': qmfast_ver,
        'miniprot': _cmd_version([tools.miniprot, '--version']) if tools.miniprot else 'not found',
        'minimap2': _cmd_version([mm2_bin, '--version']) if mm2_bin else 'not found',
        'LASTZ': _cmd_version([tools.lastz, '--version']) if tools.lastz else 'not found',
        'sdust': sdust_ver,
        'pdfunite': _cmd_version([shutil.which('pdfunite'), '-v']) if shutil.which('pdfunite') else 'not installed (optional)',
    }
    _SOFTWARE_CACHE[cache_key] = dict(result)
    return result


DEPENDENCIES = [
    ('Quickmap / qmfast', 'Analysis workflow, Rust projection engine, scoring and figures',
     'MIT', PROJECT_URL,
     'Xiao W. Quickmap: rapid protein-to-genome window projection and comparative synteny/VISTA analysis. ' + PROJECT_URL),
    ('TOGA / TOGA2 (classification framework)', 'Gene orthology and loss-status classification scheme followed by qmfast; TOGA2 itself is not executed',
     'MIT (TOGA/TOGA2 software; not bundled)', 'https://github.com/hillerlab/TOGA2',
     'Kirilenko BM et al. Integrating gene annotation with orthology inference at scale. Science. 2023;380(6643):eabn3107. '
     'doi:10.1126/science.abn3107; Malovichko Y et al. Accurate, comprehensive gene annotation and ortholog identification '
     'across thousands of vertebrate genomes with TOGA2. bioRxiv 2026. doi:10.64898/2026.06.30.735536. '
     'Repositories: https://github.com/hillerlab/TOGA and https://github.com/hillerlab/TOGA2'),
    ('miniprot', 'Protein-to-genome alignment (invoked by qmfast)',
     'MIT', 'https://github.com/lh3/miniprot',
     'Li H. Protein-to-genome alignment with miniprot. Bioinformatics. 2023;39(1):btad014.'),
    ('minimap2', 'Local nucleotide alignment in secondary locus validation',
     'MIT', 'https://github.com/lh3/minimap2',
     'Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094-3100.'),
    ('LASTZ', 'Pairwise local alignment for comparative conservation profiles',
     'MIT', 'https://github.com/lastz/lastz',
     'Harris RS. Improved pairwise alignment of genomic DNA. PhD thesis, The Pennsylvania State University, 2007.'),
    ('sdust', 'Low-complexity masking for conservation sensitivity audit',
     'MIT', 'https://github.com/lh3/sdust',
     'Li H. sdust: symmetric DUST low-complexity masker (https://github.com/lh3/sdust).'),
    ('VISTA (visualization concept)', 'Conservation plot presentation follows the VISTA concept; Quickmap uses an independent implementation and does not include VISTA code or call the VISTA web service',
     'Not bundled (attribution only)', 'https://genome.lbl.gov/vista/index.shtml',
     'Mayor C et al. VISTA: visualizing global DNA sequence alignments of arbitrary length. Bioinformatics. 2000;16(11):1046-1047. '
     'doi:10.1093/bioinformatics/16.11.1046; Frazer KA et al. VISTA: computational tools for comparative genomics. '
     'Nucleic Acids Res. 2004;32(Web Server issue):W273-W279. doi:10.1093/nar/gkh458'),
    ('Mash-distance estimator', 'Fixed-rate MinHash genome distance for reference ranking',
     'Free software (Mash reference implementation)', 'https://github.com/marbl/Mash',
     'Ondov BD et al. Mash: fast genome and metagenome distance estimation using MinHash. Genome Biol. 2016;17:132. '
     'The distance estimator follows the Mash formula and is implemented inside qmfast.'),
    ('NumPy', 'Array computation for profiles and statistics', 'BSD-3-Clause', 'https://numpy.org',
     'Harris CR et al. Array programming with NumPy. Nature. 2020;585:357-362.'),
    ('Matplotlib', 'Publication-grade vector and raster figure rendering', 'Matplotlib License (PSF-based)',
     'https://matplotlib.org', 'Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng. 2007;9(3):90-95.'),
    ('Poppler (pdfunite)', 'Merging per-gene PDF pages (optional)', 'GPL-2.0/GPL-3.0 (external executable)',
     'https://poppler.freedesktop.org', 'Poppler PDF utilities project (https://poppler.freedesktop.org).'),
]


def _table(headers, rows):
    out = ['| ' + ' | '.join(str(h) for h in headers) + ' |',
           '| ' + ' | '.join('---' for _ in headers) + ' |']
    for row in rows:
        out.append('| ' + ' | '.join('' if v is None else str(v).replace('|', '/').replace('\n', ' ')
                                     for v in row) + ' |')
    return '\n'.join(out)


def _fmt(v, digits=4):
    if v is None:
        return ''
    if isinstance(v, bool):
        return 'yes' if v else 'no'
    if isinstance(v, float):
        return ('%.' + str(digits) + 'f') % v
    if isinstance(v, (list, tuple)):
        return ', '.join(str(x) for x in v)
    return str(v)


def _summary_table(d):
    return _table(['metric', 'value'], [(k, _fmt(v)) for k, v in d.items()])


def _gene_events(gene):
    muts = []
    for t in gene.get('transcripts', []) or []:
        for m in t.get('mutations', []) or []:
            mm = dict(m)
            mm.setdefault('projection', t.get('tx_name', ''))
            muts.append(mm)
    counts = {}
    for m in muts:
        cat = str(m.get('category') or m.get('type') or 'other')
        counts[cat] = counts.get(cat, 0) + 1
    return muts, counts


def gene_payload(gene):
    lv = gene.get('locus_validation') or {}
    metrics = dict(lv.get('metrics') or {})
    cons = dict(lv.get('conservation') or {})
    syn = dict(lv.get('synteny') or {})
    asm = dict(lv.get('assembly') or {})
    txs = []
    for t in gene.get('transcripts', []) or []:
        txs.append({
            'tx_name': t.get('tx_name', ''),
            'has_query': t.get('has_query', False),
            'loss_status': t.get('loss_status', ''),
            'orthology_class': t.get('orthology_class', ''),
            'is_paralog': t.get('is_paralog', False),
            'orthology_score': t.get('orthology_score'),
            'query_region': ('%s:%s-%s(%s)' % (t.get('query_chrom', ''), t.get('query_start0', ''), t.get('query_end0', ''), t.get('strand', '')))
                            if t.get('has_query') else '',
            'identity': t.get('identity'), 'coverage': t.get('coverage'),
            'status_reason': t.get('status_reason', ''),
        })
    muts, counts = _gene_events(gene)
    return {
        'gene_key': gene.get('gene_key', ''),
        'gene_name': gene.get('gene_name', ''),
        'status': gene.get('status', ''),
        'status_reason': gene.get('status_reason', ''),
        'ref_region': '%s:%s-%s(%s)' % (gene.get('ref_chrom', ''), gene.get('ref_start1', ''),
                                         gene.get('ref_end', ''), gene.get('ref_strand', '')),
        'validation_status': lv.get('validation_status', ''),
        'validation_name': lv.get('validation_name', ''),
        'validation_reason': lv.get('reason', ''),
        'metrics': metrics,
        'synteny': syn,
        'conservation': cons,
        'assembly': asm,
        'transcripts': txs,
        'mutations': muts,
        'mutation_counts': counts,
    }


def single_payload(j, args, res, ref_rows, selection_mode, mode, dna_path, protein_path,
                   elapsed, figs, outdir):
    genes = [gene_payload(g) for g in j.get('genes', []) or []]
    mut_total = sum(len(g['mutations']) for g in genes)
    return {
        'flow': 'single-genome / window analysis',
        'mode': mode,
        'inputs': [{'label': j.get('query_name', ''), 'path': dna_path,
                    'note': ('protein FASTA: ' + protein_path) if protein_path else 'auto-detected targets'}],
        'reference': {
            'species': j.get('ref_species', ''),
            'method': selection_mode,
            'rows': ref_rows or [],
        },
        'parameters': {
            'window_bp': getattr(args, 'vista_window', 100),
            'step_bp': getattr(args, 'vista_step', 5),
            'conservation_threshold': getattr(args, 'vista_threshold', 70.0),
            'validate_loss': getattr(args, 'validate_loss', 'auto'),
            'synteny_layout': getattr(args, 'synteny_layout', 'both'),
            'vista_style': getattr(args, 'vista_style', 'publication'),
            'threads': getattr(args, 'threads', 0),
            'flanking_genes': getattr(args, 'flanking_genes', 2),
            'flanking_padding_bp': getattr(args, 'flanking_padding', 5000),
            'synteny_orientation': getattr(args, 'synteny_orientation', 'normalized'),
        },
        'genes': genes,
        'elapsed_s': elapsed,
        'figures': figs or [],
        'outdir': outdir,
        'query_summary': {
            'genes': len(genes),
            'transcripts': sum(len(g['transcripts']) for g in genes),
            'mutations': mut_total,
            'projected_transcripts': sum(1 for g in genes for t in g['transcripts'] if t.get('has_query')),
        },
    }


def panel_gene_payload(key, lv, params):
    tracks = []
    for i, t in enumerate(lv.get('tracks', []) or []):
        st = t.get('statistics') or {}
        tgt = st.get('target') or {}
        ov = st.get('overview') or {}
        q = t.get('query') or {}
        tracks.append({
            'index': i,
            'role': t.get('role', ''),
            'label': t.get('label', ''),
            'mash_distance': t.get('distance'),
            'strand': t.get('strand', ''),
            'query_region': '%s:%s-%s' % (q.get('chrom', ''), q.get('start', ''), q.get('end', '')),
            'n_blocks': t.get('n_blocks', ''),
            'target_windows': tgt.get('windows', ''),
            'target_aligned': tgt.get('aligned', ''),
            'target_positive': tgt.get('positive', ''),
            'target_high_ge_threshold': tgt.get('high', ''),
            'target_no_alignment': tgt.get('no_alignment', ''),
            'target_unknown': tgt.get('unknown', ''),
            'target_dust_sensitive': tgt.get('dust_sensitive', ''),
            'target_max_score': tgt.get('maximum'),
            'overview_windows': ov.get('windows', ''),
            'overview_high_ge_threshold': ov.get('high', ''),
            'overview_max_score': ov.get('maximum'),
            'unmapped_gap_count': (t.get('assembly') or {}).get('unmapped_gap_count', ''),
        })
    ref = lv.get('reference') or {}
    tgt = ref.get('target') or {}
    return {
        'gene_key': key,
        'ref_species': lv.get('ref_species', ''),
        'annotation_name': lv.get('annotation_name', ''),
        'ref_coordinate_system': '0-based half-open',
        'reference_interval': '%s:%s-%s' % (ref.get('chrom', ''), ref.get('start', ''), ref.get('end', '')),
        'target_interval': '%s:%s-%s' % (tgt.get('chrom', ''), tgt.get('start', ''), tgt.get('end', '')),
        'conservation': lv.get('conservation') or {},
        'tracks': tracks,
        'params': params,
    }


def panel_payload(args, outdir, rank, panel_genes, figs, elapsed):
    params = {
        'window_bp': getattr(args, 'vista_window', 100),
        'step_bp': getattr(args, 'vista_step', 5),
        'conservation_threshold': getattr(args, 'vista_threshold', 70.0),
        'vista_style': getattr(args, 'vista_style', 'journal'),
        'threads': getattr(args, 'threads', 0),
        'flanking_genes': getattr(args, 'flanking_genes', 2),
        'flanking_padding_bp': getattr(args, 'flanking_padding', 5000),
    }
    return {
        'flow': 'four-reference comparative VISTA (' + str(getattr(args, 'clade', '') or 'teleost') + ')',
        'mode': 'genome',
        'inputs': [{'label': q, 'path': rank.get('query_sources', {}).get(q, '')}
                   for q in rank.get('queries', [])],
        'reference': {
            'species': rank.get('reference', ''),
            'method': 'auto-selected by mean Mash distance across query genomes' if not getattr(args, 'ref', None)
                      else 'user-specified within four-reference panel',
            'clade': getattr(args, 'clade', ''),
            'ranking': rank,
            'rows': [],
        },
        'parameters': params,
        'genes': [],
        'panel_genes': panel_genes,
        'elapsed_s': elapsed,
        'figures': figs or [],
        'outdir': outdir,
    }


def multi_payload(args, outdir, sp, ref_method, rows, gene_keys, all_summary, all_created, elapsed):
    params = {
        'window_bp': getattr(args, 'vista_window', 100),
        'step_bp': getattr(args, 'vista_step', 5),
        'conservation_threshold': getattr(args, 'vista_threshold', 70.0),
        'vista_style': getattr(args, 'vista_style', 'publication'),
        'threads': getattr(args, 'threads', 0),
        'flanking_genes': getattr(args, 'flanking_genes', 2),
        'flanking_padding_bp': getattr(args, 'flanking_padding', 5000),
    }
    return {
        'flow': 'multi-query comparative VISTA',
        'mode': 'genome',
        'inputs': [{'label': r['label'], 'path': r['genome']} for r in rows],
        'reference': {'species': sp, 'method': ref_method, 'rows': []},
        'parameters': params,
        'genes': [],
        'multi_summary': all_summary,
        'multi_gene_keys': gene_keys,
        'elapsed_s': elapsed,
        'figures': all_created or [],
        'outdir': outdir,
    }


def methods_markdown(ctx):
    p = ctx.get('parameters', {})
    refsp = (ctx.get('reference') or {}).get('species') or 'the selected reference species'
    w = p.get('window_bp', 100)
    step = p.get('step_bp', 5)
    thr = p.get('conservation_threshold', 70.0)
    flow = ctx.get('flow', '')
    lines = []
    lines.append('## Publication-grade Methods')
    lines.append('')
    lines.append('### Data inputs and coordinate conventions')
    lines.append('DNA inputs were supplied as FASTA files (plain or gzip-compressed). Window/assembly mode was '
                 'determined automatically (genome mode when total length or longest contig was at least 10 Mb; '
                 'otherwise window mode). Unless stated otherwise, reference gene and exon intervals follow the '
                 'source annotation with 1-based gene starts converted to 0-based half-open intervals; exported '
                 'locus panels and all reported query intervals are 0-based half-open. Original query coordinates '
                 'are preserved; orientation normalization is used only for comparison and plotting copies.')
    lines.append('')
    lines.append('### Reference selection')
    lines.append('When --ref was omitted, a reference species was selected automatically from the installed '
                 'animal reference library. For short window inputs, a protein 6-mer prefilter (six-frame '
                 'translation against canonical reference proteomes, implemented in qmfast) ranked compatible '
                 'reference species. For genome-scale inputs and comparative panels, canonical 21-mer sketches '
                 'with fixed-rate 1/2048 sampling were compared using the Mash distance estimator '
                 'd = -ln(2c/(a+b))/21, where a, b and c are the numbers of query, reference and shared hashes, '
                 'respectively. In the four-reference teleost comparison (zebrafish, stickleback, northern '
                 'pike and medaka; run automatically for genome input when the four references are installed, '
                 'with --clade teleost kept as an optional explicit switch), each query genome was sketched against all four references in '
                 'parallel; the reference with the smallest equal-weight mean distance across queries was used '
                 'for annotation, with ties resolved deterministically by species key. If --ref was provided, '
                 'that species was used. Distances are approximate genome-wide similarity rankings and are not '
                 'converted to divergence times.')
    lines.append('')
    lines.append('### Primary projection and loss classification')
    lines.append('Protein-to-genome projection was performed with miniprot through the Quickmap Rust engine '
                 '(qmfast). For genome mode, target genes were resolved in ' + str(refsp) + ' from the '
                 'reference annotation or input protein FASTA; for window mode, genes were auto-detected from '
                 'the selected reference proteome when -g was omitted. Alignments were evaluated for query '
                 'coverage, identity, orthology class, paralog status, frameshifts, premature stops, splice '
                 'changes and exon presence following the TOGA/TOGA2 orthology and gene-loss classification '
                 'framework. The Rust engine implements projection and classification directly and does not '
                 'invoke the TOGA2 Nextflow pipeline. When loss calls are used, cite Kirilenko et al. 2023 '
                 'Science and Malovichko et al. 2026 bioRxiv (https://github.com/hillerlab/TOGA2). No '
                 'biological decision thresholds were altered in ' + RELEASE_NAME + '. Full allele-level '
                 'variants, exon statuses and per-transcript trajectories are written to result.json, '
                 'summary/mutations.tsv, summary/exon_status.tsv and quickmap_output/report.txt.')
    lines.append('')
    lines.append('### Secondary locus validation')
    lines.append('For genes selected by --validate-loss (default: all), flanking genes were projected and '
                 'orientation-normalized core collinearity, strand consistency, anchor orthology, local '
                 'bracketing, assembly gaps and target CDS conservation were evaluated. Local nucleotide '
                 'alignments used minimap2 and region extraction was followed by conservation profiling. '
                 'Secondary evidence supports or refutes the primary projection call but does not overwrite '
                 'the original status. Query orientation is inferred from immediate flanking anchors; '
                 'orientation-normalized copies are used only for comparative metrics and plotting.')
    lines.append('')
    lines.append('### Comparative VISTA and microsynteny')
    lines.append('For comparative panels and multi-query analyses, a shared reference interval was defined by '
                 'the target gene and its nearest protein-coding flanks. Pairwise local alignments were '
                 'computed with LASTZ for each assembly within anchor-bounded partitions that require '
                 'consistent flank orientation and identity >= 0.45 and coverage >= 0.40. For each valid '
                 'reference window, the conservation score was 100 x the maximum number of exact matching '
                 'bases in a single local alignment divided by the number of valid reference bases; ties '
                 'were resolved by higher paired coverage and distinct hits were not spliced. Default '
                 'parameters were a ' + str(w) + ' bp window, ' + str(step) + ' bp step and a ' + str(thr) +
                 '% fill threshold. Low-complexity sensitivity was audited by removing entire hits touching '
                 'sdust-masked bases and reporting whether score or tie-breaking coverage changed; raw scores '
                 'remain in the main track. Windows with no alignment, all-N reference content and absent '
                 'sampling were distinguished; curves were not interpolated across unaligned, missing or gap '
                 'regions, and isolated points were not expanded into artificial peaks.')
    lines.append('')
    lines.append('### Visualization')
    lines.append('Projection, VISTA and microsynteny figures were exported in PDF, editable SVG and 600 dpi PNG '
                 'where applicable, using orientation-normalized query display coordinates with original '
                 'coordinates retained in data tables. The four-reference journal layout displays the '
                 'selected reference model at top, the remaining references ordered by Mash distance, and '
                 'query genomes on one shared reference axis; panel.json stores parameters, digests, '
                 'anchors, search ranges and window statistics for deterministic offline redraw. '
                 'Per-format PDF/SVG/PNG export can run in parallel; graphical output is deterministic and '
                 'does not alter numeric results. Conservation plot presentation follows the VISTA concept '
                 '(Mayor et al., Bioinformatics 2000;16:1046-1047; Frazer et al., Nucleic Acids Res 2004;32:W273-W279; '
                 'https://genome.lbl.gov/vista/index.shtml). Quickmap uses an independent implementation and does '
                 'not include VISTA code or call the VISTA web service.')
    lines.append('')
    lines.append('### Software, availability and reproducibility')
    lines.append('Analyses were run with ' + RELEASE_NAME + ' (' + VERSION + '; ' + PROJECT_URL + '; '
                 'author ' + AUTHOR + ', ' + CONTACT_EMAIL + '). The qmfast engine is implemented in Rust and '
                 'orchestrates miniprot; secondary validation uses minimap2; comparative conservation uses '
                 'LASTZ and sdust; figures use Matplotlib and NumPy. Executable command line, parameters, '
                 'reference selection tables, input hashes and software versions are recorded in this report '
                 'and in result.json / panel.json / distances.json. External tools and reference genomes are '
                 'not redistributed with Quickmap and remain under their own licenses; see '
                 'THIRD_PARTY_NOTICES.md in the distribution.')
    return '\n'.join(lines)


def _render_markdown(payload, tools=None, versions=None):
    ts = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    versions = versions or software_versions(tools)
    lines = []
    lines.append('# Quickmap analysis report (' + RELEASE_NAME + ' ' + VERSION + ')')
    lines.append('')
    lines.append('Generated: ' + ts)
    lines.append('')
    lines.append('- Author: ' + AUTHOR + ' <' + CONTACT_EMAIL + '>')
    lines.append('- Project: ' + PROJECT_URL)
    lines.append('- Output directory: ' + str(payload.get('outdir', '')))
    lines.append('- Workflow: ' + str(payload.get('flow', '')))
    lines.append('- Input mode: ' + str(payload.get('mode', '')))
    if payload.get('elapsed_s') is not None:
        lines.append('- Wall time: %.2f s' % float(payload['elapsed_s']))
    lines.append('- Command: ' + ' '.join(os.sys.argv))
    lines.append('')
    lines.append('## 1. Inputs')
    lines.append('')
    inputs = payload.get('inputs') or []
    if inputs:
        rows = []
        for x in inputs:
            if isinstance(x, dict):
                rows.append([x.get('label', ''), x.get('path', ''), x.get('note', '')])
            else:
                rows.append(['', x, ''])
        lines.append(_table(['label', 'path / content', 'note'], rows))
    else:
        lines.append('(none recorded)')
    lines.append('')
    ref = payload.get('reference') or {}
    lines.append('## 2. Reference selection')
    lines.append('')
    lines.append('- Selected reference species: ' + str(ref.get('species', '')))
    lines.append('- Selection method: ' + str(ref.get('method', '')))
    if ref.get('clade'):
        lines.append('- Clade preset: ' + str(ref.get('clade')))
    rows = ref.get('rows') or []
    if rows:
        headers = list(dict.fromkeys(k for r in rows for k in r.keys()))
        lines.append('')
        lines.append(_table(headers, [[r.get(h, '') for h in headers] for r in rows]))
    rank = ref.get('ranking') or {}
    if rank:
        lines.append('')
        lines.append('### Mash distances (canonical 21-mer, fixed-rate 1/2048)')
        lines.append('')
        lines.append('- Metric: ' + str(rank.get('metric', '')))
        lines.append('- Reference: ' + str(rank.get('reference', '')) + ' | other references (near to far): '
                     + ', '.join(rank.get('references', []) or []))
        lines.append('- Queries (ordered): ' + ', '.join(rank.get('queries', []) or []))
        lines.append('')
        keys = list((rank.get('assemblies') or {}).keys())
        if keys:
            lines.append('Species / assembly: ' + '; '.join('%s = %s (%s)' % (
                k, rank.get('names', {}).get(k, ''), rank.get('assemblies', {}).get(k, '')) for k in keys))
            lines.append('')
        qd = rank.get('query_distances') or {}
        if qd:
            rk = qd[next(iter(qd))]
            rows2 = [[q] + [_fmt(qd[q].get(s), 5) for s in rk.keys()] for q in qd]
            lines.append(_table(['query'] + list(rk.keys()), rows2))
            lines.append('')
        if rank.get('mean_distances'):
            lines.append(_table(['reference', 'mean distance across queries'],
                                [[s, _fmt(rank['mean_distances'].get(s), 5)] for s in rank['mean_distances']]))
            lines.append('')
        if rank.get('reference_distances'):
            lines.append(_table(['reference', 'distance to selected top reference'],
                                [[s, _fmt(v, 5)] for s, v in rank['reference_distances'].items()]))
            lines.append('')
        if rank.get('query_counts'):
            lines.append('Raw hash counts (query_hashes, ref_hashes, shared_hashes):')
            lines.append('')
            rows3 = []
            for q, d in rank['query_counts'].items():
                for s, vals in d.items():
                    rows3.append([q, s, vals[0], vals[1], vals[2]])
            lines.append(_table(['query', 'reference', 'query_hashes', 'ref_hashes', 'shared_hashes'], rows3))
            lines.append('')
    lines.append('## 3. Analysis results')
    lines.append('')
    if payload.get('query_summary'):
        lines.append('### Run summary')
        lines.append('')
        lines.append(_summary_table(payload['query_summary']))
        lines.append('')
    genes = payload.get('genes') or []
    for g in genes:
        lines.append('### Gene ' + str(g.get('gene_key', '')))
        lines.append('')
        lines.append('- Reference locus: ' + str(g.get('ref_region', '')))
        lines.append('- Primary projection status: ' + str(g.get('status', '')) +
                     ((' (' + g.get('status_reason', '') + ')') if g.get('status_reason') else ''))
        lines.append('- Secondary validation: ' + str(g.get('validation_name', '') or 'not performed') +
                     ' [' + str(g.get('validation_status', '') or 'n/a') + ']')
        if g.get('validation_reason'):
            lines.append('- Validation rationale: ' + str(g['validation_reason']))
        lines.append('')
        if g.get('transcripts'):
            lines.append('#### Transcripts')
            lines.append('')
            lines.append(_table(
                ['transcript', 'has_query', 'loss_status', 'orthology_class', 'paralog', 'orthology_score',
                 'query_region', 'identity', 'coverage', 'reason'],
                [[t.get('tx_name', ''), _fmt(t.get('has_query')), t.get('loss_status', ''),
                  t.get('orthology_class', ''), _fmt(t.get('is_paralog')), _fmt(t.get('orthology_score')),
                  t.get('query_region', ''), _fmt(t.get('identity')), _fmt(t.get('coverage')),
                  t.get('status_reason', '')] for t in g['transcripts']]))
            lines.append('')
        if g.get('mutations'):
            lines.append('#### Variants / mutations (' + str(len(g['mutations'])) + ')')
            lines.append('')
            if g.get('mutation_counts'):
                lines.append('Counts by category: ' + ', '.join('%s=%d' % (k, v) for k, v in sorted(g['mutation_counts'].items())))
                lines.append('')
            rows = []
            for m in g['mutations']:
                rows.append([m.get('projection', ''), m.get('exon', ''), m.get('category', m.get('type', '')),
                             m.get('type', ''), m.get('ref_codon', ''), m.get('chrom', ''),
                             m.get('start', ''), m.get('end', ''), m.get('description', '')])
            lines.append(_table(['projection', 'exon', 'category', 'type', 'ref_codon', 'chrom', 'start', 'end', 'description'], rows))
            lines.append('')
        if not g.get('transcripts') and not g.get('mutations'):
            # multi summary / validation-only genes
            pass
        if g.get('metrics'):
            lines.append('#### Secondary validation metrics')
            lines.append('')
            lines.append(_summary_table(g['metrics']))
            lines.append('')
        if g.get('conservation'):
            lines.append('#### Conservation profile summary')
            lines.append('')
            cons = g['conservation']
            keep = {k: v for k, v in cons.items() if not isinstance(v, (list, dict))}
            if keep:
                lines.append(_summary_table(keep))
                lines.append('')
        if g.get('synteny'):
            syn = g['synteny']
            keep = {k: v for k, v in syn.items() if not isinstance(v, (list, dict))}
            if keep:
                lines.append('#### Synteny summary')
                lines.append('')
                lines.append(_summary_table(keep))
                lines.append('')
    multi = payload.get('multi_summary') or []
    if multi:
        lines.append('### Multi-query comparative summary')
        lines.append('')
        cols = ['gene_key', 'label', 'original_status', 'validation_status', 'validation_name', 'synteny',
                'anchor_recovery', 'regional_collinearity', 'query_orientation', 'core_collinearity',
                'core_anchors', 'core_kendall_tau', 'core_order_pairs', 'local_bracketing', 'local_inversion',
                'anchor_orthology', 'target_cds_coverage', 'target_cds_match_pct', 'target_cds_identity',
                'alignment_mode', 'self_comparison', 'figure_group']
        lines.append(_table(cols, [[r.get(c, '') for c in cols] for r in multi]))
        lines.append('')
    panels = payload.get('panel_genes') or []
    for pg in panels:
        lines.append('### Four-reference panel: ' + str(pg.get('gene_key', '')))
        lines.append('')
        lines.append('- Reference species / annotation: ' + str(pg.get('ref_species', '')) + ' / ' + str(pg.get('annotation_name', '')))
        lines.append('- Reference interval: ' + str(pg.get('reference_interval', '')) + ' (' + str(pg.get('ref_coordinate_system', '')) + ')')
        lines.append('- Target interval: ' + str(pg.get('target_interval', '')))
        cons = pg.get('conservation') or {}
        if cons:
            lines.append('- Conservation scoring: ' + str(cons.get('alignment_mode', '')) + '; ' + str(cons.get('score', '')))
            lines.append('- Parameters: window=' + str(cons.get('window', '')) + ' bp, step=' + str(cons.get('step', '')) +
                         ' bp, threshold=' + str(cons.get('threshold', '')) + '%; ' + str(cons.get('dust_sensitive', '')))
        lines.append('')
        tr = pg.get('tracks') or []
        if tr:
            lines.append(_table(
                ['#', 'role', 'assembly / query', 'Mash D', 'strand', 'query region', 'LASTZ blocks',
                 'target windows', 'aligned', 'positive', 'score >= threshold', 'no alignment', 'unknown',
                 'sdust-sensitive', 'max score', 'overview max', 'unmapped gaps'],
                [[t.get('index', ''), t.get('role', ''), t.get('label', ''), _fmt(t.get('mash_distance'), 5),
                  t.get('strand', ''), t.get('query_region', ''), t.get('n_blocks', ''),
                  t.get('target_windows', ''), t.get('target_aligned', ''), t.get('target_positive', ''),
                  t.get('target_high_ge_threshold', ''), t.get('target_no_alignment', ''),
                  t.get('target_unknown', ''), t.get('target_dust_sensitive', ''),
                  _fmt(t.get('target_max_score'), 2), _fmt(t.get('overview_max_score'), 2),
                  t.get('unmapped_gap_count', '')] for t in tr]))
            lines.append('')
    # figures
    lines.append('## 4. Figures and output files')
    lines.append('')
    figs = payload.get('figures') or []
    if figs:
        outdir = os.path.abspath(str(payload.get('outdir', '.')))
        lines.append('Generated figure files:')
        lines.append('')
        for f in figs:
            try:
                rel = os.path.relpath(os.path.abspath(f), outdir)
            except Exception:
                rel = str(f)
            lines.append('- ' + rel)
        lines.append('')
    lines.append('Key output files:')
    lines.append('')
    lines.append('- quickmap_report.md / quickmap_report.log — this analysis, methods and dependency report')
    lines.append('- figures/ — projection, VISTA and microsynteny figures (PDF, SVG, PNG)')
    lines.append('- result.json / summary/*.tsv / quickmap_output/* — structured results and tables')
    flow = payload.get('flow', '')
    if 'panel' in flow:
        lines.append('- distances.json, <gene>/panel.json, <gene>/track_*.tsv and track_*.npz — panel data for offline redraw')
    if 'multi' in flow:
        lines.append('- summary/multi_query_summary.tsv, summary/multi_query_status_matrix.tsv — multi-query tables')
    lines.append('- logs/ — reference selection and engine logs')
    lines.append('')
    lines.append(methods_markdown(payload))
    lines.append('')
    lines.append('## 5. Software dependencies and licenses')
    lines.append('')
    lines.append(_table(['software', 'observed version'], [[k, v] for k, v in versions.items()]))
    lines.append('')
    lines.append(_table(['component', 'role', 'license / redistribution', 'project URL', 'citation'],
                        [list(x) for x in DEPENDENCIES]))
    lines.append('')
    lines.append('Quickmap itself is released under the MIT License (see LICENSE). External executables and '
                 'reference genomes are external dependencies, are not bundled in the source distribution, '
                 'and remain subject to their own licenses and citation requirements. See THIRD_PARTY_NOTICES.md.')
    lines.append('')
    lines.append('## 6. Interpretation notes and limitations')
    lines.append('')
    lines.append('- Window statistics use window centers within the target interval; windows overlap and are descriptive, not independent replicates.')
    lines.append('- Mash distances are approximate similarity rankings and are not divergence times.')
    lines.append('- Unplaced gaps (>=100 consecutive N bases not anchored to the shared reference) are reported separately and cannot by themselves assign a true deletion.')
    lines.append('- Short local match peaks do not alone prove gene or exon retention; secondary validation supports but does not overwrite the primary call.')
    lines.append('- Original query coordinates are retained; orientation-normalized coordinates are used only for comparison and display.')
    lines.append('')
    lines.append('## 7. Citation and contact')
    lines.append('')
    lines.append('If you use Quickmap, please cite the project and the external tools used in this run:')
    lines.append('')
    lines.append('- Quickmap: ' + AUTHOR + ', ' + PROJECT_URL + ' (version ' + VERSION + ')')
    lines.append('- Contact: ' + CONTACT_EMAIL)
    lines.append('')
    return '\n'.join(lines)


def markdown_to_log(md):
    out = []
    for line in md.splitlines():
        s = line
        if s.startswith('|'):
            if re.match(r'^\|\s*-+', s):
                continue
            s = s.replace('|', ' ').strip()
        s = re.sub(r'^#+\s*', '', s)
        s = s.replace('**', '')
        out.append(s)
    return '\n'.join(out) + '\n'


def write_preview_report(outdir, payload, tools=None):
    """Write quickmap_report.md and quickmap_report.log in outdir; returns both paths."""
    os.makedirs(outdir, exist_ok=True)
    md = _render_markdown(payload, tools=tools)
    md_path = os.path.join(outdir, 'quickmap_report.md')
    log_path = os.path.join(outdir, 'quickmap_report.log')
    with open(md_path, 'w', encoding='utf-8') as fh:
        fh.write(md)
    with open(log_path, 'w', encoding='utf-8') as fh:
        fh.write(markdown_to_log(md))
    return [md_path, log_path]
