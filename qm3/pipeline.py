# -*- coding: utf-8 -*-
"""Quickmap v3.2 pipeline: zero-config auto-detection + qmfast Rust fast projection."""
import gzip
import json
import os
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

from .catalog import RefLibrary, log as _clog, load_catalog
from .config import Tools, V31_DIR as V32_DIR, default_threads, parallel_budget, prepare_scratch_env, scratch_dir
from .version import VERSION as _QM_VERSION

DNA_EXTS = ('.fa', '.fasta', '.fna', '.fas', '.dna', '.fa.gz', '.fasta.gz', '.fna.gz', '.fas.gz')
PROT_EXTS = ('.faa', '.faa.gz', '.pep', '.pep.fa', '.pep.fasta', '.protein.fa', '.aa', '.faa', '.faa.gz')
FASTA_LIKE = ('.fa', '.fasta', '.fna', '.fas', '.faa', '.pep', '.aa', '.fna.gz', '.fa.gz', '.fasta.gz', '.faa.gz')


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime('%H:%M:%S'), msg))
    sys.stderr.flush()


def _open_maybe_gz(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', errors='replace')
    return open(path, 'r', errors='replace')


def classify_fasta(path):
    """Sniff a FASTA-like file as dna / protein / None from its actual sequence content."""
    if not os.path.isfile(path):
        return None
    low = path.lower()
    if not low.endswith(FASTA_LIKE + ('.txt', '.seq')):
        return None
    dna = ae = other = 0
    try:
        with _open_maybe_gz(path) as fh:
            for line in fh:
                if line.startswith('>'):
                    continue
                s = line.strip().upper()
                for ch in s:
                    if ch in 'ACGTN':
                        dna += 1
                    elif ch in 'EFILPQZ':
                        ae += 1
                    elif 'A' <= ch <= 'Z':
                        other += 1
                if dna + ae + other >= 4000:
                    break
    except Exception:
        return None
    total = dna + ae + other
    if total == 0:
        return None
    if dna / float(total) >= 0.80:
        return 'dna'
    return 'protein'


def _stats_from_fai(fai_path):
    sizes = {}
    try:
        with open(fai_path) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) >= 2:
                    try:
                        sizes[p[0]] = int(p[1])
                    except ValueError:
                        pass
    except OSError:
        return None
    if not sizes:
        return None
    total = sum(sizes.values())
    return {'sizes': sizes, 'total': total, 'max_contig': max(sizes.values()), 'n_contigs': len(sizes)}


def fasta_stats(path, cache_dir=None):
    # Fast path 1: samtools/minimap2 .fai index beside the FASTA.
    if not path.endswith('.gz'):
        fai = path + '.fai'
        try:
            if os.path.isfile(fai) and os.path.getmtime(fai) >= os.path.getmtime(path):
                stats = _stats_from_fai(fai)
                if stats:
                    return stats
        except OSError:
            pass
    # Fast path 2: path/size/mtime-keyed JSON cache used on repeated runs.
    cache_path = None
    cache_key = None
    if cache_dir and not path.endswith('.gz'):
        try:
            import hashlib
            st = os.stat(path)
            cache_key = hashlib.sha1(('%s|%d|%d' % (os.path.abspath(path), st.st_size, int(st.st_mtime))).encode('utf-8')).hexdigest()[:16]
            cache_path = os.path.join(cache_dir, 'fasta_stats_%s.json' % cache_key)
            if os.path.isfile(cache_path):
                with open(cache_path) as fh:
                    cached = json.load(fh)
                if cached.get('path') == os.path.abspath(path) and cached.get('size') == st.st_size and cached.get('mtime') == int(st.st_mtime):
                    return cached['stats']
        except Exception:
            cache_path = None
    sizes = {}
    name = None
    n = 0
    if not path.endswith('.gz'):
        # Binary line scan avoids decoding the whole genome sequence to text.
        with open(path, 'rb') as fh:
            for line in fh:
                if line[:1] == b'>':
                    if name is not None:
                        sizes[name] = n
                    hdr = line[1:].strip()
                    name = hdr.split(None, 1)[0].decode('utf-8', 'replace') if hdr else ''
                    n = 0
                else:
                    n += len(line.strip())
            if name is not None:
                sizes[name] = n
    else:
        with _open_maybe_gz(path) as fh:
            for line in fh:
                if line.startswith('>'):
                    if name is not None:
                        sizes[name] = n
                    name = line[1:].strip().split()[0] if line[1:].strip() else ''
                    n = 0
                else:
                    n += len(line.strip())
            if name is not None:
                sizes[name] = n
    total = sum(sizes.values())
    maxc = max(sizes.values()) if sizes else 0
    stats = {'sizes': sizes, 'total': total, 'max_contig': maxc, 'n_contigs': len(sizes)}
    if cache_path:
        try:
            st = os.stat(path)
            with open(cache_path, 'w') as fh:
                json.dump({'path': os.path.abspath(path), 'size': st.st_size, 'mtime': int(st.st_mtime), 'stats': stats}, fh)
        except Exception:
            pass
    return stats


def detect_mode(stats):
    # Animal chromosome-level genome or multi-contig large assembly -> genome mode;
    # non-chromosome-scale (short) DNA fragment -> window mode.
    if stats['total'] >= 10_000_000 or stats['max_contig'] >= 10_000_000:
        return 'genome'
    return 'window'


def discover_inputs(directory, explicit=None):
    dna_cands = []
    prot_cands = []
    if explicit:
        ep = os.path.abspath(explicit)
        if os.path.isfile(ep):
            typ = classify_fasta(ep)
            if typ == 'dna':
                dna_cands.append(ep)
            elif typ == 'protein':
                prot_cands.append(ep)
        directory = os.path.dirname(ep) if os.path.isfile(ep) else ep
    try:
        entries = sorted(os.listdir(directory))
    except OSError:
        entries = []
    for f in entries:
        if f.startswith('.') or f.startswith('~'):
            continue
        p = os.path.join(directory, f)
        if not os.path.isfile(p) or p in dna_cands or p in prot_cands:
            continue
        base = f.split('.')[0].lower()
        if base in ('quickmap3_output', 'quickmap_output', 'quickmap_multi_output', 'refs', 'work', 'logs'):
            continue
        typ = classify_fasta(p)
        if typ == 'dna':
            dna_cands.append(p)
        elif typ == 'protein':
            prot_cands.append(p)
    if not dna_cands:
        raise RuntimeError('No DNA/window FASTA found in %s. Put your window.fa or genome.fa here, or pass an input path.' % os.path.abspath(directory))
    if len(dna_cands) == 1:
        dna = dna_cands[0]
    else:
        if explicit and os.path.isfile(explicit) and os.path.abspath(explicit) in dna_cands:
            dna = os.path.abspath(explicit)
        else:
            # prefer names suggesting query/window/genome, otherwise largest file
            pref = [p for p in dna_cands if any(k in os.path.basename(p).lower() for k in ('window', 'genome', 'query'))]
            dna = max(pref or dna_cands, key=lambda p: os.path.getsize(p))
            log('Note: multiple DNA FASTA files found (%s); using %s (pass an explicit INPUT path to override).'
                % (', '.join(os.path.basename(p) for p in dna_cands), os.path.basename(dna)))
    protein = None
    if prot_cands:
        pref = [p for p in prot_cands if any(k in os.path.basename(p).lower() for k in ('target', 'query', 'protein'))]
        protein = max(pref or prot_cands, key=lambda p: os.path.getsize(p))
        if len(prot_cands) > 1:
            log('Note: multiple protein FASTA files found; auto-using %s' % os.path.basename(protein))
    return dna, protein


def legacy_multi_query_rows(directory, cache_dir=None):
    """Return manifest rows when directory holds >=2 genome-scale DNA FASTAs."""
    if not directory or not os.path.isdir(directory):
        return None
    try:
        from .multi import read_query_manifest
        rows = read_query_manifest(directory)
    except Exception:
        return None
    if len(rows) < 2:
        return None
    try:
        if not all(detect_mode(fasta_stats(r['genome'], cache_dir=cache_dir)) == 'genome' for r in rows):
            return None
    except Exception:
        return None
    return rows


def ensure_plain_fasta(path, workdir):
    if not path.endswith('.gz'):
        return path
    os.makedirs(workdir, exist_ok=True)
    base = os.path.basename(path)[:-3]
    dst = os.path.join(workdir, base)
    if not os.path.exists(dst):
        log('Decompressing %s ...' % os.path.basename(path))
        with gzip.open(path, 'rb') as fi, open(dst + '.tmp', 'wb') as fo:
            shutil.copyfileobj(fi, fo, 1024 * 1024)
        os.replace(dst + '.tmp', dst)
    return dst


def _env_for_qmfast(tools):
    env = dict(os.environ)
    extra = []
    if tools.miniprot and os.path.dirname(tools.miniprot):
        extra.append(os.path.dirname(tools.miniprot))
    if tools.toga_bin:
        extra.append(tools.toga_bin)
    env['PATH'] = os.pathsep.join(extra + [env.get('PATH', '')])
    return env


def _run_qmfast(tools, args, log_path=None, preload=None):
    if not tools.qmfast or not os.path.isfile(tools.qmfast):
        raise RuntimeError('qmfast binary not found: %s (build with: cd rust/qmfast && cargo build --release)' % tools.qmfast)
    cmd = [tools.qmfast] + list(args)
    env = _env_for_qmfast(tools)
    if preload is None:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, env=env)
        out = p.stdout or ''
        rc = p.returncode
    else:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True, env=env)
        try:
            preload()
        except Exception:
            pass
        out, _ = proc.communicate()
        out = out or ''
        rc = proc.returncode
    if log_path:
        with open(log_path, 'w') as fh:
            fh.write('# ' + ' '.join(cmd) + '\n\n' + out)
    if rc != 0:
        tail = '\n'.join(out.splitlines()[-25:])
        raise RuntimeError('qmfast failed (exit %d):\n%s' % (rc, tail))
    return out


def parse_selection_table(out):
    rows = []
    selected = None
    header = None
    for line in out.splitlines():
        line = line.strip()
        if not line or line.startswith('['):
            continue
        if line.startswith('SELECTED'):
            selected = line.split('\t')[1].strip()
            continue
        if line.startswith('species\t'):
            header = line.split('\t')
            continue
        if header:
            p = line.split('\t')
            if len(p) >= len(header):
                rows.append(dict(zip(header, p)))
    return rows, selected


def select_reference(tools, lib, mode, dna_plain, outdir, logdir, threads=0, preload=None):
    threads = int(threads or default_threads())
    refs_root = lib.root
    installed = [n for n in sorted(os.listdir(refs_root)) if os.path.isdir(os.path.join(refs_root, n)) and lib.installed(n)] if os.path.isdir(refs_root) else []
    if not installed:
        raise RuntimeError('No reference genomes installed in %s yet. Run: quickmap ref download teleost  (or: quickmap ref download all)' % refs_root)
    tmp = os.path.join(scratch_dir(), 'screen_tmp')
    os.makedirs(tmp, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)
    if mode == 'genome':
        log('Auto-selecting reference genome by genome-wide k-mer distance (fixed-rate MinHash/Mash) ...')
        out = _run_qmfast(tools, ['sketch', '--input', dna_plain, '--refs', refs_root, '--threads', str(threads)],
                          os.path.join(logdir, 'ref_selection.log'), preload=preload)
    else:
        log('Auto-selecting reference genome by protein 6-mer prefilter (six-frame translation vs canonical proteomes) ...')
        screen_threads = 1 if mode == 'window' else threads
        out = _run_qmfast(tools, ['screen', '--input', dna_plain, '--refs', refs_root, '--tmpdir', tmp, '--threads', str(screen_threads)],
                          os.path.join(logdir, 'ref_selection.log'), preload=preload)
    rows, selected = parse_selection_table(out)
    log('Reference distance/similarity ranking:')
    for r in rows[:10]:
        if mode == 'genome':
            log('  %-14s Mash distance=%s  Jaccard=%s  shared_hashes=%s' % (r.get('species', ''), r.get('mash_distance', ''),
                                                                            r.get('jaccard', ''), r.get('shared_hashes', '')))
        else:
            log('  %-14s kmer_score=%s  containment=%s  shared=%s  best_gene=%s' % (
                r.get('species', ''), r.get('kmer_score', ''), r.get('containment', ''),
                r.get('shared_kmers', ''), r.get('best_gene', '')))
    if not selected:
        raise RuntimeError('Could not determine reference species from selection output:\n' + out[-1000:])
    log('Selected reference species: %s' % selected)
    return selected, rows


def parse_gene_spec(value):
    if not value:
        return []
    tokens = []
    if os.path.isfile(value):
        with open(value) as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                tokens.extend([x for x in line.replace(',', ' ').split() if x])
    else:
        tokens = [x for x in value.replace(',', ' ').split() if x]
    return tokens


def convert_result(j):
    """Convert qmfast JSON into v3.1-compatible analyzed result for report/summary modules."""
    res = {
        'query_name': j.get('query_name', 'query'), 'ref_name': j.get('ref_species', ''),
        'toga_dir': '', 'window_map': {}, 'orig_chrom_sizes': {},
        'genes': {}, 'projections': [], 'mutations': [], 'exon_meta': [],
        'splice_sites': [], 'splice_shifts': [], 'transcript_meta': {},
        'ref_models': {}, 'ref_by_gene': {}, 'gene_status': {}, 'transcript_status': {},
        'fast_json': j,
    }
    for g in j.get('genes', []):
        gkey = g['gene_key']
        txs = []
        for t in g.get('transcripts', []):
            ref_tx = t['tx_name']
            txs.append(ref_tx)
            has_q = bool(t.get('has_query'))
            qchrom = t.get('query_chrom') or ''
            strand = t.get('strand') or '+'
            qblocks = []
            for b in (t.get('query_exons') or []):
                if isinstance(b, list) and len(b) >= 3:
                    qblocks.append((int(b[1]), int(b[2])))
            ref_exons_full = t.get('ref_exons') or []
            ref_pairs = [(int(b[1]), int(b[2])) for b in ref_exons_full] if ref_exons_full else []
            ref_cds_pairs = [(int(b[1]), int(b[2])) for b in (t.get('ref_cds_blocks') or [])] if t.get('ref_cds_blocks') else []
            proj = {
                'query_tx': t.get('query_tx') or '', 'ref_tx': ref_tx, 'ref_gene': gkey,
                'query_gene': g.get('gene_key', ''),
                'orthology_class': t.get('orthology_class', ''), 'loss_status': t.get('loss_status', ''),
                'orthology_score': str(t.get('orthology_score', '') or ''),
                'has_query': has_q, 'is_paralog': bool(t.get('is_paralog')),
                'query_chrom': qchrom, 'query_start1': (t.get('query_start0') + 1) if t.get('query_start0') is not None else None,
                'query_end': t.get('query_end0'), 'strand': strand,
                'query_exons': qblocks, 'query_cds_blocks': qblocks,
                'cds_seq': t.get('cds_seq', ''), 'protein_seq': t.get('protein_seq', ''),
                'ref_exons': ref_pairs, 'ref_cds_blocks': ref_cds_pairs,
                'ref_chrom': t.get('ref_chrom', ''), 'ref_start1': t.get('ref_start1'),
                'ref_end': t.get('ref_end'), 'ref_strand': t.get('ref_strand', '.'),
                'is_isoform_missing': not has_q,
                'identity': t.get('identity', 0), 'coverage': t.get('coverage', 0),
                'status_reason': t.get('status_reason', ''),
            }
            if has_q and qblocks:
                exons = qblocks
                proj['query_bed'] = {
                    'chrom': qchrom, 'start': min(s for s, e in exons), 'end': max(e for s, e in exons),
                    'strand': strand, 'exons': exons, 'cds_blocks': qblocks,
                    'thick_start': min(s for s, e in qblocks), 'thick_end': max(e for s, e in qblocks),
                    'name': proj['query_tx'], 'block_count': len(exons),
                }
            res['projections'].append(proj)
            # mutations
            for m in t.get('mutations', []):
                mm = dict(m)
                mm['projection'] = proj['query_tx'] or ref_tx
                res['mutations'].append(mm)
            # exon_meta
            for e in t.get('exons', []):
                ee = dict(e)
                ee['projection'] = proj['query_tx'] or ref_tx
                ee['nuc_id'] = e.get('identity', 0)
                ee['blosum_id'] = ''
                res['exon_meta'].append(ee)
            res['transcript_status'][ref_tx] = t.get('loss_status', '')
            # ref model dict for potential consumers
            if ref_exons_full and len(ref_exons_full[0]) >= 3:
                rc = ref_exons_full[0][0]
                rs = min(int(b[1]) for b in ref_exons_full)
                re_ = max(int(b[2]) for b in ref_exons_full)
                res['ref_models'][ref_tx] = {
                    'name': ref_tx, 'chrom': rc, 'start': rs, 'end': re_, 'strand': t.get('ref_strand', '+'),
                    'exons': ref_pairs, 'cds_blocks': ref_cds_pairs,
                    'thick_start': min(s for s, e in ref_cds_pairs) if ref_cds_pairs else rs,
                    'thick_end': max(e for s, e in ref_cds_pairs) if ref_cds_pairs else re_,
                }
        res['genes'][gkey] = {
            'gene_key': gkey, 'gene_name': g.get('gene_name', gkey),
            'chrom': g.get('ref_chrom', ''), 'start': g.get('ref_start1', ''), 'end': g.get('ref_end', ''),
            'strand': g.get('ref_strand', ''), 'biotype': 'protein_coding',
            'status': g.get('status', 'N'), 'transcripts': txs, 'n_isoforms': len(txs),
            'status_reason': g.get('status_reason', ''), 'paralog_hits': g.get('paralog_hits', []),
            'validation_status': (g.get('locus_validation') or {}).get('validation_status', ''),
            'locus_validation': g.get('locus_validation') or {},
        }
        res['ref_by_gene'][gkey] = txs
        res['gene_status'][gkey] = g.get('status', 'N')
    return res


def write_readme_txt(outdir, j, ref_rows, selection_mode, mode, dna_path, protein_path, elapsed, figs):
    lines = []
    lines.append('Quickmap ' + _QM_VERSION + ' output summary')
    lines.append('=' * 64)
    lines.append('Report           : quickmap_report.md / quickmap_report.log (analysis + Methods + dependencies)')
    lines.append('Query input      : %s (%s mode)' % (dna_path, mode))
    lines.append('Protein input    : %s' % (protein_path or 'none / auto'))
    lines.append('Reference species: %s (%s)' % (j.get('ref_species', ''), selection_mode))
    lines.append('Engine           : %s' % j.get('engine', ''))
    lines.append('Elapsed          : %.2f s' % elapsed)
    lines.append('')
    lines.append('Genes and statuses:')
    for g in j.get('genes', []):
        vn = (g.get('locus_validation') or {}).get('validation_name', '')
        lines.append('  %-16s %-4s  isoforms=%d  %s%s' % (g['gene_key'], g.get('status', ''), len(g.get('transcripts', [])),
                                                          (g.get('status_reason') or '')[:75], ('  [secondary: %s]' % vn) if vn else ''))
    lines.append('')
    lines.append('Main outputs:')
    lines.append('  quickmap_output/report.txt       Quickmap/FGENESH-style report (all isoforms in one file)')
    lines.append('  quickmap_output/standard.gff3    Standard GFF3')
    lines.append('  quickmap_output/cds.fa           CDS sequences')
    lines.append('  quickmap_output/protein.fa       Protein sequences')
    lines.append('  quickmap_output/quality_report.txt')
    lines.append('  summary/gene_loss_matrix.tsv / orthology_classification.tsv / mutations.tsv / exon_status.tsv / run_summary.tsv')
    lines.append('  codon_alignment/all_codon_alignment.fa, all_protein_alignment.fa')
    lines.append('  figures/<query>_<gene>_projection.pdf/.svg, figures/projection_figure.pdf (publication vectors)')
    lines.append('  figures/<query>_<gene>_vista.pdf/.svg/.png  VISTA (publication compact or report overview+zoom)')
    lines.append('  figures/<query>_<gene>_synteny.pdf/.svg  Microsynteny ribbon figure (orientation-normalized query by default)')
    lines.append('  figures/multi_<gene>_vista.pdf/.svg     Multi-query conservation (with --query-list)')
    lines.append('  locus_validation/<gene>/         Flank anchors, synteny, local alignment PAF, conservation.npz, validation.json')
    lines.append('  summary/locus_validation.tsv     Secondary validation status per gene')
    lines.append('  result.json                      Full structured projection result (qmfast engine)')
    lines.append('  logs/qmfast.log, logs/ref_selection.log')
    with open(os.path.join(outdir, 'README.txt'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


def prepare_genome_index(genome_path, threads=0):
    """Pre-build the shared miniprot genome index in .cache/mpi (same key as qmfast)."""
    from . import config
    genome_path = os.path.abspath(genome_path)
    if not os.path.isfile(genome_path):
        raise RuntimeError('Genome FASTA not found: %s' % genome_path)
    tools = Tools()
    mpi_dir = os.path.join(tools.cache_dir, 'mpi')
    os.makedirs(mpi_dir, exist_ok=True)
    key = 1469598103934665603
    for b in genome_path.encode('utf-8'):
        key ^= b
        key = (key * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    key ^= os.path.getsize(genome_path)
    key = (key * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    idx = os.path.join(mpi_dir, '%016x.mpi' % key)
    if os.path.exists(idx) and os.path.getsize(idx) >= 1000:
        log('Index already cached: %s' % idx)
        return idx
    miniprot = tools.miniprot or 'miniprot'
    env = _env_for_qmfast(tools)
    import tempfile
    log('Building miniprot genome index: %s' % idx)
    with tempfile.TemporaryDirectory(dir=mpi_dir) as build:
        temp = os.path.join(build, 'genome.mpi')
        cmd = [miniprot, '-d', temp]
        if threads:
            cmd += ['-t', str(threads)]
        p = subprocess.run(cmd + [genome_path], env=env)
        if p.returncode != 0 or not os.path.exists(temp) or os.path.getsize(temp) < 1000:
            raise RuntimeError('miniprot index build failed')
        os.replace(temp, idx)
    return idx


def run_pipeline(args):
    from . import report
    prepare_scratch_env()
    if not getattr(args, 'threads', 0):
        args.threads = default_threads()
    if getattr(args, 'query_list', None):
        from .multi import run_multi_query
        return run_multi_query(args)
    t0 = time.time()
    profile_marks = []
    def _pmark(stage):
        profile_marks.append((stage, time.time() - t0))
    preloaded = [False]
    preload_thread = [None]
    def _preload_figures_once():
        if preloaded[0] or getattr(args, 'no_figure', False):
            return
        preloaded[0] = True
        def _load():
            try:
                from . import figure2
                figure2._mpl()
            except Exception:
                pass
        t = threading.Thread(target=_load, name='quickmap-preload-matplotlib', daemon=True)
        preload_thread[0] = t
        t.start()
    tools = Tools()
    cache_dir = tools.cache_dir
    os.makedirs(cache_dir, exist_ok=True)
    lib = RefLibrary(getattr(args, 'ref_dir', None), tools)

    # ---- output dir ----
    explicit_input = getattr(args, 'input', None)
    if explicit_input:
        explicit_input = os.path.abspath(explicit_input)
        if not os.path.exists(explicit_input):
            raise RuntimeError('Input path not found: %s' % explicit_input)
    if getattr(args, 'out', None):
        outdir = os.path.abspath(args.out)
    elif explicit_input and os.path.isdir(explicit_input):
        outdir = os.path.abspath(os.path.join(explicit_input, 'quickmap_output'))
    else:
        outdir = os.path.abspath('quickmap_output')
    os.makedirs(outdir, exist_ok=True)
    workdir = os.path.join(outdir, 'work')
    logdir = os.path.join(outdir, 'logs')
    os.makedirs(workdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    # Multiple genome FASTA files supplied as a folder -> multi-query comparative mode.
    mrows = legacy_multi_query_rows(explicit_input, cache_dir=cache_dir) if explicit_input else None
    if mrows:
        from .multi import run_multi_query
        if not getattr(args, 'gene', None):
            raise RuntimeError('Multi-query genome folder requires -g GENE (e.g. -g tbx4)')
        if not getattr(args, 'out', None):
            args.out = outdir
        log('Input folder contains %d genome assemblies -> multi-query comparative mode' % len(mrows))
        return run_multi_query(args)

    # ---- discover inputs & mode ----
    search_dir = os.getcwd()
    if explicit_input:
        if os.path.isdir(explicit_input):
            search_dir = explicit_input
        elif os.path.isfile(explicit_input):
            search_dir = os.path.dirname(explicit_input)
    dna_path, auto_protein = discover_inputs(search_dir, explicit_input if explicit_input and os.path.isfile(explicit_input) else None)
    if auto_protein and explicit_input and os.path.isfile(explicit_input):
        # Avoid picking an unrelated protein FASTA from a shared directory when an
        # explicit DNA file was given; require a naming hint (targets.faa etc).
        bp = os.path.basename(auto_protein).lower()
        stem = os.path.splitext(os.path.basename(explicit_input))[0].lower()
        if not any(k in bp for k in ('target', 'protein', 'query')) and not bp.startswith(stem):
            auto_protein = None
    protein_path = getattr(args, 'protein', None) or auto_protein
    if getattr(args, 'protein', None):
        protein_path = os.path.abspath(args.protein)
        if not os.path.isfile(protein_path):
            raise RuntimeError('Protein FASTA not found: %s' % protein_path)
    dna_plain = ensure_plain_fasta(dna_path, workdir)
    if protein_path:
        protein_path = ensure_plain_fasta(os.path.abspath(protein_path), workdir)
    st = fasta_stats(dna_plain, cache_dir=cache_dir)
    mode = detect_mode(st)
    _pmark('input_discovery')
    qname = os.path.splitext(os.path.basename(dna_path))[0]
    if qname.lower().endswith(('.fa', '.fasta', '.fna')):
        qname = os.path.splitext(qname)[0]
    log('Input     : %s (%d contigs, %d bp, max contig %d bp)' % (dna_path, st['n_contigs'], st['total'], st['max_contig']))
    log('Auto mode : %s mode (%s)' % (mode, 'non-chromosome-scale short DNA -> window' if mode == 'window' else 'chromosome-level/large assembly -> genome'))
    log('Protein   : %s' % (protein_path if protein_path else ('auto-detect from %s' % os.path.basename(dna_path) if mode == 'window' else 'none (use -g or add protein FASTA)')))

    # ---- reference species ----
    ref_rows = []
    if getattr(args, 'ref', None):
        row_ref = lib.resolve(args.ref)
        sp = row_ref['species']
        if not lib.installed(sp):
            if row_ref.get('custom') or not row_ref.get('genome_url'):
                raise RuntimeError('Reference %s resolved to %s but its reference files are not installed in %s' % (
                    args.ref, sp, lib.root))
            log('Reference species %s not installed; running mandatory NCBI download/prepare ...' % sp)
            lib.download(sp)
        selection_mode = 'user-specified'
        log('Reference : %s (user-specified)' % sp)
    else:
        sp, ref_rows = select_reference(tools, lib, mode, dna_plain, outdir, logdir, threads=getattr(args, 'threads', 0), preload=_preload_figures_once)
        selection_mode = 'auto-selected'

    _pmark('reference_selection')
    # Start hiding Matplotlib/figure import behind the primary qmfast wait only,
    # after reference screening so it cannot contend with the screen step.
    _preload_figures_once()
    # ---- target specification ----
    tokens = parse_gene_spec(getattr(args, 'gene', None))
    gene_keys = []
    if tokens:
        matched, warnings = lib.resolve_genes(sp, tokens)
        for w in warnings:
            log('  ! ' + w)
        gene_keys = [r['gene_key'] for r in matched]
        if not gene_keys:
            raise RuntimeError('None of the requested genes were found in reference species %s: %s' % (sp, ', '.join(tokens)))
        log('Targets   : %s (%d gene(s) from -g)' % (', '.join(gene_keys), len(gene_keys)))
    elif protein_path:
        log('Targets   : input protein FASTA %s' % os.path.basename(protein_path))
    elif mode == 'genome':
        raise RuntimeError('Genome mode needs target genes (-g fgf1,tbx4) or a protein FASTA in the input directory.')
    else:
        log('Targets   : auto-identify genes in the window from the selected reference proteome')

    # ---- run qmfast ----
    json_path = os.path.join(outdir, 'result.json')
    cargs = ['project', '--mode', mode, '--input', dna_plain, '--refdir', lib.paths(sp)['dir'],
             '--species', sp, '--outdir', outdir, '--json', json_path, '--query-name', qname,
             '--threads', str(getattr(args, 'threads', 0) or default_threads()), '--cache-dir', cache_dir]
    if gene_keys:
        cargs += ['--gene', ','.join(gene_keys)]
    if protein_path and not gene_keys:
        cargs += ['--protein', protein_path]
    log('Running fast projection engine (qmfast) ...')
    out = _run_qmfast(tools, cargs, os.path.join(logdir, 'qmfast.log'), preload=_preload_figures_once)
    for line in out.splitlines():
        if 'target genes' in line or 'ERROR' in line or 'warn' in line or 'Total' in line or 'times' in line:
            log('  ' + line)
    if not os.path.isfile(json_path):
        raise RuntimeError('qmfast finished but result.json missing')
    with open(json_path) as fh:
        j = json.load(fh)
    if j.get('version') != _QM_VERSION:
        # qmfast's compiled JSON version string can lag behind the Quickmap release;
        # normalize the release field without touching any analysis result.
        j['version'] = _QM_VERSION
        with open(json_path, 'w') as fh:
            json.dump(j, fh)
    _pmark('primary_projection')

    # ---- secondary locus validation (flanking synteny + VISTA conservation) ----
    val_rows = []
    val_elapsed = 0.0
    val_mode = getattr(args, 'validate_loss', 'all') or 'all'
    if val_mode != 'off' and j.get('genes'):
        t_val = time.time()
        try:
            from . import locus as locus_mod
            todo = [g for g in j.get('genes', []) if locus_mod.should_validate(g, val_mode)]
            val_threads = int(getattr(args, 'threads', 0) or default_threads())
            workers, per_thread = parallel_budget(len(todo), val_threads)
            vargs = SimpleNamespace(**vars(args))
            vargs.threads = per_thread if workers > 1 else val_threads

            def _validate_one(g):
                return locus_mod.validate_gene(tools, lib, sp, dna_plain, mode, g, outdir, vargs)

            if workers > 1:
                with ThreadPoolExecutor(max_workers=workers, thread_name_prefix='quickmap-validate') as pool:
                    pending = [(g, pool.submit(_validate_one, g)) for g in todo]
                    outcomes = []
                    for g, fut in pending:
                        try:
                            outcomes.append((g, fut.result(), None))
                        except Exception as exc:
                            outcomes.append((g, None, exc))
            else:
                outcomes = []
                for g in todo:
                    try:
                        outcomes.append((g, _validate_one(g), None))
                    except Exception as exc:
                        outcomes.append((g, None, exc))
            for g, lv, err in outcomes:
                if err is not None:
                    log('  ! secondary validation failed for %s: %s' % (g.get('gene_key', '?'), err))
                    continue
                g['locus_validation'] = lv
                val_rows.append((g, lv))
                log('  [validate] %-14s -> %s (%s)' % (g.get('gene_key', '?'),
                    lv.get('validation_name', lv.get('validation_status', '')), lv.get('validation_status', '')))
            if val_rows:
                with open(json_path, 'w') as fh:
                    json.dump(j, fh)
                sdir = os.path.join(outdir, 'summary')
                os.makedirs(sdir, exist_ok=True)
                with open(os.path.join(sdir, 'locus_validation.tsv'), 'w') as fh:
                    cols = ['gene_key', 'status', 'validation_status', 'validation_name', 'anchor_recovery',
                            'regional_collinearity', 'regional_kendall_tau', 'consistent_order_pairs', 'total_order_pairs',
                            'largest_collinear_block', 'query_orientation', 'orientation_status',
                            'core_collinearity', 'core_anchors', 'core_kendall_tau', 'core_order_pairs',
                            'core_strand_consistency', 'discordant_anchors',
                            'local_bracketing', 'local_orientation', 'local_inversion', 'anchor_orthology',
                            'immediate_left', 'immediate_right', 'min_anchor_identity', 'min_anchor_coverage',
                            'interval_integrity', 'target_cds_coverage', 'target_cds_match_pct', 'target_cds_identity',
                            'synteny', 'anchors', 'expected_anchors', 'orientation', 'assembly_gap',
                            'n_alignments', 'alignment_mode', 'mean_score', 'max_score', 'reason']
                    fh.write('\t'.join(cols) + '\n')
                    for g, lv in val_rows:
                        syn = lv.get('synteny') or {}
                        cons = lv.get('conservation') or {}
                        asm = lv.get('assembly') or {}
                        m = lv.get('metrics') or syn.get('metrics') or {}
                        def _fmt(v):
                            if v is None: return ''
                            if isinstance(v, float): return '%.4f' % v
                            return str(v).replace('\t', ' ')
                        row = {
                            'gene_key': g.get('gene_key', ''), 'status': g.get('status', ''),
                            'validation_status': lv.get('validation_status', ''),
                            'validation_name': lv.get('validation_name', ''),
                            'anchor_recovery': m.get('anchor_recovery', ''),
                            'regional_collinearity': m.get('regional_collinearity', ''),
                            'regional_kendall_tau': m.get('regional_kendall_tau', m.get('kendall_tau')),
                            'consistent_order_pairs': m.get('consistent_order_pairs', ''),
                            'total_order_pairs': m.get('total_order_pairs', ''),
                            'largest_collinear_block': m.get('largest_collinear_block', ''),
                            'query_orientation': m.get('query_orientation') or '',
                            'orientation_status': m.get('orientation_status', ''),
                            'core_collinearity': m.get('core_collinearity', ''),
                            'core_anchors': ','.join(m.get('core_anchors') or []),
                            'core_kendall_tau': m.get('core_kendall_tau'),
                            'core_order_pairs': m.get('core_order_pairs', ''),
                            'core_strand_consistency': m.get('core_strand_consistency', ''),
                            'discordant_anchors': ';'.join(
                                '%s(%s)' % (d.get('gene', ''), ','.join([x for x in (
                                    'position' if d.get('position_discordance') else '',
                                    'strand' if d.get('strand_discordance') else '') if x]))
                                for d in (m.get('discordant_anchors') or []) if isinstance(d, dict)),
                            'local_bracketing': m.get('local_bracketing', ''),
                            'local_orientation': m.get('local_orientation') or '',
                            'local_inversion': str(m.get('local_inversion', '')),
                            'anchor_orthology': m.get('anchor_orthology', ''),
                            'immediate_left': m.get('immediate_left') or '',
                            'immediate_right': m.get('immediate_right') or '',
                            'min_anchor_identity': m.get('min_anchor_identity'),
                            'min_anchor_coverage': m.get('min_anchor_coverage'),
                            'interval_integrity': m.get('interval_integrity', ''),
                            'target_cds_coverage': m.get('target_cds_coverage'),
                            'target_cds_match_pct': m.get('target_cds_match_pct'),
                            'target_cds_identity': m.get('target_cds_identity'),
                            'synteny': syn.get('status', ''), 'anchors': syn.get('total_anchors', ''),
                            'expected_anchors': syn.get('expected_anchors', ''),
                            'orientation': syn.get('orientation', '') or '',
                            'assembly_gap': 'yes' if asm.get('gap_in_expected_region') else 'no',
                            'n_alignments': cons.get('n_alignments', ''),
                            'alignment_mode': cons.get('alignment_mode', ''),
                            'mean_score': float(cons.get('mean_score') or 0.0),
                            'max_score': float(cons.get('max_score') or 0.0),
                            'reason': lv.get('reason', ''),
                        }
                        fh.write('\t'.join(_fmt(row.get(c)) for c in cols) + '\n')
        except Exception as exc:
            log('  ! secondary validation module failed: %s' % exc)
        val_elapsed = time.time() - t_val
    _pmark('locus_validation')
    elapsed = time.time() - t0

    # ---- write reports & summaries ----
    res = convert_result(j)
    res['orig_chrom_sizes'] = st['sizes'] if mode == 'window' else {}
    results = [(qname, res)]
    # save selection table to summary
    sdir = os.path.join(outdir, 'summary')
    os.makedirs(sdir, exist_ok=True)
    if ref_rows:
        keys = list(ref_rows[0].keys())
        with open(os.path.join(sdir, 'ref_selection.tsv'), 'w') as fh:
            fh.write('\t'.join(keys) + '\n')
            for r in ref_rows:
                fh.write('\t'.join(str(r.get(k, '')) for k in keys) + '\n')
    report.write_quickmap_outputs(outdir, results)
    report.write_summary_tables(outdir, results)
    # timings table
    with open(os.path.join(sdir, 'timings.tsv'), 'w') as fh:
        fh.write('step\tt_seconds\n')
        for tk in j.get('timings', []):
            fh.write('%s\t%.3f\n' % (tk.get('step', ''), tk.get('t', 0)))
        if val_rows:
            fh.write('locus_validation\t%.3f\n' % val_elapsed)
        qf_total = (j.get('timings', [{}])[-1].get('t', 0) if j.get('timings') else 0)
        fh.write('python_overhead\t%.3f\n' % max(0.0, elapsed - qf_total - val_elapsed))

    elapsed_pre = elapsed
    _pmark('reports_summaries')
    # ---- figures (new publication-grade) ----
    if preload_thread[0] is not None:
        preload_thread[0].join()
    figs = []
    if not getattr(args, 'no_figure', False):
        try:
            from . import figure2
            figs = figure2.create_figures(outdir, j, res,
                                          synteny_layout=getattr(args, 'synteny_layout', 'both'),
                                          vista_style=getattr(args, 'vista_style', 'publication'),
                                          synteny_orientation=getattr(args, 'synteny_orientation', 'normalized'),
                                          jobs=getattr(args, 'jobs', 0))
        except Exception as exc:
            import traceback
            traceback.print_exc(file=sys.stderr)
            log('! Figure generation failed: %s' % exc)
    _pmark('figure_rendering')
    elapsed = time.time() - t0
    # ---- detailed Markdown/log report with publication-grade methods ----
    try:
        from . import preview_report
        payload = preview_report.single_payload(j, args, res, ref_rows, selection_mode, mode,
                                                dna_path, protein_path, elapsed, figs, outdir)
        preview_report.write_preview_report(outdir, payload, tools)
    except Exception as exc:
        log('! detailed report generation failed: %s' % exc)
    write_readme_txt(outdir, j, ref_rows, selection_mode, mode, dna_path, protein_path, elapsed, figs)
    _pmark('serialization')
    # ---- profiling table (wall/CPU/peak RSS + stage deltas) ----
    try:
        import resource
        usage = resource.getrusage(resource.RUSAGE_SELF)
        peak_mb = usage.ru_maxrss / 1024.0
        cpu_s = usage.ru_utime + usage.ru_stime
    except Exception:
        peak_mb = None; cpu_s = None
    try:
        with open(os.path.join(sdir, 'profiling.tsv'), 'w') as fh:
            fh.write('stage\tseconds\tdelta_seconds\n')
            prev = 0.0
            for stg, sec in profile_marks:
                fh.write('%s\t%.3f\t%.3f\n' % (stg, sec, sec - prev)); prev = sec
            fh.write('total_wall\t%.3f\t%.3f\n' % (time.time() - t0, time.time() - t0 - prev))
            if cpu_s is not None:
                fh.write('cpu_seconds\t%.3f\t\n' % cpu_s)
            if peak_mb is not None:
                fh.write('peak_rss_mb\t%.1f\t\n' % peak_mb)
    except Exception:
        pass
    log('=' * 60)
    for g in j.get('genes', []):
        log('  %-16s status=%-3s isoforms=%d' % (g['gene_key'], g.get('status', ''), len(g.get('transcripts', []))))
    log('All done in %.2f s. Outputs: %s' % (elapsed, outdir))
    if figs:
        log('Figures: %s' % ', '.join(os.path.basename(f) for f in figs))
    return 0
