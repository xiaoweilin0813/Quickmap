"""Four-assembly presets and genome-wide distance ranking for shared-axis VISTA."""
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from . import catalog, pipeline
from .config import parallel_budget

PRESETS = {'teleost': ('zebrafish', 'stickleback', 'pike', 'medaka')}


def members(clade):
    keys = PRESETS.get(clade, ())
    if len(set(keys)) != 4 or len(keys) != 4:
        raise ValueError('Unknown or incomplete four-reference preset: %s' % clade)
    return keys


def ready(lib, key):
    meta = lib.meta(key)
    return (lib.installed(key) and meta.get('species') == key and not meta.get('custom')
            and meta.get('accession') == lib.resolve(key)['accession']
            and int(meta.get('n_genes') or 0) > 0 and int(meta.get('n_transcripts') or 0) > 0
            and all((Path(lib.sdir(key))/f).is_file() and (Path(lib.sdir(key))/f).stat().st_size
                    for f in ('genome.fa', 'transcripts.bed', 'isoforms.tsv', 'genes.tsv.gz',
                              'chrom.sizes', 'proteins.faa')))


def require_panel(lib, clade):
    keys = members(clade)
    missing = [k for k in keys if not ready(lib, k)]
    if missing:
        raise RuntimeError('Missing or invalid references: %s. Run quickmap3 ref download --clade %s --ref-dir %s'
                           % (', '.join(missing), clade, lib.root))
    return keys


def validate_labels(labels):
    if (not labels or len({s.casefold() for s in labels}) != len(labels)
            or any(not s.strip() or s in ('.','..') or any(ord(ch)<32 or ch in ('/',chr(92)) for ch in s) for s in labels)):
        raise ValueError('Expected unique query labels without path separators or control characters')


def distance(row):
    # Reconstruct from integer counts rather than the five-decimal printed distance.
    a, b, c = (int(row[k]) for k in ('query_hashes', 'ref_hashes', 'shared_hashes'))
    if not 0 < c <= min(a, b):
        raise ValueError('No usable shared 21-mer hashes. Cannot rank genomes.')
    return -math.log(2*c/(a+b))/21


def nearest(keys, matrix):
    if not matrix or any(set(row) != set(keys) or any(not isinstance(x, (int, float))
            or not math.isfinite(x) or x < 0 for x in row.values()) for row in matrix.values()):
        raise ValueError('Incomplete or invalid query-to-reference distance matrix')
    means = {s: math.fsum(row[s] for row in matrix.values()) / len(matrix) for s in keys}
    return min(keys, key=lambda s: (means[s], s)), means


def order(sp, matrix, ref_distances):
    others = sorted((s for s in ref_distances if s != sp), key=lambda s:(ref_distances[s], s))
    queries = sorted(matrix, key=lambda q:(matrix[q][sp], q))
    return others, queries


def rank(lib, keys, queries, tools, work, threads, preferred=None):
    # A private view excludes unrelated installed species and keeps sketch writes local.
    view = work/'panel'
    for key in keys:
        d = view/key
        d.mkdir(parents=True)
        for name in ('genome.fa','transcripts.bed','proteins.faa'):
            (d/name).symlink_to((Path(lib.sdir(key))/name).resolve())
    def sketch(genome, stem, nth):
        out = pipeline._run_qmfast(tools, ['sketch','--input',str(genome),'--refs',str(view),
                                      '--threads',str(nth)], str(work/(stem+'.log')))
        rows, _ = pipeline.parse_selection_table(out)
        if len(rows) != len(keys) or {r['species'] for r in rows} != set(keys):
            raise RuntimeError('qmfast did not return every reference genome')
        return {r['species']: distance(r) for r in rows}, {r['species']:[int(r[k]) for k in
                ('query_hashes','ref_hashes','shared_hashes')] for r in rows}
    labels = list(queries.keys())
    matrix, counts = {}, {}
    workers, per_thread = parallel_budget(len(labels), threads)
    if workers <= 1:
        for i, label in enumerate(labels):
            matrix[label], counts[label] = sketch(queries[label], 'query_%d' % i, threads)
    else:
        # Independent query sketches run concurrently within the thread budget.
        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix='quickmap-sketch') as pool:
            futures = {label: pool.submit(sketch, queries[label], 'query_%d' % i, per_thread)
                       for i, label in enumerate(labels)}
            for label in labels:
                matrix[label], counts[label] = futures[label].result()
    if preferred:
        if preferred not in keys:
            raise ValueError('Reference %s is not part of the four-species panel' % preferred)
        sp = preferred
        means = {s: math.fsum(row[s] for row in matrix.values()) / len(matrix) for s in keys}
    else:
        sp, means = nearest(keys,matrix)
    refs, ref_counts = sketch(lib.paths(sp)['genome_fa'], 'reference', threads)
    others, labels = order(sp,matrix,refs)
    return dict(reference=sp, references=others, queries=labels, query_distances=matrix,
                mean_distances=means, reference_distances=refs, query_counts=counts, reference_counts=ref_counts,
                metric='Mash estimate, canonical k=21, fixed-rate 1/2048, counts: input/ref/shared',
                assemblies={s:lib.meta(s)['accession'] for s in keys},
                names={s:lib.resolve(s)['common_name'] for s in keys})
