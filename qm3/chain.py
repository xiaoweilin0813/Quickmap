# -*- coding: utf-8 -*-
"""Fast localized projection chains: reference-locus x query (windows/genome) via lastz + axtChain."""
import gzip
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

from . import fasta_utils as fu


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime('%H:%M:%S'), msg))
    sys.stderr.flush()


def _run(cmd, stdout=None, stderr=None, cwd=None):
    return subprocess.call(cmd, stdout=stdout, stderr=stderr, cwd=cwd)


def decompress_gz(src, dst):
    tmp = dst + '.tmp'
    with gzip.open(src, 'rb') as fi, open(tmp, 'wb') as fo:
        shutil.copyfileobj(fi, fo, 1024 * 1024)
    os.replace(tmp, dst)


def ensure_query_fasta(path, workdir):
    """Return uncompressed fasta path for an input query genome/window."""
    if not path.endswith('.gz'):
        return path
    base = os.path.basename(path)[:-3]
    dst = os.path.join(workdir, base)
    if not os.path.exists(dst):
        log('Decompressing query FASTA %s ...' % os.path.basename(path))
        decompress_gz(path, dst)
    return dst


def fasta_to_2bit(tools, fasta, two_bit, force=False):
    if not force and os.path.isfile(two_bit) and os.path.getsize(two_bit) > 0:
        return two_bit
    cmd = [tools.fatotwobit or 'faToTwoBit', fasta, two_bit]
    log('faToTwoBit: %s -> %s' % (os.path.basename(fasta), os.path.basename(two_bit)))
    rc = _run(cmd)
    if rc != 0:
        raise RuntimeError('faToTwoBit failed: %s' % ' '.join(cmd))
    return two_bit


def chrom_sizes_from_fasta(fasta, out_path=None):
    sizes = {}
    for rec in fu.read_fasta(fasta):
        sizes[rec['name']] = len(rec['seq'])
    if out_path:
        with open(out_path, 'w') as fh:
            for k, v in sizes.items():
                fh.write('%s\t%d\n' % (k, v))
    return sizes


def extract_windows(tools, query_2bit, windows, out_fa):
    """Extract window sequences from query 2bit into out_fa with window ids as headers."""
    recs = []
    for w in windows:
        cmd = [tools.twobittofa, '-seq=' + w['chrom'], '-start=%d' % (w['start'] - 1), '-end=%d' % w['end'], query_2bit, 'stdout']
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if p.returncode != 0:
            raise RuntimeError('twoBitToFa failed for window %s: %s' % (w['id'], p.stderr[:300]))
        seq = ''.join(l.strip() for l in p.stdout.splitlines() if l and not l.startswith('>'))
        if len(seq) != w['length']:
            raise RuntimeError('Window %s length mismatch: expected %d, got %d' % (w['id'], w['length'], len(seq)))
        recs.append((w['id'], seq))
    with open(out_fa, 'w') as fh:
        for name, seq in recs:
            fh.write('>%s\n' % name)
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + '\n')
    return out_fa


def run_lastz_chain(tools, ref_2bit, loci, query_2bit, out_prefix, threads=8,
                    min_score=1000, hspthresh=1500, gappedthresh=1500, inner=1000,
                    ydrop=9400, seed='12of19', lastz_timeout=None, query_chunk_bp=5000000):
    """Align each reference locus (subrange of ref 2bit) against query 2bit; build sorted UCSC chain.

    Returns dict with chain path, n_chains, n_loci, failed.
    """
    tmpdir = out_prefix + '.lastz_tmp'
    os.makedirs(tmpdir, exist_ok=True)
    # query specs: full query, or chunks for big window inputs
    qspecs = []
    if query_chunk_bp and os.path.isfile(query_2bit):
        # estimate total size from twoBitInfo if available
        total = 0
        try:
            if tools.twobitinfo:
                p = subprocess.run([tools.twobitinfo, query_2bit, 'stdout'], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
                for line in p.stdout.splitlines():
                    f = line.split('\t')
                    if len(f) >= 2 and f[1].isdigit():
                        total += int(f[1])
        except Exception:
            total = 0
        if total <= query_chunk_bp:
            qspecs = [query_2bit]
        else:
            # enumerate sequences and split
            p = subprocess.run([tools.twobitinfo, query_2bit, 'stdout'], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            for line in p.stdout.splitlines():
                f = line.split('\t')
                if len(f) < 2 or not f[1].isdigit():
                    continue
                name, ln = f[0], int(f[1])
                for cs in range(1, ln + 1, query_chunk_bp):
                    ce = min(ln, cs + query_chunk_bp - 1)
                    qspecs.append('%s/%s[%d..%d]' % (query_2bit, name, cs, ce))
    else:
        qspecs = [query_2bit]
    jobs = []
    for li, loc in enumerate(loci):
        for qi, qs in enumerate(qspecs):
            jobs.append((li, qi, loc, qs))
    log('lastz: %d reference loci x %d query chunk(s) = %d jobs (parallel=%d)' % (len(loci), len(qspecs), len(jobs), max(1, min(threads, len(jobs)))))

    def run_job(job):
        li, qi, loc, qs = job
        tspec = '%s/%s[%d..%d]' % (ref_2bit, loc['chrom'], loc['start'], loc['end'])
        axt = os.path.join(tmpdir, 'l%05d_q%05d.axt' % (li, qi))
        err = axt + '.err'
        cmd = [tools.lastz, tspec, qs, '--chain', '--format=axt',
               '--hspthresh=%s' % hspthresh, '--gappedthresh=%s' % gappedthresh,
               '--inner=%s' % inner, '--ydrop=%s' % ydrop]
        if seed:
            cmd.append('--seed=%s' % seed)
        with open(axt, 'w') as fo, open(err, 'w') as fe:
            try:
                rc = subprocess.call(cmd, stdout=fo, stderr=fe, timeout=lastz_timeout)
            except subprocess.TimeoutExpired:
                return (li, qi, axt, -9, 'timeout')
            except Exception as exc:
                return (li, qi, axt, -1, str(exc))
        detail = ''
        if rc != 0:
            try:
                detail = open(err).read()[-300:]
            except Exception:
                pass
        return (li, qi, axt, rc, detail)

    results = []
    with ThreadPoolExecutor(max_workers=max(1, min(threads, len(jobs)))) as pool:
        for r in pool.map(run_job, jobs):
            results.append(r)
    failed = [(r[0], r[1], r[3], r[4]) for r in results if r[3] != 0]
    for r in failed[:5]:
        log('  ! lastz failed locus %d chunk %d rc=%s: %s' % (r[0], r[1], r[2], r[3][:120]))
    all_axt = out_prefix + '.all.axt'
    n_blocks = 0
    with open(all_axt, 'w') as fo:
        for li, qi, axt, rc, detail in results:
            if rc == 0 and os.path.isfile(axt) and os.path.getsize(axt) > 0:
                with open(axt) as fi:
                    data = fi.read()
                if data.strip():
                    fo.write(data)
                    if not data.endswith('\n'):
                        fo.write('\n')
                    for ln in data.splitlines():
                        if ln and ln[0].isdigit() and len(ln.split()) >= 8:
                            n_blocks += 1
    chain_raw = out_prefix + '.raw.chain'
    chain_sorted = os.path.join(os.path.dirname(out_prefix), os.path.basename(out_prefix) + '.chain')
    n_chains = 0
    if n_blocks > 0:
        cmd = [tools.axtchain, '-verbose=0', '-minScore=%d' % min_score, '-linearGap=loose', all_axt, ref_2bit, query_2bit, chain_raw]
        rc = _run(cmd, stderr=open(chain_raw + '.err', 'w'))
        if rc != 0:
            raise RuntimeError('axtChain failed (exit %d): %s' % (rc, open(chain_raw + '.err').read()[-500:]))
        if tools.chainsort:
            rc = _run([tools.chainsort, chain_raw, chain_sorted], stderr=open(chain_sorted + '.err', 'w'))
            if rc != 0:
                shutil.copyfile(chain_raw, chain_sorted)
        else:
            shutil.copyfile(chain_raw, chain_sorted)
        with open(chain_sorted) as fh:
            n_chains = sum(1 for l in fh if l.startswith('chain '))
    else:
        open(chain_sorted, 'w').close()
    log('  chain built: %d chain(s) from %d axt block(s)' % (n_chains, n_blocks))
    return {'chain': chain_sorted, 'n_chains': n_chains, 'n_loci': len(loci),
            'failed': failed, 'axt': all_axt, 'n_jobs': len(jobs)}
