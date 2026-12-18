# -*- coding: utf-8 -*-
"""TOGA2 runner with environment bootstrap (limited nextflow launcher, prank, macse2)."""
import os
import shutil
import subprocess
import sys
import time


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime('%H:%M:%S'), msg))
    sys.stderr.flush()


def ensure_nextflow_launcher(tools, outdir, inner_cpus):
    """Create a nextflow launcher that limits JVM CPU count WITHOUT altering PATH.

    The inner nextflow tasks invoke `python3` via PATH; the launcher must call java
    by absolute path only, otherwise nf_env/bin/python3 would shadow the toga2
    python (which lacks click).
    """
    d = os.path.join(outdir, 'tools', 'nf_c%d' % int(inner_cpus))
    os.makedirs(d, exist_ok=True)
    if not tools.nextflow_jar:
        raise RuntimeError('nextflow jar not found; set NEXTFLOW_JAR')
    if not tools.java_bin or not os.path.isfile(tools.java_bin):
        # fallback search
        for cand in ['/ds600/data/xiaoweilin/conda_env/nf_env/lib/jvm/bin/java', '/ds600/data/xiaoweilin/conda_env/nf_env/bin/java']:
            if os.path.isfile(cand):
                tools.java_bin = cand
                break
    if not tools.java_bin or not os.path.isfile(tools.java_bin):
        raise RuntimeError('java binary for nextflow not found')
    p = os.path.join(d, 'nextflow')
    content = '''#!/bin/bash
export JAVA_HOME=%s
JAVABIN=%s
if [ ! -x "$JAVABIN" ]; then echo "nextflow launcher: java missing: $JAVABIN" >&2; exit 127; fi
exec "$JAVABIN" -Xms512m -Xmx4g -XX:ActiveProcessorCount=%d -jar %s "$@"
''' % (tools.java_home, tools.java_bin, int(inner_cpus), tools.nextflow_jar)
    with open(p, 'w') as fh:
        fh.write(content)
    os.chmod(p, 0o755)
    return d


def run_toga2(tools, ref_2bit, query_2bit, chain_file, ref_bed, isoforms_tsv,
              ref_name, query_name, outdir, project_name=None, threads=16,
              inner_cpus=None, min_chain_score=15000, force=False, extra_args=None,
              log_path=None, toga_extra=None):
    os.makedirs(outdir, exist_ok=True)
    done_marker = os.path.join(outdir, 'loss_summary.tsv')
    if not force and os.path.isfile(done_marker) and os.path.getsize(done_marker) > 0:
        log('TOGA2 results already exist, reusing: %s' % outdir)
        return {'returncode': 0, 'reused': True, 'outdir': outdir}
    missing = tools.check(['toga2_py', 'toga2_python', 'prank'])
    if missing:
        raise RuntimeError('TOGA2 dependencies missing: ' + ', '.join(missing))
    inner_cpus = int(inner_cpus or max(1, threads))
    launcher_dir = ensure_nextflow_launcher(tools, os.path.join(outdir, '_tools_launcher'), inner_cpus)
    env = tools.toga2_env(launcher_dir)
    cmd = [tools.toga2_python, tools.toga2_py, 'run',
           '--ref_2bit', ref_2bit, '--query_2bit', query_2bit,
           '--chain_file', chain_file, '--ref_annotation', ref_bed,
           '--ref_name', ref_name, '--query_name', query_name,
           '--output', outdir, '--project_name', project_name or ('%s_vs_%s' % (ref_name, query_name)),
           '--no_spliceai', '--no_u12_file',
           '-mcs', str(min_chain_score),
           '-fj', str(threads), '-pj', str(threads), '-oj', str(threads),
           '-rc', str(min(threads, 8))]
    if isoforms_tsv and os.path.isfile(isoforms_tsv):
        cmd += ['--isoform_file', isoforms_tsv]
    else:
        cmd += ['--no_isoform_file']
    if extra_args:
        cmd += list(extra_args)
    if toga_extra:
        cmd += list(toga_extra)
    log_path = log_path or os.path.join(os.path.dirname(outdir), 'toga2_run.log')
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    log('Running TOGA2: project=%s threads=%d inner=%d' % (project_name or query_name, threads, inner_cpus))
    t0 = time.time()
    with open(log_path, 'w') as lf:
        lf.write('# ' + ' '.join(cmd) + '\n\n')
        lf.flush()
        p = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, cwd=outdir)
        rc = p.wait()
    log('TOGA2 finished with exit %d in %.1f min (log: %s)' % (rc, (time.time() - t0) / 60.0, log_path))
    if rc != 0:
        tail = ''
        try:
            tail = open(log_path, errors='replace').read()[-2000:]
        except Exception:
            pass
        raise RuntimeError('TOGA2 failed (exit %d). Log tail:\n%s' % (rc, tail))
    return {'returncode': rc, 'reused': False, 'outdir': outdir, 'log': log_path}
