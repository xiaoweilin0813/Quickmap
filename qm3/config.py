# -*- coding: utf-8 -*-
"""Runtime paths and tool discovery for Quickmap v3.1 (server defaults + env overrides)."""
import atexit
import os
import shutil
import tempfile
import threading

V31_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SCRATCH = {'dir': None}
_SCRATCH_LOCK = threading.Lock()


def parallel_budget(total, threads):
    """Return (workers, threads_per_worker) for nested parallel stages."""
    total = max(1, int(total or 1))
    threads = max(1, int(threads or 1))
    workers = min(total, threads)
    return workers, max(1, threads // workers)


def scratch_dir():
    """Per-run scratch directory, preferring tmpfs (/dev/shm) on POSIX hosts.

    QUICKMAP_SCRATCH_DIR overrides the location; QUICKMAP_DISABLE_SHM=1 disables
    /dev/shm. The directory is created lazily and removed at process exit.
    """
    with _SCRATCH_LOCK:
        if _SCRATCH['dir']:
            return _SCRATCH['dir']
        override = os.environ.get('QUICKMAP_SCRATCH_DIR', '').strip()
        root = None
        if override:
            os.makedirs(override, exist_ok=True)
            root = override
        elif os.name == 'posix' and os.path.isdir('/dev/shm') and os.access('/dev/shm', os.W_OK) \
                and os.environ.get('QUICKMAP_DISABLE_SHM', '').strip().lower() not in ('1', 'true', 'yes', 'on'):
            root = '/dev/shm'
        path = tempfile.mkdtemp(prefix='quickmap-%d-' % os.getpid(), dir=root)

        def _cleanup():
            shutil.rmtree(path, ignore_errors=True)
        atexit.register(_cleanup)
        _SCRATCH['dir'] = path
        return path


def prepare_scratch_env():
    """Point child processes and Python tempfile at the per-run scratch dir."""
    path = scratch_dir()
    for key in ('TMPDIR', 'TMP', 'TEMP'):
        os.environ[key] = path
    try:
        tempfile.tempdir = path
    except Exception:
        pass
    return path


def default_threads():
    """Default worker threads for qmfast/miniprot/alignments (auto, modest cap)."""
    raw = os.environ.get('QUICKMAP_THREADS', '').strip()
    if raw:
        try:
            n = int(raw)
            if n > 0:
                return n
        except ValueError:
            pass
    # Benchmark-guided default (see V3.6.3-preview release notes): up to 8 threads
    # on larger hosts, capped by log2-style practical parallel stage budget.
    return max(1, min(8, os.cpu_count() or 1))


def _first_existing(paths, default=None):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return default


def _which(name):
    return shutil.which(name)


def env_path(primary, fallbacks):
    val = os.environ.get(primary)
    if val and os.path.exists(val):
        return val
    cands = [f for f in fallbacks if f]
    return _first_existing(cands)


class Tools(object):
    def __init__(self):
        toga_bin = '/ds600/data/xiaoweilin/conda_env/toga2/bin'
        lz_pipe_bin = '/ds600/data/xiaoweilin/conda_env/lastz_pipeline/bin'
        nf_env = '/ds600/data/xiaoweilin/conda_env/nf_env'
        tools01 = '/ds600/data/xiaoweilin/minimax_workdir/01_test/tools'
        self.toga2_home = os.environ.get('TOGA2_HOME') or _first_existing(
            ['/ds600/data/xiaoweilin/app/TOGA2'], '/ds600/data/xiaoweilin/app/TOGA2')
        self.toga2_py = os.path.join(self.toga2_home, 'toga2.py')
        self.toga2_python = os.environ.get('TOGA2_PYTHON') or _first_existing(
            [os.path.join(toga_bin, 'python'), os.path.join(toga_bin, 'python3')], 'python3')
        self.toga_bin = toga_bin if os.path.isdir(toga_bin) else ''
        self.lz_pipe_bin = lz_pipe_bin if os.path.isdir(lz_pipe_bin) else ''
        self.java_home = os.environ.get('JAVA_HOME_NF') or _first_existing([nf_env], '')
        self.java_bin = os.path.join(self.java_home, 'lib', 'jvm', 'bin', 'java') if self.java_home else ''
        self.nextflow_jar = os.environ.get('NEXTFLOW_JAR') or _first_existing([
            os.path.join(tools01, 'nextflow-25.04.6-dist'),
            '/ds600/data/xiaoweilin/minimax_workdir/01_test/tools/nextflow-25.04.6-dist',
        ], '')
        self.lastz = env_path('QUICKMAP3_LASTZ', [
            os.path.join(toga_bin, 'lastz'), '/public/home/zelin/bin/lastz', _which('lastz')])
        self.axtchain = env_path('QUICKMAP3_AXTCHAIN', [
            os.path.join(lz_pipe_bin, 'axtChain'), os.path.join(tools01, 'axtChain'), _which('axtChain')])
        self.chainsort = env_path('QUICKMAP3_CHAINSORT', [
            os.path.join(lz_pipe_bin, 'chainSort'), os.path.join(tools01, 'chainSort'), _which('chainSort')])
        self.fatotwobit = env_path('QUICKMAP3_FATOTWOBIT', [
            os.path.join(toga_bin, 'faToTwoBit'), os.path.join(tools01, 'faToTwoBit'), _which('faToTwoBit')])
        self.twobittofa = env_path('QUICKMAP3_TWOBITTOFA', [
            os.path.join(toga_bin, 'twoBitToFa'), os.path.join(tools01, 'twoBitToFa'), _which('twoBitToFa')])
        self.twobitinfo = env_path('QUICKMAP3_TWOBITINFO', [
            os.path.join(toga_bin, 'twoBitInfo'), _which('twoBitInfo')])
        self.miniprot = env_path('QUICKMAP3_MINIPROT', [
            '/public/home/xiaoweilin/miniconda3/envs/miniprot/bin/miniprot', _which('miniprot')])
        self.prank = env_path('PRANK_PATH', [
            os.path.join(toga_bin, 'prank'), os.path.join(self.toga2_home, 'bin', 'prank'), _which('prank')])
        self.macse2 = env_path('QUICKMAP3_MACSE2', [
            os.path.join(tools01, 'macse2'), '/ds600/data/xiaoweilin/app/macse2', _which('macse2')])
        self.ref_dir = os.environ.get('QUICKMAP3_REF_DIR') or os.path.join(V31_DIR, 'refs')
        self.qmfast = os.environ.get('QUICKMAP3_QMFASE') or _first_existing([
            os.path.join(V31_DIR, 'bin', 'qmfast'),
            os.path.join(V31_DIR, 'rust', 'qmfast', 'target', 'release', 'qmfast'),
        ], os.path.join(V31_DIR, 'bin', 'qmfast'))
        self.cache_dir = os.environ.get('QUICKMAP3_CACHE_DIR') or os.path.join(V31_DIR, '.cache')

    def check(self, names):
        missing = []
        for n in names:
            v = getattr(self, n, None)
            if not v or not os.path.exists(v):
                missing.append('%s=%r' % (n, v))
        return missing

    def toga2_env(self, launcher_dir, extra_dirs=None):
        env = dict(os.environ)
        parts = []
        if launcher_dir:
            parts.append(launcher_dir)
        for d in [self.toga_bin, self.lz_pipe_bin] + (extra_dirs or []):
            if d and os.path.isdir(d) and d not in parts:
                parts.append(d)
        if self.prank and os.path.dirname(self.prank):
            d = os.path.dirname(self.prank)
            if d not in parts:
                parts.append(d)
        if self.macse2 and os.path.dirname(self.macse2):
            d = os.path.dirname(self.macse2)
            if d not in parts:
                parts.append(d)
        env['PATH'] = os.pathsep.join(parts + [env.get('PATH', '')])
        if self.java_home:
            env['JAVA_HOME'] = self.java_home
        if self.prank:
            env['PRANK_PATH'] = self.prank
        return env
