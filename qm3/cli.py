#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Quickmap command line interface (minimal-argument, auto-detection)."""
import argparse
import os
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from qm3.version import VERSION, RELEASE_NAME, PROJECT_URL, CONTACT_EMAIL, AUTHOR
from qm3.clades import PRESETS

RUN_HELP = f"""Quickmap {VERSION} ({RELEASE_NAME}) - 快速蛋白到基因组投影、共线性与多物种 VISTA
Author: {AUTHOR} <{CONTACT_EMAIL}> | Project: {PROJECT_URL}

用法:
  quickmap [INPUT] [选项]
  quickmap render INPUT [INPUT ...] -o NEW_DIR

输入（--ref 可省略，自动按距离选择参考）:
  INPUT             当前目录或指定 DNA FASTA / 基因组文件夹；自动判断窗口或基因组模式。
  窗口模式          短 DNA 序列；无需 -g，自动识别窗口中的基因。
  基因组模式        必须 -g GENE（或同目录蛋白 FASTA）；默认同时输出单参考投影/共线性图与
                    四参考比较 VISTA（已安装 teleost 四参考时自动执行，按 Mash 距离选参考，
                    不需要 --clade）。
  多 query 文件夹   文件夹内多个基因组 FASTA 自动并行距离推断与多 query 比较。

常用选项:
  -g, --gene VALUE    目标基因名，逗号分隔（如 -g tbx4,fgf1）或基因列表文件。
  --ref SPECIES       指定参考物种；省略时自动选择。
  --clade teleost     可选，兼容旧命令；通常无需指定，自动检测四参考比较。
  -o, --out DIR       输出目录（默认 ./quickmap_output 或 INPUT目录/quickmap_output）。
  --threads N         分析线程数（默认 min(8, CPU)）。
  --jobs N            图形导出并行进程数（0=auto 最多4）。
  --synteny-layout    微共线性布局：both（默认）/ schematic / genomic。
  --vista-style       VISTA 风格：publication（默认）/ report / classic / journal / journal-full。
  --validate-loss     二级验证：all（默认）/ auto / off。
  --query-list FILE   多物种 manifest（TSV: label<TAB>genome）或基因组文件夹。
  -h, --help          显示本帮助。
  --version           显示版本。

输出:
  figures/            投影图、VISTA 图、微共线性图（PDF/SVG/PNG）
  quickmap_report.md / .log   详细结果、Methods、依赖版本与引用
  summary/            TSV 汇总表；result.json 完整结构化结果
  quickmap_output/    GFF3、CDS、蛋白、质量报告与文本报告

参考库:
  quickmap ref list
  quickmap ref download teleost         下载斑马鱼、三刺鱼、白斑狗鱼、青鳉四套参考
  quickmap ref download all             下载全部模式动物参考
  quickmap ref download zebrafish       下载指定物种
  quickmap ref add NAME --genome FA --gff GFF3
  quickmap ref validate --genome FA --gff GFF3
  quickmap ref install zebrafish --genome-fna FA --gff GFF3

示例:
  quickmap window.fa -o out_window              # 窗口模式，自动找参考/找基因
  quickmap -g tbx4 HER.genome.fa -o out_her     # 基因组模式：投影/共线性 + 自动四参考 VISTA
  quickmap -g tbx4 genomes_dir/ -o out_multi    # 多个基因组文件夹
  quickmap --ref zebrafish window.fa
  quickmap ref download teleost
"""


def _run_parser():
    ap = argparse.ArgumentParser(prog='quickmap', add_help=False, usage='quickmap [INPUT] [选项]')
    ap.add_argument('input', nargs='?', default=None)
    ap.add_argument('-g', '--gene', dest='gene', default=None)
    ap.add_argument('--ref', default=None)
    ap.add_argument('--clade', choices=sorted(PRESETS))
    ap.add_argument('-o', '--out', default=None)
    ap.add_argument('-h', '--help', action='store_true')
    ap.add_argument('--version', action='store_true')
    # hidden compatibility / advanced options
    ap.add_argument('--protein', default=None, help=argparse.SUPPRESS)
    ap.add_argument('--threads', type=int, default=0, help=argparse.SUPPRESS)
    ap.add_argument('--ref-dir', default=None, help=argparse.SUPPRESS)
    ap.add_argument('--no-figure', action='store_true', help=argparse.SUPPRESS)
    ap.add_argument('--validate-loss', choices=['auto', 'off', 'all'], default='all')
    ap.add_argument('--flanking-genes', type=int, default=2, help=argparse.SUPPRESS)
    ap.add_argument('--flanking-padding', type=int, default=5000, help=argparse.SUPPRESS)
    ap.add_argument('--flanking-max-distance', type=int, default=2000000, help=argparse.SUPPRESS)
    ap.add_argument('--vista-window', type=int, default=100, help=argparse.SUPPRESS)
    ap.add_argument('--vista-step', type=int, default=5, help=argparse.SUPPRESS)
    ap.add_argument('--vista-threshold', type=float, default=70.0, help=argparse.SUPPRESS)
    ap.add_argument('--vista-min', type=float, default=50.0, help=argparse.SUPPRESS)
    ap.add_argument('--no-vista', action='store_true', help=argparse.SUPPRESS)
    ap.add_argument('--vista-zoom-padding', type=int, default=20000, help=argparse.SUPPRESS)
    ap.add_argument('--synteny-layout', choices=['schematic', 'genomic', 'both'], default='both')
    ap.add_argument('--query-list', default=None)
    ap.add_argument('--vista-style', choices=['publication', 'report', 'classic', 'journal', 'journal-full'], default=None)
    ap.add_argument('--vista-alignment', choices=['fast', 'sensitive'], default='fast')
    ap.add_argument('--synteny-orientation', choices=['normalized', 'raw'], default='normalized')
    ap.add_argument('--jobs', type=int, default=0, help='parallel figure export workers (0=auto, 1=sequential)')
    ap.add_argument('--include-self', action='store_true', help=argparse.SUPPRESS)
    return ap


def handle_ref(argv):
    from qm3.catalog import RefLibrary, load_catalog
    rp = argparse.ArgumentParser(prog='quickmap ref', description='Manage animal reference genome/annotation library')
    sub = rp.add_subparsers(dest='action')
    for act in ('list', 'status'):
        sub.add_parser(act, help='List catalog and installed status')
    p = sub.add_parser('download', help='Download and prepare catalog species (or "all")')
    p.add_argument('species', nargs='*')
    p.add_argument('--clade', choices=sorted(PRESETS))
    p.add_argument('--force', action='store_true')
    p.add_argument('--ref-dir', default=None)
    p = sub.add_parser('install', help='Install a catalog species from local genome FASTA + GFF3')
    p.add_argument('species')
    p.add_argument('--genome-fna', required=True)
    p.add_argument('--gff', required=True)
    p.add_argument('--force', action='store_true')
    p.add_argument('--ref-dir', default=None)
    p = sub.add_parser('add', help='Validate and install a custom reference (genome FASTA + GFF3)')
    p.add_argument('name')
    p.add_argument('--genome', '--genome-fna', dest='genome', required=True)
    p.add_argument('--gff', required=True)
    p.add_argument('--common-name', default='')
    p.add_argument('--clade', default='custom')
    p.add_argument('--force', action='store_true')
    p.add_argument('--ref-dir', default=None)
    p = sub.add_parser('validate', help='Validate a user-prepared reference against Quickmap spec')
    p.add_argument('--genome', '--genome-fna', dest='genome', required=True)
    p.add_argument('--gff', required=True)
    p.add_argument('--ref-dir', default=None)
    args = rp.parse_args(argv)
    if not args.action or args.action in ('list', 'status'):
        lib = RefLibrary(getattr(args, 'ref_dir', None))
        rows = lib.status_rows()
        print('%-14s %-24s %-18s %-28s %-9s %-8s %-8s %s' % ('species', 'clade', 'accession', 'assembly', 'installed', 'genes', 'tx', 'path'))
        for r in rows:
            print('%-14s %-24s %-18s %-28s %-9s %-8s %-8s %s' % (
                r['species'], (r.get('clade') or '')[:24], r['accession'], r['assembly'][:28], r['installed'],
                r['n_genes'], r['n_transcripts'], r['path']))
        # also show custom refs not in catalog
        cat_names = set(r['species'] for r in rows)
        if os.path.isdir(lib.root):
            for name in sorted(os.listdir(lib.root)):
                if name in cat_names or not lib.installed(name):
                    continue
                m = lib.meta(name)
                print('%-14s %-24s %-18s %-28s %-9s %-8s %-8s %s' % (
                    name, (m.get('clade') or 'custom')[:24], m.get('accession', 'custom'),
                    m.get('assembly_name', 'custom')[:28], 'yes', m.get('n_genes', ''), m.get('n_transcripts', ''), lib.sdir(name)))
        return 0
    if args.action == 'download':
        lib = RefLibrary(args.ref_dir)
        tokens = args.species
        clade = args.clade
        if not clade and len(tokens) == 1 and tokens[0].lower() in PRESETS:
            clade = tokens[0].lower()
            tokens = []
        if clade:
            from qm3.clades import members, ready, require_panel
            if tokens or args.force:
                rp.error('--clade downloads missing references only. Use a separate --ref-dir to replace a panel.')
            for key in members(clade):
                if ready(lib,key):
                    continue
                if lib.installed(key) or os.path.islink(lib.sdir(key)):
                    rp.error('Conflicting existing reference: '+key+'; select an empty --ref-dir')
                lib.download(key)
            require_panel(lib,clade)
            print('Complete four-reference preset:',clade)
            return 0
        if not tokens:
            rp.error('specify species, teleost, or all')
        if any(t.lower() == 'all' for t in tokens):
            tokens = [r['species'] for r in load_catalog() if not lib.installed(r['species'])]
            if not tokens:
                print('All catalog reference species are already installed.')
                return 0
        for t in tokens:
            lib.download(t, force=args.force)
        return 0
    if args.action == 'install':
        lib = RefLibrary(args.ref_dir)
        lib.install_local(args.species, args.genome_fna, args.gff, force=args.force)
        return 0
    if args.action == 'add':
        lib = RefLibrary(args.ref_dir)
        lib.add_custom(args.name, args.genome, args.gff, common_name=args.common_name, clade=args.clade, force=args.force)
        print('Custom reference installed: %s -> %s' % (args.name, lib.sdir(args.name)))
        return 0
    if args.action == 'validate':
        lib = RefLibrary(args.ref_dir)
        ok, rep = lib.validate_reference(args.genome, args.gff)
        print('Reference validation: %s' % ('PASS' if ok else 'FAIL'))
        for k in ('n_sequences', 'total_bp', 'n_genes', 'n_transcripts', 'n_exons', 'n_cds'):
            if k in rep:
                print('  %-14s %s' % (k, rep[k]))
        for w in rep.get('warnings', []):
            print('  WARNING: ' + w)
        for e in rep.get('errors', []):
            print('  ERROR: ' + e)
        return 0 if ok else 2
    rp.print_help()
    return 1


def _default_outdir(args):
    if getattr(args, 'out', None):
        return os.path.abspath(args.out)
    if getattr(args, 'query_list', None):
        return os.path.abspath('quickmap_multi_output')
    inp = getattr(args, 'input', None)
    if inp and os.path.isdir(inp):
        return os.path.abspath(os.path.join(inp, 'quickmap_output'))
    return os.path.abspath('quickmap_output')


def _next_empty_subdir(parent, name):
    cand = os.path.join(parent, name)
    if not os.path.exists(cand) or (os.path.isdir(cand) and not os.listdir(cand)):
        return cand
    i = 2
    while True:
        cand = os.path.join(parent, '%s_%d' % (name, i))
        if not os.path.exists(cand) or (os.path.isdir(cand) and not os.listdir(cand)):
            return cand
        i += 1


def _auto_four_reference_keys(args, lib):
    if getattr(args, 'clade', None) is not None:
        return None
    if not getattr(args, 'gene', None) or getattr(args, 'no_figure', False):
        return None
    try:
        from . import clades, multi, pipeline
        keys = clades.require_panel(lib, 'teleost')
        if getattr(args, 'ref', None):
            row = lib.resolve(args.ref)
            if row.get('species') not in keys:
                return None
        cache_dir = getattr(getattr(lib, 'tools', None), 'cache_dir', None)
        genomes = []
        ql = getattr(args, 'query_list', None)
        inp = getattr(args, 'input', None)
        if ql:
            rows = multi.read_query_manifest(ql)
            genomes = [r['genome'] for r in rows]
        elif inp:
            ip = os.path.abspath(inp)
            if os.path.isdir(ip):
                rows = pipeline.legacy_multi_query_rows(ip, cache_dir=cache_dir)
                if rows:
                    genomes = [r['genome'] for r in rows]
                else:
                    dna, _protein = pipeline.discover_inputs(ip, None)
                    genomes = [dna]
            elif os.path.isfile(ip):
                genomes = [ip]
        else:
            dna, _protein = pipeline.discover_inputs(os.getcwd(), None)
            genomes = [dna]
        if not genomes:
            return None
        for g in genomes:
            st = pipeline.fasta_stats(g, cache_dir=cache_dir)
            if pipeline.detect_mode(st) != 'genome':
                return None
        return keys
    except Exception:
        return None


def discover_cwd_input():
    from . import pipeline
    return pipeline.discover_inputs(os.getcwd(), None)


def _merge_panel_outputs(outdir, panel_out):
    root_figs = os.path.join(outdir, 'figures')
    os.makedirs(root_figs, exist_ok=True)
    panel_figs = os.path.join(panel_out, 'figures')
    if os.path.isdir(panel_figs):
        for name in sorted(os.listdir(panel_figs)):
            src = os.path.join(panel_figs, name)
            if os.path.isfile(src):
                dst = os.path.join(root_figs, name)
                if not os.path.exists(dst):
                    shutil.copy2(src, dst)
    for ext in ('md', 'log'):
        src = os.path.join(panel_out, 'quickmap_report.' + ext)
        if os.path.isfile(src):
            shutil.copy2(src, os.path.join(outdir, 'four_reference_report.' + ext))


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == 'render':
        from qm3.render import main as render_main
        return render_main(argv[1:])
    if argv and argv[0] == 'ref':
        return handle_ref(argv[1:])
    if argv and argv[0] == 'prepare-genome':
        from qm3.pipeline import prepare_genome_index
        if len(argv) < 2:
            print('Usage: quickmap prepare-genome <genome.fa> [--threads N]')
            return 2
        threads = 0
        if '--threads' in argv:
            i = argv.index('--threads')
            if i + 1 < len(argv):
                try: threads = int(argv[i+1])
                except ValueError: threads = 0
            argv = argv[:i] + argv[i+2:]
        idx = prepare_genome_index(argv[1], threads=threads)
        print(idx)
        return 0
    if len(argv) == 1 and argv[0] in ('--version', '-V'):
        print('Quickmap ' + VERSION)
        return 0
    ap = _run_parser()
    args = ap.parse_args(argv)
    if args.help:
        print(RUN_HELP)
        return 0
    if args.version:
        print('Quickmap ' + VERSION)
        return 0
    if getattr(args, 'threads', 0) == 0:
        from qm3.config import default_threads
        args.threads = default_threads()
    requested_style = args.vista_style
    if args.vista_style is None:
        args.vista_style = 'journal' if args.clade else 'publication'
    if args.clade:
        if args.vista_style not in ('journal','journal-full'):
            ap.error('--clade supports --vista-style journal or journal-full')
        from qm3.clades import require_panel
        from qm3.catalog import RefLibrary
        try:
            lib = RefLibrary(args.ref_dir)
            keys = require_panel(lib,args.clade)
            from qm3.panel import compare
            return compare(args,lib,keys)
        except (ValueError, RuntimeError, OSError) as exc:
            ap.error(str(exc))
    from qm3.pipeline import run_pipeline
    auto_lib = None
    auto_keys = None
    try:
        from qm3.catalog import RefLibrary
        probe_lib = RefLibrary(args.ref_dir)
        auto_keys = _auto_four_reference_keys(args, probe_lib)
        if auto_keys:
            auto_lib = probe_lib
    except Exception:
        auto_lib = None
        auto_keys = None
    rc = run_pipeline(args)
    if rc == 0 and auto_keys:
        outdir = _default_outdir(args)
        panel_out = _next_empty_subdir(outdir, 'four_reference')
        pargs = argparse.Namespace(**vars(args))
        pargs.clade = 'teleost'
        pargs.out = panel_out
        pargs.vista_style = requested_style if requested_style in ('journal', 'journal-full') else 'journal'
        if not getattr(pargs, 'input', None) and not getattr(pargs, 'query_list', None):
            try:
                dna, _protein = discover_cwd_input()
                pargs.input = dna
            except Exception:
                pass
        try:
            from qm3.panel import compare
            sys.stderr.write('[%s] Auto four-reference comparative VISTA (teleost)\n' % time.strftime('%H:%M:%S'))
            sys.stderr.flush()
            crc = compare(pargs, auto_lib, auto_keys)
            if crc:
                rc = crc
            else:
                _merge_panel_outputs(outdir, panel_out)
                sys.stderr.write('[%s] Combined figures: %s\n' % (time.strftime('%H:%M:%S'), os.path.join(outdir, 'figures')))
                sys.stderr.flush()
        except Exception as exc:
            sys.stderr.write('! Auto four-reference comparison skipped: %s\n' % exc)
            sys.stderr.flush()
    return rc


if __name__ == '__main__':
    sys.exit(main())
