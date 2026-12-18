#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Quickmap command line interface (minimal-argument, auto-detection)."""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from qm3.version import VERSION, RELEASE_NAME, PROJECT_URL, CONTACT_EMAIL, AUTHOR
from qm3.clades import PRESETS

RUN_HELP = f"""Quickmap v{VERSION} ({RELEASE_NAME}) - 动物基因组定向投影、方向归一化共线性与论文风格多物种 VISTA
Author: {AUTHOR} <{CONTACT_EMAIL}> | Project: {PROJECT_URL}

用法（最少无需任何参数，自动识别当前目录文件并运行）:
  quickmap [INPUT] [选项]
  quickmap render INPUT [INPUT ...] -o NEW_DIR  # 输入为 result.json 或 queries/<label> 目录

输入自动识别（--ref 可省略，自动按进化距离选择参考物种）:
  INPUT             可省略：自动在当前目录寻找 DNA 窗口(短序列) 或基因组 FASTA，
                    并自动检测同目录的蛋白氨基酸 FASTA。也可显式指定文件或目录。
  文件夹输入        文件夹内包含一个或多个基因组 FASTA 时，作为多 query 合并分析
                    （--clade 下并行计算各 query 到四套参考的进化距离并自动选参）。
  窗口/基因组判定   总长<10 Mb且最长 contig<10 Mb -> 窗口模式；否则 -> 基因组模式。
  -g 何时需要       仅基因组模式必须提供 -g（或同目录蛋白 FASTA）；窗口模式自动识别基因。

选项:
  -g, --gene VALUE    目标基因名，逗号分隔(如 -g fgf1,tbx4,emx2)，或一列基因名的文件。
                      基因组模式必须指定；窗口模式省略时自动识别窗口中的基因。
  --clade teleost     四参考共轴 VISTA（斑马鱼、三刺鱼、白斑狗鱼、青鳉）：输入单个基因组、
                      基因组文件夹或 --query-list；需 -g；按平均 Mash 距离选最近参考；
                      一次输出 journal 主图、全长图与目标区间放大图。
  --ref SPECIES       参考模式物种（可省略；省略时按进化距离/蛋白兼容性自动选择）。
                      --clade 中指定时强制以该面板物种为参考。
  -o, --out DIR       输出目录(默认: ./quickmap3_output 或 INPUT目录/quickmap3_output)
  --validate-loss MODE 二次确认模式: all(默认，输出全部可用共线性/VISTA 图表)/ auto(仅丢失/
                      缺失/不确定基因)/ off
  --synteny-layout MODE 微共线性 ribbon 图布局: both(默认，同时输出 schematic 与 genomic)/
                      schematic / genomic
  --vista-style MODE  VISTA 风格: publication(默认论文图)/ report(分析报告 Overview+Zoom)/ classic /
                      journal(共轴论文图) / journal-full(0–100%)
  --jobs N            图形导出并行进程数 (0=auto 最多4, 1=顺序)
  --threads N         分析线程数 (默认 auto 最多8; 影响 qmfast/miniprot/比对与并行任务)
  --query-list FILE   多物种比较 VISTA manifest (TSV: label<TAB>genome)，也可直接给基因组文件夹
  -h, --help          显示本帮助
  --version           显示版本

输出（一次运行输出全部可用图表与报告）:
  figures/            基因投影图、VISTA 保守性图、微共线性图（PDF/SVG/PNG）
  report/             分析结果与方法学报告 quickmap_report.md / .log
  summary/            TSV 汇总表；result.json 完整结构化结果
  quickmap_output/    GFF3、CDS、蛋白、质量报告与文本报告

参考库管理(支持自定义参考基因组与注释):
  quickmap ref list                         查看模式动物库与安装状态
  quickmap ref download --clade teleost     安装斑马鱼、三刺鱼、白斑狗鱼、青鳉四套参考
  quickmap ref download all                 从 NCBI 下载并构建全部模式动物参考库
  quickmap ref download zebrafish           下载指定物种
  quickmap ref add NAME --genome FA --gff GFF3   校验并安装自定义参考(符合规范)
  quickmap ref validate --genome FA --gff GFF3   仅校验自定义参考文件
  quickmap ref install zebrafish --genome-fna FA --gff GFF3  用本地文件安装内置物种

示例:
  quickmap                                    # 当前目录只有 window.fa -> 自动找参考/找基因/投影
  quickmap -g tbx4,emx2                       # 当前目录有 genome.fa -> 自动选参考并投影
  quickmap -g tbx4 HER.genome.fa -o out_her   # 海马基因组，预期 tbx4 丢失(L)
  quickmap -g tbx4 genomes_dir/ -o out_panel  # 多个 query 基因组：并行距离推断
  quickmap --clade teleost -g tbx4 genomes_dir/ -o out_panel
  quickmap --ref zebrafish window.fa
  quickmap prepare-genome genome.fa           # 预构建/复用共享 miniprot 基因组索引加速冷启动

环境变量:
  QUICKMAP_THREADS=N        覆盖默认线程数
  QUICKMAP_SCRATCH_DIR=DIR  指定临时目录（默认优先 /dev/shm，其次系统临时目录）
  QUICKMAP_DISABLE_SHM=1    禁用 /dev/shm
  QUICKMAP_PARALLEL_EXPORT=0 关闭图形三格式并行导出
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
    rp = argparse.ArgumentParser(prog='quickmap3 ref', description='Manage animal reference genome/annotation library')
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
        if args.clade:
            from qm3.clades import members, ready, require_panel
            if tokens or args.force:
                rp.error('--clade downloads missing references only. Use a separate --ref-dir to replace a panel.')
            for key in members(args.clade):
                if ready(lib,key):
                    continue
                if lib.installed(key) or os.path.islink(lib.sdir(key)):
                    rp.error('Conflicting existing reference: '+key+'; select an empty --ref-dir')
                lib.download(key)
            require_panel(lib,args.clade)
            print('Complete four-reference preset:',args.clade)
            return 0
        if not tokens:
            rp.error('specify species or --clade teleost')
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
            print('Usage: quickmap3 prepare-genome <genome.fa> [--threads N]')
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
        print('Quickmap v' + VERSION)
        return 0
    ap = _run_parser()
    args = ap.parse_args(argv)
    if args.help:
        print(RUN_HELP)
        return 0
    if args.version:
        print('Quickmap v' + VERSION)
        return 0
    if getattr(args, 'threads', 0) == 0:
        from qm3.config import default_threads
        args.threads = default_threads()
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
    # legacy: quickmap3 <dir> is simply INPUT=dir, now auto-detected
    from qm3.pipeline import run_pipeline
    return run_pipeline(args)


if __name__ == '__main__':
    sys.exit(main())
