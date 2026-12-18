<p align="center">
  <a href="https://github.com/xiaoweilin0813/Quickmap"><img alt="release" src="https://img.shields.io/badge/release-preview-orange"></a>
  <a href="#install-with-conda"><img alt="conda" src="https://img.shields.io/badge/conda-coming%20soon-yellow"></a>
  <a href="https://github.com/xiaoweilin0813/Quickmap/actions"><img alt="CI" src="https://img.shields.io/badge/CI-no%20status-lightgrey"></a>
</p>

<p align="center">
  <img src="docs/images/quickmap_logo.svg" alt="Quickmap" width="520">
</p>

# quickmap-preview

<p align="center">
  <img src="docs/images/quickmap-flowchart.jpg" alt="批量基因丢失分析使用 TOGA/TOGA2；单基因快速判断与可视化使用 Quickmap" width="100%">
</p>

批量做基因丢失分析使用 TOGA / TOGA2；聚焦单个基因的快速判断和可视化使用 Quickmap。

Quickmap 把参考基因模型的蛋白映射到查询基因组。它不做全基因组全对全比对，只针对目标基因所在的基因座窗口进行分析，检查局部基因顺序，并绘制目标基因的保守性轨道。目标是输入简单、出图清楚。

版本：`preview`

- 当前仅支持 Linux，后续版本将支持 Windows。
- English README: [README.md](README.md)

> [!WARNING]
> 当前为 preview 预览版本，部分功能可能不稳定，请谨慎使用；我们非常感谢您的反馈。

## 安装

### 从源码安装

```bash
git clone https://github.com/xiaoweilin0813/Quickmap.git
cd Quickmap
bash install.sh
export PATH="$HOME/.local/bin:$PATH"   # 写入 ~/.bashrc 一次即可
quickmap ref download teleost
```

`install.sh` 会在项目目录创建本地环境。有 mamba 或 conda 时，会按 `environment.yml` 安装 Python 和外部工具；没有 conda 时会创建 Python venv，缺少的工具按检查提示安装。参考基因组在首次使用时从 NCBI 下载。

要求：Linux、Python 3.10 或更高版本、支持符号链接的文件系统。用到的外部工具见[外部工具](#外部工具)。

<a id="install-with-conda"></a>
### 使用 conda/mamba 安装（后续将支持，推荐使用 mamba）

公共 conda 频道尚未发布。配方在 `conda/recipe`，发布包内附带本地预览频道。把包加入已配置的频道后（后续 BioConda/conda-forge，或当前本地频道），可用 mamba 或 conda 安装：

```bash
mamba config --add channels conda-forge
mamba config --add channels bioconda
mamba config --add channels file:///path/to/quickmap-preview/conda-channel
mamba install quickmap   # 也可以用 conda install quickmap
```

也可以从源码构建：

```bash
mamba install -c conda-forge conda-build
conda build conda/recipe
mamba install --use-local quickmap
```

conda 安装后默认把参考库和缓存放在 `~/.quickmap/refs` 与 `~/.quickmap/cache`，可用 `QUICKMAP3_REF_DIR`、`QUICKMAP3_CACHE_DIR` 覆盖。

## 运行

```bash
# 基因组输入。-g 指定目标基因；参考选择与四参考比较自动完成。
quickmap -g tbx4 HER.genome.fa -o out_her

# 多个查询基因组放在一个文件夹。
quickmap -g tbx4 genomes_dir/ -o out_multi

# 短 DNA 窗口。-g 可省略，窗口中的基因自动识别。
quickmap window.fa -o out_window
```

常用参数：

| 参数 | 作用 |
| --- | --- |
| `-g, --gene` | 目标基因名，例如 `tbx4` 或 `tbx4,fgf1`；基因组输入必需。 |
| `--ref` | 可选，指定参考物种；省略时按序列距离自动选择。 |
| `-o, --out` | 输出目录，默认 `quickmap_output`。 |
| `--threads` | 线程数，默认 `min(8, CPU)`。 |
| `--query-list` | 可选，每行标签与基因组路径的 TSV；也可以直接给基因组文件夹。 |
| `-h, --help` | 完整参数说明。 |

基因组输入时，Quickmap 会运行常规的投影与共线性分析；已安装四套硬骨鱼参考基因组时，还会自动运行四参考比较 VISTA。参考物种按查询基因组的 Mash 距离选择。`--clade teleost` 仅为兼容旧命令保留，不再需要填写。

## 图表

每次运行会在 `figures/` 输出 PDF、SVG 和 PNG 图，在根目录生成 `quickmap_report.md` 与 `quickmap_report.log`，在 `summary/` 输出表格，在 `result.json` 输出结构化结果。

命令会把投影图和共线性图写入 `out_her/figures/`，并在 `out_her/four_reference/` 中自动运行四参考比较；四参考 VISTA 图（`multi_tbx4_vista*`）也会复制到 `out_her/figures/`。报告为 `out_her/quickmap_report.md` 与 `out_her/four_reference_report.md`。

海马是基因丢失的典型案例。2016 年海马基因组论文将 *tbx4* 的丢失与腹鳍缺失联系起来（Lin Q, Fan S, Zhang Y, 等. The seahorse genome and the evolution of its specialized morphology. *Nature* 2016;540(7633):395-399. doi:10.1038/nature20595）。这里以海马 *tbx4* 基因座作为测试案例。

测试案例：海马基因组 tbx4 位点与四套硬骨鱼参考的 VISTA 比较（目标区间）。参考物种按与海马基因组的 Mash 距离选择：用固定采样率 1/2048 的 canonical 21-mer MinHash 草图计算 *d* = −ln(2*c*/(*a*+*b*))/21（*a*、*b*、*c* 分别为查询、参考和共享哈希数），其中三刺鱼的距离最小（D = 0.22801；青鳉 0.23058、斑马鱼 0.23710、白斑狗鱼 0.25214）。详见 Ondov BD 等. Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biology* 2016;17:132. doi:10.1186/s13059-016-0997-x。

### 复现 tbx4 图

需要准备的文件：
- `HER.genome.fa`：线纹海马（*Hippocampus erectus*）基因组 FASTA。
- 四套硬骨鱼参考基因组：首次执行 `quickmap ref download teleost` 下载（斑马鱼、三刺鱼、白斑狗鱼、青鳉）。

完整命令：

```bash
quickmap ref download teleost
quickmap -g tbx4 HER.genome.fa -o out_her
```

tbx4 四参考 VISTA 比较（目标区间）：

<p align="center">
  <img src="docs/images/tbx4_vista.svg" alt="tbx4 four-reference VISTA" width="100%">
</p>

tbx4 基因组坐标微共线性图，只显示目标基因及其左右相邻各一个基因：

<p align="center">
  <img src="docs/images/tbx4_synteny_genomic.svg" alt="tbx4 genomic synteny" width="100%">
</p>

海马基因组 tbx4 投影图（参考物种：三刺鱼），包含参考基因结构、直系同源证据与旁系同源比对：

<p align="center">
  <img src="docs/images/HER.genome_tbx4_projection.png" alt="tbx4 projection" width="100%">
</p>

## 外部工具

Quickmap 调用或遵循下列工具，源码树不包含这些工具，它们保留各自许可。

| 工具 | 作用 | 代码仓库 |
| --- | --- | --- |
| TOGA / TOGA2 | 直系同源与基因丢失分类框架，丢失与同源分类沿用该框架 | https://github.com/hillerlab/TOGA2 ，https://github.com/hillerlab/TOGA |
| VISTA（概念） | 保守性图的展示风格与术语；独立实现，不使用 VISTA 代码或网页服务 | https://genome.lbl.gov/vista/index.shtml |
| miniprot | 蛋白到基因组比对 | https://github.com/lh3/miniprot |
| minimap2 | 局部核苷酸比对 | https://github.com/lh3/minimap2 |
| LASTZ | 保守性轨道所需的成对比对 | https://github.com/lastz/lastz |
| sdust | 低复杂度屏蔽 | https://github.com/lh3/sdust |
| Poppler（`pdfunite`，可选） | 合并单基因 PDF | https://gitlab.freedesktop.org/poppler/poppler |
| NumPy | 数组运算 | https://github.com/numpy/numpy |
| Matplotlib | 图形导出 | https://github.com/matplotlib/matplotlib |

基因丢失与直系同源分类沿用 TOGA/TOGA2 的分类方案。当前 Rust 引擎 `qmfast` 直接完成这些判定，不运行 TOGA2 流程。

VISTA 风格的保守性图沿用 VISTA 的展示概念。Quickmap 使用自己的实现，不包含 VISTA 代码，也不调用 VISTA 网页服务。引用 VISTA：Mayor C 等. VISTA: visualizing global DNA sequence alignments of arbitrary length. *Bioinformatics* 2000;16(11):1046-1047；Frazer KA 等. VISTA: computational tools for comparative genomics. *Nucleic Acids Research* 2004;32:W273-W279。VISTA 网页工具：https://genome.lbl.gov/vista/index.shtml

使用基因丢失结果时请引用：

- Kirilenko BM 等. Integrating gene annotation with orthology inference at scale. *Science* 2023;380(6643):eabn3107. doi:10.1126/science.abn3107
- Malovichko Y 等. Accurate, comprehensive gene annotation and ortholog identification across thousands of vertebrate genomes with TOGA2. *bioRxiv* 2026. doi:10.64898/2026.06.30.735536

## 引用与联系

引用 Quickmap：Weilin Xiao, Quickmap (quickmap-preview), https://github.com/xiaoweilin0813/Quickmap；同时引用本次运行实际使用的上述工具。依赖声明见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。联系：xiaoweilin21@mails.ucas.ac.cn
