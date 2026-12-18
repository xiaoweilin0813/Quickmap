# Quickmap — quickmap-preview

**快速蛋白到基因组窗口投影、方向归一化共线性与论文级多物种 VISTA 比较工具**

- 版本：`3.6.3-preview`（发行名：`quickmap-preview`，预览版/内测版）
- 作者：Weilin Xiao（肖伟林）· 邮箱：xiaoweilin21@mails.ucas.ac.cn
- 项目地址：https://github.com/xiaoweilin0813/Quickmap
- 开源协议：MIT（见 [LICENSE](LICENSE)）；第三方依赖与数据条款见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)

> quickmap-preview 基于 v3.6.3 的绘图与性能实现，保留原有可视化样式、阈值、颜色与布局，不改变参考选择、比对、计分和缺失判定的生物学逻辑；方向归一化仅用于比较与绘图副本，原始查询坐标保持不变。本版新增：`--ref` 可省略、基因组文件夹输入、多 query/多基因并行、默认一次运行输出全部可用图表、`.md/.log` 详细分析+方法学报告、恢复 ASCII 启动横幅及完整帮助文档。

---

## 1. 快速开始（全新机器）

要求 Linux/macOS（推荐）或 Windows + Python 3.10+。外部科学工具 **miniprot、minimap2、LASTZ、sdust** 和参考基因组不随包分发，需要按下面步骤安装/下载。

### 1.1 部署与安装依赖

```bash
# 解压源码包后进入目录
cd quickmap-preview
bash install.sh            # 有 mamba/conda 时创建 .conda-env 并安装 Python + miniprot + minimap2 + LASTZ + sdust + curl
# 或者仅安装 Python 依赖到 .venv（外部工具已自行安装时）:
bash install.sh --venv
# 只检查环境:
bash install.sh --check
```

- 若没有 conda/mamba：可使用 `bash install.sh --venv`，再按 `install.sh --check` 的提示通过系统包管理器/conda-forge/bioconda 安装 miniprot、minimap2、LASTZ、sdust、curl（poppler 的 pdfunite 为可选合并 PDF 工具，不装入 .conda-env，可按系统单独安装）。
- `qmfast` 为 Rust 引擎：发行包提供 Linux x86_64 预编译 `bin/qmfast`；GitHub 源码仓库不含编译产物，缺失且本机有 cargo 时 `install.sh` 会自动执行 `cargo build --release`。也可手动构建：
  ```bash
  cd rust/qmfast && cargo build --release && cp target/release/qmfast ../../bin/qmfast
  ```
- 可用环境变量覆盖工具路径：`QUICKMAP3_MINIPROT`、`QUICKMAP3_LASTZ`、`QUICKMAP3_SDUST`、`QUICKMAP2_MINIMAP2`、`QUICKMAP3_QMFASE`、`QUICKMAP3_REF_DIR`、`QUICKMAP3_CACHE_DIR`。
- 注意：`--clade` 及新分析需要能创建符号链接的文件系统（Linux 本地盘、常见服务器存储等）。

### 1.2 下载参考库（首次必须）

```bash
bash quickmap3 ref list
bash quickmap3 ref download --clade teleost   # 斑马鱼、三刺鱼、白斑狗鱼、青鳉四套参考
# 或下载全部模式动物参考：
bash quickmap3 ref download all
```

参考基因组/注释从 NCBI 运行时下载并构建索引，保存在 `refs/`，构建缓存保存在 `.cache/`。也可使用自定义参考：

```bash
bash quickmap3 ref add my_species --genome genome.fa --gff annotation.gff3
bash quickmap3 ref validate --genome genome.fa --gff annotation.gff3
```

### 1.3 运行

```bash
# 窗口模式（短 DNA 窗口；无需 -g，自动识别基因）
bash quickmap3 window.fa -o out_window
bash quickmap3 --ref zebrafish window.fa -o out_window   # --ref 可选

# 基因组模式（必须 -g，或同目录放蛋白 FASTA）
bash quickmap3 -g tbx4 HER.genome.fa -o out_her
bash quickmap3 -g tbx4 genomes_folder/ -o out_multi       # 多 query 基因组文件夹

# 四参考比较 VISTA（-g 必须；--ref 可省略，自动按平均 Mash 距离从四参考中选最近者）
bash quickmap3 --clade teleost -g tbx4 HER.genome.fa -o out_panel
bash quickmap3 --clade teleost -g tbx4 genomes_folder/ -o out_panel
bash quickmap3 --clade teleost -g tbx4 --query-list manifest.tsv -o out_panel
```

Windows 可用 `python quickmap ...` 或 `quickmap.bat ...`。

---

## 2. 输入与参数简化

- `--ref` 可选：窗口模式用蛋白 6-mer 预筛选、基因组/四参考面板用全基因组 Mash 距离自动选参考；若指定则使用指定参考（`--clade` 中必须属于该面板四物种）。
- 输入文件夹：`--clade` 的位置参数或 `--query-list` 可直接给包含多个基因组 FASTA（`.fa/.fasta/.fna/.fa.gz/.fasta.gz/.fna.gz` 等）的文件夹；legacy 模式（`quickmap -g tbx4 genomes_dir/`）检测到文件夹内有 ≥2 个基因组 FASTA 时也会自动进入多 query 比较模式（需 `-g`）；按文件名去扩展名作为 query 标签，重复标签报错；基因组规模检查与重复组装检查照常执行。
- 多 query 距离推断并行：`--clade` 中对每个 query 的 `qmfast sketch` 在总线程预算内并行执行，输出顺序与输入 query 顺序一致；多 query 比较（`--query-list`）中每个基因内各 query 的投影+验证也并行执行。
- `-g` 仅在基因组模式必须；窗口模式省略 `-g` 时自动从参考蛋白组识别窗口中的基因。
- 一次运行输出全部可用图表：`--synteny-layout` 默认 `both`（同时输出 schematic 与 genomic 两种微共线性图），`--validate-loss` 默认 `all`（全部基因运行二级侧翼共线性/VISTA 保守性验证）；`--clade` 默认一次输出 journal 主图、`_full` 与 `_target`。无需用户自选图型/风格。

常用参数：

| 参数 | 说明 |
|---|---|
| `-g, --gene` | 目标基因名（逗号分隔）或基因列表文件；基因组模式必需 |
| `--ref SPECIES` | 可选；省略时自动选参考 |
| `--clade teleost` | 四参考共轴 VISTA：斑马鱼、三刺鱼、白斑狗鱼、青鳉 |
| `-o, --out DIR` | 输出目录 |
| `--validate-loss all\|auto\|off` | 二级验证范围，默认 `all` |
| `--synteny-layout both\|schematic\|genomic` | 微共线性布局，默认 `both` |
| `--vista-style publication\|report\|classic\|journal\|journal-full` | VISTA 风格；legacy 默认 `publication`，`--clade` 默认 `journal` |
| `--query-list FILE_OR_DIR` | 多物种比较 manifest（TSV：label<TAB>genome）或基因组文件夹 |
| `--threads N` | 分析线程数（默认 `min(8, CPU)`，`QUICKMAP_THREADS` 覆盖；并行任务在该预算内分配） |
| `--jobs N` | 图形导出并行进程数（0=auto，最多 4） |
| `-h, --help` / `--version` | 帮助 / 版本 |

环境变量：`QUICKMAP_THREADS`、`QUICKMAP_SCRATCH_DIR`（指定临时目录）、`QUICKMAP_DISABLE_SHM=1`（禁用 /dev/shm）、`QUICKMAP_PARALLEL_EXPORT=0`（关闭 PDF/SVG/PNG 并行导出）、`QUICKMAP_NO_BANNER=1`（关闭启动横幅）。

---

## 3. 输出文件与图表

每次运行均在输出目录生成：

- `quickmap_report.md` 与 `quickmap_report.log`：**详细分析结果 + 发表级英文 Methods + 依赖软件版本/许可/引用 + 文件清单**（含作者、邮箱、项目地址）。
- `figures/`：
  - 单基因/多基因：`<query>_<gene>_projection.{pdf,svg,png}`、`projection_figure.pdf`；
  - VISTA 保守性：`<query>_<gene>_vista.*`（或 `--clade` 的 `multi_<gene>_vista.{pdf,svg,png}`、`_full.*`、`_target.*`）；
  - 微共线性：`<query>_<gene>_synteny.*` 与 `_synteny_genomic.*`（默认 both）；
  - 多 query：`multi_<gene>_vista.*`，自比较 QC 为 `multi_<gene>_vista_qc.*`。
- `result.json` / `panel.json` / `distances.json`：完整结构化结果、参数、哈希、距离矩阵与绘图数据。
- `summary/`：`locus_validation.tsv`、`mutations.tsv`、`exon_status.tsv`、`ref_selection.tsv`、`timings.tsv`、`profiling.tsv`、`multi_query_summary.tsv` 等。
- `quickmap_output/`：GFF3、BED12、CDS、蛋白、`report.txt`、`quality_report.txt`。
- `logs/`：参考筛选与 qmfast 日志；`locus_validation/<gene>/`：锚点、PAF、保守性 NPZ 与 `validation.json`。

---

## 4. 性能与实现说明

- 所有分析线程统一受 `--threads`（默认 `min(8, CPU)`；基于 50 kb 窗口实测 1/2/4/8 线程为 84.1/50.3/21.9/13.9 s，8 线程最快）预算控制：
  - `--clade` / `--query-list`：多 query 距离推断（`qmfast sketch`）并行；panel 中每个基因的 4 参考+query 轨道（投影、LASTZ、sdust 评分）并行；多基因二级验证并行。
  - 图形导出：POSIX 下 PDF/SVG/600 dpi PNG 三格式 `fork` 并行；Matplotlib 在 qmfast 主投影期间后台预加载。
- `/dev/shm` 临时目录：POSIX 下默认把运行期临时文件放入 `/dev/shm/quickmap-<pid>-*`（进程退出自动清理）；不可写或 Windows 自动回退系统临时目录；可用 `QUICKMAP_SCRATCH_DIR` 覆盖。
- Rust 核心：`qmfast` 以 Rust 实现投影解析/评分/筛选与 RefDb 二进制缓存；miniprot、minimap2、LASTZ、sdust 已是高性能原生实现。当前 Python 负责编排、报告和 Matplotlib 论文绘图；报告渲染与版本探测已用 fast-anything 测量并缓存（重复调用从约 2.8 s 降到亚秒级）。Rust 化评估结论：继续用 Rust 编写外部对齐器/绘图库无收益且会破坏既有可视化一致性，因此保留现有分工。
- 参考模型缓存 `.cache/refdb` 与 miniprot 基因组索引 `.cache/mpi` 首次构建后自动复用。

---

## 5. 方法学摘要（详细英文 Methods 见每次输出的 quickmap_report.md）

1. 自动参考选择：窗口模式用六框翻译蛋白 6-mer 预筛选；基因组/面板用 canonical 21-mer、1/2048 固定抽样的 Mash 距离估计 `d = -ln(2c/(a+b))/21`；四参考面板按多 query 等权平均距离最小选参考。距离仅用于近似排序，不换算成分化时间。
2. 蛋白到基因组投影：miniprot（由 qmfast 调用）完成比对；外显子/内含子、移码、提前终止、剪接变异与缺失判定沿用 Quickmap 原始规则。原始查询坐标保留；方向归一化副本只用于比较与绘图。
3. 二级位点验证：按侧翼基因方向归一化核心共线性、链一致性、锚点 orthology、局部夹逼、组装缺口与目标 CDS 保守性；不覆盖主判定。
4. 四参考/多 query VISTA：共同参考坐标上逐个组装运行 LASTZ；要求两侧锚点方向一致且 identity ≥ 0.45、coverage ≥ 0.40；默认 100 bp 窗、5 bp 步长、70% 阈值；每窗分数 = 单个局部比对最多精确匹配数 / 有效参考碱基数 × 100；不跨无比对/缺测/缺口插值，不扩峰；紫色短线标记 sdust 低复杂度敏感。
5. 统一 0-based 半开区间；统计按目标区间内窗口中心计数，窗口重叠仅作描述、不作独立重复或显著性检验。

---

## 6. 已知边界

- 本预览版只做了真实海马基因组 *tbx4* 的回归/图表人工审核；其他物种结论需自行验证。
- 当 legacy 单基因二级验证无法建立有效查询区间/侧翼共线性时（例如目标丢失且锚点不足），不会伪造 VISTA 曲线；四参考 `--clade` 流程仍会输出共享坐标 VISTA（含该 query 轨道）。
- 大基因组首轮需构建参考/查询 miniprot 索引，耗时明显；共享服务器负载高时墙钟时间会波动。
- 参考库下载依赖 NCBI 网络；不可联网时请用 `quickmap ref install/add` 从本地文件安装。

## 7. 开源协议、引用与联系

- Quickmap 源码与文档：MIT License，© 2025-2026 Weilin Xiao。
- 外部工具（miniprot、minimap2、LASTZ、sdust、Poppler 等）与参考基因组不随包分发，保留各自许可；见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
- 引用 Quickmap 时请注明：Weilin Xiao, Quickmap (quickmap-preview v3.6.3-preview), https://github.com/xiaoweilin0813/Quickmap；并引用实际使用的 miniprot、minimap2、LASTZ、sdust 等工具。
- 联系与反馈：xiaoweilin21@mails.ucas.ac.cn

English README: [README.en.md](README.en.md)。中文图文使用指南（PDF 见发行包 `docs/Quickmap-preview_用户指南_zh.pdf`）；文字版：[docs/USER_GUIDE_zh.md](docs/USER_GUIDE_zh.md)。
