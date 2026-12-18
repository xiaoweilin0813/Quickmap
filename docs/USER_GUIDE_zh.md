# Quickmap quickmap-preview 中文使用指南（文字版）

> 对应 PDF 图文版：`docs/Quickmap-preview_用户指南_zh.pdf`（发行包内提供）。
> 版本：v3.6.3-preview · 作者：Weilin Xiao · 邮箱：xiaoweilin21@mails.ucas.ac.cn · 项目：https://github.com/xiaoweilin0813/Quickmap

## 1. 安装与部署（全新机器）

要求：Linux/macOS（推荐）或 Windows；Python 3.10+；可创建符号链接的文件系统。

外部工具不随包分发：miniprot、minimap2、LASTZ、sdust、curl（pdfunite 可选）；参考基因组首次运行时从 NCBI 下载。Linux x86_64 预编译 `qmfast` 在发行包 `bin/qmfast`；缺失时 `install.sh` 用 cargo 构建。

```bash
cd quickmap-preview
bash install.sh            # 有 mamba/conda：创建项目内 .conda-env（Python + numpy + matplotlib + miniprot + minimap2 + LASTZ + sdust + poppler + curl）
bash install.sh --check    # 检查全部依赖与 qmfast；PASS 后再运行
bash quickmap3 ref download --clade teleost   # 首次下载四套鱼类参考
bash quickmap3 ref list
```

无 conda/mamba：

```bash
bash install.sh --venv     # 仅安装 Python 依赖到 .venv
bash install.sh --check    # 按提示安装 miniprot、minimap2、LASTZ、sdust、curl
```

工具路径覆盖：`QUICKMAP3_MINIPROT`、`QUICKMAP3_LASTZ`、`QUICKMAP3_SDUST`、`QUICKMAP2_MINIMAP2`、`QUICKMAP3_QMFASE`、`QUICKMAP3_REF_DIR`、`QUICKMAP3_CACHE_DIR`。离线可用 `quickmap3 ref add/install` 从本地安装参考。

Windows：`python quickmap --version` 或 `quickmap.bat -g tbx4 genome.fa -o out_her`。

## 2. 输入简化与快速运行

| 模式 | 命令示例 | 说明 |
|---|---|---|
| 窗口模式 | `bash quickmap3 window.fa -o out_win` | 短 DNA 窗口；无需 `-g`；自动找参考/找基因 |
| 窗口+指定参考 | `bash quickmap3 --ref zebrafish window.fa -o out_win` | `--ref` 可选 |
| 基因组模式 | `bash quickmap3 -g tbx4 HER.genome.fa -o out_her` | 必须 `-g`，或同目录提供蛋白 FASTA |
| 多 query | `bash quickmap3 -g tbx4 genomes_dir/ -o out_multi` | 基因组文件夹；标签取文件名；重复标签/组装报错 |
| 四参考 VISTA | `bash quickmap3 --clade teleost -g tbx4 HER.genome.fa -o out_panel` | 自动按平均 Mash 距离从 4 参考选最近者 |
| 四参考文件夹 | `bash quickmap3 --clade teleost -g tbx4 genomes_dir/ -o out_panel` | 多 query 距离推断并行，顺序保持 |
| 多物种清单 | `bash quickmap3 --clade teleost -g tbx4 --query-list manifest.tsv -o out_panel` | TSV: label<TAB>genome；也接受文件夹 |

- 默认一次输出全部可用图表：`--synteny-layout both`（schematic+genomic）、`--validate-loss all`（全部基因二级验证）、`--clade` 默认 journal 主图+`_full`+`_target`。
- `--threads N` 默认 `min(8, CPU)`（50 kb 窗口实测 1/2/4/8 线程为 84.1/50.3/21.9/13.9 s，8 线程最快），`QUICKMAP_THREADS` 可覆盖；并行任务共享预算。`--jobs` 控制图形导出并行进程数。
- 临时目录默认优先 `/dev/shm`（`QUICKMAP_SCRATCH_DIR` 可覆盖，`QUICKMAP_DISABLE_SHM=1` 禁用），进程退出自动清理。
- 启动横幅显示版本、作者、邮箱、项目链接；`QUICKMAP_NO_BANNER=1` 关闭；`bash quickmap3 --help` 查看完整帮助。

## 3. 输出文件与图表解读

- `quickmap_report.md` / `.log`：详细分析结果 + 发表级英文 Methods + 依赖软件版本/许可/引用 + 文件清单（含作者、邮箱、项目地址）。
- `figures/`：`<query>_<gene>_projection.{pdf,svg,png}`、`projection_figure.pdf`；VISTA 图；微共线性 schematic 与 genomic；四参考 journal 图（主图、`_full`、`_target`）。
- `summary/`：`locus_validation.tsv`、`mutations.tsv`、`exon_status.tsv`、`ref_selection.tsv`、`timings.tsv`、`profiling.tsv` 等；`result.json`/`panel.json`/`distances.json` 保存参数、哈希、距离矩阵与重绘数据。
- `quickmap_output/`：GFF3、BED12、CDS、蛋白、`report.txt`、`quality_report.txt`；`logs/` 保存日志。

## 4. 海马 tbx4 实例与人工审核要点

真实数据回归：`HER.genome.fa`（420 Mb，22 contigs），仅测试 `tbx4`。

- 四参考面板（`--clade teleost -g tbx4`，自动选参）：Mash 距离平均最小为三刺鱼（0.22801；青鳉 0.23058、斑马鱼 0.23710、狗鱼 0.25214）。
- 共享坐标 VISTA 中，海马 query 轨道在 tbx4 目标区间几乎无保守填色（仅 1 个小峰），与 legacy 主判定 `status=L`（Gene loss）一致；legacy 二级评估为 `PARTIAL_LOSS_SUPPORT`。
- legacy 侧翼锚点恢复 4/4，直接侧翼 brip1 / tbx2b 支持局部夹逼，方向 FORWARD；但区域/核心共线性为 UNRESOLVED（kendall tau 无法计算），因此 legacy 不伪造本地 VISTA 曲线。
- 四参考 `--clade` 不依赖 legacy 查询区间是否解析成功，仍输出 journal 主图、`_full` 与 `_target`，供逐轨人工审核。
- 人工审核建议：检查目标区间填色、sdust 敏感紫色短线、无比对/未知/缺口区分、参考模型方向、query 链向归一化标注、坐标轴与比例尺；不要将短峰单独解释为基因保留。

## 5. 方法与合规摘要

- 参考选择：窗口 6-mer 蛋白预筛选；基因组/面板 canonical 21-mer、1/2048 固定抽样，`d = -ln(2c/(a+b))/21`；四参考取平均距离最小；距离不是分化时间。
- VISTA 计分：LASTZ 共享参考坐标逐对比较；两侧锚点方向一致且 identity ≥ 0.45、coverage ≥ 0.40；默认 100 bp 窗、5 bp 步长、70% 阈值；每窗分数 = 单个局部比对最多精确匹配数 / 有效参考碱基数 × 100；不跨无比对/缺测/缺口插值，不扩峰。
- 许可：Quickmap 源码与文档为 MIT License（© 2025-2026 Weilin Xiao）；miniprot、minimap2、LASTZ、sdust、Poppler、参考基因组均为外部依赖/数据，不随包分发，保留各自许可与引用（详见 `THIRD_PARTY_NOTICES.md`）。
- 引用与联系：Weilin Xiao, Quickmap (quickmap-preview v3.6.3-preview), https://github.com/xiaoweilin0813/Quickmap；邮箱 xiaoweilin21@mails.ucas.ac.cn。

> 提示：预览版仅对海马 tbx4 做了真实数据回归与图表审核；其他物种/基因请先核对报告与图像。大基因组首轮需构建 miniprot 索引，耗时较长；共享服务器高负载时墙钟时间会波动。
