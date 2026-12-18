# Quickmap preview 中文使用指南

![Quickmap](images/quickmap_logo.svg)

版本：`preview` · 作者：Weilin Xiao · 邮箱：xiaoweilin21@mails.ucas.ac.cn · 项目：https://github.com/xiaoweilin0813/Quickmap

## 安装（仅 Linux）

```bash
git clone https://github.com/xiaoweilin0813/Quickmap.git
cd Quickmap
bash install.sh
export PATH="$HOME/.local/bin:$PATH"   # 写入 ~/.bashrc 一次
quickmap ref download teleost
```

`install.sh` 在项目目录创建环境：有 mamba 或 conda 时安装 Python 与外部工具；没有 conda 时创建 Python venv，缺少的工具按 `bash install.sh --check` 提示安装。`quickmap` 命令安装在 `$HOME/.local/bin`。目前只支持 Linux，不支持 Windows。

## 运行

```bash
# 基因组输入：需要 -g；自动选择参考并运行四参考 VISTA
quickmap -g tbx4 HER.genome.fa -o out_her

# 多个查询基因组：文件夹输入
quickmap -g tbx4 genomes_dir/ -o out_multi

# 短 DNA 窗口：无需 -g，自动识别基因
quickmap window.fa -o out_window
```

- `--ref` 可省略，默认按序列距离选择参考。
- 基因组输入默认同时输出投影、微共线性与四参考比较 VISTA；已安装四套硬骨鱼参考时自动运行，不需要 `--clade`。
- 每次运行输出 `figures/`、`quickmap_report.md`、`quickmap_report.log`、`summary/` 与 `result.json`。

## 海马 tbx4 示例图

海马基因组 tbx4 位点与四套硬骨鱼参考的 VISTA 比较，自动选择三刺鱼为参考：

![tbx4 four-reference VISTA](images/tbx4_vista.svg)

tbx4 基因组坐标微共线性图，只显示目标基因及左右相邻各一个基因：

![tbx4 genomic synteny](images/tbx4_synteny_genomic.svg)

## 外部工具与引用

Quickmap 使用或遵循下列工具，源码树不包含这些工具，它们保留各自许可：

| 工具 | 作用 | 代码仓库 |
| --- | --- | --- |
| TOGA / TOGA2 | 直系同源与基因丢失分类框架 | https://github.com/hillerlab/TOGA2 ，https://github.com/hillerlab/TOGA |
| VISTA（概念） | 保守性图展示风格，独立实现，不使用 VISTA 代码或网页服务 | https://genome.lbl.gov/vista/index.shtml |
| miniprot | 蛋白到基因组比对 | https://github.com/lh3/miniprot |
| minimap2 | 局部核苷酸比对 | https://github.com/lh3/minimap2 |
| LASTZ | 保守性轨道成对比对 | https://github.com/lastz/lastz |
| sdust | 低复杂度屏蔽 | https://github.com/lh3/sdust |
| Poppler（`pdfunite`，可选） | 合并 PDF | https://gitlab.freedesktop.org/poppler/poppler |
| NumPy | 数组运算 | https://github.com/numpy/numpy |
| Matplotlib | 图形导出 | https://github.com/matplotlib/matplotlib |

基因丢失与直系同源分类沿用 TOGA/TOGA2 分类方案；`qmfast` 直接完成判定，不运行 TOGA2 流程。VISTA 风格保守性图沿用 VISTA 展示概念，Quickmap 使用独立实现，不包含 VISTA 代码，也不调用 VISTA 网页服务；引用 Mayor C 等, *Bioinformatics* 2000;16:1046-1047 与 Frazer KA 等, *Nucleic Acids Research* 2004;32:W273-W279，网页工具 https://genome.lbl.gov/vista/index.shtml 。使用丢失判定时请引用：

- Kirilenko BM 等. Integrating gene annotation with orthology inference at scale. *Science* 2023;380(6643):eabn3107. doi:10.1126/science.abn3107
- Malovichko Y 等. Accurate, comprehensive gene annotation and ortholog identification across thousands of vertebrate genomes with TOGA2. *bioRxiv* 2026. doi:10.64898/2026.06.30.735536

## 许可与联系

Quickmap 源码与文档采用 MIT License。依赖声明见 `THIRD_PARTY_NOTICES.md`。引用 Quickmap：Weilin Xiao, Quickmap (quickmap-preview), https://github.com/xiaoweilin0813/Quickmap。联系：xiaoweilin21@mails.ucas.ac.cn
