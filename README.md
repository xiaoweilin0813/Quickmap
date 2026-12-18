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
  <img src="docs/images/quickmap-flowchart.jpg" alt="TOGA2 for batch gene loss analysis; Quickmap for single-gene analysis and visualization" width="100%">
</p>

Batch gene loss analysis uses TOGA / TOGA2. Focused single-gene assessment and figures use Quickmap.

Quickmap projects proteins from a reference gene model onto a query genome. It does not run whole-genome all-vs-all alignment: it works only on the target gene locus window, checks local gene order, and draws conservation tracks for the target gene. The goal is simple input and clear figures.

Version: `preview`

- Linux only. Windows support is planned for a future release.
- Chinese README: [README.zh-CN.md](README.zh-CN.md)

> [!WARNING]
> This is a preview release. Some features may be unstable; please use it with caution. We greatly appreciate your feedback.

## Install

### Install from source

```bash
git clone https://github.com/xiaoweilin0813/Quickmap.git
cd Quickmap
bash install.sh
export PATH="$HOME/.local/bin:$PATH"   # add this line to ~/.bashrc once
quickmap ref download teleost
```

`install.sh` creates a local environment in the project folder. When mamba or conda is available it installs Python and the external tools from `environment.yml`. Without conda it creates a Python venv; `bash install.sh --check` lists any missing tools. Reference genomes are downloaded from NCBI on first use.

Requirements: Linux, Python 3.10 or newer, and a filesystem that supports symbolic links. The tools used by Quickmap are listed under [External tools](#external-tools).

<a id="install-with-conda"></a>
### Install with conda (coming in a future release; mamba recommended)

Public conda packages are not published yet. The recipe is in `conda/recipe`, and a local preview channel is included in the release archive. Once the package is in a configured channel (BioConda/conda-forge in a future release, or the local channel now), install it with mamba or conda:

```bash
mamba config --add channels conda-forge
mamba config --add channels bioconda
mamba config --add channels file:///path/to/quickmap-preview/conda-channel
mamba install quickmap   # conda install quickmap also works
```

To build from source:

```bash
mamba install -c conda-forge conda-build
conda build conda/recipe
mamba install --use-local quickmap
```

The installed command uses `~/.quickmap/refs` and `~/.quickmap/cache` by default; override them with `QUICKMAP3_REF_DIR` and `QUICKMAP3_CACHE_DIR`.

## Run

```bash
# Genome input. -g names the target gene. Reference selection and four-reference comparison are automatic.
quickmap -g tbx4 HER.genome.fa -o out_her

# Several query genomes in one folder.
quickmap -g tbx4 genomes_dir/ -o out_multi

# Short DNA window. -g is optional; genes in the window are detected automatically.
quickmap window.fa -o out_window
```

Options you normally need:

| Option | What it does |
| --- | --- |
| `-g, --gene` | Target gene name, for example `tbx4` or `tbx4,fgf1`. Required for genome input. |
| `--ref` | Optional reference species. Without it Quickmap picks a reference by sequence distance. |
| `-o, --out` | Output folder. Default: `quickmap_output`. |
| `--threads` | Worker threads. Default: `min(8, CPU)`. |
| `--query-list` | Optional TSV with query label and genome path; a genome folder also works. |
| `-h, --help` | Full option list. |

For genome input, Quickmap runs the usual projection and synteny analysis and, when the four teleost reference genomes are installed, also runs the four-reference comparative VISTA. The reference genome is chosen by Mash distance from the query genome. `--clade teleost` is kept for old scripts but is not needed.

## Figures

Each run writes PDF, SVG and PNG figures to `figures/`, a text report to `quickmap_report.md` and `quickmap_report.log`, tables to `summary/`, and structured results to `result.json`.

The run writes the projection and synteny figures to `out_her/figures/` and runs the automatic four-reference comparison in `out_her/four_reference/`; its VISTA figures (`multi_tbx4_vista*`) are copied to `out_her/figures/` as well. Reports: `out_her/quickmap_report.md` and `out_her/four_reference_report.md`.

Seahorse is a classic case of gene loss. The 2016 seahorse genome paper linked loss of *tbx4* to pelvic fin loss (Lin Q, Fan S, Zhang Y, et al. The seahorse genome and the evolution of its specialized morphology. *Nature* 2016;540(7633):395-399. doi:10.1038/nature20595). Here the seahorse *tbx4* locus is used as a test case.

Test case: tbx4 in the seahorse genome with the four teleost references, target region. Stickleback was selected as the reference by Mash distance: canonical 21-mer MinHash sketches with fixed-rate 1/2048 sampling give *d* = −ln(2*c*/(*a*+*b*))/21, where *a*, *b* and *c* are the numbers of query, reference and shared hashes; stickleback had the smallest distance (D = 0.22801; medaka 0.23058, zebrafish 0.23710, pike 0.25214). See Ondov BD et al. Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biology* 2016;17:132. doi:10.1186/s13059-016-0997-x.

### Reproducing the tbx4 figures

Files you need:
- `HER.genome.fa`: lined seahorse (*Hippocampus erectus*) genome FASTA.
- Four teleost references, downloaded once with `quickmap ref download teleost` (zebrafish, stickleback, northern pike, medaka).

Full commands:

```bash
quickmap ref download teleost
quickmap -g tbx4 HER.genome.fa -o out_her
```

tbx4 four-reference VISTA comparison, target region.

<p align="center">
  <img src="docs/images/tbx4_vista.svg" alt="tbx4 four-reference VISTA" width="100%">
</p>

tbx4 local synteny on genomic coordinates. Only the target gene and its immediate left and right neighbors are shown.

<p align="center">
  <img src="docs/images/tbx4_synteny_genomic.svg" alt="tbx4 genomic synteny" width="100%">
</p>

tbx4 projection on the seahorse genome (reference: stickleback): reference gene structure, orthology evidence and paralogous alignments.

<p align="center">
  <img src="docs/images/HER.genome_tbx4_projection.png" alt="tbx4 projection" width="100%">
</p>

## External tools

Quickmap calls or follows the tools below. They are not bundled in the source tree and keep their own licenses.

| Tool | Role | Source code |
| --- | --- | --- |
| TOGA / TOGA2 | Orthology and gene-loss classification framework followed by the loss and orthology calls | https://github.com/hillerlab/TOGA2 , https://github.com/hillerlab/TOGA |
| VISTA (concept) | Conservation plot style and terminology; independent implementation, no VISTA code or web service used | https://genome.lbl.gov/vista/index.shtml |
| miniprot | Protein-to-genome alignment | https://github.com/lh3/miniprot |
| minimap2 | Local nucleotide alignment | https://github.com/lh3/minimap2 |
| LASTZ | Pairwise alignment for conservation profiles | https://github.com/lastz/lastz |
| sdust | Low-complexity masking | https://github.com/lh3/sdust |
| Poppler (`pdfunite`, optional) | Merge per-gene PDF pages | https://gitlab.freedesktop.org/poppler/poppler |
| NumPy | Array operations | https://github.com/numpy/numpy |
| Matplotlib | Figure export | https://github.com/matplotlib/matplotlib |

Gene loss and orthology classes follow the TOGA/TOGA2 classification scheme. The current Rust engine (`qmfast`) makes these calls directly and does not run the TOGA2 pipeline.

VISTA-style conservation plots follow the VISTA presentation concept. Quickmap has its own implementation and does not include VISTA code or call the VISTA web service. Cite VISTA as Mayor C et al. VISTA: visualizing global DNA sequence alignments of arbitrary length. *Bioinformatics* 2000;16(11):1046-1047, and Frazer KA et al. VISTA: computational tools for comparative genomics. *Nucleic Acids Research* 2004;32:W273-W279. VISTA web tools: https://genome.lbl.gov/vista/index.shtml

If you use the gene-loss calls, cite:

- Kirilenko BM et al. Integrating gene annotation with orthology inference at scale. *Science* 2023;380(6643):eabn3107. doi:10.1126/science.abn3107
- Malovichko Y et al. Accurate, comprehensive gene annotation and ortholog identification across thousands of vertebrate genomes with TOGA2. *bioRxiv* 2026. doi:10.64898/2026.06.30.735536

## Citation and contact

Cite Quickmap as Weilin Xiao, Quickmap (quickmap-preview), https://github.com/xiaoweilin0813/Quickmap, and cite the tools listed above that were used in your run. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for dependency notices. Contact: xiaoweilin21@mails.ucas.ac.cn
