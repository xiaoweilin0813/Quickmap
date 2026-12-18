# Quickmap — quickmap-preview

**Rapid protein-to-genome window projection, orientation-normalized synteny and publication-grade multi-species VISTA**

- Version: `3.6.3-preview` (distribution name: `quickmap-preview`, preview/beta release)
- Author: Weilin Xiao · Email: xiaoweilin21@mails.ucas.ac.cn
- Project: https://github.com/xiaoweilin0813/Quickmap
- License: MIT (see [LICENSE](LICENSE)); third-party dependencies and data terms: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)

> quickmap-preview keeps the visualization styles, thresholds, colors and layouts of v3.6.3 unchanged, and does not alter the biological logic of reference selection, alignment, scoring or loss calling. Orientation-normalized copies are used only for comparison and plotting; original query coordinates are preserved. New in this release: `--ref` is optional; genome-folder input; parallel multi-query/multi-gene work; all available figures produced in one run; a detailed `.md/.log` analysis report with publication-grade Methods; restored ASCII banner and expanded help.

---

## 1. Quick start (fresh machine)

Requirements: Linux/macOS (recommended) or Windows, Python 3.10+. The external tools **miniprot, minimap2, LASTZ, sdust** and reference genomes are not bundled; install/download them as below.

### 1.1 Deploy and install dependencies

```bash
cd quickmap-preview
bash install.sh            # with mamba/conda: creates .conda-env (Python + miniprot + minimap2 + LASTZ + sdust + curl)
# or Python-only environment (external tools already installed):
bash install.sh --venv
# check only:
bash install.sh --check
```

- Without conda/mamba: run `bash install.sh --venv` and install miniprot, minimap2, LASTZ, sdust and curl with your package manager or conda-forge/bioconda as indicated by `install.sh --check` (`pdfunite` from Poppler is an optional system tool for merging PDFs and is not installed into .conda-env).
- `qmfast` is a Rust engine. The release archive ships a prebuilt Linux x86_64 `bin/qmfast`; the GitHub source repository does not include build products, and `install.sh` builds it with `cargo build --release` when missing and cargo is available. Manual build:
  ```bash
  cd rust/qmfast && cargo build --release && cp target/release/qmfast ../../bin/qmfast
  ```
- Tool overrides: `QUICKMAP3_MINIPROT`, `QUICKMAP3_LASTZ`, `QUICKMAP3_SDUST`, `QUICKMAP2_MINIMAP2`, `QUICKMAP3_QMFASE`, `QUICKMAP3_REF_DIR`, `QUICKMAP3_CACHE_DIR`.
- `--clade` and new analyses require a filesystem that supports symlinks.

### 1.2 Download the reference library (first run)

```bash
bash quickmap3 ref list
bash quickmap3 ref download --clade teleost   # zebrafish, stickleback, northern pike, medaka
bash quickmap3 ref download all               # or all catalog species
```

References are downloaded from NCBI at runtime and prepared under `refs/`; caches live in `.cache/`. Custom references:

```bash
bash quickmap3 ref add my_species --genome genome.fa --gff annotation.gff3
bash quickmap3 ref validate --genome genome.fa --gff annotation.gff3
```

### 1.3 Run

```bash
# Window mode (short DNA window; -g optional, genes auto-detected)
bash quickmap3 window.fa -o out_window
bash quickmap3 --ref zebrafish window.fa -o out_window   # --ref optional

# Genome mode (-g required unless a protein FASTA is in the folder)
bash quickmap3 -g tbx4 HER.genome.fa -o out_her
bash quickmap3 -g tbx4 genomes_folder/ -o out_multi       # multiple query genomes

# Four-reference comparative VISTA (-g required; --ref optional; nearest reference by mean Mash distance)
bash quickmap3 --clade teleost -g tbx4 HER.genome.fa -o out_panel
bash quickmap3 --clade teleost -g tbx4 genomes_folder/ -o out_panel
bash quickmap3 --clade teleost -g tbx4 --query-list manifest.tsv -o out_panel
```

On Windows use `python quickmap ...` or `quickmap.bat ...`.

---

## 2. Simplified inputs and options

- `--ref` is optional: window mode uses a protein 6-mer prefilter; genome/panel mode uses genome-wide Mash distance. If supplied it is used (for `--clade` it must belong to the four-species panel).
- Folder input: the positional input of `--clade` or `--query-list` may be a folder of genome FASTA files (`.fa/.fasta/.fna/.fa.gz/.fasta.gz/.fna.gz`, etc.). In legacy mode (`quickmap -g tbx4 genomes_dir/`), a folder containing >=2 genome FASTAs automatically routes to the multi-query comparative mode (requires `-g`). Labels are filename stems; duplicate labels are rejected; genome-scale and duplicate-assembly checks still apply.
- Parallel distance inference: in `--clade`, each query `qmfast sketch` runs concurrently within the thread budget and results preserve input query order. In `--query-list` multi-query runs, per-query projection/validation within each gene also runs concurrently.
- `-g` is required only for genome mode; window mode auto-detects genes from the reference proteome when omitted.
- All available figures are produced in one run: `--synteny-layout` defaults to `both` (schematic and genomic microsynteny), `--validate-loss` defaults to `all` (flanking synteny/VISTA validation for every gene), and `--clade` outputs journal main, `_full` and `_target` figures.

Common options:

| Option | Description |
|---|---|
| `-g, --gene` | Target gene name(s), comma-separated, or a file of names; required in genome mode |
| `--ref SPECIES` | Optional reference species; auto-selected when omitted |
| `--clade teleost` | Four-reference shared-axis VISTA: zebrafish, stickleback, pike, medaka |
| `-o, --out DIR` | Output directory |
| `--validate-loss all\|auto\|off` | Secondary validation scope; default `all` |
| `--synteny-layout both\|schematic\|genomic` | Microsynteny layouts; default `both` |
| `--vista-style publication\|report\|classic\|journal\|journal-full` | VISTA style; legacy default `publication`, `--clade` default `journal` |
| `--query-list FILE_OR_DIR` | Multi-query manifest (TSV: label<TAB>genome) or genome folder |
| `--threads N` | Analysis threads (default `min(8, CPU)`, override with `QUICKMAP_THREADS`; parallel tasks share this budget) |
| `--jobs N` | Figure export workers (0=auto up to 4) |
| `-h, --help` / `--version` | Help / version |

Environment: `QUICKMAP_THREADS`, `QUICKMAP_SCRATCH_DIR`, `QUICKMAP_DISABLE_SHM=1`, `QUICKMAP_PARALLEL_EXPORT=0`, `QUICKMAP_NO_BANNER=1`.

---

## 3. Outputs and figures

- `quickmap_report.md` and `quickmap_report.log`: **detailed analysis results + publication-grade English Methods + software versions/licenses/citations + file inventory** (with author, email and project URL).
- `figures/`: projection (`<query>_<gene>_projection.{pdf,svg,png}`, `projection_figure.pdf`), VISTA (`<query>_<gene>_vista.*` or `multi_<gene>_vista.{pdf,svg,png}`, `_full.*`, `_target.*`), microsynteny (`<query>_<gene>_synteny.*` and `_synteny_genomic.*` by default), and multi-query (`multi_<gene>_vista.*`, self-comparison QC `multi_<gene>_vista_qc.*`).
- `result.json`, `panel.json`, `distances.json`: structured results, parameters, digests, distance matrix and redraw data.
- `summary/`: `locus_validation.tsv`, `mutations.tsv`, `exon_status.tsv`, `ref_selection.tsv`, `timings.tsv`, `profiling.tsv`, `multi_query_summary.tsv`, etc.
- `quickmap_output/`: GFF3, BED12, CDS, proteins, `report.txt`, `quality_report.txt`.
- `logs/` and `locus_validation/<gene>/`: logs, anchors, PAF, conservation NPZ and `validation.json`.

---

## 4. Performance and implementation

- All analysis threads share the `--threads` budget (default `min(8, CPU)`; benchmark on a 50 kb window: 1/2/4/8 threads = 84.1/50.3/21.9/13.9 s, 8 threads fastest): parallel query sketching in `--clade`/`--query-list`; parallel per-track panel projection/LASTZ/sdust scoring; parallel multi-gene secondary validation.
- Figure export writes PDF/SVG/600 dpi PNG in parallel via POSIX fork; Matplotlib is preloaded during the primary qmfast run.
- `/dev/shm`: on POSIX, per-run scratch files go to `/dev/shm/quickmap-<pid>-*` (auto-cleaned at exit); falls back to the system temp directory when unavailable or on Windows; override with `QUICKMAP_SCRATCH_DIR`.
- Rust core: `qmfast` implements projection parsing/scoring/screening and RefDb caching in Rust; miniprot, minimap2, LASTZ and sdust are already high-performance native tools. Python handles orchestration, reporting and Matplotlib publication figures; report/version rendering was profiled with fast-anything and cached (repeat calls from ~2.8 s to sub-second). Further Rust rewrites of external aligners/plotting were assessed as no-gain and risky for visual parity.
- Reference caches `.cache/refdb` and miniprot genome indexes `.cache/mpi` are reused after first build.

---

## 5. Methods summary (full English Methods in quickmap_report.md)

1. Automatic reference selection: six-frame protein 6-mer prefilter for windows; canonical 21-mer, fixed-rate 1/2048 Mash distance estimator `d = -ln(2c/(a+b))/21` for genomes/panels; four-reference panels choose the smallest equal-weight mean distance across queries. Distances are approximate rankings, not divergence times.
2. Protein-to-genome projection: miniprot (invoked by qmfast); exon/intron, frameshift, premature stop, splice and loss rules follow original Quickmap logic. Original query coordinates are preserved; orientation-normalized copies are used only for comparison/plotting.
3. Secondary locus validation: orientation-normalized core collinearity, strand consistency, anchor orthology, local bracketing, assembly gaps and target CDS conservation; supports but does not overwrite primary calls.
4. Four-reference/multi-query VISTA: pairwise LASTZ in shared reference coordinates; consistent flank orientation with identity >= 0.45 and coverage >= 0.40; default 100 bp window, 5 bp step, 70% threshold; score = maximum exact matches in a single local alignment / valid reference bases x 100; no interpolation across unaligned/missing/gap regions, no peak expansion; purple ticks mark sdust-sensitive windows.
5. All exported intervals are 0-based half-open; statistics count window centers inside the target interval and are descriptive, not independent replicates or significance tests.

---

## 6. Known limitations

- Only real seahorse (HER) *tbx4* has been regression-tested and visually reviewed in this preview; validate other species independently.
- When legacy single-gene secondary validation cannot establish a query region/flanking synteny (e.g. lost target with insufficient anchors), no VISTA curve is fabricated; the four-reference `--clade` workflow still produces shared-axis VISTA including that query track.
- First runs build reference/query miniprot indexes and can take time; wall time fluctuates on shared servers.
- Reference download requires NCBI network access; offline installations can use `quickmap ref install/add` from local files.

## 7. License, citation and contact

- Quickmap source and documentation: MIT License, © 2025-2026 Weilin Xiao.
- External tools (miniprot, minimap2, LASTZ, sdust, Poppler, etc.) and reference genomes are not redistributed and remain under their own licenses; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
- Cite Quickmap as: Weilin Xiao, Quickmap (quickmap-preview v3.6.3-preview), https://github.com/xiaoweilin0813/Quickmap; also cite the external tools used.
- Contact: xiaoweilin21@mails.ucas.ac.cn

中文 README: [README.md](README.md)。Chinese illustrated user guide (PDF is provided in the release archive at `docs/Quickmap-preview_用户指南_zh.pdf`); text version: [docs/USER_GUIDE_zh.md](docs/USER_GUIDE_zh.md).
