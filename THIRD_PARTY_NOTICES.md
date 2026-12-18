# Third-party components and licensing notices

Quickmap (including the quickmap-preview distribution and the bundled Rust
engine `qmfast`) is released under the MIT License (see `LICENSE`).
Copyright (c) 2025-2026 Weilin Xiao.

Quickmap orchestrates external scientific software and downloads public
reference genomes at runtime. **No third-party executable, reference genome,
annotation, or database is bundled in the Quickmap source distribution.**
Users must install external tools and obtain reference genomes under their
own licenses and terms of use. Quickmap does not relicense or redistribute
those components.

## External software invoked by Quickmap

| Component | Role in Quickmap | License / distribution terms | Project / citation |
|---|---|---|---|
| TOGA / TOGA2 | Orthology and gene-loss classification framework followed by qmfast loss/orthology calls; TOGA2 is not executed or bundled | MIT (TOGA/TOGA2 software; not bundled) | https://github.com/hillerlab/TOGA2 and https://github.com/hillerlab/TOGA — Kirilenko BM et al. Integrating gene annotation with orthology inference at scale. *Science* 2023;380(6643):eabn3107. doi:10.1126/science.abn3107; Malovichko Y et al. Accurate, comprehensive gene annotation and ortholog identification across thousands of vertebrate genomes with TOGA2. *bioRxiv* 2026. doi:10.64898/2026.06.30.735536. |
| miniprot | Protein-to-genome alignment invoked by qmfast | MIT | https://github.com/lh3/miniprot — Li H. Protein-to-genome alignment with miniprot. *Bioinformatics* 2023;39(1):btad014. |
| minimap2 | Local nucleotide alignment in secondary locus validation | MIT | https://github.com/lh3/minimap2 — Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 2018;34(18):3094-3100. |
| LASTZ | Pairwise local alignment for comparative VISTA/conservation profiles | MIT | https://github.com/lastz/lastz — Harris RS. Improved pairwise alignment of genomic DNA. PhD thesis, Pennsylvania State University, 2007. |
| sdust | Low-complexity masking for the conservation sensitivity audit | MIT | https://github.com/lh3/sdust — Li H. sdust (symmetric DUST low-complexity masker). |
| Poppler utilities (`pdfunite`, optional) | Merging per-gene PDF pages into a combined projection figure | GPL-2.0 / GPL-3.0 (external executable, invoked only as a separate process; not linked into Quickmap) | https://gitlab.freedesktop.org/poppler/poppler — Poppler PDF utilities project. If you redistribute a combined binary package that includes Poppler, comply with its GPL terms; the Quickmap source distribution does not include Poppler. |
| curl | Downloading reference genome/annotation files from NCBI | curl license (MIT-like) | https://curl.se — used only as an external download utility. |

Quickmap's optional Mash-distance estimator is implemented inside `qmfast`
from the published Mash formula; the Mash reference software is not bundled.
Citation: Ondov BD, Treangen TJ, Melsted P, Mallonee AB, Bergman NH, Koren S,
Phillippy AM. Mash: fast genome and metagenome distance estimation using
MinHash. *Genome Biology* 2016;17:132.

## Python and Rust dependencies

| Component | License | Use |
|---|---|---|
| Python (3.10+) | PSF License | Runtime |
| NumPy | BSD-3-Clause | Numerical arrays and profile statistics |
| Matplotlib | Matplotlib License (PSF-based, BSD-compatible) | Publication-grade PDF/SVG/PNG rendering |
| Rust standard library (for building qmfast) | MIT OR Apache-2.0 | Compiling the bundled `qmfast` source; `rust/qmfast/Cargo.toml` declares no third-party crates |

Python packages are installed by the user via `requirements.txt` or
`environment.yml` and remain under their respective licenses.

## Reference genomes and annotations

Reference genomes, GFF3 annotations, and transcript/protein sequences are
downloaded at runtime from NCBI (https://www.ncbi.nlm.nih.gov/) using the
catalog in `catalog/model_species.tsv`. They are not included in Quickmap.
Use of NCBI data is subject to NCBI's terms of use and the data providers'
terms; users are responsible for compliance and for citing the original
genome assemblies and annotations in publications.

## Scope of the MIT license

The MIT License applies to Quickmap's original source code, documentation,
and the bundled `qmfast` source code. It does not grant rights to third-party
software or data beyond the rights granted by their own licenses. The names
and citations above are provided for attribution and reproducibility.
