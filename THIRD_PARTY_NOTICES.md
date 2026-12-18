# Third-party components, attributions and licensing audit

This file records the third-party software, algorithms, visualization concepts, data sources and fonts relevant to Quickmap (quickmap-preview). It is an attribution and compliance record, not a relicensing of third-party work.

## 1. Scope and summary

- Quickmap source code, documentation and the bundled Rust engine `qmfast` are released under the MIT License (see `LICENSE`). Copyright (c) 2025-2026 Weilin Xiao.
- **No third-party executable, reference genome, annotation, database or third-party source code is bundled in the Quickmap source distribution.** The prebuilt `bin/qmfast` is compiled from the bundled `rust/qmfast` source (no third-party crates).
- External programs are installed by the user and invoked only as separate processes (or followed as classification frameworks). Their licenses and terms remain in force.
- Reference genomes and annotations are downloaded from NCBI at runtime. They are not redistributed by Quickmap.
- Test fixtures are synthetic. HER `tbx4` figures and reports in `validation/` were generated from a user-supplied genome; no genome sequence is included.

## 2. External executables invoked by Quickmap

| Component | Role | Upstream license | Repository and citation |
|---|---|---|---|
| miniprot | Protein-to-genome alignment invoked by qmfast | MIT | https://github.com/lh3/miniprot — Li H. Protein-to-genome alignment with miniprot. *Bioinformatics* 2023;39(1):btad014. |
| minimap2 | Local nucleotide alignment in secondary locus validation | MIT | https://github.com/lh3/minimap2 — Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 2018;34(18):3094-3100. |
| LASTZ | Pairwise local alignment for conservation profiles | MIT | https://github.com/lastz/lastz — Harris RS. Improved pairwise alignment of genomic DNA. PhD thesis, Pennsylvania State University, 2007. |
| sdust | Low-complexity masking for the conservation sensitivity audit | MIT | https://github.com/lh3/sdust — Li H. sdust, symmetric DUST low-complexity masker. |
| curl | Downloading reference files from NCBI | curl license | https://curl.se — COPYRIGHT AND PERMISSION NOTICE. Used only as an external download utility. |
| Poppler utilities (`pdfunite`, optional) | Merging per-gene PDF pages | GPL-2.0-or-later (external executable) | https://gitlab.freedesktop.org/poppler/poppler — invoked as a separate process, not linked into Quickmap, not included in the source distribution. If you redistribute a combined package that includes Poppler, comply with its GPL terms. |

License notes verified against upstream repositories at preparation time: LASTZ MIT (Robert S. Harris), minimap2 MIT, curl license, TOGA/TOGA2 MIT. miniprot and sdust are MIT-licensed upstream projects; users should keep the license file shipped with their installed copy.

## 3. Classification frameworks and visualization concepts

These works are credited for methods or presentation concepts. Quickmap does not bundle their code and does not call their web services or pipelines.

| Work | Relationship to Quickmap | Attribution / citation |
|---|---|---|
| TOGA / TOGA2 | Gene orthology and loss-status classes follow the TOGA/TOGA2 classification framework. `qmfast` implements the projection and classification directly and does not run the TOGA2 Nextflow pipeline. Upstream software is MIT licensed and not bundled. | https://github.com/hillerlab/TOGA and https://github.com/hillerlab/TOGA2 — Kirilenko BM et al. Integrating gene annotation with orthology inference at scale. *Science* 2023;380(6643):eabn3107. doi:10.1126/science.abn3107; Malovichko Y et al. Accurate, comprehensive gene annotation and ortholog identification across thousands of vertebrate genomes with TOGA2. *bioRxiv* 2026. doi:10.64898/2026.06.30.735536. |
| VISTA | Conservation-plot presentation follows the VISTA visualization concept. Quickmap uses an independent implementation (Python/Matplotlib with its own window scoring); it does not include VISTA source code and does not call the VISTA web server. | VISTA web tools: https://genome.lbl.gov/vista/index.shtml — Mayor C, Brudno M, Schwartz JR, Poliakov A, Rubin EM, Frazer KA, Pachter LS, Dubchak I. VISTA: visualizing global DNA sequence alignments of arbitrary length. *Bioinformatics* 2000;16(11):1046-1047. doi:10.1093/bioinformatics/16.11.1046; Frazer KA, Pachter L, Poliakov A, Rubin EM, Dubchak I. VISTA: computational tools for comparative genomics. *Nucleic Acids Research* 2004;32(Web Server issue):W273-W279. doi:10.1093/nar/gkh458. |
| Mash | The fixed-rate MinHash distance estimator follows the published Mash formula and is implemented inside `qmfast`. The Mash reference software is not bundled or invoked. | https://github.com/marbl/Mash — Ondov BD, Treangen TJ, Melsted P, Mallonee AB, Bergman NH, Koren S, Phillippy AM. Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biology* 2016;17:132. |

## 4. Python and Rust dependencies

| Component | License | Use / redistribution |
|---|---|---|
| Python 3.10+ | PSF License | User-installed runtime; not bundled. |
| NumPy | BSD-3-Clause | Array operations; installed via `requirements.txt` or `environment.yml`; not bundled in source tree. |
| Matplotlib | Matplotlib License (PSF-based, BSD-compatible) | PDF/SVG/PNG figures; installed by user; not bundled in source tree. |
| Rust standard library | MIT OR Apache-2.0 | Builds `qmfast`; `rust/qmfast/Cargo.toml` declares no third-party crates. |

Transitive dependencies of NumPy and Matplotlib (for example contourpy, cycler, fonttools, kiwisolver, packaging, pillow, pyparsing, python-dateutil, tzdata) are installed by pip or conda with their own licenses and are not redistributed by Quickmap. Users distributing a bundled environment should collect those licenses from the installed package metadata.

## 5. Reference genomes and annotations

Reference genome FASTA files, GFF3 annotations, transcript/protein sequences and prebuilt indexes are downloaded at runtime from NCBI using `catalog/model_species.tsv`. They are not included in Quickmap. Use of NCBI data is subject to NCBI terms of use and the original data providers' terms; cite the assemblies and annotations used in publications.

## 6. Fonts, logos and documentation assets

- Figures use Matplotlib's default DejaVu Sans font (free DejaVu license); glyphs are rendered into the output, not distributed as font files.
- The Chinese PDF user guide embeds a subset of the Microsoft YaHei system font for Chinese text rendering. The font file itself is not redistributed; the guide is generated documentation. If a redistributor needs a fully open-font build, replace the font with an OFL-licensed CJK font such as Noto Sans CJK.
- The QUICKMAP wordmark is supplied by the project author (Weilin Xiao) and included as `docs/images/quickmap_logo.svg` and `docs/images/quickmap_logo.png`.
- `docs/images/tbx4_*.svg/png` are Quickmap outputs for the seahorse `tbx4` example; `docs/images/quickmap_flowchart.jpg` is an explanatory diagram generated with the image model for the README; no third-party stock images are used.

## 7. Redistribution guidance

- Keep `LICENSE`, this file and the upstream citations with any copy of Quickmap.
- Do not describe external tools or NCBI data as part of Quickmap or relicense them under MIT.
- If you build a single binary package, include external tool license files separately and do not link GPL tools (such as Poppler) into the MIT-licensed program unless you comply with GPL obligations.
- Authors of Quickmap are not affiliated with or endorsed by the TOGA/TOGA2, VISTA, Mash, miniprot, minimap2, LASTZ, sdust, Poppler or curl projects.
