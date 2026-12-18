# quickmap-preview release notes

Version: `preview`

## Highlights

- Simple input: `--ref` is optional, `-g` is only required for genome input, and a folder of genome FASTA files is processed as multiple queries.
- Automatic four-reference comparison: genome input runs the projection/synteny analysis and the four-reference teleost VISTA in one command. `--clade teleost` is kept only for old scripts.
- Microsynteny figures show the target gene and one flanking gene on each side, keeping the reference and query tracks readable.
- Each run writes `quickmap_report.md` and `quickmap_report.log` with results, methods, software versions, licenses and citations.
- `install.sh` installs a `quickmap` command in `$HOME/.local/bin`, so the tool runs by name from any directory.
- Linux only. Windows is not supported in this preview.

## Gene loss and orthology attribution

Gene loss and orthology classes follow the TOGA/TOGA2 classification framework. The Rust engine `qmfast` implements the projection and classification directly and does not run the TOGA2 pipeline. VISTA-style conservation plots credit the original VISTA papers and web tools and use an independent implementation. See `THIRD_PARTY_NOTICES.md` for the dependency and license audit, repositories and citations.

## Validation

- Tested with seahorse (HER) genome `tbx4`: projection, microsynteny and four-reference VISTA figures are included in `docs/images/` and the validation archive.
- Local test suite: 104 tests run, 103 passed and one POSIX fork test skipped on the development host.
- Fresh directory deployment was tested earlier with `install.sh --venv` and a 50 kb window run; final packaging is built from the same files.
