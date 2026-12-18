# Conda package for Quickmap

The package name is `quickmap`; the installed command is also `quickmap`.

## Build and test from this repository (Linux)

```bash
conda install -c conda-forge conda-build
conda build conda/recipe
quickmap_check=$(conda build conda/recipe --output 2>/dev/null | tail -n 1)
conda install --use-local quickmap
quickmap --version
```

The recipe installs the source code and the Linux x86_64 `qmfast` binary under
`$PREFIX/share/quickmap`, installs the `quickmap` wrapper in `$PREFIX/bin`,
and declares Python, NumPy, Matplotlib, miniprot, minimap2, LASTZ, sdust and curl
as run dependencies. Downloadable references and caches default to
`~/.quickmap/refs` and `~/.quickmap/cache` for conda installs (override with
`QUICKMAP3_REF_DIR` and `QUICKMAP3_CACHE_DIR`).

## Local channel from a release archive

The source release archive includes `conda-channel/linux-64` with the built
package and repodata. On Linux, add it once and install by name:

```bash
conda config --add channels file:///path/to/quickmap-preview/conda-channel
conda install quickmap
```

## Publishing to BioConda or conda-forge

This directory contains a standard conda-build recipe. For a public channel,
replace the local `source: path` entry in `conda/recipe/meta.yaml` with a
tagged release archive URL and sha256, then open a pull request to the target
channel. No package is currently published to BioConda or conda-forge from this
preview repository, so `conda install quickmap` with default channels requires
that channel publication or the local channel above.
