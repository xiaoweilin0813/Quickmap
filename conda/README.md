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

## Publishing to anaconda.org and official channels

No package is published yet, so a plain `conda install quickmap` cannot find it on
the default channels until one of the following is done.

### 1. Personal anaconda.org channel (fastest; appears in anaconda.org search)

This needs your own free account at https://anaconda.org and runs interactively on
your machine. Credentials and tokens must not be shared.

```bash
conda install -c conda-forge anaconda-client
anaconda login
anaconda upload conda-channel/linux-64/quickmap-preview-0.tar.bz2
```

The package then appears at https://anaconda.org/<your-username>/quickmap and in
https://anaconda.org/search?q=quickmap, and can be installed with:

```bash
conda install -c <your-username> quickmap
```

### 2. BioConda (recommended official bioinformatics channel)

1. Create a tagged GitHub release (for example `v0.1.0`) and compute
   `sha256sum` of its source tarball.
2. In `conda/recipe/meta.yaml`, replace the local `source: path: ../..` with:

   ```yaml
   source:
     url: https://github.com/xiaoweilin0813/Quickmap/archive/refs/tags/<tag>.tar.gz
     sha256: <sha256>
   ```

3. Fork `bioconda/bioconda-recipes`, copy `conda/recipe/meta.yaml` and
   `conda/recipe/build.sh` to `recipes/quickmap/`, and open a pull request.
4. BioConda CI runs lint, builds the linux-64 package and tests
   `quickmap --version`. After review and merge, the bot uploads it to
   https://anaconda.org/bioconda/quickmap.
5. Users then run `conda install -c bioconda quickmap` (or
   `conda install quickmap` if the bioconda channel is already configured).

### 3. conda-forge

Open a pull request to `conda-forge/staged-recipes` with the recipe. conda-forge
normally expects builds for several platforms; because the bundled `qmfast`
binary is Linux x86_64 only, BioConda is the more natural official channel for
this preview.
