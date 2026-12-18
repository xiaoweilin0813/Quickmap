#!/usr/bin/env bash
# quickmap-preview installer: Python environment + dependency/tool checks.
# Usage: bash install.sh [--venv | --conda | --check]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-auto}"
if [ "$MODE" = "-h" ] || [ "$MODE" = "--help" ]; then
  echo "Usage: bash install.sh [--venv | --conda | --check]"
  echo "  (default)  create .conda-env with mamba/conda if available, otherwise .venv + pip"
  echo "  --venv     install Python dependencies into ./.venv"
  echo "  --conda    install Python + bio tools into ./.conda-env from environment.yml"
  echo "  --check    only verify environment and required tools"
  exit 0
fi

find_conda_exe() {
  for c in "${QUICKMAP_CONDA:-}" mamba micromamba conda; do
    if [ -n "$c" ] && command -v "$c" >/dev/null 2>&1; then command -v "$c"; return 0; fi
  done
  for c in "$HOME/miniconda3/condabin/mamba" "$HOME/miniconda3/bin/conda" "$HOME/anaconda3/bin/conda" /opt/conda/bin/conda; do
    if [ -x "$c" ]; then echo "$c"; return 0; fi
  done
  return 1
}

CONDA_EXE="$(find_conda_exe || true)"
PY=""

if [ "$MODE" = "--check" ]; then
  if [ -x "$ROOT/.conda-env/bin/python" ]; then PY="$ROOT/.conda-env/bin/python"
  elif [ -x "$ROOT/.venv/bin/python" ]; then PY="$ROOT/.venv/bin/python"
  elif [ -n "${QUICKMAP_PYTHON:-}" ] && command -v "$QUICKMAP_PYTHON" >/dev/null 2>&1; then PY="$QUICKMAP_PYTHON"
  else PY="$(command -v python3 || command -v python || true)"; fi
  FAIL=0
  echo "Quickmap environment check (root: $ROOT)"
  if [ -z "$PY" ]; then echo "  [FAIL] Python 3.10+ not found"; FAIL=1
  else
    VER="$($PY -c 'import sys; print("%d.%d"%sys.version_info[:2])' 2>/dev/null || echo 0.0)"
    if $PY -c 'import sys; raise SystemExit(0 if sys.version_info>=(3,10) else 1)' 2>/dev/null; then
      echo "  [ OK ] Python $VER ($PY)"
    else echo "  [FAIL] Python >=3.10 required (found $VER at $PY)"; FAIL=1; fi
    $PY -c 'import numpy' 2>/dev/null && echo "  [ OK ] numpy $($PY -c 'import numpy;print(numpy.__version__)')" || { echo "  [FAIL] numpy missing"; FAIL=1; }
    $PY -c 'import matplotlib' 2>/dev/null && echo "  [ OK ] matplotlib $($PY -c 'import matplotlib;print(matplotlib.__version__)')" || { echo "  [FAIL] matplotlib missing"; FAIL=1; }
  fi
  QMF="$ROOT/bin/qmfast"
  if [ -x "$QMF" ]; then echo "  [ OK ] qmfast binary: $QMF"
  else echo "  [FAIL] qmfast binary missing or not executable: run bash install.sh (or build with: cd rust/qmfast && cargo build --release && cp target/release/qmfast ../../bin/qmfast)"; FAIL=1; fi
  SEARCH_PATH="$ROOT/.conda-env/bin:$PATH"
  for tool in miniprot minimap2 lastz sdust curl; do
    if PATH="$SEARCH_PATH" command -v "$tool" >/dev/null 2>&1; then
      echo "  [ OK ] $tool: $(PATH="$SEARCH_PATH" command -v "$tool")"
    else echo "  [FAIL] $tool not found on PATH"; FAIL=1; fi
  done
  if PATH="$SEARCH_PATH" command -v pdfunite >/dev/null 2>&1; then echo "  [ OK ] pdfunite (optional): $(PATH="$SEARCH_PATH" command -v pdfunite)"; else echo "  [WARN] pdfunite not found (optional; combined PDF merge disabled)"; fi
  if [ "$FAIL" -eq 0 ]; then echo "RESULT: PASS"; exit 0; else echo "RESULT: FAIL"; echo "Installation hints: bash install.sh --conda  (or see README.md)"; exit 1; fi
fi

if [ "$MODE" = "--venv" ]; then USE_CONDA=0; else USE_CONDA=1; fi
if [ "$MODE" = "--conda" ]; then USE_CONDA=1; fi

if [ "$USE_CONDA" = "1" ] && [ -n "$CONDA_EXE" ]; then
  if [ ! -x "$ROOT/.conda-env/bin/python" ]; then
    echo "Creating local conda environment .conda-env (environment.yml) ..."
    "$CONDA_EXE" env create -p "$ROOT/.conda-env" -f "$ROOT/environment.yml" -y
  else
    echo "Using existing local conda environment .conda-env"
  fi
  PY="$ROOT/.conda-env/bin/python"
elif [ "$MODE" = "--conda" ] && [ -z "$CONDA_EXE" ]; then
  echo "ERROR: --conda requested but mamba/conda was not found." >&2
  exit 1
else
  if [ ! -x "$ROOT/.venv/bin/python" ]; then
    BASEPY="${QUICKMAP_PYTHON:-$(command -v python3 || command -v python || true)}"
    if [ -z "$BASEPY" ]; then echo "ERROR: Python 3.10+ not found. Install Python or conda first." >&2; exit 1; fi
    echo "Creating Python virtual environment .venv ..."
    "$BASEPY" -m venv "$ROOT/.venv"
  fi
  PY="$ROOT/.venv/bin/python"
  echo "Installing Python requirements into .venv ..."
  "$PY" -m pip install --upgrade pip >/dev/null 2>&1 || true
  "$PY" -m pip install -r "$ROOT/requirements.txt"
fi

# Ensure qmfast binary (fix permissions lost by zip extraction)
mkdir -p "$ROOT/bin"
if [ -f "$ROOT/bin/qmfast" ]; then
  chmod +x "$ROOT/bin/qmfast" 2>/dev/null || true
fi
if [ ! -x "$ROOT/bin/qmfast" ]; then
  if command -v cargo >/dev/null 2>&1; then
    echo "Building qmfast (Rust) ..."
    (cd "$ROOT/rust/qmfast" && cargo build --release --offline 2>/dev/null || cargo build --release)
    cp "$ROOT/rust/qmfast/target/release/qmfast" "$ROOT/bin/qmfast"
    chmod +x "$ROOT/bin/qmfast"
  else
    echo "ERROR: bin/qmfast is missing and cargo is not installed." >&2
    echo "Install Rust (https://rustup.rs) and run: cd rust/qmfast && cargo build --release && cp target/release/qmfast ../../bin/qmfast" >&2
    exit 1
  fi
fi

# Verify external tools with PATH including conda env
export PATH="$ROOT/.conda-env/bin:$ROOT/.venv/bin:$PATH"
MISSING=""
for tool in miniprot minimap2 lastz sdust curl; do
  command -v "$tool" >/dev/null 2>&1 || MISSING="$MISSING $tool"
done
if [ -n "$MISSING" ]; then
  echo "Missing external tools:$MISSING" >&2
  echo "Recommended (Linux with mamba/conda): bash install.sh --conda" >&2
  echo "Or install miniprot, minimap2, LASTZ, sdust, curl via conda-forge/bioconda or your package manager." >&2
  exit 1
fi
# Install a `quickmap` command into ~/.local/bin so it can be run from any directory.
BIN_DIR="$HOME/.local/bin"
mkdir -p "$BIN_DIR"
cat > "$BIN_DIR/quickmap" <<EOF
#!/usr/bin/env bash
exec "$PY" "$ROOT/quickmap" "\$@"
EOF
chmod +x "$BIN_DIR/quickmap" "$ROOT/quickmap"
echo "Installation complete."
echo "Interpreter: $PY"
echo "Command installed: $BIN_DIR/quickmap"
case ":$PATH:" in
  *":$BIN_DIR:"*) ;;
  *) echo "Add this line to ~/.bashrc: export PATH=\"$BIN_DIR:\$PATH\"" ;;
esac
echo "Next steps:"
echo "  export PATH=\"$BIN_DIR:\$PATH\"   # if quickmap is not yet on PATH"
echo "  quickmap --help"
echo "  quickmap ref download teleost"
