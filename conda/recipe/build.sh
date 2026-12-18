#!/bin/bash
set -euo pipefail

SHARE="$PREFIX/share/quickmap"
mkdir -p "$SHARE" "$SHARE/bin" "$PREFIX/bin"

cp -a "$SRC_DIR/qm3" "$SHARE/"
cp -a "$SRC_DIR/catalog" "$SHARE/"
cp "$SRC_DIR/quickmap" "$SHARE/quickmap"
cp "$SRC_DIR/bin/qmfast" "$SHARE/bin/qmfast"
cp "$SRC_DIR/LICENSE" "$SRC_DIR/THIRD_PARTY_NOTICES.md" "$SRC_DIR/README.md" "$SRC_DIR/README.zh-CN.md" "$SHARE/"
mkdir -p "$SHARE/docs"
cp "$SRC_DIR/docs/USER_GUIDE_zh.md" "$SRC_DIR/docs/RELEASE_NOTES.md" "$SRC_DIR/docs/Quickmap-preview_用户指南_zh.pdf" "$SHARE/docs/"
chmod +x "$SHARE/quickmap" "$SHARE/bin/qmfast"

cat > "$PREFIX/bin/quickmap" <<'WRAPPER'
#!/usr/bin/env bash
set -e
PREFIX="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$PREFIX/bin:$PATH"
export QUICKMAP3_REF_DIR="${QUICKMAP3_REF_DIR:-$HOME/.quickmap/refs}"
export QUICKMAP3_CACHE_DIR="${QUICKMAP3_CACHE_DIR:-$HOME/.quickmap/cache}"
exec "$PREFIX/bin/python" "$PREFIX/share/quickmap/quickmap" "$@"
WRAPPER
chmod +x "$PREFIX/bin/quickmap"
