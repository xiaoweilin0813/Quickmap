#!/usr/bin/env python3
"""Build a linux-64 conda package and a local channel from this source tree.

This is a lightweight packager for environments where conda-build is not
installed. The official conda recipe is in conda/recipe/meta.yaml.
"""
import hashlib
import io
import json
import os
import stat
import sys
import tarfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "conda-channel", "linux-64")
NAME = "quickmap"
VERSION = "preview"
BUILD = "0"
DEPENDS = ["python >=3.10", "numpy >=1.24", "matplotlib >=3.6",
           "miniprot >=0.13", "minimap2 >=2.26", "lastz >=1.04",
           "sdust", "curl"]

WRAPPER = """#!/usr/bin/env bash
set -e
PREFIX="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$PREFIX/bin:$PATH"
export QUICKMAP3_REF_DIR="${QUICKMAP3_REF_DIR:-$HOME/.quickmap/refs}"
export QUICKMAP3_CACHE_DIR="${QUICKMAP3_CACHE_DIR:-$HOME/.quickmap/cache}"
exec "$PREFIX/bin/python" "$PREFIX/share/quickmap/quickmap" "$@"
"""


def add_file(files, path, data, mode=0o644):
    if isinstance(data, str):
        data = data.encode("utf-8")
    files[path] = (data, mode)


def main():
    qmf = os.path.join(ROOT, "bin", "qmfast")
    if not os.path.isfile(qmf):
        raise SystemExit("bin/qmfast is missing")
    with open(qmf, "rb") as fh:
        head = fh.read(20)
    if head[:4] != b"\x7fELF" or head[18:20] != b"\x3e\x00":
        raise SystemExit("bin/qmfast must be a Linux x86_64 ELF executable")
    files = {}
    add_file(files, "bin/quickmap", WRAPPER, 0o755)
    add_file(files, "share/quickmap/quickmap", open(os.path.join(ROOT, "quickmap"), "rb").read(), 0o755)
    add_file(files, "share/quickmap/bin/qmfast", open(qmf, "rb").read(), 0o755)
    for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", "README.md", "README.zh-CN.md"):
        add_file(files, "share/quickmap/" + name, open(os.path.join(ROOT, name), "rb").read())
    add_file(files, "share/quickmap/catalog/model_species.tsv",
             open(os.path.join(ROOT, "catalog", "model_species.tsv"), "rb").read())
    qm3 = os.path.join(ROOT, "qm3")
    for f in sorted(os.listdir(qm3)):
        if f.endswith(".py"):
            add_file(files, "share/quickmap/qm3/" + f, open(os.path.join(qm3, f), "rb").read())
    for rel in ("USER_GUIDE_zh.md", "RELEASE_NOTES.md", "Quickmap-preview_用户指南_zh.pdf"):
        add_file(files, "share/quickmap/docs/" + rel, open(os.path.join(ROOT, "docs", rel), "rb").read())
    for rel in ("meta.yaml", "build.sh"):
        add_file(files, "info/recipe/" + rel, open(os.path.join(ROOT, "conda", "recipe", rel), "rb").read(), 0o755 if rel.endswith(".sh") else 0o644)

    paths = []
    for p in sorted(files):
        data, mode = files[p]
        paths.append({
            "path_type": "hardlink",
            "_path": p,
            "sha256": hashlib.sha256(data).hexdigest(),
            "size_in_bytes": len(data),
        })
    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, "%s-%s-%s.tar.bz2" % (NAME, VERSION, BUILD))
    index = {
        "name": NAME, "version": VERSION, "build": BUILD, "build_number": 0,
        "depends": DEPENDS, "license": "MIT", "license_family": "MIT",
        "subdir": "linux-64", "timestamp": int(time.time() * 1000),
        "platform": "linux", "arch": "x86_64",
    }
    info_files = "\n".join(sorted(files)) + "\n"
    paths_json = {"paths_version": 1, "paths": paths}
    with tarfile.open(out, "w:bz2", format=tarfile.GNU_FORMAT) as tf:
        def put(name, data, mode):
            ti = tarfile.TarInfo(name)
            ti.size = len(data); ti.mode = mode
            ti.mtime = int(time.time()); ti.uid = 0; ti.gid = 0
            ti.uname = "root"; ti.gname = "root"
            tf.addfile(ti, io.BytesIO(data))
        put("info/index.json", json.dumps(index, indent=2).encode(), 0o644)
        put("info/files", info_files.encode(), 0o644)
        put("info/paths.json", json.dumps(paths_json, indent=2).encode(), 0o644)
        put("info/has_prefix", b"", 0o644)
        put("info/about.json", json.dumps({"home": "https://github.com/xiaoweilin0813/Quickmap", "license": "MIT", "summary": index.get("summary", "Quickmap")}).encode(), 0o644)
        for p in sorted(files):
            data, mode = files[p]
            put(p, data, mode)
    print(out, os.path.getsize(out))


if __name__ == "__main__":
    main()
