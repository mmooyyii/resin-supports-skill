#!/bin/sh
# Builds the optional Rust module sgnative next to supportgen.py. supportgen works without it (numpy fallback).
#   sh native/build.sh [python]      python: the interpreter supportgen runs with (default: python3)
set -e
cd "$(dirname "$0")"
PY=${1:-python3}
PYO3_PYTHON="$PY" cargo build --release
SUF=$("$PY" -c "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'))")
for f in target/release/libsgnative.dylib target/release/libsgnative.so; do
  [ -f "$f" ] && cp "$f" "../sgnative$SUF" && echo "built ../sgnative$SUF" && exit 0
done
echo "no library found in target/release" >&2; exit 1
