#!/bin/bash
# Build the portable Mac package (Apple silicon; no install, no network at run time).
# Runs on macOS with uv. From the repo root:  bash app/build_mac.sh
# Output: app/build/pd-to-md-converter_v<version>_mac.zip
set -euo pipefail

PYTHON_VERSION="3.14.9"
PANDAS_VERSION="3.1.2"
NUMPY_VERSION="2.5.5"

APP="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "$APP")"
EXAMPLE="$REPO/tests/data/PXD051554"

VERSION=$(grep '^version' "$REPO/pyproject.toml" | cut -d'"' -f2)
NAME="pd-to-md-converter_v${VERSION}_mac"
OUT="$APP/build/$NAME"
rm -rf "$OUT" "$APP/build/$NAME.zip" "$APP/cache/wheel"
mkdir -p "$OUT/_internal" "$OUT/example" "$APP/cache"

# 1. Standalone relocatable Python (python-build-standalone, via uv), copied whole
uv python install -q "cpython-$PYTHON_VERSION-macos-aarch64-none"
cp -R "$(uv python dir)/cpython-$PYTHON_VERSION-macos-aarch64-none" "$OUT/_internal/python"

# 2. The converter plus pandas/numpy as Mac packages, unpacked into _internal/packages
(cd "$REPO" && uv build --wheel -o "$APP/cache/wheel" -q)
uv pip install -q --target "$OUT/_internal/packages" \
  --python-platform aarch64-apple-darwin --python-version "${PYTHON_VERSION%.*}" \
  "pandas==$PANDAS_VERSION" "numpy==$NUMPY_VERSION" "$APP"/cache/wheel/*.whl

# 3. App, launcher, docs, example export and its expected output
cp "$APP/pd_to_md_app.py" "$OUT/_internal/"
cp "$APP/package/RUN_CONVERTER.command" "$APP/package/README_MAC.txt" "$OUT/"
chmod +x "$OUT/RUN_CONVERTER.command"
cp "$EXAMPLE"/PXD051554_mini_* "$APP/package/ABOUT_THIS_EXAMPLE.txt" "$OUT/example/"
cp -r "$APP/package/example_expected_output" "$OUT/"

(cd "$APP/build" && zip -qry "$NAME.zip" "$NAME")
echo "Built $APP/build/$NAME.zip"
