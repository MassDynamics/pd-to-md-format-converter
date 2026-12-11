#!/bin/bash
# Build the portable Windows package (no install, no network at run time).
# Runs on macOS or Linux with uv. From the repo root:  bash app/build_windows.sh
# Output: app/build/pd-to-md-converter_v<version>_windows.zip
set -euo pipefail

PYTHON_VERSION="3.14.11"
PANDAS_VERSION="3.1.2"
NUMPY_VERSION="2.5.5"

APP="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "$APP")"
EXAMPLE="$REPO/tests/data/PXD051554"

VERSION=$(grep '^version' "$REPO/pyproject.toml" | cut -d'"' -f2)
NAME="pd-to-md-converter_v${VERSION}_windows"
OUT="$APP/build/$NAME"
rm -rf "$OUT" "$APP/build/$NAME.zip" "$APP/cache/wheel"
mkdir -p "$OUT/_internal/python" "$OUT/example" "$APP/cache"

# 1. Official Windows embeddable Python (no installer, no admin rights)
EMBED="$APP/cache/python-$PYTHON_VERSION-embed-amd64.zip"
[ -f "$EMBED" ] || curl -sfL -o "$EMBED" \
  "https://www.python.org/ftp/python/$PYTHON_VERSION/python-$PYTHON_VERSION-embed-amd64.zip"
unzip -q "$EMBED" -d "$OUT/_internal/python"
printf '..\\packages\r\n' >> "$(ls "$OUT"/_internal/python/python3*._pth)"

# 2. The converter plus pandas/numpy as Windows packages, unpacked into _internal/packages
(cd "$REPO" && uv build --wheel -o "$APP/cache/wheel" -q)
uv pip install -q --target "$OUT/_internal/packages" \
  --python-platform x86_64-pc-windows-msvc --python-version "${PYTHON_VERSION%.*}" \
  "pandas==$PANDAS_VERSION" "numpy==$NUMPY_VERSION" "$APP"/cache/wheel/*.whl

# 3. App, launcher, docs, example export and its expected output
cp "$APP/pd_to_md_app.py" "$OUT/_internal/"
cp "$APP"/package/{RUN_CONVERTER.bat,README.txt,IT_REQUIREMENTS.txt} "$OUT/"
cp "$EXAMPLE"/PXD051554_mini_* "$APP/package/ABOUT_THIS_EXAMPLE.txt" "$OUT/example/"
cp -r "$APP/package/example_expected_output" "$OUT/"

(cd "$APP/build" && zip -qr "$NAME.zip" "$NAME")
echo "Built $APP/build/$NAME.zip"
