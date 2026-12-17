#!/bin/bash
# PD to MD Format converter. Double-click, then drag your PD export folder into the window.
HERE="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="$HERE/_internal/packages" PYTHONUTF8=1
"$HERE/_internal/python/bin/python3" "$HERE/_internal/pd_to_md_app.py" "$@"
