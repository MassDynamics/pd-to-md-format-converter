# Portable Windows and Mac packages

`build_windows.sh` builds a ZIP that runs the converter on Windows with nothing to install and
no network access: the official Windows embeddable Python, pandas/numpy and this package,
unpacked into `_internal/`, started by `RUN_CONVERTER.bat`. `build_mac.sh` builds the same for
Apple silicon Macs, with a standalone Python from uv, started by `RUN_CONVERTER.command`. Both
build from macOS with [uv](https://docs.astral.sh/uv/) (the Windows one also from Linux):

```bash
bash app/build_windows.sh   # -> app/build/pd-to-md-converter_v<version>_windows.zip
bash app/build_mac.sh       # -> app/build/pd-to-md-converter_v<version>_mac.zip
```

- `pd_to_md_app.py`: the interactive runner (folder in, editable `sample_names.csv`, MD Format
  and `experiment_design.csv` out).
- `package/`: the launchers, user guides (`README.txt` for Windows, `README_MAC.txt`), IT
  requirements and the expected output for the bundled example (`tests/data/PXD051554`).

The library itself keeps pandas as its only dependency; nothing here changes it.
