# Portable Windows package

`build_windows.sh` builds a ZIP that runs the converter on Windows with nothing to install and
no network access: the official Windows embeddable Python, pandas/numpy and this package,
unpacked into `_internal/`, started by `RUN_CONVERTER.bat`. It builds from macOS or Linux with
[uv](https://docs.astral.sh/uv/):

```bash
bash app/build_windows.sh   # -> app/build/pd-to-md-converter_v<version>_windows.zip
```

- `pd_to_md_app.py`: the interactive runner (folder in, editable `sample_names.csv`, MD Format out).
- `package/`: the launcher, user guide (`README.txt`), IT requirements and the expected output
  for the bundled example (`tests/data/PXD051554`).

The library itself keeps pandas as its only dependency; nothing here changes it.
