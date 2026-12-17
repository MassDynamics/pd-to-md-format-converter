# Running the converter on Windows and Mac

There are two ways to run the converter. Both produce the same `protein.tsv` and `peptide.tsv`
for a manual **MD Format** upload to Mass Dynamics.

| | Windows: standalone package | Mac (or Windows with Python allowed): uv |
|---|---|---|
| Install | none, unzip a folder | uv, which fetches Python and pandas |
| Network | none | needed on first run |
| Admin rights | no | no |
| How you run it | drag a folder onto `RUN_CONVERTER.bat` | one command in Terminal |

In both cases, export from Proteome Discoverer first: apply your filters in PD (FDR confidence,
contaminants, minimum peptides, missing values), then export the **Proteins** table (required),
**Peptide Groups** (label-free) and optionally **Study Information** as tab-delimited text into
one folder. Export Proteins and Peptide Groups from the same result with the same filters.

## Windows: standalone package

The ZIP contains its own Python, pandas and the converter, so nothing is installed and nothing is
downloaded. Download `pd-to-md-converter_v<version>_windows.zip` from the
[Releases page](https://github.com/MassDynamics/pd-to-md-format-converter/releases) (under
**Assets**). It can also be built with `bash app/build_windows.sh` (see
[`app/README.md`](../app/README.md)).

1. Right-click the ZIP, choose **Properties**, tick **Unblock** if shown, then **Extract All**.
2. Check it works: drag the `example` folder onto `RUN_CONVERTER.bat` and press Enter when asked.
   If Windows shows "Windows protected your PC", click **More info**, then **Run anyway**.
   `example\md_format` should match `example_expected_output` (36 protein rows, 84 peptide rows).
3. Drag your own export folder onto `RUN_CONVERTER.bat`. It creates `md_format\sample_names.csv`
   inside that folder with suggested names. Edit the **Sample name** column and fill in the
   **Condition** column in Excel, save as CSV, close it, and press Enter.
4. Upload `md_format\protein.tsv` (and `peptide.tsv`) to Mass Dynamics as **MD Format**, with
   `md_format\experiment_design.csv` as the experiment design.
   If anything goes wrong, send us `md_format\converter_log.txt`.

The full user guide is [`app/package/README.txt`](../app/package/README.txt) and the IT summary
(no install, no admin rights, no network) is
[`app/package/IT_REQUIREMENTS.txt`](../app/package/IT_REQUIREMENTS.txt).

## Mac: standalone package

On an Apple silicon Mac (M1 or later), download `pd-to-md-converter_v<version>_mac.zip` from the
[Releases page](https://github.com/MassDynamics/pd-to-md-format-converter/releases). It holds its
own Python and pandas and needs no network. Follow `README_MAC.txt` inside it: the package is not
signed, so it is unblocked once with `xattr -dr com.apple.quarantine <folder>`, then run by
double-clicking `RUN_CONVERTER.command`.

## Mac: uv

1. Install [uv](https://docs.astral.sh/uv/). In Terminal:

   ```bash
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```

   Open a new Terminal window and check with `uv --version`.
2. Download this repository (green **Code** button, **Download ZIP**) and unzip it.
3. In Terminal, go to that folder (type `cd `, drag the folder onto the window, press Enter) and run:

   ```bash
   uv run --no-dev python app/pd_to_md_app.py
   ```

   The first time this downloads Python and pandas, which needs network access.
4. Check it works: when asked, drag `tests/data/PXD051554` onto the Terminal window and press
   Enter twice. Its `md_format` folder should match `app/package/example_expected_output`
   (36 protein rows, 84 peptide rows).
5. Run the same command again and drag your own export folder in. It creates
   `md_format/sample_names.csv` inside that folder with suggested names. Edit the **Sample name**
   column and fill in the **Condition** column (Excel or Numbers, save as CSV), then press Enter.
6. Upload `md_format/protein.tsv` (and `peptide.tsv`) to Mass Dynamics as **MD Format**, with
   `md_format/experiment_design.csv` as the experiment design.
   If anything goes wrong, send us `md_format/converter_log.txt`.

The same steps work on Windows in PowerShell if your network allows the downloads; install uv
with `powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"`.

## After uploading

The converter uses PD's raw Abundance values by default, so run Mass Dynamics' normalisation step
before comparisons. It does not filter, impute or normalise. This is a beta: please check your
protein and peptide counts look as expected and tell us about anything odd.
