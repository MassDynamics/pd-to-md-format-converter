PD TO MD FORMAT CONVERTER (BETA), WINDOWS
=========================================

This converts a Proteome Discoverer (PD) export into files you upload to Mass Dynamics
as "MD Format". Everything it needs is in this folder: there is nothing to install and
nothing is downloaded. Your data stays on your computer until you upload the result.


1. UNZIP
--------
Before unzipping, right-click the ZIP file, choose Properties, tick "Unblock" if it is
shown, and click OK. Then right-click > Extract All, to any folder you like (for example
Documents). Keep all the files together.


2. CHECK IT WORKS WITH THE EXAMPLE
----------------------------------
Drag the "example" folder onto RUN_CONVERTER.bat.

If Windows shows "Windows protected your PC", click "More info" then "Run anyway".

A window opens and lists the samples it found. It creates example\md_format\sample_names.csv
with suggested names. For the example, just press Enter. It should finish with:

    Wrote ...\example\md_format\protein.tsv (36 rows)
    Wrote ...\example\md_format\peptide.tsv (84 rows)

The files in example\md_format should match the ones in example_expected_output.


3. EXPORT YOUR DATA FROM PROTEOME DISCOVERER
--------------------------------------------
Apply your filters in PD first (FDR confidence, contaminants, minimum peptides, missing
values). The converter does not filter, impute or normalise.

Export these tables as tab-delimited text into one folder, with nothing else in it:
  - Proteins (required)
  - Peptide Groups (label-free data, gives the peptide table)
  - Study Information (optional, gives better suggested sample names)

Export Proteins and Peptide Groups from the same result with the same filters.

Supported: label-free (protein and peptide tables), single-plex TMT (protein table only),
PD 2.4 to 3.3. Not supported: .xlsx, .msf, .pdResult, multi-plex TMT, iTRAQ, SILAC.


4. CONVERT YOUR DATA
--------------------
Drag your export folder onto RUN_CONVERTER.bat. (Or double-click RUN_CONVERTER.bat and
drag the folder into the window, then press Enter.)

It creates an "md_format" folder inside your export folder, with sample_names.csv in it.
Open sample_names.csv in Excel, change any names in the "Sample name" column to the names
you want in Mass Dynamics, fill in the "Condition" column (for example WT, KO), save (keep
CSV format) and close it. Then press Enter in the converter window.

It writes protein.tsv, peptide.tsv (label-free only), experiment_design.csv and
converter_log.txt into md_format.

To change names later, edit sample_names.csv and run again. To start over, delete the
md_format folder.


5. UPLOAD TO MASS DYNAMICS
--------------------------
Create a new experiment, choose "MD Format" as the upload type and upload protein.tsv
(and peptide.tsv). At the experiment design step, upload experiment_design.csv instead of
typing the design in. It already has the same sample names as the .tsv files, which Mass
Dynamics needs to link the two: if the names differ, the upload is accepted but the
intensity step fails. To change names, edit sample_names.csv and run the converter again.

The converter uses PD's raw Abundance values, so run Mass Dynamics' normalisation before
comparisons.


6. TELL US HOW IT WENT
----------------------
This is a beta. Please check your protein and peptide numbers look as expected. If anything
is wrong, or you see an ERROR, send us converter_log.txt from the md_format folder.
