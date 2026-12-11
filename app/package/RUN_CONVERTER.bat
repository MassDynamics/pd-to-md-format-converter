@echo off
rem PD to MD Format converter. Double-click, or drag your PD export folder onto this file.
set PYTHONUTF8=1
"%~dp0_internal\python\python.exe" "%~dp0_internal\pd_to_md_app.py" %*
if errorlevel 1 pause
