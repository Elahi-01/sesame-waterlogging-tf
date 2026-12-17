@echo off
setlocal
cd /d "%~dp0"
set MPLBACKEND=Agg
set PYTHONUTF8=1
echo ============================================================
echo Sesame Expression FINAL - automatic setup and run
echo ============================================================
python --version
if errorlevel 1 (
  echo ERROR: Python was not found. Install 64-bit Python 3.11 or newer first.
  pause
  exit /b 1
)
if not exist .venv (
  echo Creating virtual environment...
  python -m venv .venv
)
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
if errorlevel 1 goto :fail
python -m pip install -r requirements.txt
if errorlevel 1 goto :fail
python run_all.py
if errorlevel 1 goto :fail
echo.
echo DONE. Open analysis_run_summary.txt and 06_figures.
pause
exit /b 0
:fail
echo.
echo FAILED. Please open pipeline.log and copy the final error message.
pause
exit /b 1
