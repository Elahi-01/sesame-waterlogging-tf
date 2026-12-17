@echo off
setlocal
cd /d "%~dp0"
set MPLBACKEND=Agg
if not exist .venv (
  echo Creating Python environment...
  py -3 -m venv .venv 2>nul || python -m venv .venv
)
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
pip install -r requirements.txt
python run_final_integration.py
if errorlevel 1 (
  echo.
  echo ANALYSIS FAILED. Check final_integration.log
  pause
  exit /b 1
)
echo.
echo DONE. Open FINAL_INTEGRATION_SUMMARY.txt first.
pause
