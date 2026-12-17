@echo off
setlocal
cd /d "%~dp0"
set MPLBACKEND=Agg
py -3.12 -V >nul 2>&1
if %errorlevel%==0 (set "PYTHON_CMD=py -3.12") else (
    py -3 -V >nul 2>&1
    if %errorlevel%==0 (set "PYTHON_CMD=py -3") else (set "PYTHON_CMD=python")
)
if not exist .venv %PYTHON_CMD% -m venv .venv
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
pip install -r requirements.txt
python run_ml.py --quick
pause
