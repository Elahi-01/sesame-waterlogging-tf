@echo off
setlocal
cd /d "%~dp0"
set MPLBACKEND=Agg

echo ============================================================
echo Sesame TF ML FINAL - Publication mode
echo Hybrid consensus: Elastic-net LR + Linear SVM + Random Forest
echo ============================================================

py -3.12 -V >nul 2>&1
if %errorlevel%==0 (
    set "PYTHON_CMD=py -3.12"
) else (
    py -3 -V >nul 2>&1
    if %errorlevel%==0 (
        set "PYTHON_CMD=py -3"
    ) else (
        set "PYTHON_CMD=python"
    )
)

if not exist .venv (
    echo [1/4] Creating virtual environment...
    %PYTHON_CMD% -m venv .venv
    if errorlevel 1 goto :fail
)

call .venv\Scripts\activate.bat
if errorlevel 1 goto :fail

python -m pip install --upgrade pip
if errorlevel 1 goto :fail

echo [2/4] Installing packages...
pip install -r requirements.txt
if errorlevel 1 goto :fail

echo [3/4] Running full ML analysis...
python run_ml.py
if errorlevel 1 goto :fail

echo [4/4] DONE.
echo Read ML_RUN_SUMMARY.txt first.
echo Figures are in 06_figures.
pause
exit /b 0

:fail
echo.
echo ANALYSIS STOPPED WITH AN ERROR.
echo Please send ml_pipeline.log and the last terminal lines.
pause
exit /b 1
