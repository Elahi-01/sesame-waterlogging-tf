@echo off
setlocal
cd /d "%~dp0"
set MPLBACKEND=Agg

echo ============================================================
echo Sesame FINAL GO + KEGG Pathway Analysis
echo ============================================================
echo Internet is required on the FIRST run for UniProtKB + KEGG.
echo Downloaded annotations will be cached for later runs.
echo.

where py >nul 2>nul
if %errorlevel%==0 (
    set PYEXE=py -3
) else (
    set PYEXE=python
)

if not exist .venv (
    echo [1/4] Creating virtual environment...
    %PYEXE% -m venv .venv
    if errorlevel 1 goto :error
)

echo [2/4] Activating environment...
call .venv\Scripts\activate.bat
if errorlevel 1 goto :error

echo [3/4] Installing/updating required Python packages...
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
if errorlevel 1 goto :error

echo [4/4] Running GO + KEGG pipeline...
python run_go_kegg_pathway.py
if errorlevel 1 goto :error

echo.
echo ============================================================
echo FINISHED SUCCESSFULLY
echo Open: GO_KEGG_RUN_SUMMARY.txt
echo Then ZIP this whole folder and send it for review.
echo ============================================================
pause
exit /b 0

:error
echo.
echo ============================================================
echo PIPELINE STOPPED WITH AN ERROR
echo Check PIPELINE_FAILED.txt and go_kegg_pipeline.log
echo ============================================================
pause
exit /b 1
