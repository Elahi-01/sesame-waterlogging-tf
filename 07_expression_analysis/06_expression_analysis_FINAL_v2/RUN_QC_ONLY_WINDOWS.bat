@echo off
setlocal
cd /d "%~dp0"
python run_all.py --qc-only
pause
