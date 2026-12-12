@echo off
setlocal
cd /d "%~dp0"
python validate_na12878.py
if errorlevel 1 (
    echo Validation failed. See README.md for input files and dependencies.
    pause
    exit /b 1
)
start "" "runs\NA12878\report.html"
