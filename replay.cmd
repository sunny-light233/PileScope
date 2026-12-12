@echo off
setlocal
cd /d "%~dp0"
python -m pilescope run --ref demo/test/reference.fa --reads demo/test/reads.sam --truth demo/test/truth.vcf --model demo/fusion.pt --small-model demo/stats.pt --compare demo/stats.pt --out runs/replay
if errorlevel 1 (
  echo Check your Python environment and requirements.txt.
  pause
  exit /b 1
)
start "" "runs\replay\report.html"
