@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>&1
if errorlevel 1 (
  python v14\desktop.py
) else (
  py -3 v14\desktop.py
)
pause
