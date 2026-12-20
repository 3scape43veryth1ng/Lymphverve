@echo off
setlocal
cd /d "%~dp0"
title Lymphverve - Human lymph node study
echo Lymphverve was created by Hyeonjun Jeon (KAIST).
echo.
echo Downloading three public data sets and running seeds 301, 302 and 303.
echo Study output: D:\2_\Lymphverve-v19
echo The original data stay on this computer. Reopen this file to resume.
echo.
if not exist "D:\." (
  echo Drive D is not available. No other drive will be used.
  goto :failed
)
if not exist "v19\study.py" (
  echo Extract the entire ZIP archive before starting.
  goto :failed
)
if not exist "runtime\python\python.exe" (
  echo The portable Windows runtime is missing. See WINDOWS_STUDY.md for the source checkout.
  goto :failed
)
if not exist "runtime\node\node.exe" (
  echo The portable Node.js runtime is missing. Extract the entire Windows bundle.
  goto :failed
)
set "OPENBLAS_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
set "PATH=%~dp0runtime\python;%~dp0runtime\node;%PATH%"
"runtime\python\python.exe" -E -s -B -X utf8 -u "v19\study.py" --work "D:\2_\Lymphverve-v19" --node "%~dp0runtime\node\node.exe"
if errorlevel 1 goto :failed
echo.
echo Complete. Open D:\2_\Lymphverve-v19 to inspect the reports and LN-results.zip.
pause
exit /b 0
:failed
echo.
echo Incomplete. See the messages above. A completed seed will be reused after validation.
pause
exit /b 1
