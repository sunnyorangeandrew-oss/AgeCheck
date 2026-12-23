@echo off
rem Double-click to open AgeCheck. Opens its own window if pywebview is installed (pip install pywebview), otherwise your browser.
cd /d "%~dp0"
python agecheck_app.py
if errorlevel 1 (
  echo.
  echo Failed to start. Make sure Python 3 with numpy, pandas and scipy is installed.
  pause
)
