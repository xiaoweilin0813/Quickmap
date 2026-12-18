@echo off
setlocal
set "ROOT=%~dp0"
if exist "%ROOT%.conda-env\python.exe" (
  "%ROOT%.conda-env\python.exe" "%ROOT%quickmap" %*
) else if exist "%ROOT%.conda-env\Scripts\python.exe" (
  "%ROOT%.conda-env\Scripts\python.exe" "%ROOT%quickmap" %*
) else if exist "%ROOT%.venv\Scripts\python.exe" (
  "%ROOT%.venv\Scripts\python.exe" "%ROOT%quickmap" %*
) else (
  python "%ROOT%quickmap" %*
)
