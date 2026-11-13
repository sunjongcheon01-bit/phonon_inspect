@echo off
rem phonon_inspect: starts the local server and opens the page. Close this window to stop the server.
rem Needs Python 3 with numpy and scipy, and optic_RCWA_inspect at C:\Github\optic_RCWA_inspect (or set OPTIC_REPO).
set PY=%LOCALAPPDATA%\Programs\Python\Python313\python.exe
if not exist "%PY%" set PY=py
start "" /min cmd /c "timeout /t 2 /nobreak >nul & start "" http://127.0.0.1:8791/"
"%PY%" "%~dp0scripts\server.py" 8791
if errorlevel 1 pause
