@echo off
rem phonon_inspect: starts the local server and opens the page. Close this window to stop the server.
rem Needs Python 3 with numpy (numba recommended: ~60x faster 3D), and optic_RCWA_inspect at C:\Github\optic_RCWA_inspect
rem (or set OPTIC_REPO). Missing packages are offered for installation (pip, needs internet) on start.
set PY=%LOCALAPPDATA%\Programs\Python\Python313\python.exe
if not exist "%PY%" set PY=py
"%PY%" -c "import numpy" 2>nul
if errorlevel 1 (
  echo numpy가 없습니다. 설치합니다...
  "%PY%" -m pip install numpy
  if errorlevel 1 ( echo numpy 설치에 실패했습니다. & pause & exit /b 1 )
)
"%PY%" -c "import numba" 2>nul
if errorlevel 1 (
  echo.
  echo numba가 없습니다. 없어도 동작하지만 3D 계산이 약 60배 느립니다.
  choice /C YN /T 20 /D Y /M "지금 numba를 설치할까요 (인터넷 필요, 약 1분)"
  if not errorlevel 2 (
    "%PY%" -m pip install numba
    if errorlevel 1 echo numba 설치에 실패했습니다 - numpy로 계속합니다.
  )
)
start "" /min cmd /c "timeout /t 2 /nobreak >nul & start "" http://127.0.0.1:8791/"
"%PY%" "%~dp0scripts\server.py" 8791
if errorlevel 1 pause
