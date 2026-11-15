@echo off
rem phonon_inspect: starts the local server and opens the page. Close this window to stop the server.
rem Needs Python 3 with numpy and scipy (numba recommended: ~60x faster 3D) and the optic_RCWA_inspect folder, found next to this
rem folder (also as optic_RCWA_inspect-main / -master from a ZIP), at C:\Github\optic_RCWA_inspect, or via OPTIC_REPO.
rem Missing packages are offered for installation (pip, needs internet) on start.
set PY=%LOCALAPPDATA%\Programs\Python\Python313\python.exe
if exist "%PY%" goto havepy
set PY=py
%PY% -3 -c "import sys" 2>nul && goto havepy
set PY=python
%PY% -c "import sys" 2>nul && goto havepy
echo Python 3을 찾지 못했습니다. https://www.python.org/downloads/ 에서 설치하세요 (설치 화면에서 "Add python.exe to PATH" 선택).
pause
exit /b 1
:havepy
"%PY%" -c "import numpy, scipy" 2>nul
if errorlevel 1 (
  echo numpy / scipy가 없습니다. 설치합니다 (인터넷 필요^)...
  "%PY%" -m pip install numpy scipy
  if errorlevel 1 ( echo numpy / scipy 설치에 실패했습니다. & pause & exit /b 1 )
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
