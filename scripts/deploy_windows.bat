@echo off
setlocal
if "%~1"=="" (
  echo Usage: deploy_windows.bat C:\Qt\6.x.x\msvc2022_64
  exit /b 2
)
set QT_ROOT=%~1
set APP=%~dp0..\build\release\InterferometerFilterQt.exe
if not exist "%APP%" (
  echo Application not found: %APP%
  exit /b 1
)
"%QT_ROOT%\bin\windeployqt.exe" --release "%APP%"
endlocal
