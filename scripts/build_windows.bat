@echo off
setlocal
if "%~1"=="" (
  echo Usage: build_windows.bat C:\Qt\6.x.x\msvc2022_64
  exit /b 2
)
set QT_ROOT=%~1
cmake -S "%~dp0.." -B "%~dp0..\build\release" -G Ninja ^
  -DCMAKE_BUILD_TYPE=Release ^
  -DCMAKE_PREFIX_PATH="%QT_ROOT%"
if errorlevel 1 exit /b 1
cmake --build "%~dp0..\build\release"
if errorlevel 1 exit /b 1
echo.
echo Built: %~dp0..\build\release\InterferometerFilterQt.exe
endlocal
