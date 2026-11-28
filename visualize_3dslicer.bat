@echo off
REM ============================================================
REM  3D Slicer auto-visualization launcher (Windows)
REM  Usage:
REM    visualize_3dslicer.bat <vtk_path> [options...]
REM    visualize_3dslicer.bat --headless <vtk_path> [options...]
REM ============================================================

setlocal

REM --- Slicer executable (set SLICER_EXE environment variable) ---
if not defined SLICER_EXE (
    echo ERROR: SLICER_EXE is not set. Please set it to your 3D Slicer executable path.
    echo   e.g. set "SLICER_EXE=C:\Program Files\Slicer\Slicer.exe"
    exit /b 1
)

set "SCRIPT_DIR=%~dp0"
set "SCRIPT=%SCRIPT_DIR%visualize_3dslicer.py"

REM --- Check for --headless flag ---
set "HEADLESS="
if "%~1"=="--headless" (
    set "HEADLESS=--no-main-window"
    shift
)

REM --- Forward all remaining arguments to the Python script ---
set "ARGS="
:argloop
if "%~1"=="" goto run
set ARGS=%ARGS% %1
shift
goto argloop

:run
"%SLICER_EXE%" %HEADLESS% --python-script "%SCRIPT%" %ARGS%

endlocal
