@echo off
setlocal
cd /d "%~dp0"
rem Build a single native Windows GUI executable using MSYS2 UCRT64 GCC.
rem If MSYS2 is installed somewhere else, edit the PATH below.
set "PATH=C:\msys64\ucrt64\bin;%PATH%"

where gcc >nul 2>nul
if errorlevel 1 (
  echo ERROR: gcc not found. Install MSYS2 UCRT64 GCC first.
  echo In an MSYS2 UCRT64 terminal, run:
  echo pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-libpng
  pause
  exit /b 1
)

rem The source includes png.h; libpng must be installed in the same UCRT64 environment.

echo [1/4] Compiling image simulation engine...
gcc -std=c11 -O2 -finput-charset=UTF-8 -fexec-charset=CP949 -Dmain=polar_image_entry -c polar_image_engine.c -o polar_image_engine.o
if errorlevel 1 goto :error

echo [2/4] Compiling BER/FER engine...
gcc -std=c11 -O2 -finput-charset=UTF-8 -fexec-charset=CP949 -Dmain=polar_compare_entry -c polar_compare_engine.c -o polar_compare_engine.o
if errorlevel 1 goto :error

echo [3/4] Compiling native Win32 GUI...
gcc -std=c11 -O2 -finput-charset=UTF-8 -fexec-charset=CP949 -c polar_code_gui.c -o polar_code_gui.o
if errorlevel 1 goto :error

echo [4/4] Linking one standalone GUI executable...
gcc -O2 -static -mwindows polar_code_gui.o polar_image_engine.o polar_compare_engine.o -lpng -lz -lm -lcomdlg32 -lshell32 -lole32 -lgdi32 -luser32 -lcomctl32 -o PolarCode.exe
if errorlevel 1 (
  echo Static link unavailable; trying a side-by-side libpng DLL build...
  gcc -O2 -static-libgcc -mwindows polar_code_gui.o polar_image_engine.o polar_compare_engine.o -lpng -lz -lm -lcomdlg32 -lshell32 -lole32 -lgdi32 -luser32 -lcomctl32 -o PolarCode.exe
  if errorlevel 1 goto :error
  if exist "C:\msys64\ucrt64\bin\libpng16-16.dll" copy /Y "C:\msys64\ucrt64\bin\libpng16-16.dll" . >nul
  if exist "C:\msys64\ucrt64\bin\zlib1.dll" copy /Y "C:\msys64\ucrt64\bin\zlib1.dll" . >nul
  if exist "C:\msys64\ucrt64\bin\libgcc_s_seh-1.dll" copy /Y "C:\msys64\ucrt64\bin\libgcc_s_seh-1.dll" . >nul
)

echo.
echo Build successful: %CD%\PolarCode.exe
echo Select an input PNG and output folder in the GUI.
echo Generated PNG images and BER/FER text data are saved in the selected output folder.
pause
exit /b 0

:error
echo.
echo BUILD FAILED. Check the error messages above.
echo Make sure libpng is installed for MSYS2 UCRT64 and that this folder contains all three .c files.
pause
exit /b 1
