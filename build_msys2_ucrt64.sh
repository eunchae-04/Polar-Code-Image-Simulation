#!/usr/bin/env bash
set -euo pipefail
# Run inside the MSYS2 UCRT64 shell. Requires mingw-w64-ucrt-x86_64-gcc and libpng.
gcc -std=c11 -O2 -Dmain=polar_image_entry -c polar_image_engine.c -o polar_image_engine.o
gcc -std=c11 -O2 -Dmain=polar_compare_entry -c polar_compare_engine.c -o polar_compare_engine.o
gcc -std=c11 -O2 -c polar_lab_gui.c -o polar_lab_gui.o
if gcc -O2 -static -mwindows polar_lab_gui.o polar_image_engine.o polar_compare_engine.o \
  -lpng -lz -lm -lcomdlg32 -lshell32 -lgdi32 -luser32 -lcomctl32 -o PolarLab.exe; then
  echo "Built a statically linked executable: $(pwd)/PolarLab.exe"
else
  echo "Static libpng link unavailable; trying a side-by-side DLL build..."
  gcc -O2 -static-libgcc -mwindows polar_lab_gui.o polar_image_engine.o polar_compare_engine.o \
    -lpng -lz -lm -lcomdlg32 -lshell32 -lgdi32 -luser32 -lcomctl32 -o PolarLab.exe
  for dll in libpng16-16.dll zlib1.dll libgcc_s_seh-1.dll; do
    if [[ -f "/ucrt64/bin/$dll" ]]; then cp "/ucrt64/bin/$dll" .; fi
  done
  echo "Built: $(pwd)/PolarLab.exe (with any required DLLs copied beside it)"
fi
