#!/bin/bash
set -euo pipefail # ensure that failure of the script doesn't go unnoticed

# Simple install script for goat.

# Construct build directories for the different configurations
mkdir -p build-debug build-release executables/Debug executables/Release

# Add top directory to the path variable, if not there already
if [[ ! -v GOATTOP ]]; then
    echo "GOATTOP variable is not defined, not adding to path. Do source setup.csh first"
elif [[ ":$PATH:" != *":$GOATTOP:"* ]]; then
    export PATH="$GOATTOP:$PATH"
fi

# Execute CMake through the repository presets
cmake --preset debug
cmake --build --preset debug --verbose
cmake --install build-debug --prefix ./executables/Debug --verbose

cmake --preset release
cmake --build --preset release --verbose
cmake --install build-release --prefix ./executables/Release

# Construct symlinks to executables
ln -sfn ./executables/Debug/goat goat_debug.exe
ln -sfn ./executables/Release/goat goat.exe

