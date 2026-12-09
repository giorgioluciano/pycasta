# Building the pocketlab backend on Windows

`pycasta2` needs `pocketlab`, a C++ extension (pybind11 + CGAL) that computes the
exact weighted alpha complex. It is installed separately from `pycasta2`.
The reference build used for the COACH420 benchmark is the commit tagged
`pocketlab-baseline-20261204` (Python 3.12, `core.cp312-win_amd64.pyd`); the first
public release is tagged `v0.1.0`.

License note: `pocketlab` is GPL-3.0-or-later because CGAL's alpha-shape and
triangulation code is GPL.

## Prerequisites

- Python 3.11 or newer (3.12 is the reference), for example from Miniconda
- Git
- Visual Studio Build Tools 2019, or Visual Studio 2019/2022, with the C++ workload
- CMake 3.18 or newer

## Step 1: clone pocketlab

    cd C:\github
    git clone https://github.com/giorgioluciano/pocketlab.git
    cd pocketlab
    git checkout v0.1.0

## Step 2: install CGAL and its dependencies with vcpkg

    cd C:\github\pocketlab
    git clone https://github.com/Microsoft/vcpkg.git
    cd vcpkg
    .\bootstrap-vcpkg.bat
    .\vcpkg install cgal --triplet x64-windows

This installs CGAL, Boost, GMP and MPFR into
`C:\github\pocketlab\vcpkg\installed\x64-windows`. It can take 20-30 minutes and
download several GB.

## Step 3: build pocketlab

Run this in a Command Prompt, in the same Python environment you use for `pycasta2`:

    cd C:\github\pocketlab
    set CMAKE_TOOLCHAIN_FILE=C:\github\pocketlab\vcpkg\scripts\buildsystems\vcpkg.cmake
    set VCPKG_TARGET_TRIPLET=x64-windows
    pip install -v --no-deps .

## Step 4: make the runtime DLLs available

The vcpkg runtime DLLs must be reachable by Python. Copy them next to the extension:

    copy C:\github\pocketlab\vcpkg\installed\x64-windows\bin\*.dll %CONDA_PREFIX%\Lib\site-packages\pocketlab\

## Step 5: check the installation

    python -c "import pocketlab; print(pocketlab.__file__)"
    cd C:\github\pocketlab
    python -m pytest tests

Then run `pycasta2` on the bundled example:

    pycasta2 run examples\1fkf.pdb --out out_1fkf

If `pocketlab` is missing, `pycasta2 run` and `pycasta2 batch` stop with an error
message and exit code 2.