# Pre-compiling the OpenCL kernels in SPIR-V format

LuxCore can embed the OpenCL render kernels (PATHOCL, TILEPATHOCL and
RTPATHOCL, in the generic/AMD/NVIDIA variants) pre-compiled in SPIR-V format
in the binaries. At run time, the OpenCL drivers supporting the
`cl_khr_il_program` extension ingest the modules directly
(`clCreateProgramWithIL`), skipping the source compilation: the kernels are
ready in a fraction of the time and the whole OpenCL compiler can even be
absent from the driver.

The kernels are baked with the `make spirv` command, through a
dependency-free standalone project (`build-system/spirv`): no `make deps`, no
conan, no LuxCoreDeps - only a C++20 compiler with the boost headers, CMake,
Ninja and clspv able to compile OpenCL C in SPIR-V format.

The SPIR-V format is platform independent: the modules baked once can be
embedded by the build on any platform (it is what the CI does, baking them
once under Linux and serving them to all the build legs).

This document is a practical guide for **Windows**, where the bake needs a
bit of setup (on Linux, `apt install g++ cmake ninja-build libboost-dev` plus
clspv on PATH, and `make spirv` usually just works).

## Quick summary

From a Windows terminal:

```
> make spirv
> make luxcore        (or luxcoreui, luxcoreconsole, ...)
```

The first command bakes the modules in `out\\spirv-build\\baked` (~9 files of a
few MB each). The second one - like any build target - configures CMake with
`LUXRAYS_SPIRV_BAKED_DIR` pointing at the bake, and the modules are embedded
in the binaries. The configuration log confirms it:

```
-- Using the pre-baked OpenCL kernels in SPIR-V format from
   <...>\\out\\spirv-build\\baked
```

Without any bake, the build proceeds as before (no embedded modules, source
compilation at run time). `make clear` also removes the bake.

## Prerequisites (Windows)

| Tool | Used for | Notes |
|------|----------|-------|
| Python | the `make` helper (`build-system/luxmake`) | already needed to build LuxCore |
| CMake, Ninja | the bake project (`-G Ninja`) | already needed to build LuxCore |
| C++20 compiler | the `spirv-baker` tool of the bake project | MSVC (a VS developer prompt) or any other |
| Boost (headers) | the `spirv-baker` tool includes luxrays/slg headers using them | MSYS2 `mingw-w64-ucrt-x86_64-boost`; Linux `libboost-dev`; with MSVC, provide a matching boost (the compiled `iostreams` and `serialization` libraries are needed at link time) |
| clspv | compiling the kernels to SPIR-V | provided by the LuxCoreBuildTools release (`make deps` puts it on PATH via `out/tools`), or install it manually: https://github.com/google/clspv |

The kernels are compiled to SPIR-V with **clspv**
(https://github.com/google/clspv), which compiles OpenCL C directly to SPIR-V
and works the same way on every platform - Windows included, no MSYS2 or
oneAPI setup needed.

clspv is provided by the
[LuxCoreBuildTools](https://github.com/LuxCoreRender/LuxCoreBuildTools)
release: after `make deps`, its bin directory is put on `PATH` (`out/tools`,
see `build-system/luxmake`). Alternatively, install clspv manually and make
sure `clspv` (or `clspv.exe`) is on `PATH`. The configure-time probe verifies
that it can actually compile a kernel to SPIR-V and reports a clear error if
not.

Note about the compiler of the bake project: the `spirv-baker` tool needs
boost (see the table above). With the MSYS2 packages, build it with the MSYS2
compiler - from the MSYS2 `UCRT64` shell `g++` is picked up automatically -
or, from any other shell, configure the bake project with
`-DCMAKE_CXX_COMPILER=C:/msys64/ucrt64/bin/g++.exe`. With MSVC, a separately
provided boost is required instead (e.g. the LuxCoreDeps one, but the
compiled libraries must then match the toolset/flags of the bake project,
which is not the case out of the box).

### Not needed for the LuxCore build itself

The bake only needs the tools above; the usual LuxCore build prerequisites
(`make deps` etc.) are not involved. Conversely, having baked modules changes
nothing for the build: same compilers, same dependencies - only the embedded
modules are added.

## Baking

From the LuxCore source root, in a terminal with the prerequisites available
(a shell with clspv on PATH - e.g. after `make deps`, or with clspv installed
manually; run `python -m build-system.luxmake spirv` there):

```
> make spirv
```

Expected output (the interesting lines):

```
-- Baking the OpenCL kernels in SPIR-V format with <...>/clspv.exe (clspv mode)
[...]
[xx/xx] Compiling pathocl_nvidia in SPIR-V format
[...]
INFO:LuxCore:OpenCL kernels baked in SPIR-V format in '<...>\\out\\spirv-build\\baked'
INFO:LuxCore:They will be used by the next 'make config' (see the LUXRAYS_SPIRV_BAKED_DIR CMake variable)
```

The bake takes a few minutes (monolithic sources of ~1.2 MB each,
compiled to SPIR-V in parallel). It writes, in `out\\spirv-build\\baked`:

- the `.spv` modules (`<engine>_<platform>.spv`, with the engine in
PATHOCL/TILEPATHOCL/RTPATHOCL and the platform in generic/amd/nvidia);

Note: the RTPATHOCL variants are temporarily suspended (their clspv
compilation is abnormally slow): `LUXRAYS_SPIRV_SKIP_RTPATHOCL` defaults to
ON in `build-system/cmake/KernelFiles.cmake`, so only 6 modules are baked.
Re-enable all 9 by reconfiguring every build dir with
`-DLUXRAYS_SPIRV_SKIP_RTPATHOCL=OFF`.
- the matching `.cl` sources and `.params` parameter files (debugging aid);
- `spirvmanifest.txt`, the list of the modules (used by the build to check
the completeness of the directory).

The modules are baked with the exact parameters used at run time (including
the default `scene.epsilon.min/max` and the fast-math OpenCL options), so
they match the kernel cache hash: they are used as they are, on any platform,
without recompilation.

## Building with the baked modules

Nothing special to do: the next `make <target>` reconfigures CMake and picks
the bake up automatically (through the `LUXRAYS_SPIRV_BAKED_DIR` CMake
variable). Check the configuration log:

```
-- Using the pre-baked OpenCL kernels in SPIR-V format from ...
```

The same rule applies to the whole build (including `make clear`, which
removes the bake).

## Using modules baked elsewhere

`LUXRAYS_SPIRV_BAKED_DIR` (CMake variable or environment variable) can point
to any directory containing a complete bake. This is how the CI works (baked
once under Linux, served to all the platforms), and it allows two convenient
Windows alternatives to a local toolchain:

- **WSL**: bake in the Linux side (`make spirv` inside WSL, with clspv on
PATH there), then either let WSL write into a Windows-visible directory or
copy `out/spirv-build/baked` across, and set
`LUXRAYS_SPIRV_BAKED_DIR` to it;

- **CI artifacts**: download the bake artifact from a wheels/samples builder
run and set `LUXRAYS_SPIRV_BAKED_DIR` to the extracted directory.

## Verifying at run time

The OpenCL kernel compilation log tells what was used, e.g.:

```
[PathOCL kernel] Compilation completed in 135 ms (translated from embedded SPIR-V)
[PathOCL kernel AdvancePaths_MK_RT_NEXT_VERTEX] Compilation completed in 135 ms (cached)
[PathOCL kernel AdvancePaths_MK_RT_DL] Compilation completed in 227 ms (compiled from source)
```

Caveat: the NVIDIA OpenCL devices and the AMD devices under the
Windows OpenCL drivers do not support the ingestion (`cl_khr_il_program` is
absent from the driver, whatever the version): on such a device the embedded
modules can not be used, a message is emitted and the kernels are compiled
from source. It is expected: on NVIDIA hardware, use
the CUDA path, which has its own pre-compilation.

The first compilation of a kernel with an embedded module populates the
persistent kernel cache (`~/.config/luxcorerender.org/ocl_kernel_cache` on
Linux); the next runs show `(cached)`. Deleting the cache is the way to
re-test the SPIR-V ingestion.

## Troubleshooting

| Symptom | Cause / fix |
|---------|-------------|
| `clspv not found or not working: it is required to bake the OpenCL kernels in SPIR-V format...` (fatal, at `make spirv` configure time) | `clspv` is not visible on PATH or fails its probe: run `make deps` (puts clspv on PATH via `out/tools`) or install clspv manually and check the PATH |
| `... can not compile the probe kernel to SPIR-V` (warning, configure time) | The `clspv` found on PATH is broken or not executable: check `clspv --version` |
| `The embedded pre-compiled SPIR-V modules don't match these kernels ...` (warning, at render time) | The bake is stale (kernel sources changed after it) or the kernel parameters differ (e.g. non-default `scene.epsilon.*`), or the device doesn't support the ingestion: re-run `make spirv` then `make <target>` |
| `(compiled from source)` on an AMD/Intel device that supports the ingestion | Same as above: check the warning preceding it in the log |
| `fatal error C1083: Cannot open include file: 'boost/...'` (building `spirv-baker`) | The bake compiler has no boost available: use the MSYS2 compiler + the MSYS2 `boost` package, or provide a matching boost to the compiler of your choice |
| `LNK1104`/`LNK1319`/`LNK1120` linking `spirv-baker` with the LuxCoreDeps boost | The LuxCoreDeps boost libraries don't match the bake project build (toolset/flags): use the MSYS2 compiler + the MSYS2 `boost` package |
| `Running '/usr/bin/ninja.exe' '--version' failed with: no such file or directory` (fatal, at `make spirv` configure time) | `out/spirv-build` holds a CMake cache created from another environment (e.g. an MSYS2 shell): delete `out/spirv-build/CMakeCache.txt` and `out/spirv-build/CMakeFiles`, then re-run |
