# SPDX-FileCopyrightText: 2026 Authors (see AUTHORS.txt)
#
# SPDX-License-Identifier: Apache-2.0

# Detect clspv, the compiler used to compile OpenCL C sources in SPIR-V
# format.
#
# clspv (https://github.com/google/clspv) compiles OpenCL C directly to
# SPIR-V: it is the only supported compilation path. It is provided by the
# LuxCoreBuildTools release: after 'make deps', its bin directory is on PATH
# (out/tools, see build-system/luxmake), or it can be installed manually.
#
# The detection is verified with a compile probe.
#
# Sets in the caller scope:
# - SPIRV_COMPILE_MODE: "clspv" or "none"
# - CLSPV_EXECUTABLE: the clspv binary ("clspv" mode only)

macro(find_spirv_compiler)
  set(SPIRV_COMPILE_MODE "none")

  find_program(CLSPV_EXECUTABLE NAMES clspv clspv.exe)
  if(CLSPV_EXECUTABLE)
    # Probe the compilation with clspv
    set(spirv_probe_cl "${CMAKE_BINARY_DIR}/spirv-probe.cl")
    set(spirv_probe_spv "${CMAKE_BINARY_DIR}/spirv-probe.spv")
    file(WRITE ${spirv_probe_cl} "__kernel void LuxCoreSPIRVProbe() {}\n")
    execute_process(
      COMMAND ${CLSPV_EXECUTABLE} ${spirv_probe_cl} -o ${spirv_probe_spv}
      RESULT_VARIABLE spirv_probe_result
      OUTPUT_QUIET ERROR_QUIET
    )
    if(spirv_probe_result EQUAL 0)
      set(SPIRV_COMPILE_MODE "clspv")
    else()
      message(WARNING "${CLSPV_EXECUTABLE} can not compile the probe kernel to SPIR-V")
    endif()

    file(REMOVE ${spirv_probe_cl})
    file(REMOVE ${spirv_probe_spv})
  endif()
endmacro()
