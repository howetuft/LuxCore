################################################################################
# Copyright 1998-2026 by authors (see AUTHORS.txt)
#
#   This file is part of LuxCoreRender.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
################################################################################

# Compile an OpenCL source in SPIR-V format with clspv.
#
# The parameters are read from the PARAMS file (one per line) in order to use
# exactly the same parameters used to compute the kernel cache hash.
#
# clspv (https://github.com/google/clspv) is the only supported compiler
# (see build-system/cmake/SPIRVCompiler.cmake).

if(NOT DEFINED CLSPV_EXECUTABLE OR NOT DEFINED SRC OR NOT DEFINED PARAMS OR NOT DEFINED DST)
  message(FATAL_ERROR "Usage: cmake -DCLSPV_EXECUTABLE=... -DSRC=... -DPARAMS=... -DDST=... -P CompileSPIRV.cmake")
endif()

file(STRINGS ${PARAMS} SPIRV_PARAMETERS)

# clspv expects "-D" and the macro definition as separate arguments
# --cl-single-precision-constant: treat unsuffixed (double) floating-point
#   literals as single precision, so the baked modules do not require the
#   Float64 capability (rejected by no-fp64 devices such as Intel iGPUs)
# --spv-version=1.3: StorageBuffer storage class is core in SPIR-V 1.3, so
#   the SPV_KHR_storage_buffer_storage_class extension is not declared
#   (unknown to some IL loaders, e.g. Intel's cl_khr_il_program)
set(SPIRV_CLSPV_PARAMETERS --cl-single-precision-constant --spv-version=1.3)
foreach(param ${SPIRV_PARAMETERS})
  if(param MATCHES "^-D (.*)$")
    list(APPEND SPIRV_CLSPV_PARAMETERS "-D" "${CMAKE_MATCH_1}")
  else()
    list(APPEND SPIRV_CLSPV_PARAMETERS "${param}")
  endif()
endforeach()

execute_process(
  COMMAND ${CLSPV_EXECUTABLE} ${SPIRV_CLSPV_PARAMETERS} ${SRC} -o ${DST}
  RESULT_VARIABLE SPIRV_RESULT
  OUTPUT_VARIABLE SPIRV_OUTPUT
  ERROR_VARIABLE SPIRV_OUTPUT
)
if(NOT SPIRV_RESULT EQUAL 0)
  message(FATAL_ERROR "Unable to compile ${SRC} in SPIR-V format with ${CLSPV_EXECUTABLE}:\n${SPIRV_OUTPUT}")
endif()
