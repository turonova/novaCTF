cmake_minimum_required(VERSION 3.18)

project(novaCTF LANGUAGES CXX)

# GPU backend (CUDA with cuFFT). The CPU-only build does not need CUDA.
# The GPU architectures can be chosen with CMAKE_CUDA_ARCHITECTURES (default 70;75;80;86;89;90).
option(NOVACTF_USE_CUDA "Build the GPU backend (CUDA and cuFFT)" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED)

find_path(FFTW3_INCLUDE_DIR fftw3.h)
find_library(FFTW3F_LIBRARY fftw3f)
if(NOT FFTW3_INCLUDE_DIR OR NOT FFTW3F_LIBRARY)
    message(FATAL_ERROR "Single precision FFTW3 (fftw3.h and libfftw3f) was not found. Set FFTW3_INCLUDE_DIR and FFTW3F_LIBRARY.")
endif()

# CUDA has to be enabled before the target is created so that its CUDA_ARCHITECTURES are set
if(NOVACTF_USE_CUDA)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES 70 75 80 86 89 90)
    endif()
    enable_language(CUDA)
    find_package(CUDAToolkit 12 REQUIRED)
endif()

add_executable(novaCTF
    src/common.cpp
    src/ctf3d.cpp
    src/ctfCorrection.cpp
    src/defocus.cpp
    src/defocusFileFormats.cpp
    src/fftRoutines.cpp
    src/filterProjections.cpp
    src/imodLocalModel.cpp
    src/main.cpp
    src/microscopeGeometry.cpp
    src/mrcStack.cpp
    src/parameterSetup.cpp
    src/particleList.cpp
    src/processingCPU.cpp
    src/projectionSet.cpp
    src/starFile.cpp
    src/tiltSeries.cpp
    src/tinyxml2.cpp
    src/volumeIO.cpp
    src/warpGrids.cpp
    src/warpModel.cpp
    src/warpXml.cpp
)

target_include_directories(novaCTF PRIVATE src ${FFTW3_INCLUDE_DIR})
target_link_libraries(novaCTF PRIVATE ${FFTW3F_LIBRARY} OpenMP::OpenMP_CXX)

if(NOVACTF_USE_CUDA)
    target_sources(novaCTF PRIVATE
        src/fftRoutinesCuda.cu
        src/processingGPU.cu
    )

    set_target_properties(novaCTF PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
    )

    # sm_70 is deprecated in CUDA 12.9; only this warning is silenced
    target_compile_options(novaCTF PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Wno-deprecated-gpu-targets>)

    # The CUDA runtime is linked by CMake (CMAKE_CUDA_RUNTIME_LIBRARY)
    target_compile_definitions(novaCTF PRIVATE NOVACTF_USE_CUDA)
    target_link_libraries(novaCTF PRIVATE CUDA::cufft)
endif()
