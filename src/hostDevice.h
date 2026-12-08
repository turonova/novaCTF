#pragma once

// Functions marked NOVACTF_HD are compiled for the CPU and, when compiled by nvcc, also for the GPU
#if defined(__CUDACC__)
    #define NOVACTF_HD __host__ __device__
#else
    #define NOVACTF_HD
#endif

namespace novaCTF
{
    // Interleaved single precision complex value, same memory layout as fftwf_complex and cufftComplex
    struct Complex32
    {
        float re;
        float im;
    };

    constexpr float PI_F = 3.14159265358979f;
}
