#pragma once

#include <stddef.h>
#include "hostDevice.h"

/* Thin wrapper around batched 2D real-to-complex and complex-to-real FFTs of width x height images (width is the
 * fastest dimension, the spectrum has width/2+1 complex values per row). The FFTW backend works on host memory, the
 * cuFFT backend on device memory. The transforms are unnormalized and the complex-to-real transform may overwrite its
 * input. The plan can be executed on other arrays than the ones it was created with, also from several host threads.
 */
class FFTPlan
{
public:

    enum class Backend
    {
        FFTW,
        CUFFT
    };

    enum class Direction
    {
        RealToComplex,
        ComplexToReal
    };

    FFTPlan(Backend aBackend, Direction aDirection, int aWidth, int aHeight, int aBatch, float* aReal, novaCTF::Complex32* aSpectrum);
    ~FFTPlan();

    FFTPlan(const FFTPlan&) = delete;
    FFTPlan& operator=(const FFTPlan&) = delete;

    void execute(float* real, novaCTF::Complex32* spectrum);

    // Size of the work area the cuFFT plan needs (zero for FFTW); it has to be set before each execution
    size_t workAreaSize();
    void setWorkArea(void* workArea);

private:

    void createCuFFT();
    void destroyCuFFT();
    void executeCuFFT(float* real, novaCTF::Complex32* spectrum);
    void setCuFFTWorkArea(void* workArea);

    Backend backend;
    Direction direction;
    int width;
    int height;
    int batch;

    void* fftwPlan;         // fftwf_plan
    int cufftPlan;          // cufftHandle
    size_t cufftWorkSize;
};
