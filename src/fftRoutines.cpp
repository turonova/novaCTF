#include "fftRoutines.h"
#include <fftw3.h>
#include <stdexcept>

FFTPlan::FFTPlan(Backend aBackend, Direction aDirection, int aWidth, int aHeight, int aBatch, float* aReal, novaCTF::Complex32* aSpectrum)
    : backend(aBackend), direction(aDirection), width(aWidth), height(aHeight), batch(aBatch), fftwPlan(nullptr), cufftPlan(0), cufftWorkSize(0)
{
    if(backend==Backend::CUFFT)
    {
#ifdef NOVACTF_USE_CUDA
        createCuFFT();
        return;
#else
        throw std::runtime_error("novaCTF was built without CUDA support, the cuFFT backend is not available!");
#endif
    }

    int dimensions[2] = {height, width};
    int realSize = width*height;
    int complexSize = (width/2 + 1)*height;
    unsigned int flags = FFTW_ESTIMATE | FFTW_UNALIGNED;    // FFTW_ESTIMATE does not overwrite the arrays

    fftwf_complex* spectrum = reinterpret_cast<fftwf_complex*>(aSpectrum);

    if(direction==Direction::RealToComplex)
        fftwPlan = fftwf_plan_many_dft_r2c(2, dimensions, batch, aReal, nullptr, 1, realSize, spectrum, nullptr, 1, complexSize, flags);
    else
        fftwPlan = fftwf_plan_many_dft_c2r(2, dimensions, batch, spectrum, nullptr, 1, complexSize, aReal, nullptr, 1, realSize, flags);

    if(fftwPlan==nullptr)
        throw std::runtime_error("FFTW could not create a plan!");
}

FFTPlan::~FFTPlan()
{
    if(backend==Backend::CUFFT)
    {
#ifdef NOVACTF_USE_CUDA
        destroyCuFFT();
#endif
        return;
    }

    fftwf_destroy_plan(static_cast<fftwf_plan>(fftwPlan));
}

void FFTPlan::execute(float* real, novaCTF::Complex32* spectrum)
{
    if(backend==Backend::CUFFT)
    {
#ifdef NOVACTF_USE_CUDA
        executeCuFFT(real, spectrum);
#endif
        return;
    }

    // The new-array execute functions are thread-safe
    if(direction==Direction::RealToComplex)
        fftwf_execute_dft_r2c(static_cast<fftwf_plan>(fftwPlan), real, reinterpret_cast<fftwf_complex*>(spectrum));
    else
        fftwf_execute_dft_c2r(static_cast<fftwf_plan>(fftwPlan), reinterpret_cast<fftwf_complex*>(spectrum), real);
}

size_t FFTPlan::workAreaSize()
{
    return cufftWorkSize;
}

void FFTPlan::setWorkArea(void* workArea)
{
#ifdef NOVACTF_USE_CUDA
    if(backend==Backend::CUFFT)
        setCuFFTWorkArea(workArea);
#else
    (void)workArea;
#endif
}
