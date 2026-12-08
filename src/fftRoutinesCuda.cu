#include "fftRoutines.h"
#include <cufft.h>
#include <stdexcept>
#include <string>

namespace
{
    void checkCuFFT(cufftResult result, const char* operation)
    {
        if(result!=CUFFT_SUCCESS)
            throw std::runtime_error(std::string("cuFFT error in ") + operation + " (error code " + std::to_string((int)result) + ")!");
    }
}

// The work area is not allocated by cuFFT, so that all plans can share one buffer
void FFTPlan::createCuFFT()
{
    int dimensions[2] = {height, width};
    cufftHandle handle;

    checkCuFFT(cufftCreate(&handle), "cufftCreate");
    cufftPlan = handle;

    checkCuFFT(cufftSetAutoAllocation(handle, 0), "cufftSetAutoAllocation");

    cufftType type = (direction==Direction::RealToComplex) ? CUFFT_R2C : CUFFT_C2R;
    checkCuFFT(cufftMakePlanMany(handle, 2, dimensions, nullptr, 1, 0, nullptr, 1, 0, type, batch, &cufftWorkSize), "cufftMakePlanMany");
}

void FFTPlan::destroyCuFFT()
{
    cufftDestroy(cufftPlan);
}

void FFTPlan::setCuFFTWorkArea(void* workArea)
{
    checkCuFFT(cufftSetWorkArea(cufftPlan, workArea), "cufftSetWorkArea");
}

void FFTPlan::executeCuFFT(float* real, novaCTF::Complex32* spectrum)
{
    cufftComplex* complexData = reinterpret_cast<cufftComplex*>(spectrum);

    if(direction==Direction::RealToComplex)
        checkCuFFT(cufftExecR2C(cufftPlan, real, complexData), "cufftExecR2C");
    else
        checkCuFFT(cufftExecC2R(cufftPlan, complexData, real), "cufftExecC2R");
}
