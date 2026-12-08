#pragma once

#include "parameterSetup.h"
#include "pipelineKernels.h"

using namespace std;
using namespace novaCTF;


/* Parameters of the CTF correction. The correction itself (computeCTF of the previous version) is ctfWeight in
 * pipelineKernels.h, applied to each defocus plane in the Fourier step of the reconstruction.
 */
class CTFCorrection
{
public:

    CTFCorrection(ParameterSetup& aParams, std::vector<std::vector<float>>& aDefocusFileValues);
    ~CTFCorrection();

    novaCTF::CTFParameters getParameters();

private:

    void initVariables();
    void checkAstigmatism(std::vector<std::vector<float>>& defocusFileValues);

    ParameterSetup params;

    float amplitude;
    float cs;
    float evk;
    double lambda;

    string ctfCorrectionType;

    bool correctAstigmatism;
};
