#include "ctfCorrection.h"
#include <math.h>
#include <iostream>

CTFCorrection::CTFCorrection(ParameterSetup& aParams, std::vector<std::vector<float>>& aDefocusFileValues)
{
    params=aParams;
    initVariables();
    checkAstigmatism(aDefocusFileValues);
}

CTFCorrection::~CTFCorrection()
{
}

/* If astigmatism correction is required it performs check whether the values are available.
 * If they are not, than the warning is written out and the correction is performed without
 * the astigmatism correction.
 */
void CTFCorrection::checkAstigmatism(std::vector<std::vector<float>>& defocusFileValues)
{
    if(!correctAstigmatism || ctfCorrectionType=="none")
        return;

    float diff = 0.0f;

    for(unsigned int i=0; i<defocusFileValues.size(); i++)
    {
        diff= diff+fabs(defocusFileValues[i][0]-defocusFileValues[i][1]);
    }

    if(diff<0.0001)
    {
        cout << "The values necessary for astigmatism correction are not present in the defocus file!!!" << std::endl;
        cout << "The CTF correction will be performed without the astigmatism correction!!!" << std::endl << std::endl;
        correctAstigmatism=false;
    }
}

void CTFCorrection::initVariables()
{
    ctfCorrectionType = params.CtfCorrectionType();

    amplitude = params.Amplitude();
    cs=params.Cs();
    evk=params.Evk();

    //Convert spherical aberration term from mm to Angstroms
    cs = cs*(1.0e7);

    // Calculate electron wavelength
    // Most of the equations here are from Mindell and Grigorieff (2003)

    double h = 6.62606957e-34;
    double c = 299792458;
    float eRest = 511000;
    float v = evk*1000;
    float eCharge = 1.602e-19;
    lambda = (c*h)/sqrt(((2*eRest*v)+(v*v))*(eCharge*eCharge))*(pow(10.0,10));

    correctAstigmatism=params.CorrectAstigmatism();
}

novaCTF::CTFParameters CTFCorrection::getParameters()
{
    novaCTF::CTFParameters ctf;

    ctf.lambda = (float)lambda;
    ctf.cs = cs;
    ctf.amplitude = amplitude;
    ctf.phaseContrast = sqrt(1.0f-amplitude*amplitude);
    if(ctfCorrectionType=="phaseflip")
        ctf.correctionType = novaCTF::CTF_PHASEFLIP;
    else if(ctfCorrectionType=="multiplication")
        ctf.correctionType = novaCTF::CTF_MULTIPLICATION;
    else
        ctf.correctionType = novaCTF::CTF_NONE;

    ctf.correctAstigmatism = correctAstigmatism;

    return ctf;
}
