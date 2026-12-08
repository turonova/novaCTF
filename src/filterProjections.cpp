#include "filterProjections.h"
#include "common.h"
#include <math.h>
#include <cmath>
#include <algorithm>
#include <float.h>
#include <iostream>

using namespace novaCTF;
using namespace std;



FilterProjections::FilterProjections(ParameterSetup& aParams, std::vector<float>& aAnglesInDegrees, int aReferenceWidth)
{
    params=aParams;

    projRes.x = aReferenceWidth;

    numberOfAngles = aAnglesInDegrees.size();
    angles.resize(numberOfAngles);

    float degreesToRadiansFactor = M_PI/180.0;

    for(size_t i = 0; i<numberOfAngles;i++)
    {
        angles[i]=-degreesToRadiansFactor*(aAnglesInDegrees[i]);
    }

    initParameters();
}

FilterProjections::~FilterProjections()
{
}

std::vector<float>& FilterProjections::getRadialFilter()
{
    return radialFilter;
}

int FilterProjections::tableLength()
{
    return paddedResX/2;
}

int FilterProjections::referenceLength()
{
    return projRes.x+npad;
}

// Set up padding: 10% of X size or minimum of 16, max of 50
int FilterProjections::padding(int size)
{
    return min(50, 2 * max(8, size / 20));
}

void FilterProjections::initParameters()
{
    npad = padding(projRes.x);
    paddedResX=2*((projRes.x+npad)/2+1);		//storage of the complex half spectrum of the padded line

    if(params.UseOverlapWeighting())
    {
        overlapWeighting();
    }
    else
    {
        // Set up radial weighting
        int irmax;
        int ifall;

        if(params.UseRadialFilter())
        {
            irmax=params.RadialCutOff();
            ifall=params.RadialFallOff();
            if(irmax==0)  //this is little bit weird - this can happen if cutoff is smaller than 0.5 due to int cast
                irmax=projRes.x*params.RadialCutOff();

            if(ifall==0)
                ifall=projRes.x*params.RadialFallOff();
        }
        else    // Default radial weighting parameters - no smooth cut-off at the edges
        {
            irmax = projRes.x / 2 + 1;
            ifall = 0.0;
        }

        radialWeighting(irmax, ifall);
    }
}

// Function to draw a line using DDA algorithm
void FilterProjections::drawLineDDA(std::vector<std::vector<int>>& image, int x1, int y1, int x2, int y2)
{
    int dx = x2 - x1;
    int dy = y2 - y1;
    int steps = std::max(abs(dx), abs(dy));
    if (steps == 0)
    {
        return; // No need to draw if the line has zero length
    }
    float incrX = dx / static_cast<float>(steps);
    float incrY = dy / static_cast<float>(steps);
    for (int i = 0; i < steps; ++i)
    {
        int x = (int)std::round(x1 + i*incrX);
        int y = (int)std::round(y1 + i*incrY);
        if (0 <= x && x < (int)image.size() && 0 <= y && y < (int)image[0].size())
        {
            image[x][y] += 1;
        }
    }
}

/* Set filter for weighting out projections: the central lines of all views are drawn into a half plane of the
 * frequency space and the filter of each view is the weighting divided by the number of lines that pass through each
 * of its frequencies.
 */
void FilterProjections::overlapWeighting()
{
    int paddedResXHalf = paddedResX / 2; // should be safe since paddedResX is always even

    std::vector<std::vector<int>> emptyImage(paddedResXHalf, std::vector<int>(paddedResX, 0));

    // Iterate over angles
    for(unsigned int i=0; i<numberOfAngles;i++)
    {
        int x1 = std::round(paddedResXHalf * std::cos(angles[i]));
        int y1 = std::round(paddedResXHalf * std::sin(angles[i]));

        // Plot the rotated line on the empty image using DDA algorithm
        drawLineDDA(emptyImage, x1, y1 + paddedResXHalf, 0, 0);
    }

    // create line of x
    std::vector<int> lineX(paddedResXHalf);
    for (int i = 0; i < paddedResXHalf; i++)
    {
        lineX[i] = i;
    }

    // Variant of the weighting (OverlapWeightingType): 1 constant (numberOfAngles * factor), 2 ramp (i * factor), 3 both (numberOfAngles * i * factor)
    int overlapWeightingType = params.OverlapWeightingType();

    std::vector<float> weighting(paddedResXHalf);

    float weightingFactor = params.OverlapWeightingFactor();

    for (int i = 0; i < paddedResXHalf; i++)
    {
        if(overlapWeightingType == 1)
        {
            weighting[i] = numberOfAngles * weightingFactor;
        }
        else if(overlapWeightingType == 2)
        {
            weighting[i] = i * weightingFactor;
        }
        else if(overlapWeightingType == 3)
        {
            weighting[i] = numberOfAngles * i * weightingFactor;
        }
    }

    if (overlapWeightingType == 2)
    {
        weighting[0] = 0.2f * weightingFactor;
    }
    else if(overlapWeightingType == 3)
    {
        weighting[0] = numberOfAngles * 0.2f * weightingFactor;
    }

    for(unsigned int i=0; i<numberOfAngles;i++)
    {
        float angle = angles[i];
        for(int x = 0; x < paddedResXHalf; x++)
        {
            int rotX = std::round(lineX[x] * std::cos(angle));
            int rotY = std::round(lineX[x] * std::sin(angle)) + paddedResXHalf;

            float overlapValue = 1.0f;

            if (0 <= rotX && rotX < (int)emptyImage.size() && 0 <= rotY && rotY < (int)emptyImage[0].size())
            {
                overlapValue = std::max(1,emptyImage[rotX][rotY]);
            }

            radialFilter.push_back(weighting[x]/overlapValue);
            radialFilter.push_back(weighting[x]/overlapValue);
        }
    }

}

// Fake SIRT-like filter
// All the values here correspond to the values from tilt routine
// in IMOD package
unsigned int FilterProjections::computeSirtIterations()
{
    int finalFakeSirtIterations = 0;

    if(params.UseFakeSirtIterations())
    {
        if (params.FakeSirtIterations() <= 0)
        {
            finalFakeSirtIterations = 0;
        }
        else if (params.FakeSirtIterations() > 30)
        {
            finalFakeSirtIterations = 27 + 0.6 * (params.FakeSirtIterations() - 30);
        }
        else if(params.FakeSirtIterations() > 15)
        {
            finalFakeSirtIterations = 15 + 0.8 * (params.FakeSirtIterations() - 15);
        }
        else
        {
            finalFakeSirtIterations = params.FakeSirtIterations();
        }
    }

    return (unsigned int)finalFakeSirtIterations;
}

// Set Radial Transform weighting
// Linear ramp plus Gaussian fall off
void FilterProjections::radialWeighting(float cutOff, float fallOff)
{
    std::vector<float> wincr;
    wincr.push_back(2.0f);
    wincr.push_back(1.0f/1.5f);

    std::vector<float> wgtAngles;
    wgtAngles.resize(numberOfAngles);

    unsigned int fakeSirtIterations=computeSirtIterations();

    //constant values for fake SIRT filter - ugly but corresponds to the tilt routine from IMOD
    float fakeMatchAdd = 0.3f;
    float fakeAlpha = 0.00195f;

    for(unsigned int i=0; i<numberOfAngles;i++)
    {
        wgtAngles[i]=angles[i];
    }

    std::vector<float> wgtAtten;
    wgtAtten.resize(numberOfAngles);

    int iend = paddedResX / 2;
    float stretch = float(projRes.x + npad) / projRes.x;

    int irmax = round(cutOff*stretch);
    int ifall = round(fallOff*stretch);
    float avgint = 1.0;
    float attensum = 0.0f;

    if (numberOfAngles>1)
    {
        avgint = (wgtAngles[numberOfAngles-1] - wgtAngles[0]) / (numberOfAngles - 1);
    }

    float atten;

    // Set up the attenuations for the weighting angles
    for (int iv = 0; iv < (int)numberOfAngles; iv++)
    {
        atten = 1.0;
        if (numberOfAngles > 1)
        {
            float sumint = 0;
            float wsum = 0.0f;
            for (int iw = 0; iw < 2; iw++)
            {
                if ((iv - iw)>0)
                {
                    wsum = wsum + wincr[iw];
                    sumint = sumint + wincr[iw] * (wgtAngles[iv - iw] - wgtAngles[iv - iw - 1]);
                }

                if ((unsigned int)(iv + iw+1) < numberOfAngles)
                {
                    wsum = wsum + wincr[iw];
                    sumint = sumint + wincr[iw]*(wgtAngles[iv +iw+1] - wgtAngles[iv + iw]);
                }
            }
            atten = atten*(sumint / wsum) / avgint;
        }
        wgtAtten[iv] = atten;
    }

    // Set up linear ramp
    for (unsigned int iv = 0; iv < numberOfAngles; iv++)
    {
        // Get weighting from nearest weighting angle
        atten = 1.0f;
        if (numberOfAngles > 1)
        {
            float diffmin = FLT_MAX;
            for (int iw = 0; iw < (int)numberOfAngles; iw++)
            {
                float diff = fabs(angles[iv] - wgtAngles[iw]);

                if (diff < diffmin)
                {
                    diffmin = diff;
                    atten = wgtAtten[iw];
                }
            }
            //cout<< "angle: " << angles[iv] << ", atten: " << atten << endl;

        }
        attensum = attensum + atten;


        for (int i = 0; i < min(irmax, iend); i++)
        {
            float frequency = (float)(i) / (float)(paddedResX);

            // Value 0.2 based on Kak & Slaney book
            if (i == 0)
            {
                radialFilter.push_back(atten*0.2f);
                radialFilter.push_back(atten*0.2f);
            }
            else if (params.UseFakeSirtIterations() && frequency >= fakeAlpha)
            {
                float fakeSirtValue=atten*i*(1.0f-pow((1.0f - fakeAlpha / frequency),(fakeSirtIterations + fakeMatchAdd)));
                radialFilter.push_back(fakeSirtValue);
                radialFilter.push_back(fakeSirtValue);
            }
            else if(params.UseSteepRampFilter())
            {
                radialFilter.push_back(atten*(2*i-1));
                radialFilter.push_back(atten*2*i);
            }
            else
            {
                radialFilter.push_back(atten*i);
                radialFilter.push_back(atten*i);
            }

        }

        for (int i = irmax; i < iend; i++)
        {
        	radialFilter.push_back(0.0f);		//filling to allocate for the final loop
        	radialFilter.push_back(0.0f);
        }
    }

    attensum = attensum/numberOfAngles;
    cout << "Attenuation sum:" << attensum << endl;

    // Set up Gaussian
    for (int i = irmax; i < iend; i++)
    {
        float arg = (float)(i + 1 - irmax) / (float)(ifall);
        atten = exp(-arg*arg);
        int ibase = 0;
        for (unsigned int iv = 0; iv < numberOfAngles; iv++)
        {
            int radInd = ibase + 2 * irmax-1;
            float radValue = radialFilter[radInd];
            float z = atten*radValue;
            radialFilter[ibase + 2 * i] = z;
            radialFilter[ibase + 2 * i+1] = z;
            ibase = ibase + paddedResX;
        }
    }

}
