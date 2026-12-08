#pragma once
#include "parameterSetup.h"
#include "common.h"

using namespace novaCTF;

/* Radial (weighting) filter of the weighted backprojection, one per view. It is computed as before for the rows of
 * the aligned images (padded line of referenceLength pixels) and applied in the Fourier step of the reconstruction,
 * perpendicular to the tilt axis.
 */
class FilterProjections
{
public:
	FilterProjections(ParameterSetup& aParams, std::vector<float>& aAnglesInDegrees, int aReferenceWidth);
	~FilterProjections();

	// For each view tableLength() complex values (real and imaginary weights) for the frequencies 0 ... referenceLength()/2
	std::vector<float>& getRadialFilter();
	int tableLength();
	int referenceLength();

	// Padding of a line of the given size used for the edge handling (as in IMOD tilt)
	static int padding(int size);

private:
	void radialWeighting(float cutOff, float fallOff);
	void initParameters();
	void drawLineDDA(std::vector<std::vector<int>>& image, int x1, int y1, int x2, int y2);
	void overlapWeighting();

	unsigned int computeSirtIterations();

	ParameterSetup params;


	Vec3i projRes;
	unsigned int numberOfAngles;    	// number of input views, or number used

	int npad;
	vector<float> angles;				// B: tilt angles
	int paddedResX;

	vector<float> radialFilter;				// for radial filter storage;
};
