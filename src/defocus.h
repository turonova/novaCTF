#pragma once

#include "parameterSetup.h"
#include "projectionSet.h"
#include "microscopeGeometry.h"
#include "defocusFileFormats.h"
#include "pipelineKernels.h"
#include "tiltSeries.h"

using namespace std;
using namespace novaCTF;


/* Defocus of each defocus plane of the 3D-CTF correction: the measured defocus shifted by the position of the plane
 * along the beam. Plane 0 is the plane closest to the source (as the first input stack of the previous workflow).
 */
class Defocus
{
public:

	Defocus(ParameterSetup& aParams, Geometry& aGeometry, TiltSeries& aTiltSeries);
	~Defocus();

	void run();

	unsigned int getNumberOfPlanes();
	novaCTF::PlaneDefocus getPlaneDefocus(unsigned int aProjectionIndex, unsigned int aPlaneIndex);

	// Values read from the defocus file in Angstroms: defocus #1, defocus #2, astigmatism angle, phase shift
	vector<vector<float>>& getFileValues();

private:

	ParameterSetup params;
	Geometry& microscopeGeometry;

	void calculateDefocus();
	void readDefocusFile();
	void computeCompleteAdditionalShift();

	unsigned int numberOfProjections;
	unsigned int numberOfPlanes;
	string defocusFileFormat;

	vector<vector<float>> defocusFileValues;
	vector<vector<vector<float>>> newDefocusValues;

	float completeDefocusZShift;
};
