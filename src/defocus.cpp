#include "defocus.h"
#include "mrcStack.h"
#include <vector>
#include <algorithm>
#include <sstream>
#include <fstream>
#include "exception.h"
#include <iomanip>


using namespace novaCTF;
using namespace std;

Defocus::Defocus(ParameterSetup& aParams, Geometry& aGeometry, TiltSeries& aTiltSeries)
	: microscopeGeometry(aGeometry)
{
	params=aParams;
	numberOfProjections = aTiltSeries.getNumberOfProjections();
	numberOfPlanes = 0;
	completeDefocusZShift = 0.0f;
	defocusFileValues = aTiltSeries.getDefocusValues();
}

Defocus::~Defocus()
{
}

void Defocus::run()
{
	calculateDefocus();

	cout << "Number of defocus planes: " << numberOfPlanes << endl;
}

// The defocus file contains all projections of the input stack, including the excluded ones
void Defocus::readDefocusFile()
{
	defocusFileFormat = params.DefocusFileFormat();

	ProjectionSetIdentity allProjections;
	allProjections.init(numberOfProjections);

	defocusFileValues.resize(numberOfProjections);
	DefocusFileFormat* defFile=DefocusFileFormat::createFileFormat(defocusFileFormat);
	defFile->read(params.DefocusFile(),allProjections);
	defFile->getValues(defocusFileValues,allProjections,"angstroms");
	delete defFile;
}

// The plane positions use DefocusShiftFile only; SHIFT is applied in the backprojection (see TiltSeries::readImod)
void Defocus::computeCompleteAdditionalShift()
{
	if(params.UseAdditionalShift())
	{
		ifstream infile;
		infile.open(params.DefocusShiftFile().c_str());

		if (!infile.good())
		{
			throw ExceptionFileOpen(params.DefocusShiftFile().c_str());
		}

		float additionalZShift;
		infile >> additionalZShift;

		additionalZShift = (float)params.VolumeDimensions().z*0.5f - additionalZShift;

		completeDefocusZShift = additionalZShift;
		infile.close();
	}
	else
		completeDefocusZShift = 0.0f;

	cout << "Defocus-plane shift (DefocusShiftFile, in voxels): " << completeDefocusZShift << endl;

	novaCTF::Vec2f givenShift = params.ShiftAsGiven();
	novaCTF::Vec2f shift = params.ZShift();
	cout << "Reconstruction SHIFT (x and z): " << givenShift.x << " " << givenShift.y << " as given (unbinned pixels), "
		 << shift.x << " " << shift.y << " in voxels of the output" << endl;
}

/* Without the 3D-CTF correction there is one plane with the measured defocus (2D CTF correction), without CTF
 * correction one plane. Otherwise the number of planes follows from DefocusStep (nm), the reconstruction pixel size and the volume thickness.
 */
void Defocus::calculateDefocus()
{
	if(!params.Use3DCTF() || params.CtfCorrectionType()=="none")
	{
		numberOfPlanes = 1;
		newDefocusValues.resize(1);
		newDefocusValues[0] = defocusFileValues;
		return;
	}

	if(params.DefocusStep()==0.0f)
	{
		cout << "The defocus step size (DefocusStep in nm) has to be specified!" << endl;
		exit(EXIT_FAILURE);
	}

	numberOfPlanes = microscopeGeometry.computeNumberOfParts(params.DefocusStep(),params.ReconstructionPixelSize(),params.VolumeThicknessType());
	cout << "Number of defocus planes based on DefocusStep, ReconstructionPixelSize and volume thickness (THICKNESS) is: " << numberOfPlanes << endl;

	newDefocusValues.resize(numberOfPlanes);

	for(unsigned int i=0; i<numberOfPlanes;i++)
	{
		newDefocusValues[i].resize(numberOfProjections);
	}

	computeCompleteAdditionalShift();

	// The defocus values are in Angstroms
	microscopeGeometry.calculateGridCenters(newDefocusValues,defocusFileValues,numberOfPlanes,params.VolumeThicknessType(),params.ReconstructionPixelSize()*10.0f,completeDefocusZShift);
}

unsigned int Defocus::getNumberOfPlanes()
{
	return numberOfPlanes;
}

// The planes from calculateGridCenters are ordered from the detector to the source
novaCTF::PlaneDefocus Defocus::getPlaneDefocus(unsigned int aProjectionIndex, unsigned int aPlaneIndex)
{
	vector<float>& shiftedValues = newDefocusValues[numberOfPlanes-aPlaneIndex-1][aProjectionIndex];

	novaCTF::PlaneDefocus planeDefocus;
	planeDefocus.defocus1 = shiftedValues[0];
	planeDefocus.defocus2 = shiftedValues[1];
	planeDefocus.astigmatism = defocusFileValues[aProjectionIndex][2];
	planeDefocus.phaseShift = defocusFileValues[aProjectionIndex][3];

	return planeDefocus;
}

vector<vector<float>>& Defocus::getFileValues()
{
	return defocusFileValues;
}
