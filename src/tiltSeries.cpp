#include "tiltSeries.h"
#include "defocusFileFormats.h"
#include "projectionSet.h"
#include "warpXml.h"
#include "warpModel.h"
#include "imodLocalModel.h"
#include "exception.h"
#include <fstream>
#include <iostream>
#include <math.h>

using namespace std;

TiltSeries::TiltSeries(ParameterSetup& aParams, MRCStack& aStack)
{
	params = aParams;
	numberOfProjections = aStack.getNumberOfProjections();
	stackResolution = aStack.getResolution();
	xAxisTilt = 0.0f;
	beamDirection = 1.0f;
	particleDepthInverted = false;
	outputDepthMirrored = false;
	useLocalModel = false;

	// Pixel size of the MRC header (Angstroms) in nm
	MRCHeader header = aStack.getStackHeader();
	headerPixelSize = (header.mx > 0) ? header.cellDimX/(float)header.mx/10.0f : 0.0f;
}

TiltSeries::~TiltSeries()
{
}

void TiltSeries::read()
{
	if(params.InputMode()=="warp")
		readWarp();
	else
		readImod();
}

/* IMOD mode: tilt angles from TILTFILE, transforms from AlignmentFile (.xf), defocus from DefocusFile and dose from
 * DoseFile, each with one entry per projection of the input stack. All projections are used. The local alignments of
 * LOCALFILE, if given, form the local model.
 */
void TiltSeries::readImod()
{
	bool volumeFromInput[3];
	params.setupSampling(InputDefaults(),novaCTF::Vec2ui{stackResolution.x,stackResolution.y},headerPixelSize,volumeFromInput);

	loadTiltAngles();
	loadAlignment();
	readDefocusFile();
	loadDoses();
	loadZFactors();

	imageCenter.x = ((float)stackResolution.x - 1.0f)*0.5f;
	imageCenter.y = ((float)stackResolution.y - 1.0f)*0.5f;
	xAxisTilt = params.XAxisTilt();
	beamDirection = 1.0f;

	// Particle coordinates and the output are in the rotx frame: z counted from the other end of our z
	particleDepthInverted = true;

	for(unsigned int i=0; i<numberOfProjections; i++)
		tiltIndices.push_back(i);

	/* Rotation center of the previous backprojection (IMOD tilt), shifted by SHIFT (x and z, scaled to output voxels
	 * and fractional as in tilt) as the previous backprojection did
	 */
	novaCTF::Vec3ui volume = params.VolumeDimensions();
	novaCTF::Vec2f shift = params.ZShift();
	volumeCenter.x = (float)(volume.x/2) - 0.5f + shift.x;
	volumeCenter.y = ((float)params.AlignedImageDimensions().y - 1.0f)*0.5f;
	volumeCenter.z = (float)(volume.z/2) - 0.5f + shift.y;

	if(!params.LocalAlignmentFile().empty())
	{
		ImodLocalModel::Setup setup;
		setup.fileName = params.LocalAlignmentFile();
		setup.numberOfProjections = numberOfProjections;
		setup.tiltAngles = tiltAngles;
		setup.angleOffset = params.Offset().x;
		setup.xAxisTilt = xAxisTilt;
		setup.binning = params.UnbinnedPixelsPerVoxel();
		setup.unbinnedPixelSize = params.PixelSize()*10.0f;
		setup.useZFactors = !params.ZFactorFile().empty();
		setup.volumeCenter[0] = ((float)volume.x - 1.0f)*0.5f;
		setup.volumeCenter[1] = ((float)volume.y - 1.0f)*0.5f;
		setup.volumeCenter[2] = ((float)volume.z - 1.0f)*0.5f;

		imodLocalModel.reset(new ImodLocalModel(setup));
		useLocalModel = true;
	}
}

void TiltSeries::loadTiltAngles()
{
	ifstream infile;
	infile.open(params.TiltAnglesFilename().c_str());

	if (!infile.good())
	{
		throw ExceptionFileOpen(params.TiltAnglesFilename());
	}

	tiltAngles.resize(numberOfProjections);

	for(size_t i = 0; i<tiltAngles.size();i++)
	{
		infile >>tiltAngles[i];
	}

	infile.close();
}

/* Reads the IMOD .xf file with one line per projection: a11 a12 a21 a22 dx dy. The transform maps the raw image
 * to the aligned image (coordinates relative to the image centers, unbinned pixels). Without the file the raw
 * images are taken as aligned.
 */
void TiltSeries::loadAlignment()
{
	alignment.assign(numberOfProjections, std::vector<float>{1.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f});

	if(params.AlignmentFile().empty())
	{
		cout << "No AlignmentFile given: the input projections are taken as aligned." << endl;
		return;
	}

	ifstream infile;
	infile.open(params.AlignmentFile().c_str());

	if (!infile.good())
	{
		throw ExceptionFileOpen(params.AlignmentFile());
	}

	for(size_t i = 0; i<alignment.size();i++)
	{
		for(size_t j = 0; j<6; j++)
			infile >> alignment[i][j];

		if(infile.fail())
		{
			cout << "The alignment file " << params.AlignmentFile() << " contains fewer transforms than the number of projections (" << alignment.size() << ")!" << endl;
			exit(EXIT_FAILURE);
		}
	}

	infile.close();
}

// Without CTF correction the defocus is not needed
void TiltSeries::readDefocusFile()
{
	if(params.CtfCorrectionType()=="none")
	{
		defocusValues.assign(numberOfProjections, std::vector<float>{0.0f, 0.0f, 0.0f, 0.0f});
		return;
	}

	ProjectionSetIdentity allProjections;
	allProjections.init(numberOfProjections);

	defocusValues.resize(numberOfProjections);
	DefocusFileFormat* defFile=DefocusFileFormat::createFileFormat(params.DefocusFileFormat());
	defFile->read(params.DefocusFile(),allProjections);
	defFile->getValues(defocusValues,allProjections,"angstroms");
	delete defFile;
}

/* ZFACTORFILE of tilt: for each projection a pair of factors, the shifts in x and y of the projection per unit of z
 * (read as tilt reads them, independent of the line breaks). Without the file the factors are zero.
 */
void TiltSeries::loadZFactors()
{
	zFactors.assign(numberOfProjections, std::vector<float>{0.0f, 0.0f});

	if(params.ZFactorFile().empty())
		return;

	ifstream infile;
	infile.open(params.ZFactorFile().c_str());

	if (!infile.good())
	{
		throw ExceptionFileOpen(params.ZFactorFile());
	}

	for(unsigned int i=0; i<numberOfProjections; i++)
	{
		infile >> zFactors[i][0] >> zFactors[i][1];

		if(infile.fail())
		{
			cout << "The z factor file " << params.ZFactorFile() << " contains fewer values than two per projection (" << numberOfProjections << ")!" << endl;
			exit(EXIT_FAILURE);
		}
	}

	infile.close();
	cout << "Z-dependent shifts are applied with the factors from " << params.ZFactorFile() << endl;
}

// The dose file contains the accumulated dose (e/A^2) of all projections of the input stack in stack order
void TiltSeries::loadDoses()
{
	doses.assign(numberOfProjections,0.0f);

	if(params.DoseFile().empty())
	{
		cout << "No DoseFile given: the dose filter is not applied." << endl;
		return;
	}

	ifstream infile;
	infile.open(params.DoseFile().c_str());

	if (!infile.good())
	{
		throw ExceptionFileOpen(params.DoseFile());
	}

	for(unsigned int i=0; i<numberOfProjections; i++)
	{
		infile >> doses[i];

		if(infile.fail())
		{
			cout << "The dose file " << params.DoseFile() << " contains fewer values than the number of projections (" << numberOfProjections << ")!" << endl;
			exit(EXIT_FAILURE);
		}
	}

	infile.close();
}

/* Warp mode: everything comes from the tilt series XML. The input stack contains either all tilts of the XML or only
 * the used ones (as written by WarpTools ts_stack), in the order of the XML. The XML provides defaults for PixelSize,
 * Volt, Cs, AmplitudeContrast and the volume size; explicit parameters override them.
 *
 * Warp projects a point by Euler(0, angle + LevelAngleY, -AxisAngle) * RotateX(LevelAngleX), adds AxisOffsetX/Y (A) and
 * the image center, subtracts the movement grids and scales by the size rounding factors (GetPositionInAllTilts).
 * Without local grids this is the IMOD model with the .xf transform A = (S R)^-1 and d = -A S offset, where R is the
 * in-plane rotation by AxisAngle and S the size rounding (see WarpModel). MagnificationCorrection is not applied.
 */
void TiltSeries::readWarp()
{
	WarpTiltSeriesXml xml(params.WarpXml());

	bool magnificationIsIdentity = true;
	for(int r=0; r<2; r++)
		for(int c=0; c<2; c++)
			magnificationIsIdentity = magnificationIsIdentity && xml.getMagnificationCorrection(r,c)==(r==c ? 1.0f : 0.0f);

	if(!magnificationIsIdentity)
		cout << "WARNING: the MagnificationCorrection of the Warp XML is not the identity, it is not applied!" << endl;

	InputDefaults defaults;
	defaults.hasPixelSize = xml.hasPixelSize();
	defaults.pixelSize = xml.getPixelSize()/10.0f;
	defaults.hasVolt = xml.hasVoltage();
	defaults.volt = xml.getVoltage();
	defaults.hasCs = xml.hasCs();
	defaults.cs = xml.getCs();
	defaults.hasAmplitude = xml.hasAmplitude();
	defaults.amplitude = xml.getAmplitude();
	defaults.imageDimensions[0] = xml.getImageDimensionX();
	defaults.imageDimensions[1] = xml.getImageDimensionY();
	for(int i=0; i<3; i++)
		defaults.volumeDimensions[i] = xml.getVolumeDimension(i);

	params.setInputDefaults(defaults);

	bool volumeFromInput[3];
	params.setupSampling(defaults,novaCTF::Vec2ui{stackResolution.x,stackResolution.y},headerPixelSize,volumeFromInput);

	unsigned int numberOfTilts = xml.getNumberOfTilts();
	std::vector<bool>& useTilt = xml.getUseTilt();

	unsigned int numberOfUsedTilts = 0;
	for(unsigned int t=0; t<numberOfTilts; t++)
		numberOfUsedTilts += useTilt[t] ? 1 : 0;

	// Tilt of the XML for each section of the stack
	if(numberOfProjections==numberOfTilts)
	{
		for(unsigned int t=0; t<numberOfTilts; t++)
		{
			tiltIndices.push_back(t);
			if(!useTilt[t])
				excludedProjections.insert(t);
		}
	}
	else if(numberOfProjections==numberOfUsedTilts)
	{
		for(unsigned int t=0; t<numberOfTilts; t++)
			if(useTilt[t])
				tiltIndices.push_back(t);
	}
	else
	{
		cout << "The input stack has " << numberOfProjections << " projections, the Warp XML has " << numberOfTilts << " tilts (" << numberOfUsedTilts << " used)!" << endl;
		exit(EXIT_FAILURE);
	}

	// A stack binned or rescaled after the alignment (e.g. ts_stack --angpix) has the stack pixel size (setupSampling)
	float pixelSize = params.StackPixelSize()*10.0f;							// Angstroms
	float reconstructionPixelSize = params.ReconstructionPixelSize()*10.0f;	// Angstroms
	float unbinnedPixelSize = params.PixelSize()*10.0f;						// Angstroms
	novaCTF::Vec3ui volume = params.VolumeDimensions();
	novaCTF::Vec2ui aligned = params.AlignedImageDimensions();

	/* Voxel i of an axis whose size comes from the XML is at i * pixel size in Warp's volume coordinates (as in
	 * ReconstructFull); a volume of another size is centered on Warp's volume center.
	 */
	float volumeSizes[3] = {(float)volume.x, (float)volume.y, (float)volume.z};
	float centerVoxel[3];
	for(int i=0; i<3; i++)
	{
		float physical = xml.getVolumeDimension(i) > 0.0f ? xml.getVolumeDimension(i) : volumeSizes[i]*reconstructionPixelSize;
		centerVoxel[i] = volumeFromInput[i] ? physical*0.5f/reconstructionPixelSize : volumeSizes[i]*0.5f;
	}

	volumeCenter = novaCTF::Vec3f(centerVoxel[0],centerVoxel[1],centerVoxel[2]);

	WarpModel::Setup setup;
	setup.tiltOfSection = tiltIndices;
	setup.stackPixelSize = pixelSize;
	setup.reconstructionPixelSize = reconstructionPixelSize;
	setup.centerVoxel = volumeCenter;
	setup.referenceVoxel = novaCTF::Vec3f((volumeSizes[0] - 1.0f)*0.5f,(volumeSizes[1] - 1.0f)*0.5f,(volumeSizes[2] - 1.0f)*0.5f);
	setup.axisOffset = params.Offset().y;
	setup.angleOffset = params.Offset().x;
	setup.alignedWidth = (float)aligned.x;
	setup.alignedHeight = (float)aligned.y;
	setup.stackWidth = stackResolution.x;
	setup.stackHeight = stackResolution.y;
	for(int i=0; i<3; i++)
		setup.defaultVolumeDimensions[i] = volumeSizes[i]*reconstructionPixelSize;

	warpModel.reset(new WarpModel(xml,setup));
	useLocalModel = warpModel->hasLocalGrids();

	if(params.DoseWeighting()=="warp" && warpModel->locationDoseGridsVary())
		cout << "WARNING: GridLocationWeights or GridLocationBfacs vary in x/y, they are evaluated at the center of each chunk!" << endl;

	float sx = warpModel->getSizeRoundingX();
	float sy = warpModel->getSizeRoundingY();

	tiltAngles.resize(numberOfProjections);
	alignment.resize(numberOfProjections);
	defocusValues.resize(numberOfProjections);
	doses.resize(numberOfProjections);
	zFactors.assign(numberOfProjections, std::vector<float>{0.0f, 0.0f});

	for(unsigned int i=0; i<numberOfProjections; i++)
	{
		unsigned int t = tiltIndices[i];

		tiltAngles[i] = xml.getAngles()[t] + xml.getLevelAngleY();

		// S * R, with R the in-plane rotation Euler(0, 0, -AxisAngle) applied to the aligned position
		float axisAngle = xml.getAxisAngles()[t]/180.f*M_PI;
		float r11 = cos(axisAngle);
		float r12 = -sin(axisAngle);
		float r21 = sin(axisAngle);
		float r22 = cos(axisAngle);

		float b11 = sx*r11;
		float b12 = sx*r12;
		float b21 = sy*r21;
		float b22 = sy*r22;

		float determinant = b11*b22 - b12*b21;
		float a11 = b22/determinant;
		float a12 = -b12/determinant;
		float a21 = -b21/determinant;
		float a22 = b11/determinant;

		float offsetX = sx*xml.getAxisOffsetsX()[t]/unbinnedPixelSize;
		float offsetY = sy*xml.getAxisOffsetsY()[t]/unbinnedPixelSize;
		alignment[i] = {a11, a12, a21, a22, -(a11*offsetX + a12*offsetY), -(a21*offsetX + a22*offsetY)};

		// The defocus of the tilt is the one at the center of the reconstructed volume (GridCTF plus the depth)
		float defocus = warpModel->getReferenceDefocus(i);
		float defocusDelta = xml.getDefocusDelta()[t]*1.0e4f;
		defocusValues[i] = {defocus + 0.5f*defocusDelta, defocus - 0.5f*defocusDelta, xml.getDefocusAngle()[t], xml.getPhaseShift()[t]*(float)M_PI};

		doses[i] = xml.getDose()[t];
	}

	imageCenter = warpModel->getImageCenter();
	xAxisTilt = xml.getLevelAngleX();
	beamDirection = xml.getAreAnglesInverted() ? -1.0f : 1.0f;

	// Voxel z of the volume is z of Warp's volume; FlipHandedness mirrors the output along z
	particleDepthInverted = false;
	outputDepthMirrored = params.FlipHandedness()==1;
	if(outputDepthMirrored)
		cout << "The output is mirrored along z (FlipHandedness 1)." << endl;

	cout << "Warp XML: " << numberOfTilts << " tilts, " << numberOfUsedTilts << " used." << endl;
	cout << "Warp model: " << (useLocalModel ? "local (grids)" : "global") << endl;

	std::vector<WarpTiltSeriesXml::GridInfo>& grids = xml.getGrids();
	for(size_t i=0; i<grids.size(); i++)
	{
		cout << "Warp XML grid " << grids[i].name << ": " << grids[i].width << " x " << grids[i].height << " x " << grids[i].depth;
		if(grids[i].duration > 0)
			cout << " x " << grids[i].duration;
		cout << endl;
	}
}

ParameterSetup& TiltSeries::getParameters()
{
	return params;
}

std::vector<unsigned int>& TiltSeries::getTiltIndices()
{
	return tiltIndices;
}

novaCTF::Vec3f TiltSeries::getVolumeCenter()
{
	return volumeCenter;
}

const LocalModel* TiltSeries::getLocalModel()
{
	if(!useLocalModel)
		return nullptr;

	if(imodLocalModel)
		return imodLocalModel.get();

	return warpModel.get();
}

bool TiltSeries::hasDoseWeights()
{
	return warpModel!=nullptr;
}

TiltSeries::DoseWeights TiltSeries::getDoseWeights(unsigned int projIndex, float x, float y)
{
	WarpModel::DoseWeights warpWeights = warpModel->doseWeights(projIndex,x,y);

	DoseWeights weights;
	weights.scale = warpWeights.scale;
	weights.bfactor = warpWeights.bfactor;
	weights.bfactorDelta = warpWeights.bfactorDelta;
	weights.bfactorAngle = warpWeights.bfactorAngle;

	return weights;
}

unsigned int TiltSeries::getNumberOfProjections()
{
	return numberOfProjections;
}

std::vector<float>& TiltSeries::getTiltAngles()
{
	return tiltAngles;
}

std::vector<std::vector<float>>& TiltSeries::getAlignment()
{
	return alignment;
}

std::vector<std::vector<float>>& TiltSeries::getDefocusValues()
{
	return defocusValues;
}

std::vector<float>& TiltSeries::getDoses()
{
	return doses;
}

std::vector<std::vector<float>>& TiltSeries::getZFactors()
{
	return zFactors;
}

std::set<unsigned int> TiltSeries::getExcludedProjections()
{
	return excludedProjections;
}

novaCTF::Vec2f TiltSeries::getImageCenter()
{
	return imageCenter;
}

float TiltSeries::getXAxisTilt()
{
	return xAxisTilt;
}

float TiltSeries::getBeamDirection()
{
	return beamDirection;
}

bool TiltSeries::isParticleDepthInverted()
{
	return particleDepthInverted;
}

bool TiltSeries::isOutputDepthMirrored()
{
	return outputDepthMirrored;
}

bool TiltSeries::isOutputDepthInverted()
{
	return particleDepthInverted!=outputDepthMirrored;
}

int TiltSeries::depthIndex(int z, int thickness, bool inverted)
{
	return inverted ? thickness - 1 - z : z;
}
