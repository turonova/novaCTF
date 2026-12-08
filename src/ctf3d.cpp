#include "ctf3d.h"
#include "common.h"
#include "volumeIO.h"
#include "exception.h"
#include <math.h>
#include <algorithm>
#include <float.h>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string.h>
#include <omp.h>

using namespace novaCTF;
using namespace std;

// Smallest size larger than or equal to minimumSize with no prime factors other than 2, 3, 5 and 7
static int fftSize(int minimumSize)
{
	for(int size = max(minimumSize,1); ; size++)
	{
		int remainder = size;
		for(int factor : {2, 3, 5, 7})
		{
			while(remainder%factor==0)
				remainder/=factor;
		}

		if(remainder==1)
			return size;
	}
}

static MRCStack* openHalfStack(string fileName, Vec3ui resolution)
{
	MRCStack* stack = new MRCStack(fileName,false,false,true);
	Vec3ui halfResolution = stack->getResolution();

	if(halfResolution.x!=resolution.x || halfResolution.y!=resolution.y || halfResolution.z!=resolution.z)
	{
		cout << "The stack " << fileName << " does not have the size of InputProjections!" << endl;
		exit(EXIT_FAILURE);
	}

	return stack;
}

size_t CTF3d::Box::voxels() const
{
	return (size_t)width*height*depth;
}

CTF3d::CTF3d(ParameterSetup& aParams)
{
	params=aParams;

	inputStack = new MRCStack(params.InputStackName(),false,false,true);

	tiltSeries = new TiltSeries(params,*inputStack);
	tiltSeries->read();

	// The input completes the parameters that were not given explicitly (Warp XML)
	params = tiltSeries->getParameters();

	inputStackEven = nullptr;
	inputStackOdd = nullptr;
	if(params.DenoisingHalves()=="frames")
	{
		inputStackEven = openHalfStack(params.InputStackNameEven(),inputStack->getResolution());
		inputStackOdd = openHalfStack(params.InputStackNameOdd(),inputStack->getResolution());
	}

	projSet = new ProjectionSetIdentity();
	projSet->init(inputStack->getNumberOfProjections(),tiltSeries->getExcludedProjections());

	microscopeGeometry = new Geometry(*inputStack,params,*tiltSeries);
	defocus = new Defocus(params,*microscopeGeometry,*tiltSeries);
	ctfCorrection = nullptr;
	filter = nullptr;
	localModel = tiltSeries->getLocalModel();
}

CTF3d::~CTF3d()
{
	delete filter;
	delete ctfCorrection;
	delete defocus;
	delete microscopeGeometry;
	delete projSet;
	delete tiltSeries;
	delete inputStackOdd;
	delete inputStackEven;
	delete inputStack;
}

void CTF3d::run()
{
	defocus->run();
	ctfCorrection = new CTFCorrection(params,defocus->getFileValues());

	initVariables();
	loadDoses();
	initViews();
	initLattice();

	if(!params.ParticleFile().empty())
	{
		reconstructSubtomograms();
		return;
	}

	setChunkSize();

	vector<Pass> passes = createPasses();
	for(size_t i=0; i<passes.size(); i++)
		reconstruct(passes[i]);
}

void CTF3d::initVariables()
{
	volumeDimensions = params.VolumeDimensions();
	projRes = inputStack->getResolution();

	if(volumeDimensions.x==0 || volumeDimensions.y==0 || volumeDimensions.z==0 || params.AlignedImageDimensions().x==0)
	{
		cout << "The size of the volume has to be specified (FULLIMAGE and THICKNESS)!" << endl;
		exit(EXIT_FAILURE);
	}

	// The stack pixel size and ReconstructionPixelSize are given in nm
	pixelSize = params.StackPixelSize()*10.0f;
	reconstructionPixelSize = params.ReconstructionPixelSize()*10.0f;
	rawPixelsPerReconstructionPixel = reconstructionPixelSize/pixelSize;
	nyquistFrequency = 0.5f/reconstructionPixelSize;

	for(ProjectionSet::iterator it=projSet->begin(); it!=projSet->end(); it++)
		listOfIndices.push_back(it.second());

	nviews=listOfIndices.size();

	if(nviews==0)
	{
		cout << "No projections left to reconstruct!" << endl;
		exit(EXIT_FAILURE);
	}

	cout << "Number of projections used: " << nviews << " (out of " << projRes.z << ")" << endl;
}

// Accumulated dose (e/A^2) of all projections from the input
void CTF3d::loadDoses()
{
	doses = tiltSeries->getDoses();
	doseVoltageScale = 1.0f;

	bool useDose = false;
	for(unsigned int i=0; i<nviews; i++)
		useDose = useDose || (doses[listOfIndices[i]]!=0.0f);

	if(!useDose || params.DoseWeighting()!="gg")
		return;

	// Critical exposure of Grant & Grigorieff (2015) was measured at 300 kV and is scaled by 0.8 for 200 kV
	if(params.Evk()==300.0f)
		doseVoltageScale = 1.0f;
	else if(params.Evk()==200.0f)
		doseVoltageScale = 0.8f;
	else
	{
		cout << "The dose filter is available only for 200 kV and 300 kV (Volt)!" << endl;
		exit(EXIT_FAILURE);
	}
}

void CTF3d::initViews()
{
	vector<float> anglesInDegrees;

	float centerX = ((float)volumeDimensions.x - 1.0f)*0.5f;
	float centerY = ((float)volumeDimensions.y - 1.0f)*0.5f;
	float centerZ = ((float)volumeDimensions.z - 1.0f)*0.5f;

	for(unsigned int i=0; i < nviews; i++)
	{
		anglesInDegrees.push_back(microscopeGeometry->getAngleInDegrees(listOfIndices[i]) + params.Offset().x);
		models.push_back(microscopeGeometry->tiltModel(listOfIndices[i]));
		beamCenters.push_back(projectPoint(models[i],centerX,centerY,centerZ).w);
	}

	filter = new FilterProjections(params,anglesInDegrees,params.AlignedImageDimensions().x);

	vector<float>& radialFilter = filter->getRadialFilter();
	backendSetup.radialTables.resize(radialFilter.size()/2);

	for(size_t i=0; i<backendSetup.radialTables.size(); i++)
	{
		backendSetup.radialTables[i].re = radialFilter[2*i];
		backendSetup.radialTables[i].im = radialFilter[2*i+1];
	}

	PipelineConstants& constants = backendSetup.constants;
	constants.grid = microscopeGeometry->planeGrid(defocus->getNumberOfPlanes(),params.VolumeThicknessType());
	constants.ctf = ctfCorrection->getParameters();
	constants.doseWeighting = (params.DoseWeighting()=="warp") ? DOSE_WEIGHTING_WARP : DOSE_WEIGHTING_GG;
	constants.doseVoltageScale = doseVoltageScale;
	constants.radialTableLength = filter->tableLength();
	constants.radialReferenceLength = (float)filter->referenceLength();
	constants.scale = params.Scaling()/nviews;
	constants.addition = params.ScalingOffset()*nviews;
	constants.volumeWidth = volumeDimensions.x;
	constants.volumeThickness = volumeDimensions.z;

	backendSetup.gpuBlockSize = params.GPUBlockSize();
}

/* The local model is evaluated exactly on a lattice of volume points every LocalModelSpacing voxels, covering the
 * volume. Only the bounds of the node values of each view and layer of the lattice along y are kept here, for the
 * footprints of slabs; the nodes themselves are evaluated for each box and view (evaluateLattice).
 */
void CTF3d::initLattice()
{
	latticeSpacing = 0;
	latticeWidth = 0;
	latticeLayers = 0;
	latticeDepth = 0;

	if(localModel==nullptr)
		return;

	latticeSpacing = params.LocalModelSpacing();
	latticeWidth = (volumeDimensions.x - 1)/latticeSpacing + 2;
	latticeLayers = (volumeDimensions.y - 1)/latticeSpacing + 2;
	latticeDepth = (volumeDimensions.z - 1)/latticeSpacing + 2;

	cout << "Local model evaluated on a lattice of " << (size_t)latticeWidth << " x " << (size_t)latticeLayers << " x " << (size_t)latticeDepth << " nodes for each view" << endl;

	// Subtomograms take their bounds from their own nodes
	if(!params.ParticleFile().empty())
		return;

	layerBounds.resize((size_t)nviews*latticeLayers*6);

	#pragma omp parallel for collapse(2) schedule(dynamic)
	for(int view = 0; view < (int)nviews; view++)
	{
		for(int layer = 0; layer < latticeLayers; layer++)
		{
			float* bounds = &layerBounds[((size_t)view*latticeLayers + layer)*6];
			bounds[0] = FLT_MAX;
			bounds[1] = -FLT_MAX;
			bounds[2] = FLT_MAX;
			bounds[3] = -FLT_MAX;
			bounds[4] = FLT_MAX;
			bounds[5] = -FLT_MAX;

			for(int z = 0; z < latticeDepth; z++)
			{
				for(int x = 0; x < latticeWidth; x++)
				{
					LatticeValue value = localModel->evaluate(listOfIndices[view],models[view],(float)(x*latticeSpacing),(float)(layer*latticeSpacing),(float)(z*latticeSpacing));

					bounds[0] = min(bounds[0],value.u);
					bounds[1] = max(bounds[1],value.u);
					bounds[2] = min(bounds[2],value.v);
					bounds[3] = max(bounds[3],value.v);
					bounds[4] = min(bounds[4],value.w);
					bounds[5] = max(bounds[5],value.w);
				}
			}
		}
	}
}

/* The full volume, and the denoising halves: by tilts (even and odd tilt index of the series, named as in Warp: the
 * odd half has the tilts with even index) or by frames (stacks of the even and odd frames).
 */
vector<CTF3d::Pass> CTF3d::createPasses()
{
	vector<Pass> passes;

	Pass full;
	full.outputFilename = params.OutputFilename();
	full.stack = inputStack;
	for(unsigned int i=0; i<nviews; i++)
		full.views.push_back(i);
	passes.push_back(full);

	if(params.DenoisingHalves()=="tilts")
	{
		Pass even;
		even.outputFilename = halfFilename(params.OutputFilename(),"_even");
		even.stack = inputStack;

		Pass odd;
		odd.outputFilename = halfFilename(params.OutputFilename(),"_odd");
		odd.stack = inputStack;

		vector<unsigned int>& tiltIndices = tiltSeries->getTiltIndices();
		for(unsigned int i=0; i<nviews; i++)
		{
			if(tiltIndices[listOfIndices[i]]%2==0)
				odd.views.push_back(i);
			else
				even.views.push_back(i);
		}

		passes.push_back(even);
		passes.push_back(odd);
	}
	else if(params.DenoisingHalves()=="frames")
	{
		Pass even = full;
		even.outputFilename = halfFilename(params.OutputFilename(),"_even");
		even.stack = inputStackEven;

		Pass odd = full;
		odd.outputFilename = halfFilename(params.OutputFilename(),"_odd");
		odd.stack = inputStackOdd;

		passes.push_back(even);
		passes.push_back(odd);
	}

	return passes;
}

// The suffix is inserted before the extension of the file name
string CTF3d::halfFilename(string filename, string suffix)
{
	size_t dot = filename.find_last_of('.');
	size_t slash = filename.find_last_of('/');

	if(dot==string::npos || (slash!=string::npos && dot < slash))
		return filename + suffix;

	return filename.substr(0,dot) + suffix + filename.substr(dot);
}

void CTF3d::reconstruct(Pass& pass)
{
	if(pass.views.empty())
	{
		cout << "No projections for " << pass.outputFilename << "!" << endl;
		exit(EXIT_FAILURE);
	}

	cout << "Reconstructing " << pass.outputFilename << " from " << pass.views.size() << " projections." << endl;

	computeEdgeFill(pass);

	backendSetup.constants.scale = params.Scaling()/pass.views.size();
	backendSetup.constants.addition = params.ScalingOffset()*pass.views.size();

	globalMin = FLT_MAX;
	globalMax = -FLT_MAX;
	globalMean= 0.0;

	// IMOD mode: the header as trimvol -rx writes it; Warp mode: a plain xyz header as WarpTools writes it
	bool imodRotation = params.InputMode()=="imod";
	string label = imodRotation ? "novaCTF: reconstructed, written as xyz (rotx)"
		: (tiltSeries->isOutputDepthMirrored() ? "novaCTF: reconstructed, written as xyz (Warp, flip z)" : "novaCTF: reconstructed, written as xyz (Warp)");

	VolumeIO::writeHeader(params.InputStackName(),pass.outputFilename,volumeDimensions,params.OutputMode(),imodRotation,label,reconstructionPixelSize);

	backproject(pass);

	VolumeIO::convertVolumeValues(pass.outputFilename, globalMin, globalMax,(float)(globalMean/((double)volumeDimensions.z*volumeDimensions.y*volumeDimensions.x)),params.OutputMode());
}

// Region of a projection: from the input stack in host memory if it was loaded, otherwise from the file
void CTF3d::readRegion(MRCStack* stack, unsigned int projIndex, int x, int y, int width, int height, float* region)
{
	if(stack==inputStack && !stackData.empty())
	{
		const float* projection = &stackData[(size_t)projIndex*projRes.x*projRes.y];
		for(int row = 0; row < height; row++)
			memcpy(region + (size_t)row*width, projection + (size_t)(y + row)*projRes.x + x, (size_t)width*sizeof(float));
		return;
	}

	stack->readRegion(region,projIndex,x,y,width,height);
}

/* The computed edge fill is, as before, the mean of the projections corrected for the first defocus plane and filtered:
 * the Fourier step is run on each full projection of the pass for plane 0, and the means over the samples that map
 * inside the aligned image are averaged.
 */
void CTF3d::computeEdgeFill(Pass& pass)
{
	if(params.UseInputEdgeFill())
	{
		edgeFill=params.EdgeFill();
		cout << "Using input mean value: " << edgeFill << endl;
		return;
	}

	edgeFill = 0.0f;

	BackendSetup projectionSetup = backendSetup;
	projectionSetup.sizes = BufferSizes();

	vector<ViewJob> jobs;
	for(size_t i=0; i < pass.views.size(); i++)
	{
		jobs.push_back(createProjectionJob(pass.views[i]));
		addBufferSizes(projectionSetup.sizes,jobs.back());
	}

	std::unique_ptr<ProcessingBackend> backend = createBackend(projectionSetup);

	vector<float> projection((size_t)projRes.x*projRes.y);
	double sum = 0.0;

	for(size_t i=0; i < pass.views.size(); i++)
	{
		unsigned int projIndex = listOfIndices[pass.views[i]];
		readRegion(pass.stack,projIndex,0,0,projRes.x,projRes.y,projection.data());
		PlaneDefocus planeDefocus = defocus->getPlaneDefocus(projIndex,0);
		sum += backend->planeMean(jobs[i],projection.data(),&planeDefocus);
	}

	edgeFill = (float)(sum/pass.views.size());
	cout << "Using computed mean value: " << edgeFill << endl;
}

// Values of a job that do not depend on the region (no dose weighting of Warp, no lattice, no box)
ViewJob CTF3d::createJob(unsigned int viewIndex)
{
	ViewJob job;
	unsigned int projIndex = listOfIndices[viewIndex];

	job.model = models[viewIndex];
	job.viewIndex = viewIndex;
	job.imageWidth = projRes.x;
	job.imageHeight = projRes.y;
	job.beamCenter = beamCenters[viewIndex];
	job.pixelSize = pixelSize;
	job.dose = doses[projIndex];
	job.edgeFill = edgeFill;
	job.doseScale = 1.0f;
	job.bfactor = 0.0f;
	job.bfactorDelta = 0.0f;
	job.bfactorAngle = 0.0f;
	job.latticeSpacing = 0.0f;
	job.latticeWidth = 0;
	job.latticeLayers = 0;
	job.latticeDepth = 0;
	job.latticeFirstX = 0;
	job.latticeFirstLayer = 0;
	job.latticeFirstZ = 0;
	job.boxX = 0;
	job.boxY = 0;
	job.boxZ = 0;
	job.boxWidth = 0;
	job.boxHeight = 0;
	job.boxDepth = 0;
	job.boxOffset = 0;

	return job;
}

// Warp dose weighting at the voxel (x, y)
static void setDoseWeights(ViewJob& job, TiltSeries& tiltSeries, unsigned int projIndex, float x, float y)
{
	TiltSeries::DoseWeights weights = tiltSeries.getDoseWeights(projIndex,x,y);
	job.doseScale = weights.scale;
	job.bfactor = weights.bfactor;
	job.bfactorDelta = weights.bfactorDelta;
	job.bfactorAngle = weights.bfactorAngle;
}

// Sets the region x0 ... x1, y0 ... y1 of the raw image and its FFT sizes (empty region if x1 < x0 or y1 < y0)
void CTF3d::setRegion(ViewJob& job, int x0, int y0, int x1, int y1)
{
	if(x1 < x0 || y1 < y0)
	{
		job.regionX = 0;
		job.regionY = 0;
		job.regionWidth = 0;
		job.regionHeight = 0;
		job.padWidth = 0;
		job.padHeight = 0;
		job.cropWidth = 0;
		job.cropHeight = 0;
		job.cropScaleX = 0.0f;
		job.cropScaleY = 0.0f;
		job.firstPlane = 0;
		job.planeCount = 0;
		return;
	}

	job.regionX = x0;
	job.regionY = y0;
	job.regionWidth = x1 - x0 + 1;
	job.regionHeight = y1 - y0 + 1;

	// FFT sizes: existing edge padding of the region, then Fourier cropping to the reconstruction pixel size
	job.cropWidth = fftSize((int)ceil((job.regionWidth + FilterProjections::padding(job.regionWidth))/rawPixelsPerReconstructionPixel));
	job.cropHeight = fftSize((int)ceil((job.regionHeight + FilterProjections::padding(job.regionHeight))/rawPixelsPerReconstructionPixel));
	job.padWidth = (int)ceil(job.cropWidth*rawPixelsPerReconstructionPixel);
	job.padHeight = (int)ceil(job.cropHeight*rawPixelsPerReconstructionPixel);
	job.cropScaleX = (float)job.cropWidth/(float)job.padWidth;
	job.cropScaleY = (float)job.cropHeight/(float)job.padHeight;
}

// The full projection with the first defocus plane (for the edge fill)
ViewJob CTF3d::createProjectionJob(unsigned int viewIndex)
{
	ViewJob job = createJob(viewIndex);

	if(backendSetup.constants.doseWeighting==DOSE_WEIGHTING_WARP)
		setDoseWeights(job,*tiltSeries,listOfIndices[viewIndex],((float)volumeDimensions.x - 1.0f)*0.5f,((float)volumeDimensions.y - 1.0f)*0.5f);

	setRegion(job,0,0,projRes.x - 1,projRes.y - 1);
	job.firstPlane = 0;
	job.planeCount = 1;

	return job;
}

CTF3d::Box CTF3d::slab(int firstRow, int rows)
{
	Box box;
	box.x = 0;
	box.y = firstRow;
	box.z = 0;
	box.width = volumeDimensions.x;
	box.height = rows;
	box.depth = volumeDimensions.z;

	return box;
}

/* Bounds (min/max of u, v and w) of the lattice nodes of the job: from the bounds of the layers if the job covers whole
 * layers (slabs), otherwise from its nodes
 */
void CTF3d::latticeBounds(unsigned int viewIndex, const ViewJob& job, float bounds[6])
{
	bounds[0] = FLT_MAX;
	bounds[1] = -FLT_MAX;
	bounds[2] = FLT_MAX;
	bounds[3] = -FLT_MAX;
	bounds[4] = FLT_MAX;
	bounds[5] = -FLT_MAX;

	if(!layerBounds.empty() && job.latticeFirstX==0 && job.latticeWidth==latticeWidth && job.latticeFirstZ==0 && job.latticeDepth==latticeDepth)
	{
		for(int layer = job.latticeFirstLayer; layer < job.latticeFirstLayer + job.latticeLayers; layer++)
		{
			const float* layerValues = &layerBounds[((size_t)viewIndex*latticeLayers + layer)*6];
			for(int i = 0; i < 6; i += 2)
			{
				bounds[i] = min(bounds[i],layerValues[i]);
				bounds[i + 1] = max(bounds[i + 1],layerValues[i + 1]);
			}
		}
		return;
	}

	for(int layer = 0; layer < job.latticeLayers; layer++)
	{
		for(int z = 0; z < job.latticeDepth; z++)
		{
			for(int x = 0; x < job.latticeWidth; x++)
			{
				LatticeValue value = localModel->evaluate(listOfIndices[viewIndex],models[viewIndex],(float)((job.latticeFirstX + x)*latticeSpacing),
														  (float)((job.latticeFirstLayer + layer)*latticeSpacing),(float)((job.latticeFirstZ + z)*latticeSpacing));

				bounds[0] = min(bounds[0],value.u);
				bounds[1] = max(bounds[1],value.u);
				bounds[2] = min(bounds[2],value.v);
				bounds[3] = max(bounds[3],value.v);
				bounds[4] = min(bounds[4],value.w);
				bounds[5] = max(bounds[5],value.w);
			}
		}
	}
}

/* Region of the raw image, FFT sizes and defocus planes for one view of a box of the volume (a slab of slices or the
 * box of a subtomogram), stored at boxOffset in the chunk. The footprint of the box comes from the nodes of the model
 * lattice that the box uses, or from the corners of the box for the model evaluated per voxel.
 */
ViewJob CTF3d::createViewJob(unsigned int viewIndex, const Box& box, size_t boxOffset)
{
	ViewJob job = createJob(viewIndex);
	unsigned int projIndex = listOfIndices[viewIndex];

	job.boxX = box.x;
	job.boxY = box.y;
	job.boxZ = box.z;
	job.boxWidth = box.width;
	job.boxHeight = box.height;
	job.boxDepth = box.depth;
	job.boxOffset = boxOffset;

	// Location dose weights at the center of the box (for slabs the center of the slab in x)
	if(backendSetup.constants.doseWeighting==DOSE_WEIGHTING_WARP)
		setDoseWeights(job,*tiltSeries,projIndex,box.x + (box.width - 1)*0.5f,box.y + (box.height - 1)*0.5f);

	float uMin = FLT_MAX;
	float uMax = -FLT_MAX;
	float vMin = FLT_MAX;
	float vMax = -FLT_MAX;
	float wMin = FLT_MAX;
	float wMax = -FLT_MAX;

	if(latticeSpacing > 0)
	{
		// Lattice nodes around the box; the lattice values are relative to the volume center along the beam
		job.beamCenter = 0.0f;
		job.latticeSpacing = (float)latticeSpacing;
		job.latticeFirstX = box.x/latticeSpacing;
		job.latticeFirstLayer = box.y/latticeSpacing;
		job.latticeFirstZ = box.z/latticeSpacing;
		job.latticeWidth = (box.x + box.width - 1)/latticeSpacing + 2 - job.latticeFirstX;
		job.latticeLayers = (box.y + box.height - 1)/latticeSpacing + 2 - job.latticeFirstLayer;
		job.latticeDepth = (box.z + box.depth - 1)/latticeSpacing + 2 - job.latticeFirstZ;

		float bounds[6];
		latticeBounds(viewIndex,job,bounds);
		uMin = bounds[0];
		uMax = bounds[1];
		vMin = bounds[2];
		vMax = bounds[3];
		wMin = bounds[4];
		wMax = bounds[5];
	}
	else
	{
		// Bounding box of the box in the raw image and its extent along the beam, given by its corners
		for(int corner = 0; corner < 8; corner++)
		{
			float x = (corner & 1) ? (float)(box.x + box.width - 1) : (float)box.x;
			float y = (corner & 2) ? (float)(box.y + box.height - 1) : (float)box.y;
			float z = (corner & 4) ? (float)(box.z + box.depth - 1) : (float)box.z;

			ProjectedPoint point = projectPoint(job.model,x,y,z);

			uMin = min(uMin,point.u);
			uMax = max(uMax,point.u);
			vMin = min(vMin,point.v);
			vMax = max(vMax,point.v);
			wMin = min(wMin,point.w);
			wMax = max(wMax,point.w);
		}
	}

	// Defocus planes covered by the box, the plane index decreases towards the source
	const PlaneGrid& grid = backendSetup.constants.grid;
	int firstPlane = planeIndex(grid,job.beamCenter - wMax);
	int lastPlane = planeIndex(grid,job.beamCenter - wMin);

	// CTF delocalization (raw pixels) at the Nyquist frequency of the reconstruction for the largest defocus of the box
	float maxDefocus = 0.0f;
	for(int plane = firstPlane; plane <= lastPlane; plane++)
	{
		PlaneDefocus planeDefocus = defocus->getPlaneDefocus(projIndex,plane);
		maxDefocus = max(maxDefocus,max(fabs(planeDefocus.defocus1),fabs(planeDefocus.defocus2)));
	}

	float delocalization = backendSetup.constants.ctf.lambda*maxDefocus*nyquistFrequency/pixelSize;

	// The region also covers the neighbours needed for the interpolation in the cropped image
	int margin = (int)ceil(delocalization + rawPixelsPerReconstructionPixel);

	int x0 = max(0,(int)floor(uMin) - margin);
	int y0 = max(0,(int)floor(vMin) - margin);
	int x1 = min((int)projRes.x - 1,(int)ceil(uMax) + margin);
	int y1 = min((int)projRes.y - 1,(int)ceil(vMax) + margin);

	// An empty region means that the box projects outside of the raw image, all its voxels get the edge fill
	setRegion(job,x0,y0,x1,y1);

	if(job.regionWidth > 0)
	{
		job.firstPlane = firstPlane;
		job.planeCount = lastPlane - firstPlane + 1;
	}

	return job;
}

/* Lattice nodes of the job (LATTICE_VALUES per node, x fastest, then z, then the layers), evaluated exactly by the
 * local model. Returns nullptr if the job does not use the lattice.
 */
const float* CTF3d::evaluateLattice(ViewJob& job, vector<float>& values)
{
	if(job.latticeSpacing <= 0.0f)
		return nullptr;

	unsigned int projIndex = listOfIndices[job.viewIndex];
	const TiltModel& model = models[job.viewIndex];

	#pragma omp parallel for collapse(2) schedule(dynamic)
	for(int layer = 0; layer < job.latticeLayers; layer++)
	{
		for(int z = 0; z < job.latticeDepth; z++)
		{
			for(int x = 0; x < job.latticeWidth; x++)
			{
				LatticeValue value = localModel->evaluate(projIndex,model,(float)((job.latticeFirstX + x)*latticeSpacing),(float)((job.latticeFirstLayer + layer)*latticeSpacing),
														  (float)((job.latticeFirstZ + z)*latticeSpacing));

				float* node = &values[(((size_t)layer*job.latticeDepth + z)*job.latticeWidth + x)*LATTICE_VALUES];
				node[0] = value.u;
				node[1] = value.v;
				node[2] = value.w;
				node[3] = value.uAligned;
				node[4] = value.vAligned;
			}
		}
	}

	return values.data();
}

void CTF3d::addBufferSizes(BufferSizes& sizes, ViewJob& job)
{
	size_t croppedComplexSize = (size_t)(job.cropWidth/2 + 1)*job.cropHeight;

	sizes.region = max(sizes.region,(size_t)job.regionWidth*job.regionHeight);
	sizes.padded = max(sizes.padded,(size_t)job.padWidth*job.padHeight);
	sizes.spectrum = max(sizes.spectrum,(size_t)(job.padWidth/2 + 1)*job.padHeight);
	sizes.base = max(sizes.base,croppedComplexSize);
	sizes.planeSpectra = max(sizes.planeSpectra,croppedComplexSize*job.planeCount);
	sizes.planes = max(sizes.planes,(size_t)job.cropWidth*job.cropHeight*job.planeCount);
	sizes.lattice = max(sizes.lattice,(size_t)job.latticeWidth*job.latticeLayers*job.latticeDepth*LATTICE_VALUES);
	sizes.maxPlanes = max(sizes.maxPlanes,job.planeCount);
}

BufferSizes CTF3d::computeBufferSizes(int aRowsPerChunk)
{
	BufferSizes sizes;
	sizes.chunk = slab(0,aRowsPerChunk).voxels();

	for(int firstRow = 0; firstRow < (int)volumeDimensions.y; firstRow += aRowsPerChunk)
	{
		int rows = min(aRowsPerChunk,(int)volumeDimensions.y - firstRow);

		for(unsigned int i=0; i < nviews; i++)
		{
			ViewJob job = createViewJob(i,slab(firstRow,rows),0);
			addBufferSizes(sizes,job);
		}
	}

	return sizes;
}

/* MemoryLimit (MB) is the memory for the buffers of one chunk (CPU or GPU). The chunk size is the largest number of
 * slices for which the buffers fit into the limit; without a limit one slice is processed at a time.
 */
void CTF3d::setChunkSize()
{
	size_t memoryLimit = (size_t)(params.MemoryLimit()*1.0e6);

	rowsPerChunk = 1;

	if(memoryLimit==0)
	{
		cout << "The number of slices to be processed at once was set to 1." << endl;
	}
	else if(computeBufferSizes(1).bytes() > memoryLimit)
	{
		cout << "Memory limit was too low!!!" << endl;
		cout << "The number of slices to be processed at once was set to 1." << endl;
	}
	else
	{
		int lowest = 1;
		int highest = volumeDimensions.y;

		while(lowest < highest)
		{
			int middle = (lowest + highest + 1)/2;

			if(computeBufferSizes(middle).bytes() <= memoryLimit)
				lowest = middle;
			else
				highest = middle - 1;
		}

		rowsPerChunk = lowest;
		cout << "Number of slices processed at once was set to: " << (size_t) rowsPerChunk << endl;
	}

	backendSetup.sizes = computeBufferSizes(rowsPerChunk);
	cout << "Memory needed for one chunk: " << backendSetup.sizes.bytes()/1.0e6 << " MB" << endl;
	cout << "Host memory for writing one chunk in the output layout (not part of MemoryLimit): " << backendSetup.sizes.chunk*sizeof(float)/1.0e6 << " MB" << endl << endl;
}

std::unique_ptr<ProcessingBackend> CTF3d::createBackend(BackendSetup& setup)
{
	if(params.UseGPU())
	{
#ifdef NOVACTF_USE_CUDA
		return createGPUBackend(setup);
#else
		cout << "UseGPU is set but novaCTF was built without CUDA support (NOVACTF_USE_CUDA)!" << endl;
		exit(EXIT_FAILURE);
#endif
	}

	return createCPUBackend(setup);
}

// Main loop over chunks of slices perpendicular to the tilt axis
void CTF3d::backproject(Pass& pass)
{
	std::unique_ptr<ProcessingBackend> backend = createBackend(backendSetup);

	vector<float> region(backendSetup.sizes.region);
	vector<PlaneDefocus> planeDefocus(backendSetup.sizes.maxPlanes);
	vector<float> lattice(backendSetup.sizes.lattice);

	size_t sliceSize = (size_t)volumeDimensions.x*volumeDimensions.z;

	/* The output has x, y and z as columns, rows and sections (z inverted in the rotx frame and with FlipHandedness):
	 * the rows of a chunk form one block in each output section
	 */
	bool inverted = tiltSeries->isOutputDepthInverted();
	vector<float> outputChunk(backendSetup.sizes.chunk);

	int reportIndex = rowsPerChunk;
	while(reportIndex<200)
	{
		reportIndex = 2*reportIndex;
	}

	for(int firstRow = 0; firstRow < (int)volumeDimensions.y; firstRow += rowsPerChunk)
	{
		int rows = min(rowsPerChunk,(int)volumeDimensions.y - firstRow);
		Box box = slab(firstRow,rows);

		if(firstRow%reportIndex==0)
		{
			cout << "Started processing slice number " << (size_t) firstRow << "." << endl;
		}

		backend->beginChunk(box.voxels());

		for(size_t i=0; i < pass.views.size(); i++)
		{
			unsigned int view = pass.views[i];
			ViewJob job = createViewJob(view,box,0);

			if(job.planeCount > 0)
			{
				readRegion(pass.stack,listOfIndices[view],job.regionX,job.regionY,job.regionWidth,job.regionHeight,region.data());

				for(int plane = 0; plane < job.planeCount; plane++)
					planeDefocus[plane] = defocus->getPlaneDefocus(listOfIndices[view],job.firstPlane + plane);
			}

			backend->processView(job,region.data(),planeDefocus.data(),evaluateLattice(job,lattice));
		}

		const float* chunk = backend->finishChunk();
		size_t chunkSize = sliceSize*rows;

		for(size_t i=0; i < chunkSize; i++)
		{
			globalMax=max(globalMax,chunk[i]);
			globalMin=min(globalMin,chunk[i]);
			globalMean+=chunk[i];
		}

		for(unsigned int k = 0; k < volumeDimensions.z; k++)
		{
			int z = TiltSeries::depthIndex(k,volumeDimensions.z,inverted);
			for(int r = 0; r < rows; r++)
			{
				const float* line = chunk + ((size_t)r*volumeDimensions.z + z)*volumeDimensions.x;
				memcpy(&outputChunk[((size_t)k*rows + r)*volumeDimensions.x],line,volumeDimensions.x*sizeof(float));
			}
		}

		size_t outputSectionSize = (size_t)volumeDimensions.x*volumeDimensions.y;
		VolumeIO::writeVolumeChunk(pass.outputFilename,outputChunk.data(),(size_t)rows*volumeDimensions.x,volumeDimensions.z,(size_t)firstRow*volumeDimensions.x,outputSectionSize,params.OutputMode());
	}
}

// Python's rsplit("/", 1)[-1]
static string fileNameOf(const string& path)
{
	size_t slash = path.rfind('/');
	return slash==string::npos ? path : path.substr(slash + 1);
}

/* Particles of this run: the particles of the selected tomogram (Tomogram, by number for EM and STOPGAP files, by name
 * for STAR files), the part JobIndex of JobCount equal parts of them, positioned as novaSTA's extraction does
 * (ExtractSubtomos::createSubtomogram): the position (never the shifts) is converted to output voxels and truncated to
 * an integer, particles outside of the volume are skipped and the box starts at position - size/2 - 1.
 */
vector<CTF3d::Subtomogram> CTF3d::prepareSubtomograms()
{
	ParticleList list(params.ParticleFile(),params.ParticleFileFormat());

	/* Frame of the coordinates: STAR coordinates refer to the volume as Warp has it (unmirrored, the box content is
	 * mirrored with FlipHandedness), EM and STOPGAP coordinates to novaCTF's output (mirrored with FlipHandedness). In
	 * IMOD mode both refer to the rotx frame, the frame of the output.
	 */
	bool frameInverted = list.isStarFile() ? tiltSeries->isParticleDepthInverted() : tiltSeries->isOutputDepthInverted();
	bool mirrorDepth = list.isStarFile() && tiltSeries->isOutputDepthMirrored();

	/* RELION 5 centered coordinates refer to the tilt series center: the volume center, moved by SHIFT (IMOD mode) as
	 * the reconstruction moves it, x to the right and z up in the volume, so down in the rotx frame
	 */
	Vec2f shift = params.ZShift();
	double tomogramCenter[3] = {(volumeDimensions.x*0.5 + shift.x)*reconstructionPixelSize,
								volumeDimensions.y*0.5*reconstructionPixelSize,
								(volumeDimensions.z*0.5 + (frameInverted ? -shift.y : shift.y))*reconstructionPixelSize};
	list.completePositions(tomogramCenter);

	vector<ParticleList::Particle>& particles = list.getParticles();
	string tomogram = params.Tomogram();

	vector<ParticleList::Particle> selected;
	if(list.isStarFile())
	{
		set<string> names;
		for(size_t i=0; i<particles.size(); i++)
			names.insert(particles[i].tomoName);

		if(tomogram.empty() && names.size() > 1)
		{
			cout << "The particle file contains " << names.size() << " tomograms, Tomogram has to be set!" << endl;
			exit(EXIT_FAILURE);
		}

		for(size_t i=0; i<particles.size(); i++)
		{
			const string& name = particles[i].tomoName;
			string fileName = fileNameOf(name);
			string stem = fileName.substr(0,fileName.find_last_of('.'));

			if(tomogram.empty() || name==tomogram || fileName==tomogram || stem==tomogram)
				selected.push_back(particles[i]);
		}
	}
	else
	{
		set<double> ids;
		for(size_t i=0; i<particles.size(); i++)
			ids.insert(particles[i].tomoId);

		if(tomogram.empty() && ids.size() > 1)
		{
			cout << "The particle file contains " << ids.size() << " tomograms, Tomogram has to be set!" << endl;
			exit(EXIT_FAILURE);
		}

		double tomoId = tomogram.empty() ? 0.0 : atof(tomogram.c_str());
		for(size_t i=0; i<particles.size(); i++)
			if(tomogram.empty() || particles[i].tomoId==tomoId)
				selected.push_back(particles[i]);
	}

	if(selected.empty())
	{
		cout << "The particle file contains no particles of the tomogram " << tomogram << "!" << endl;
		exit(EXIT_FAILURE);
	}

	size_t first = selected.size()*(size_t)params.JobIndex()/params.JobCount();
	size_t last = selected.size()*((size_t)params.JobIndex() + 1)/params.JobCount();

	cout << "Particle file: " << list.getDescription() << ", " << particles.size() << " particles, " << selected.size() << " of the tomogram, particles "
		 << first + 1 << " ... " << last << " in this job (" << (long long)params.JobIndex() + 1 << " of " << (long long)params.JobCount() << ")" << endl;

	int size = params.SubtomoSize();
	int resolution[3] = {(int)volumeDimensions.x, (int)volumeDimensions.y, (int)volumeDimensions.z};

	vector<Subtomogram> subtomograms;
	for(size_t i=first; i<last; i++)
	{
		ParticleList::Particle& particle = selected[i];

		// Coordinate pixel size in nm: from the STAR file (Angstroms) or CoordinatePixelSize
		double coordinatePixelSize = list.isStarFile() ? particle.pixelSize/10.0 : (double)params.CoordinatePixelSize();
		double factor = coordinatePixelSize/(double)params.ReconstructionPixelSize();

		int coordinate[3] = {(int)(particle.x*factor), (int)(particle.y*factor), (int)(particle.z*factor)};

		bool inside = true;
		for(int a=0; a<3; a++)
			inside = inside && coordinate[a] >= 0 && coordinate[a] < resolution[a];

		Subtomogram subtomogram;
		subtomogram.particle = particle;
		subtomogram.depthInverted = frameInverted;
		subtomogram.mirrorDepth = mirrorDepth;

		int low[3];
		int high[3];
		for(int a=0; a<3; a++)
		{
			subtomogram.start[a] = coordinate[a] - size/2 - 1;
			low[a] = max(subtomogram.start[a],0);
			high[a] = min(subtomogram.start[a] + size,resolution[a]);
			inside = inside && high[a] > low[a];
		}

		if(!inside)
		{
			cout << "Subtomogram " << (long long)particle.subtomoId << " is out of range and will be skipped." << endl;
			continue;
		}

		subtomogram.box.x = low[0];
		subtomogram.box.y = low[1];
		subtomogram.box.z = min(TiltSeries::depthIndex(low[2],resolution[2],frameInverted),TiltSeries::depthIndex(high[2] - 1,resolution[2],frameInverted));
		subtomogram.box.width = high[0] - low[0];
		subtomogram.box.height = high[1] - low[1];
		subtomogram.box.depth = high[2] - low[2];

		subtomograms.push_back(subtomogram);
	}

	return subtomograms;
}

// Buffers for one subtomogram: its box and the largest job of its views
BufferSizes CTF3d::subtomogramSizes(const Subtomogram& subtomogram)
{
	BufferSizes sizes;
	sizes.chunk = subtomogram.box.voxels();

	for(unsigned int i=0; i < nviews; i++)
	{
		ViewJob job = createViewJob(i,subtomogram.box,0);
		addBufferSizes(sizes,job);
	}

	return sizes;
}

static BufferSizes largestSizes(const BufferSizes& a, const BufferSizes& b)
{
	BufferSizes sizes;
	sizes.chunk = max(a.chunk,b.chunk);
	sizes.region = max(a.region,b.region);
	sizes.padded = max(a.padded,b.padded);
	sizes.spectrum = max(a.spectrum,b.spectrum);
	sizes.base = max(a.base,b.base);
	sizes.planeSpectra = max(a.planeSpectra,b.planeSpectra);
	sizes.planes = max(a.planes,b.planes);
	sizes.lattice = max(a.lattice,b.lattice);
	sizes.maxPlanes = max(a.maxPlanes,b.maxPlanes);

	return sizes;
}

/* Subtomograms: the input stack is read into host memory once and the edge fill is computed once, as for the full
 * tomogram. The subtomograms are chunks of boxes: on the GPU as many as MemoryLimit allows form one chunk, on the CPU
 * each thread processes one subtomogram at a time with its own buffers, with as many threads as MemoryLimit allows.
 */
void CTF3d::reconstructSubtomograms()
{
	vector<Subtomogram> subtomograms = prepareSubtomograms();

	if(subtomograms.empty())
	{
		cout << "No subtomograms to reconstruct in this job." << endl;
		return;
	}

	stackData.resize((size_t)projRes.x*projRes.y*projRes.z);
	inputStack->readAllProjections(stackData.data());
	cout << "Input stack read into memory (" << stackData.size()*sizeof(float)/1.0e6 << " MB)" << endl;

	Pass full;
	full.stack = inputStack;
	for(unsigned int i=0; i<nviews; i++)
		full.views.push_back(i);

	computeEdgeFill(full);

	backendSetup.constants.scale = params.Scaling()/nviews;
	backendSetup.constants.addition = params.ScalingOffset()*nviews;

	vector<BufferSizes> sizes(subtomograms.size());
	BufferSizes largest;
	for(size_t i=0; i<subtomograms.size(); i++)
	{
		sizes[i] = subtomogramSizes(subtomograms[i]);
		largest = largestSizes(largest,sizes[i]);
	}

	size_t memoryLimit = (size_t)(params.MemoryLimit()*1.0e6);

	if(memoryLimit > 0 && largest.bytes() > memoryLimit)
		cout << "Memory limit was too low!!! One subtomogram is processed at a time." << endl;

	if(params.UseGPU())
	{
		// Batches of consecutive subtomograms whose boxes and buffers fit into MemoryLimit
		vector<vector<Subtomogram*>> batches;
		BufferSizes batchSizes;
		BufferSizes allBatches;

		for(size_t i=0; i<subtomograms.size(); i++)
		{
			BufferSizes extended = largestSizes(batchSizes,sizes[i]);
			extended.chunk = batchSizes.chunk + sizes[i].chunk;

			if(batches.empty() || memoryLimit==0 || extended.bytes() > memoryLimit)
			{
				batches.push_back(vector<Subtomogram*>());
				extended = sizes[i];
			}

			batches.back().push_back(&subtomograms[i]);
			batchSizes = extended;
			allBatches = largestSizes(allBatches,batchSizes);
		}

		backendSetup.sizes = allBatches;
		cout << "Subtomograms processed in " << batches.size() << " batches, memory needed for one batch: " << backendSetup.sizes.bytes()/1.0e6 << " MB" << endl;

		std::unique_ptr<ProcessingBackend> backend = createBackend(backendSetup);
		for(size_t b=0; b<batches.size(); b++)
			processSubtomograms(*backend,batches[b]);
	}
	else
	{
		int threads = omp_get_max_threads();
		if(memoryLimit > 0)
			threads = max(1,min(threads,(int)(memoryLimit/largest.bytes())));

		backendSetup.sizes = largest;
		cout << "Subtomograms processed by " << (long long)threads << " threads, memory needed for one subtomogram: " << largest.bytes()/1.0e6 << " MB" << endl;

		// The backends are created and destroyed by this thread (FFTW plans)
		vector<std::unique_ptr<ProcessingBackend>> backends;
		for(int t=0; t<threads; t++)
			backends.push_back(createBackend(backendSetup));

		#pragma omp parallel for num_threads(threads) schedule(dynamic)
		for(long long i=0; i<(long long)subtomograms.size(); i++)
		{
			vector<Subtomogram*> batch(1,&subtomograms[i]);
			processSubtomograms(*backends[omp_get_thread_num()],batch);
		}
	}

	cout << subtomograms.size() << " subtomograms written." << endl;
}

/* One chunk of subtomogram boxes: for each view and box the job is created, its region read, filtered and
 * backprojected into the box; then the subtomograms are written
 */
void CTF3d::processSubtomograms(ProcessingBackend& backend, const vector<Subtomogram*>& batch)
{
	vector<float> region(backendSetup.sizes.region);
	vector<PlaneDefocus> planeDefocus(backendSetup.sizes.maxPlanes);
	vector<float> lattice(backendSetup.sizes.lattice);

	vector<size_t> offsets(batch.size());
	size_t voxels = 0;
	for(size_t b=0; b<batch.size(); b++)
	{
		offsets[b] = voxels;
		voxels += batch[b]->box.voxels();
	}

	backend.beginChunk(voxels);

	for(unsigned int view = 0; view < nviews; view++)
	{
		for(size_t b=0; b<batch.size(); b++)
		{
			ViewJob job = createViewJob(view,batch[b]->box,offsets[b]);

			if(job.planeCount > 0)
			{
				readRegion(inputStack,listOfIndices[view],job.regionX,job.regionY,job.regionWidth,job.regionHeight,region.data());

				for(int plane = 0; plane < job.planeCount; plane++)
					planeDefocus[plane] = defocus->getPlaneDefocus(listOfIndices[view],job.firstPlane + plane);
			}

			backend.processView(job,region.data(),planeDefocus.data(),evaluateLattice(job,lattice));
		}
	}

	const float* chunk = backend.finishChunk();

	for(size_t b=0; b<batch.size(); b++)
		writeSubtomogram(*batch[b],chunk + offsets[b]);
}

/* The subtomogram in the frame of the particle coordinates (x fastest, then y, then z) from the values of its box
 * (x fastest, then z, then y), mirrored along z if required; voxels outside of the volume get the mean of the voxels
 * inside, as novaSTA fills them with the mean of the tomogram
 */
void CTF3d::writeSubtomogram(const Subtomogram& subtomogram, const float* values)
{
	int size = params.SubtomoSize();
	int resolution[3] = {(int)volumeDimensions.x, (int)volumeDimensions.y, (int)volumeDimensions.z};
	bool depthInverted = subtomogram.depthInverted;
	const Box& box = subtomogram.box;

	vector<float> cube((size_t)size*size*size);
	vector<bool> inside(cube.size(),false);
	double sum = 0.0;
	size_t count = 0;

	for(int k = 0; k < size; k++)
	{
		int frameZ = subtomogram.start[2] + k;
		for(int j = 0; j < size; j++)
		{
			int frameY = subtomogram.start[1] + j;
			for(int i = 0; i < size; i++)
			{
				int frameX = subtomogram.start[0] + i;
				if(frameX < 0 || frameX >= resolution[0] || frameY < 0 || frameY >= resolution[1] || frameZ < 0 || frameZ >= resolution[2])
					continue;

				int z = TiltSeries::depthIndex(frameZ,resolution[2],depthInverted);
				int outputK = subtomogram.mirrorDepth ? size - 1 - k : k;
				size_t index = ((size_t)outputK*size + j)*size + i;
				cube[index] = values[((size_t)(frameY - box.y)*box.depth + (z - box.z))*box.width + (frameX - box.x)];
				inside[index] = true;
				sum += cube[index];
				count++;
			}
		}
	}

	if(count < cube.size())
	{
		float mean = (float)(sum/(double)count);
		for(size_t i=0; i<cube.size(); i++)
			if(!inside[i])
				cube[i] = mean;
	}

	stringstream fileName;
	fileName << params.SubtomoName() << "_" << (long long)subtomogram.particle.subtomoId << "." << params.SubtomoFormat();

	VolumeIO::writeSubtomogram(fileName.str(),cube,size,params.SubtomoFormat(),params.OutputMode(),params.ReconstructionPixelSize());
}
