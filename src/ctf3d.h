#pragma once
#include "parameterSetup.h"
#include "mrcStack.h"
#include "projectionSet.h"
#include "microscopeGeometry.h"
#include "tiltSeries.h"
#include "defocus.h"
#include "ctfCorrection.h"
#include "filterProjections.h"
#include "processingBackend.h"
#include "particleList.h"
#include "common.h"

using namespace novaCTF;

/* Weighted backprojection with 3D-CTF correction from the raw tilt series.
 * The output volume is processed in chunks: slabs of slices (y-rows) for the tomogram, or the boxes of subtomograms
 * (ParticleFile). For each box and view only the region of the raw image the box projects to is read, filtered in
 * Fourier space (dose filter, CTF correction of each defocus plane, radial filter, Fourier cropping to the
 * reconstruction pixel size) and backprojected. A model with local deformations is evaluated on a lattice of volume
 * points and interpolated linearly in between.
 */
class CTF3d
{
public:

	CTF3d(ParameterSetup& aParams);
	~CTF3d();

	void run();
private:

	// One reconstructed volume: the full one or one of the denoising halves
	struct Pass
	{
		string outputFilename;
		MRCStack* stack;
		vector<unsigned int> views;		// indices into listOfIndices
	};

	// Box of the volume (voxels); a chunk holds one or more boxes, their values x fastest, then z, then y
	struct Box
	{
		int x;
		int y;
		int z;
		int width;
		int height;
		int depth;

		size_t voxels() const;
	};

	// Subtomogram of one particle: its box in the frame of the particle coordinates and its part inside the volume
	struct Subtomogram
	{
		ParticleList::Particle particle;
		int start[3];		// first voxel of the box in the particle frame (0 is the first voxel of the volume)
		Box box;			// part of the box inside the volume, in volume voxels
		bool depthInverted;	// z of the particle frame is (thickness - 1) - z of the volume
		bool mirrorDepth;	// the content of the box is mirrored along z when written
	};

	void initVariables();
	void initViews();
	void initLattice();
	void loadDoses();
	void computeEdgeFill(Pass& pass);
	void setChunkSize();
	void reconstruct(Pass& pass);
	void backproject(Pass& pass);
	vector<Pass> createPasses();

	void reconstructSubtomograms();
	vector<Subtomogram> prepareSubtomograms();
	BufferSizes subtomogramSizes(const Subtomogram& subtomogram);
	void processSubtomograms(ProcessingBackend& backend, const vector<Subtomogram*>& batch);
	void writeSubtomogram(const Subtomogram& subtomogram, const float* values);

	Box slab(int firstRow, int rows);
	ViewJob createViewJob(unsigned int viewIndex, const Box& box, size_t boxOffset);
	ViewJob createProjectionJob(unsigned int viewIndex);
	ViewJob createJob(unsigned int viewIndex);
	void setRegion(ViewJob& job, int x0, int y0, int x1, int y1);
	void latticeBounds(unsigned int viewIndex, const ViewJob& job, float bounds[6]);
	void addBufferSizes(BufferSizes& sizes, ViewJob& job);
	BufferSizes computeBufferSizes(int rowsPerChunk);
	std::unique_ptr<ProcessingBackend> createBackend(BackendSetup& setup);
	const float* evaluateLattice(ViewJob& job, vector<float>& values);
	void readRegion(MRCStack* stack, unsigned int projIndex, int x, int y, int width, int height, float* region);
	string halfFilename(string filename, string suffix);

	MRCStack* inputStack;
	MRCStack* inputStackEven;
	MRCStack* inputStackOdd;
	ParameterSetup params;
	TiltSeries* tiltSeries;
	ProjectionSet* projSet;
	Geometry* microscopeGeometry;
	Defocus* defocus;
	CTFCorrection* ctfCorrection;
	FilterProjections* filter;

	Vec3ui volumeDimensions;
	Vec3ui projRes;					// raw image size and number of projections
	unsigned int nviews;			// number of views used
	vector<unsigned int> listOfIndices;		// list of indices of projections after the exclusions have been processed

	vector<TiltModel> models;		// projection model of each used view
	vector<float> beamCenters;		// position of the volume center along the beam for each used view
	vector<float> doses;			// accumulated dose of each projection
	float doseVoltageScale;

	// Lattice of the local model: nodes every latticeSpacing voxels, evaluated for each box and view
	const LocalModel* localModel;
	int latticeSpacing;
	int latticeWidth;
	int latticeLayers;
	int latticeDepth;
	vector<float> layerBounds;		// for each view and layer: min/max of u, v and w of its nodes

	vector<float> stackData;		// the input stack in host memory (subtomograms), empty otherwise

	float pixelSize;				// raw pixel size in Angstroms
	float reconstructionPixelSize;	// Angstroms
	float rawPixelsPerReconstructionPixel;
	float nyquistFrequency;			// of the reconstruction pixel size

	float edgeFill;					// filling value for voxels projecting outside of the raw images

	BackendSetup backendSetup;
	int rowsPerChunk;

	float globalMin;
	float globalMax;
	double globalMean;
};
