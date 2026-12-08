#pragma once

#include <memory>
#include <set>
#include <string>
#include <vector>
#include "common.h"
#include "parameterSetup.h"
#include "mrcStack.h"
#include "localModel.h"

class WarpModel;
class ImodLocalModel;

/* Per-projection input of the reconstruction, read either from IMOD-style files (InputMode imod) or from the tilt
 * series XML of Warp (InputMode warp). All values are indexed by the sections of the input stack and use the same
 * conventions in both modes, so nothing after the reading depends on the input mode.
 */
class TiltSeries
{
public:

	struct DoseWeights
	{
		float scale;
		float bfactor;			// A^2
		float bfactorDelta;		// A^2
		float bfactorAngle;		// degrees
	};

	TiltSeries(ParameterSetup& aParams, MRCStack& aStack);
	~TiltSeries();

	void read();

	// The parameters completed by the values of the input (Warp XML) where they were not given explicitly
	ParameterSetup& getParameters();

	unsigned int getNumberOfProjections();

	std::vector<float>& getTiltAngles();					// degrees, without OFFSET
	std::vector<std::vector<float>>& getAlignment();		// IMOD .xf (raw -> aligned image, centered, unbinned pixels): a11 a12 a21 a22 dx dy
	std::vector<std::vector<float>>& getDefocusValues();	// defocus #1, defocus #2 (Angstroms), astigmatism angle (degrees), phase shift (radians)
	std::vector<float>& getDoses();						// accumulated dose in e/A^2
	std::vector<std::vector<float>>& getZFactors();		// ZFACTORFILE: x and y shift per unit of z (as in the file)
	std::vector<unsigned int>& getTiltIndices();			// index of each projection in the tilt series (for the denoising halves)
	std::set<unsigned int> getExcludedProjections();
	novaCTF::Vec2f getImageCenter();						// center of the raw images in raw pixels (0 is the center of the first pixel)
	novaCTF::Vec3f getVolumeCenter();						// voxel that projects to the center of the aligned image
	float getXAxisTilt();									// degrees
	float getBeamDirection();								// 1, or -1 if the defocus changes in the opposite direction along the beam

	/* True if the particle coordinates count z in the opposite direction of the volume: in IMOD mode the coordinates
	 * refer to the tomogram rotated as by IMOD's rotx (trimvol -rx), in Warp mode to Warp's volume
	 */
	bool isParticleDepthInverted();

	/* True if the output is mirrored along z, z -> (thickness - 1) - z (Warp mode, FlipHandedness 1); the reconstruction
	 * itself, including the choice of the defocus planes, is done in the unmirrored volume
	 */
	bool isOutputDepthMirrored();

	/* True if z of the output (its sections) counts in the opposite direction of z of the volume: in IMOD mode the
	 * output is the tomogram rotated as by rotx (the frame of the particle coordinates), in Warp mode Warp's volume
	 * mirrored with FlipHandedness 1
	 */
	bool isOutputDepthInverted();

	// The rotx relation: z of the inverted frame is (thickness - 1) - z of the volume, and the other way round
	static int depthIndex(int z, int thickness, bool inverted);

	// Model with local deformations, nullptr if the global model describes the projections exactly
	const LocalModel* getLocalModel();

	// Dose weighting of the input for the projection at the voxel (x, y), available if hasDoseWeights()
	bool hasDoseWeights();
	DoseWeights getDoseWeights(unsigned int projIndex, float x, float y);

private:

	void readImod();
	void readWarp();

	void loadTiltAngles();
	void loadAlignment();
	void readDefocusFile();
	void loadDoses();
	void loadZFactors();

	ParameterSetup params;
	unsigned int numberOfProjections;
	novaCTF::Vec3ui stackResolution;
	float headerPixelSize;			// nm, 0 if the header has none

	std::vector<float> tiltAngles;
	std::vector<std::vector<float>> alignment;
	std::vector<std::vector<float>> defocusValues;
	std::vector<float> doses;
	std::vector<std::vector<float>> zFactors;
	std::vector<unsigned int> tiltIndices;
	std::set<unsigned int> excludedProjections;
	novaCTF::Vec2f imageCenter;
	novaCTF::Vec3f volumeCenter;
	float xAxisTilt;
	float beamDirection;
	bool particleDepthInverted;
	bool outputDepthMirrored;

	std::unique_ptr<WarpModel> warpModel;
	std::unique_ptr<ImodLocalModel> imodLocalModel;
	bool useLocalModel;
};
