#pragma once

#include <vector>
#include <set>
#include "common.h"
#include <string>

using namespace std;

// Values that the input (Warp XML) provides for scalar parameters
struct InputDefaults
{
    bool hasPixelSize = false;
    float pixelSize = 0.0f;         // nm
    bool hasVolt = false;
    float volt = 0.0f;              // kV
    bool hasCs = false;
    float cs = 0.0f;                // mm
    bool hasAmplitude = false;
    float amplitude = 0.0f;
    float imageDimensions[2] = {0.0f, 0.0f};           // Angstroms, 0 if not given
    float volumeDimensions[3] = {0.0f, 0.0f, 0.0f};    // Angstroms, 0 if not given
};

class ParameterSetup
{

    public:
    ParameterSetup(std::vector<string> argList);
    ParameterSetup();

    ~ParameterSetup();

    novaCTF::Vec3ui VolumeDimensions();
    novaCTF::Vec2ui AlignedImageDimensions();
    string InputStackName();
    string TiltAnglesFilename();
    string OutputFilename();
    float XAxisTilt();
    std::set<unsigned int> ExcludedProjections();
    novaCTF::Vec2f ZShift();			// SHIFT (x and z) in voxels of the output
    novaCTF::Vec2f ShiftAsGiven();		// SHIFT as given, in unbinned pixels
    unsigned int OutputMode();

    novaCTF::Vec2f Offset();			// OFFSET: angle offset (degrees) and axis offset in voxels of the output

    bool UseRadialFilter();
    bool UseScaling();

    float RadialCutOff();
    float RadialFallOff();

    float Scaling();
    float ScalingOffset();

    novaCTF::VolumeThickness VolumeThicknessType();

    string DefocusFile();
    float PixelSize();					// unbinned pixel size (nm)
    float StackPixelSize();				// pixel size of the input stack (nm): PixelSize * StackScale
    float StackScale();					// unbinned pixels per pixel of the input stack
    float ReconstructionPixelSize();	// pixel size of the output (nm)
    float UnbinnedPixelsPerVoxel();		// ReconstructionPixelSize / PixelSize

    float MaskThreshold();

    string DefocusFileFormat();

    string AlignmentFile();
    string DoseFile();

    string InputMode();
    string WarpXml();
    string InputStackNameEven();
    string InputStackNameOdd();
    string DoseWeighting();
    string DenoisingHalves();
    int LocalModelSpacing();
    bool UsePixelSizeFromHeader();
    string LocalAlignmentFile();
    string ZFactorFile();

    // Subtomogram mode (ParticleFile given)
    string ParticleFile();
    string ParticleFileFormat();
    float CoordinatePixelSize();
    string Tomogram();
    int SubtomoSize();
    string SubtomoName();
    string SubtomoFormat();
    int JobCount();
    int JobIndex();

    int FlipHandedness();

    void setInputDefaults(InputDefaults defaults);
    void setHeaderPixelSize(float headerPixelSize);

    /* Pixel sizes and sizes of both modes from the parameters, the input (Warp XML, empty in IMOD mode), the size of
     * the input stack and the pixel size of its header (nm, 0 if none); volumeFromInput tells for each axis whether its
     * size comes from the input
     */
    void setupSampling(const InputDefaults& input, novaCTF::Vec2ui stackSize, float headerPixelSize, bool volumeFromInput[3]);

    bool Use3DCTF();
    bool UseGPU();
    int GPUBlockSize();

    bool FilterProjections();
    string DefocusShiftFile();
    float DefocusStep();

    bool UseAdditionalShift();

    novaCTF::VolumeRotation StackOrientation();

    int Binning();

    float Amplitude();
    float Cs();
    float Evk();

    string CtfCorrectionType();
    float MemoryLimit();

    bool CorrectAstigmatism();
    bool UseFakeSirtIterations();
    int FakeSirtIterations();

    bool UseOverlapWeighting();
    int OverlapWeightingType();
    float OverlapWeightingFactor();

    bool UseInputEdgeFill();
    float EdgeFill();

    bool UseSteepRampFilter();
private:

    void initVariables();
    void initSetFlags();

    void parseComFile(const string tiltcom);
    void parseCommandLine(vector<string> argList);
    void parseExcludeList();
    void checkInputMode();
    void checkSubtomogramMode();

    void storeValues(string paramName, string paramValue, char separator);
    bool parameterWithoutValue(string paramName);

    novaCTF::Vec3ui volumeDimensions;
    novaCTF::Vec2ui alignedImageDimensions;
    string inputStackName;
    string tiltAnglesFilename;
    string outputFilename;
    float xAxisTilt;
    std::set<unsigned int> excludedProjections;
    novaCTF::Vec2f zShift;
    unsigned int outputMode;

    unsigned int width;
    unsigned int height;
    unsigned int depth; 	//volume dimensions as given (WIDTH, THICKNESS), unbinned pixels
    unsigned int fullImageWidth;    //size of the aligned images as given (FULLIMAGE), unbinned pixels
    unsigned int fullImageHeight;
    int binning;

    float stackPixelSize;           // nm
    float stackScale;               // unbinned pixels per stack pixel
    float unbinnedPixelsPerVoxel;


    float zShiftX;			//unbinned pixels, read as floats as tilt does; can be also negative according to eTomo specification
    float zShiftY;			//unbinned pixels, read as floats as tilt does; can be also negative according to eTomo specification
    std::string skipProjectionsList;

    bool useRadialFilter;
    bool useScaling;

    float radialCutOff;
    float radialFallOff;

    float scaling;
    float scalingOffset;

    novaCTF::Vec2f offset;

    novaCTF::VolumeThickness volumeThicknessType;

    string defocusFile;
    string defocusFileFormat;
    float pixelSize;
    float reconstructionPixelSize;

    string alignmentFile;
    string doseFile;

    string inputMode;
    string warpXml;
    string inputStackNameEven;
    string inputStackNameOdd;
    string doseWeighting;
    string denoisingHalves;
    int localModelSpacing;
    bool usePixelSizeFromHeader;
    string localAlignmentFile;
    string zFactorFile;

    string particleFile;
    string particleFileFormat;
    float coordinatePixelSize;      // nm, 0 if not given
    string tomogram;
    int subtomoSize;
    string subtomoName;
    string subtomoFormat;
    int jobCount;
    int jobIndex;

    int flipHandedness;

    bool use3DCTF;
    bool useGPU;
    int gpuBlockSize;

    bool filterProjections;
    string defocusShiftFile;
    bool useAdditionalShift;
    float defocusStep;

    novaCTF::VolumeRotation stackOrientation;

    float amplitude;
    float cs;
    float evk;

    float memoryLimit;

    string ctfCorrectionType;

    bool correctAstigmatism;

    bool useFakeSirtIterations;
    int fakeSirtIterations;

    bool useOverlapWeighting;
    int overlapWeightingType;
    float overlapWeightingFactor;

    bool useInputEdgeFill;
    float edgeFill;

    bool useSteepRampFilter;

    //flags for setting mandatory parameters
    bool setPixelSize;
    bool setReconstructionPixelSize;
    bool setWidth;
    bool setFullImage;
    bool setThickness;
    bool setVolt;
    bool setCs;
    bool setAmplitude;
    bool setFlipHandedness;
};
