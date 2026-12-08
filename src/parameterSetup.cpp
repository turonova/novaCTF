#include <iostream>
#include <fstream>
#include <sstream>
#include <stdlib.h>
#include <stdio.h>
#include <string>
#include "parameterSetup.h"
#include <algorithm>
#include <cmath>

ParameterSetup::ParameterSetup()
{

}

void separateNameAndValue(std::string& aLine, std::string& aParamName, std::string& aParamValue)
{
    for(unsigned int i = 0; i < aLine.length(); i++)
    {
        if(isspace(aLine[i]))
        {
            //do not want the space neither in name or value
            aParamName = aLine.substr(0, i);
            aParamValue = aLine.substr(i+1, aLine.length());
            return;
        }
    }
    aParamName = aLine;
    aParamValue.clear();
}

std::string removeEmptySpacesFromString(string input)
{
    string output=input;
    output.erase(std::remove(output.begin(), output.end(), ' '), output.end());
    return output;
}

void parseDimensions2D(std::string& aParamValue,int& aX, int& aY, const char separator)
{
    for(unsigned int i = 0; i < aParamValue.length(); i++)
    {
        if(aParamValue[i]==separator)
        {
            //do not want the space neither in name or value
            string tmpX = aParamValue.substr(0, i);
            string tmpY = aParamValue.substr(i+1, aParamValue.length());
            aX = atoi(tmpX.c_str());
            aY = atoi(tmpY.c_str());
            return;
        }
    }
}

void parseFloats(std::string& aParamValue,float& aX, float& aY, const char separator)
{
    for(unsigned int i = 0; i < aParamValue.length(); i++)
    {
        if(aParamValue[i]==separator)
        {
            //do not want the space neither in name or value
            string tmpX = aParamValue.substr(0, i);
            string tmpY = aParamValue.substr(i+1, aParamValue.length());
            aX = atof(tmpX.c_str());
            aY = atof(tmpY.c_str());
            return;
        }
    }
}

void ParameterSetup::parseComFile(const string tiltcom)
{

    std::string line;
    ifstream ifs(tiltcom.c_str());

    if (!ifs)
    {
        cout << "Could not open following file: " << tiltcom.c_str() << endl;
        return;
    }

    while(getline(ifs,line))
    {
        if(line[0]!='#' && line[0]!='$')
        {
            //cout << "Processing following line:" << line << endl;

            string paramName;
            string paramValue;
            separateNameAndValue(line, paramName, paramValue);
            storeValues(paramName,paramValue,' ');
        }
    }
}

bool ParameterSetup::parameterWithoutValue(string paramName)
{
    bool paramWithoutValue = false;

    if(paramName == "-PERPENDICULAR" || paramName == "-AdjustOrigin")
    {
        paramWithoutValue = true;
    }

    return paramWithoutValue;
}

void ParameterSetup::parseCommandLine(std::vector<string> argList)
{
    for(std::vector<string>::iterator it=argList.begin(); it!=argList.end();it++)
    {
        string paramName=*it;
        string paramValue;
        std::vector<string>::iterator nextArgument = it+1;
        if(nextArgument!=argList.end() && !parameterWithoutValue(paramName))
        {
            paramValue=*nextArgument;
            it++;
        }
        else if(!parameterWithoutValue(paramName))
        {
            cout << "Missing value of the following parameter: " << *it << endl;
            return;
        }

        //if(paramName!="tilt.com")
        {
            paramName.erase(0,1); //erase "-" at the beginning of command line arguments
            storeValues(paramName,paramValue,',');
        }
    }
}

/* Parses the views to exclude (EXCLUDELIST, EXCLUDELIST2) given as in IMOD: numbered from 1, separated by commas,
 * ranges allowed (e.g. 1-3,40). The stored indices start at 0.
 */
void ParameterSetup::parseExcludeList()
{
    string list = skipProjectionsList;
    std::replace(list.begin(), list.end(), ',', ' ');

    stringstream entries(list);
    string entry;

    while(entries >> entry)
    {
        int first = 0;
        int last = 0;
        size_t dash = entry.find('-',1);

        if(dash==string::npos)
        {
            first = atoi(entry.c_str());
            last = first;
        }
        else
        {
            first = atoi(entry.substr(0,dash).c_str());
            last = atoi(entry.substr(dash+1).c_str());
        }

        if(first < 1 || last < first)
        {
            cout << "Invalid entry in EXCLUDELIST: " << entry << endl;
            exit(EXIT_FAILURE);
        }

        for(int i = first; i <= last; i++)
            excludedProjections.insert((unsigned int)(i-1));
    }
}

void ParameterSetup::storeValues(string paramName, string paramValue, char separator)
{
    if(paramName == "IMAGEBINNED")
    {
        cout << "WARNING: IMAGEBINNED is ignored, the binning of the input stack is derived from its size (FULLIMAGE or the Warp XML)!" << endl;
    }
    else if(paramName == "OutputFile")
    {
        outputFilename = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "InputProjections")
    {
        inputStackName = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "TILTFILE")
    {
        tiltAnglesFilename = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "THICKNESS")
    {
        depth = atoi(paramValue.c_str());
        setThickness = true;
    }
    else if(paramName == "XAXISTILT")
    {
        xAxisTilt = atof(paramValue.c_str());
        if(xAxisTilt!=0.0)
        {
            cout << "WARNING: novaCTF currently does not support non-zero x-tilt!!!" << endl;
            cout << "\t\t The x-tilt will be set to zero!!!" << endl;
            xAxisTilt = 0.0f;
        }
    }
    else if(paramName == "FULLIMAGE")
    {
        //width and height before binning. Will be divided at the end of parseComFile function.
        int tempW;
        int tempH;
        parseDimensions2D(paramValue, tempW, tempH, separator);
        fullImageWidth=(unsigned int) tempW;
        fullImageHeight=(unsigned int) tempH;
        setFullImage = true;
    }
    else if((paramName == "EXCLUDELIST") || (paramName == "EXCLUDELIST2"))
    {
        if(!skipProjectionsList.empty())
        {
            skipProjectionsList+=",";
        }
        skipProjectionsList +=paramValue;
    }
    else if (paramName == "SHIFT")
    {
        parseFloats(paramValue,zShiftX,zShiftY,separator);
    }
    else if(paramName == "MODE")
    {
        outputMode = atoi(paramValue.c_str());
    }
    else if (paramName == "RADIAL")
    {
        useRadialFilter = true;
        parseFloats(paramValue,radialCutOff,radialFallOff,separator);
    }
    else if (paramName == "SCALE")
    {
        parseFloats(paramValue,scalingOffset,scaling,separator);
        if(scaling!=1.0 || scalingOffset!=0.0)
            useScaling = true;
    }
    else if (paramName == "OFFSET")
    {
        if(paramValue.find(separator)!=string::npos)
        {
            parseFloats(paramValue,offset.x,offset.y,separator);
        }
        else
        {
            offset.x = atof(paramValue.c_str());
            offset.y = 0.0f;
        }
    }
    else if(paramName == "WIDTH")
    {
        width = atoi(paramValue.c_str());
        setWidth = true;
    }
    else if(paramName == "CorrectAstigmatism")
    {
        correctAstigmatism = atoi(paramValue.c_str());
    }
    else if(paramName == "DefocusFile")
    {
        defocusFile =  removeEmptySpacesFromString(paramValue.c_str());
    }
    else if(paramName == "param")
    {
        // do nothing, it was already processed
    }
    else if(paramName == "DefocusFileFormat")
    {
        defocusFileFormat =  removeEmptySpacesFromString(paramValue.c_str());
        if(defocusFileFormat!="ctffind4" && defocusFileFormat!="ctffind5" && defocusFileFormat!="gctf" && defocusFileFormat!="text")
            cout << "Unknown type of defocus file format: " << defocusFileFormat << endl;
    }
    else if(paramName == "PixelSize")
    {
        pixelSize = atof(paramValue.c_str());
        setPixelSize=true;
    }
    else if(paramName == "ReconstructionPixelSize")
    {
        reconstructionPixelSize = atof(paramValue.c_str());
        setReconstructionPixelSize=true;
    }
    else if(paramName == "AlignmentFile")
    {
        alignmentFile = removeEmptySpacesFromString(paramValue.c_str());
    }
    else if(paramName == "DoseFile")
    {
        doseFile = removeEmptySpacesFromString(paramValue.c_str());
    }
    else if(paramName == "InputMode")
    {
        inputMode = removeEmptySpacesFromString(paramValue.c_str());
    }
    else if(paramName == "WarpXml")
    {
        warpXml = removeEmptySpacesFromString(paramValue.c_str());
    }
    else if(paramName=="Use3DCTF")
    {
        use3DCTF=atoi(paramValue.c_str());
    }
    else if(paramName=="UseGPU")
    {
        useGPU=atoi(paramValue.c_str());
    }
    else if(paramName=="GPUBlockSize")
    {
        gpuBlockSize=atoi(paramValue.c_str());
    }
    else if(paramName == "VolumeThicknessType")
    {
        string thicknessType = removeEmptySpacesFromString(paramValue.c_str());
        if(thicknessType=="maximal")
            volumeThicknessType = novaCTF::VolumeThickness::MAXIMAL;
        else if(thicknessType=="minimal")
            volumeThicknessType = novaCTF::VolumeThickness::MINIMAL;
        else
            cout << "Unknown type of volume thickness: " << thicknessType << endl;
    }
    else if(paramName == "FilterProjections")
    {
        filterProjections=atoi(paramValue.c_str());
    }
    else if(paramName == "DefocusShiftFile")
    {
        defocusShiftFile =  removeEmptySpacesFromString(paramValue.c_str());
        useAdditionalShift = true;
    }
    else if(paramName == "MemoryLimit")
    {
        memoryLimit=atof(paramValue.c_str());
    }
    else if(paramName == "AmplitudeContrast")
    {
        amplitude=atof(paramValue.c_str());
        setAmplitude = true;
    }
    else if(paramName == "Cs")
    {
        cs=atof(paramValue.c_str());
        setCs = true;
    }
    else if(paramName == "Volt")
    {
        evk=atof(paramValue.c_str());
        setVolt = true;
    }
    else if(paramName == "CorrectionType")
    {
        ctfCorrectionType=removeEmptySpacesFromString(paramValue.c_str());
        if(ctfCorrectionType!="phaseflip" && ctfCorrectionType!="multiplication" && ctfCorrectionType!="none")
            cout << "Unknown type of CTF correction: " << ctfCorrectionType << endl;
    }
    else if(paramName == "StackOrientation")
    {
        string orientationType = removeEmptySpacesFromString(paramValue.c_str());
        if(orientationType=="xy")
            stackOrientation =  novaCTF::VolumeRotation::ALONG_XY;
        else if(orientationType=="xz")
            stackOrientation =  novaCTF::VolumeRotation::ALONG_XZ;
        else
            cout << "Unknown type of stack orientation: " << orientationType << endl;
    }
    else if(paramName == "DefocusStep")
    {
        defocusStep = atof(paramValue.c_str());
    }
    else if(paramName == "UseInputEdgeFill")
    {
        useInputEdgeFill=true;
        edgeFill = atof(paramValue.c_str());
    }
    else if(paramName == "FakeSIRTiterations")
    {
        fakeSirtIterations = atoi(paramValue.c_str());
        useFakeSirtIterations=true;
    }
    else if(paramName == "UseSteepRampFilter")
    {
        useSteepRampFilter=atoi(paramValue.c_str());
    }
    else if (paramName == "OverlapWeightingFactor")
    {
        overlapWeightingFactor = atof(paramValue.c_str());
    }
    else if(paramName == "UseOverlapWeighting")
    {
        useOverlapWeighting=atoi(paramValue.c_str());
    }
    else if(paramName == "OverlapWeightingType")
    {
        overlapWeightingType=atoi(paramValue.c_str());
    }
    else if(paramName == "DoseWeighting")
    {
        doseWeighting = removeEmptySpacesFromString(paramValue.c_str());
        if(doseWeighting!="gg" && doseWeighting!="warp")
            cout << "Unknown type of dose weighting: " << doseWeighting << endl;
    }
    else if(paramName == "DenoisingHalves")
    {
        denoisingHalves = removeEmptySpacesFromString(paramValue.c_str());
        if(denoisingHalves!="none" && denoisingHalves!="tilts" && denoisingHalves!="frames")
            cout << "Unknown type of denoising halves: " << denoisingHalves << endl;
    }
    else if(paramName == "InputProjectionsEven")
    {
        inputStackNameEven = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "InputProjectionsOdd")
    {
        inputStackNameOdd = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "LocalModelSpacing")
    {
        localModelSpacing = atoi(paramValue.c_str());
    }
    else if(paramName == "UsePixelSizeFromHeader")
    {
        usePixelSizeFromHeader = atoi(paramValue.c_str());
    }
    else if(paramName == "LOCALFILE")
    {
        localAlignmentFile = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "ZFACTORFILE")
    {
        zFactorFile = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "ParticleFile")
    {
        particleFile = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "ParticleFileFormat")
    {
        particleFileFormat = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "CoordinatePixelSize")
    {
        coordinatePixelSize = atof(paramValue.c_str());
    }
    else if(paramName == "Tomogram")
    {
        tomogram = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "SubtomoSize")
    {
        subtomoSize = atoi(paramValue.c_str());
    }
    else if(paramName == "SubtomoName")
    {
        subtomoName = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "SubtomoFormat")
    {
        subtomoFormat = removeEmptySpacesFromString(paramValue);
    }
    else if(paramName == "JobCount")
    {
        jobCount = atoi(paramValue.c_str());
    }
    else if(paramName == "JobIndex")
    {
        jobIndex = atoi(paramValue.c_str());
    }
    else if(paramName == "FlipHandedness")
    {
        flipHandedness = atoi(paramValue.c_str());
        setFlipHandedness = true;
    }
    else
    {
        if(paramName!="")
            cout << "Ignoring following parameter: " << paramName << endl;
    }
}

void ParameterSetup::initVariables()
{
    width = 0;
    height = 0;
    depth = 0;          //volume dimensions as given, unbinned pixels
    fullImageWidth = 0;
    fullImageHeight = 0;
    binning = 1;

    pixelSize = 0.0f;
    reconstructionPixelSize = 0.0f;
    stackPixelSize = 0.0f;
    stackScale = 1.0f;
    unbinnedPixelsPerVoxel = 1.0f;

    zShiftX = 0.0f;
    zShiftY = 0.0f;

    offset.x = 0.0f;
    offset.y = 0.0f;

    inputMode = "";
    defocusFileFormat = "";
    volumeThicknessType = novaCTF::VolumeThickness::MAXIMAL;
    correctAstigmatism = false;

    useRadialFilter = false;
    radialCutOff = 0.0f;
    radialFallOff = 0.0f;

    use3DCTF = true;
    useGPU = false;
    gpuBlockSize = 256;
    localModelSpacing = 32;
    usePixelSizeFromHeader = false;

    coordinatePixelSize = 0.0f;
    subtomoSize = 0;
    subtomoFormat = "em";
    jobCount = 1;
    jobIndex = 0;

    flipHandedness = 1;
    doseWeighting = "gg";
    denoisingHalves = "none";

    filterProjections = true;
    useAdditionalShift = false;
    defocusStep = 0.0f;

    scalingOffset = 0.0f;
    scaling = 1.0;

    stackOrientation = novaCTF::VolumeRotation::ALONG_XY;

    ctfCorrectionType = "phaseflip";
    memoryLimit=0;

    amplitude = 0.07f;
    cs = 2.7f;
    evk = 300.0f;

    xAxisTilt = 0.0f;
    outputMode = 2;

    useFakeSirtIterations= false;
    useOverlapWeighting = false;
    overlapWeightingType = 1;
    overlapWeightingFactor = 1.0f;

    useInputEdgeFill = false;

    useSteepRampFilter= false;

}

/* InputMode decides which inputs are required: in the imod mode the tilt angles, alignment, defocus and dose come from
 * their own files, in the warp mode all of them come from the Warp XML.
 */
void ParameterSetup::checkInputMode()
{
    // First, as it can switch off DenoisingHalves
    checkSubtomogramMode();

    if(flipHandedness!=0 && flipHandedness!=1)
    {
        cout << "FlipHandedness has to be 0 or 1!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(inputMode=="imod")
    {
        if(!warpXml.empty())
        {
            cout << "WarpXml cannot be used with InputMode imod!" << endl << endl;
            exit(EXIT_FAILURE);
        }

        // FlipHandedness 0 is allowed and has no effect
        if(setFlipHandedness && flipHandedness==1)
        {
            cout << "FlipHandedness 1 can be used only with InputMode warp!" << endl << endl;
            exit(EXIT_FAILURE);
        }
    }
    else if(inputMode=="warp")
    {
        if(inputStackName.empty() || warpXml.empty())
        {
            cout << "InputProjections and WarpXml have to be set for InputMode warp!" << endl << endl;
            exit(EXIT_FAILURE);
        }

        if(!tiltAnglesFilename.empty() || !alignmentFile.empty() || !defocusFile.empty() || !defocusFileFormat.empty() || !doseFile.empty())
        {
            cout << "TILTFILE, AlignmentFile, DefocusFile, DefocusFileFormat and DoseFile cannot be used with InputMode warp, these values come from WarpXml!" << endl << endl;
            exit(EXIT_FAILURE);
        }

        if(!localAlignmentFile.empty() || !zFactorFile.empty())
        {
            cout << "LOCALFILE and ZFACTORFILE cannot be used with InputMode warp!" << endl << endl;
            exit(EXIT_FAILURE);
        }

        if(zShiftX!=0.0f || zShiftY!=0.0f)
        {
            cout << "SHIFT cannot be used with InputMode warp!" << endl << endl;
            exit(EXIT_FAILURE);
        }
    }
    else
    {
        cout << "InputMode has to be set to imod or warp!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(ctfCorrectionType=="none" && !defocusFile.empty())
    {
        cout << "DefocusFile cannot be used with CorrectionType none!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(doseWeighting=="warp" && inputMode!="warp")
    {
        cout << "DoseWeighting warp is available only with InputMode warp!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(denoisingHalves=="frames" && (inputStackNameEven.empty() || inputStackNameOdd.empty()))
    {
        cout << "InputProjectionsEven and InputProjectionsOdd have to be set for DenoisingHalves frames!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(localModelSpacing < 1)
    {
        cout << "LocalModelSpacing has to be at least 1!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    if(overlapWeightingType < 1 || overlapWeightingType > 3)
    {
        cout << "OverlapWeightingType has to be 1, 2 or 3!" << endl << endl;
        exit(EXIT_FAILURE);
    }
}

/* With ParticleFile novaCTF writes subtomograms instead of the tomogram: the particle file format, the subtomogram size
 * and name are required, CoordinatePixelSize for EM and STOPGAP files; MODE is 2 or 12 (12 only for MRC output).
 */
static void parameterError(const string& message)
{
    cout << message << endl << endl;
    exit(EXIT_FAILURE);
}

void ParameterSetup::checkSubtomogramMode()
{
    if(jobCount < 1 || jobIndex < 0 || jobIndex >= jobCount)
        parameterError("JobCount has to be at least 1 and JobIndex between 0 and JobCount - 1!");

    if(particleFile.empty())
    {
        if(jobCount > 1)
            parameterError("JobCount and JobIndex can be used only with ParticleFile!");
        return;
    }

    if(particleFileFormat!="em" && particleFileFormat!="stopgap" && particleFileFormat!="relion")
        parameterError("ParticleFileFormat (em, stopgap or relion) has to be set for ParticleFile!");

    if(particleFileFormat=="relion" && coordinatePixelSize > 0.0f)
        parameterError("CoordinatePixelSize is used only for EM and STOPGAP particle files, STAR files contain the pixel size!");

    if(particleFileFormat!="relion" && coordinatePixelSize <= 0.0f)
        parameterError("CoordinatePixelSize (in nm) has to be set for EM and STOPGAP particle files!");

    if(subtomoSize < 1)
        parameterError("SubtomoSize has to be set for ParticleFile!");

    if(subtomoName.empty())
        parameterError("SubtomoName has to be set for ParticleFile!");

    if(subtomoFormat!="em" && subtomoFormat!="mrc")
        parameterError("SubtomoFormat has to be em or mrc!");

    if(outputMode!=2 && outputMode!=12)
        parameterError("MODE has to be 2 or 12 for subtomograms!");

    if(outputMode==12 && subtomoFormat=="em")
        parameterError("MODE 12 (half precision) cannot be written in the EM format, use SubtomoFormat mrc!");

    // Not supported for subtomograms: ignored
    if(denoisingHalves!="none")
    {
        cout << "WARNING: DenoisingHalves is not supported with ParticleFile and is ignored!" << endl;
        denoisingHalves = "none";
    }
}

/* Values from the input (Warp XML) for the scalar parameters that were not given explicitly. Explicit parameters
 * override them and each override is printed. The pixel size and the sizes are set by setupSampling.
 */
void ParameterSetup::setInputDefaults(InputDefaults defaults)
{
    if(defaults.hasVolt)
    {
        if(setVolt)
            cout << "Volt " << evk << " overrides the value from the input (" << defaults.volt << ")" << endl;
        else
            evk = defaults.volt;
    }

    if(defaults.hasCs)
    {
        if(setCs)
            cout << "Cs " << cs << " overrides the value from the input (" << defaults.cs << ")" << endl;
        else
            cs = defaults.cs;
    }

    if(defaults.hasAmplitude)
    {
        if(setAmplitude)
            cout << "AmplitudeContrast " << amplitude << " overrides the value from the input (" << defaults.amplitude << ")" << endl;
        else
            amplitude = defaults.amplitude;
    }

}

// Unbinned pixels of an extent of the input (Angstroms) with the pixel size of the input itself, 0 if unknown
static double inputPixels(float angstroms, const InputDefaults& input)
{
    if(angstroms <= 0.0f || !input.hasPixelSize || input.pixelSize <= 0.0f)
        return 0.0;

    return (double)angstroms/((double)input.pixelSize*10.0);
}

/* Unbinned pixels per pixel of the input stack: an integer k if the stack has the size that IMOD's binning by k gives
 * (integer division, as newstack -bin), otherwise the ratio of the widths (a stack rescaled to another pixel size, as
 * ts_stack --angpix writes it). The height has to give the same scale up to the rounding of the stack size.
 */
static float computeStackScale(unsigned int imageWidth, unsigned int imageHeight, unsigned int stackWidth, unsigned int stackHeight, bool& isInteger)
{
    // No upsampled stacks: a scale below 1
    if(stackWidth > imageWidth || stackHeight > imageHeight)
    {
        cout << "The input stack (" << stackWidth << " x " << stackHeight << ") is larger than the unbinned image ("
             << imageWidth << " x " << imageHeight << "): the stack scale would be below 1!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    double ratio = (double)imageWidth/(double)stackWidth;

    for(double candidate : {std::floor(ratio), std::nearbyint(ratio)})
    {
        unsigned int k = (unsigned int)candidate;
        if(k >= 1 && imageWidth/k==stackWidth && imageHeight/k==stackHeight)
        {
            isInteger = true;
            return (float)k;
        }
    }

    isInteger = false;

    if(std::fabs((double)imageHeight/ratio - (double)stackHeight) > 1.0)
    {
        cout << "The input stack (" << stackWidth << " x " << stackHeight << ") does not have the proportions of the unbinned image ("
             << imageWidth << " x " << imageHeight << "): the scales " << ratio << " (x) and " << (double)imageHeight/(double)stackHeight << " (y) differ!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    return (float)ratio;
}

/* One scheme for both modes, as Warp does it: PixelSize is the unbinned pixel size and all sizes and positions (FULLIMAGE,
 * WIDTH, THICKNESS, SHIFT, the axis offset of OFFSET) are in unbinned pixels; in Warp mode the image and volume sizes
 * and the pixel size default to the XML. The scale of the input stack follows from its size, the stack pixel size is
 * PixelSize times the scale (or, with UsePixelSizeFromHeader, the header pixel size, PixelSize then being the header
 * pixel size divided by the scale). The output has ReconstructionPixelSize (default: the stack pixel size), its sizes
 * are the unbinned sizes divided by f = ReconstructionPixelSize / PixelSize: in IMOD mode as tilt scales them, by
 * IMAGEBINNED b for an integer factor (FULLIMAGE rounded up, (n + b - 1) / b; WIDTH and THICKNESS rounded down, n / b)
 * and by ExpandedByFactor otherwise (FULLIMAGE and WIDTH to the nearest integer, THICKNESS truncated); in Warp mode
 * rounded to even numbers as Warp's BinnedVolumeDimensions. In IMOD mode the volume height is the height of the input
 * stack (tilt's default slice range) and, without WIDTH, the volume width is the width of the input stack, both scaled to
 * the output pixel size; FULLIMAGE then sets only the aligned image. SHIFT and the axis offset are divided by f and
 * stay fractional, as in tilt.
 */
void ParameterSetup::setupSampling(const InputDefaults& input, novaCTF::Vec2ui stackSize, float headerPixelSize, bool volumeFromInput[3])
{
    bool warp = (inputMode=="warp");

    // Unbinned image: FULLIMAGE, or the image size of the Warp XML
    unsigned int imageWidth = fullImageWidth;
    unsigned int imageHeight = fullImageHeight;
    if(!setFullImage)
    {
        imageWidth = (unsigned int)std::nearbyint(inputPixels(input.imageDimensions[0],input));
        imageHeight = (unsigned int)std::nearbyint(inputPixels(input.imageDimensions[1],input));
    }

    if(imageWidth==0 || imageHeight==0)
    {
        cout << "The size of the unbinned images is not known, FULLIMAGE (unbinned pixels) has to be set!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    bool integerScale;
    stackScale = computeStackScale(imageWidth,imageHeight,stackSize.x,stackSize.y,integerScale);

    // Unbinned pixel size: PixelSize, the stack header, the Warp XML
    string pixelSizeSource;
    if(setPixelSize)
    {
        pixelSizeSource = "PixelSize";
        if(usePixelSizeFromHeader)
            cout << "PixelSize " << pixelSize << " overrides the value from the stack header (" << headerPixelSize << " / " << stackScale << ")" << endl;
        else if(input.hasPixelSize)
            cout << "PixelSize " << pixelSize << " overrides the value from the input (" << input.pixelSize << ")" << endl;
    }
    else if(usePixelSizeFromHeader)
    {
        if(headerPixelSize <= 0.0f)
        {
            cout << "The header of the input stack does not contain a pixel size (UsePixelSizeFromHeader)!" << endl << endl;
            exit(EXIT_FAILURE);
        }

        pixelSize = headerPixelSize/stackScale;
        pixelSizeSource = "stack header";
    }
    else if(input.hasPixelSize)
    {
        pixelSize = input.pixelSize;
        pixelSizeSource = "Warp XML";
    }
    else
    {
        cout << "PixelSize (unbinned, in nm) has to be set!" << endl << endl;
        exit(EXIT_FAILURE);
    }
    setPixelSize = true;

    stackPixelSize = (pixelSizeSource=="stack header") ? headerPixelSize : pixelSize*stackScale;

    // Output pixel size: ReconstructionPixelSize, at least the stack pixel size
    if(!setReconstructionPixelSize)
        reconstructionPixelSize = stackPixelSize;
    else if(reconstructionPixelSize < stackPixelSize*(1.0f - 1.0e-5f))
    {
        cout << "ReconstructionPixelSize (" << reconstructionPixelSize << ") has to be larger than or equal to the pixel size of the input stack (" << stackPixelSize << ")!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    unbinnedPixelsPerVoxel = reconstructionPixelSize/pixelSize;
    double factor = (double)unbinnedPixelsPerVoxel;
    unsigned int integerFactor = (unsigned int)std::nearbyint(factor);
    bool isIntegerFactor = integerFactor >= 1 && std::fabs(factor - (double)integerFactor) <= 1.0e-4*factor;

    /* Size in voxels. IMOD mode as tilt.cpp: with an integer factor b (IMAGEBINNED) FULLIMAGE is rounded up (nxFull,
     * nyFull), WIDTH and THICKNESS down (mIwidth, mIthickBP); with a non-integer factor (ExpandedByFactor) FULLIMAGE
     * and WIDTH go to the nearest integer (B3DNINT, floor(n / f + 0.5)) and THICKNESS is truncated (int = int / float).
     * Warp mode rounds to even numbers.
     */
    enum SizeKind { FULL_IMAGE, WIDTH, THICKNESS };
    auto outputSize = [&](double unbinned, SizeKind kind) -> unsigned int
    {
        if(warp)
            return (unsigned int)(std::nearbyint(unbinned/factor/2.0)*2.0);
        if(isIntegerFactor)
            return (kind==FULL_IMAGE) ? ((unsigned int)unbinned + integerFactor - 1)/integerFactor : (unsigned int)unbinned/integerFactor;
        if(kind==THICKNESS)
            return (unsigned int)(unbinned/factor);
        return (unsigned int)std::floor(unbinned/factor + 0.5);
    };

    // Unbinned volume: WIDTH, FULLIMAGE and THICKNESS, or the volume size of the Warp XML
    double inputVolume[3];
    for(int i=0; i<3; i++)
    {
        inputVolume[i] = inputPixels(input.volumeDimensions[i],input);
        volumeFromInput[i] = false;
    }

    /* Width without WIDTH and height: in IMOD mode the input stack width (tilt's mNxProj) and height (tilt's default
     * slice range, mNyProj) scaled to the output pixel size, exactly the stack size if the output has the stack pixel
     * size; in Warp mode FULLIMAGE
     */
    bool stackWidthDefault = !warp && !setWidth;
    bool stackHeightDefault = !warp;
    bool outputHasStackPixelSize = std::fabs(reconstructionPixelSize - stackPixelSize) <= 1.0e-5f*reconstructionPixelSize;
    double defaultWidth = stackWidthDefault ? (double)stackSize.x*stackScale : (double)fullImageWidth;
    double defaultHeight = stackHeightDefault ? (double)stackSize.y*stackScale : (double)fullImageHeight;

    double unbinnedVolume[3] = {(double)(setWidth ? width : defaultWidth), defaultHeight, (double)depth};
    bool explicitSize[3] = {setWidth || setFullImage, setFullImage, setThickness};
    const char* names[3] = {"width (WIDTH, FULLIMAGE)", "height (FULLIMAGE)", "thickness (THICKNESS)"};
    for(int i=0; i<3; i++)
    {
        if(inputVolume[i] <= 0.0)
            continue;

        if(explicitSize[i])
            cout << "The volume " << names[i] << " " << unbinnedVolume[i] << " overrides the value from the input (" << inputVolume[i] << ")" << endl;
        else
        {
            unbinnedVolume[i] = inputVolume[i];
            volumeFromInput[i] = true;
        }
    }

    // The width and height round as WIDTH if given or taken from the stack, as FULLIMAGE otherwise
    unsigned int volumeWidth = outputSize(unbinnedVolume[0],(setWidth || stackWidthDefault) ? WIDTH : FULL_IMAGE);
    if(stackWidthDefault && outputHasStackPixelSize)
        volumeWidth = stackSize.x;

    unsigned int volumeHeight = outputSize(unbinnedVolume[1],stackHeightDefault ? WIDTH : FULL_IMAGE);
    if(stackHeightDefault && outputHasStackPixelSize)
        volumeHeight = stackSize.y;

    volumeDimensions = novaCTF::Vec3ui(volumeWidth,volumeHeight,outputSize(unbinnedVolume[2],THICKNESS));

    // Aligned image: the unbinned image (FULLIMAGE, or the image size of the Warp XML)
    alignedImageDimensions.x = outputSize(imageWidth,FULL_IMAGE);
    alignedImageDimensions.y = outputSize(imageHeight,FULL_IMAGE);

    zShift.x = (float)(zShiftX/factor);
    zShift.y = (float)(zShiftY/factor);		//actually shift in Z direction

    cout << "Unbinned pixel size: " << pixelSize << " nm (" << pixelSizeSource << ")" << endl;
    cout << "Unbinned image: " << imageWidth << " x " << imageHeight << " pixels" << (setFullImage ? " (FULLIMAGE)" : " (Warp XML)")
         << ", unbinned volume: " << unbinnedVolume[0] << " x " << unbinnedVolume[1] << " x " << unbinnedVolume[2] << " pixels" << endl;
    cout << "Input stack: " << stackSize.x << " x " << stackSize.y << " pixels, scale " << stackScale << (integerScale ? " (binned)" : " (ratio of the sizes)")
         << ", stack pixel size " << stackPixelSize << " nm" << endl;
    cout << "Output: pixel size " << reconstructionPixelSize << " nm (" << unbinnedPixelsPerVoxel << " unbinned pixels per voxel), volume "
         << volumeDimensions.x << " x " << volumeDimensions.y << " x " << volumeDimensions.z << " voxels, aligned image "
         << alignedImageDimensions.x << " x " << alignedImageDimensions.y << " ("
         << (warp ? "Warp rounding: nearest even number"
                  : (isIntegerFactor ? "IMOD tilt rounding (IMAGEBINNED): FULLIMAGE up, WIDTH and THICKNESS down"
                                     : "IMOD tilt rounding (ExpandedByFactor): FULLIMAGE and WIDTH nearest, THICKNESS truncated"))
         << (stackWidthDefault ? ", width and height from the input stack" : (stackHeightDefault ? ", height from the input stack" : "")) << ")" << endl;
}

/* Pixel size of the input stack from its MRC header (UsePixelSizeFromHeader), converted to nm by the caller. An
 * explicit PixelSize overrides it and the override is printed.
 */
void ParameterSetup::setHeaderPixelSize(float headerPixelSize)
{
    if(setPixelSize)
    {
        cout << "PixelSize " << pixelSize << " overrides the value from the stack header (" << headerPixelSize << ")" << endl;
        return;
    }

    if(headerPixelSize <= 0.0f)
    {
        cout << "The header of the input stack does not contain a pixel size (UsePixelSizeFromHeader)!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    pixelSize = headerPixelSize;
    setPixelSize = true;
    cout << "PixelSize from the stack header: " << pixelSize << " nm" << endl;
}

void ParameterSetup::initSetFlags()
{
    setPixelSize = false;
    setReconstructionPixelSize = false;
    setWidth = false;
    setFullImage = false;
    setThickness = false;
    setVolt = false;
    setCs = false;
    setAmplitude = false;
    setFlipHandedness = false;
}

ParameterSetup::ParameterSetup(std::vector<string> argList)
{
    initVariables();
    initSetFlags();


    //check if tilt.com is among the parameters and if so parse it first - the command line parameters have more priority and can later on change any parameters set by tilt.com
    for(std::vector<string>::iterator it=argList.begin(); it!=argList.end();it++)
    {
        if((*it)=="-param")
        {
            std::vector<string>::iterator nextArgument = it+1;
            cout << "Parsing the following parameter file: " << *nextArgument << endl;
            parseComFile((*nextArgument));
        }
    }

    parseCommandLine(argList);

    checkInputMode();

    if(!skipProjectionsList.empty())
    {
        //skipProjections = skipProjectionsList;
        cout << "WARNING: parameters EXCLUDELIST or EXCLUDELIST2 are currently not supported and will be ignored!" << endl;
        cout << "Make sure that your input stack contains only the projections you want to use and that the tilt angle file and the defocus file have corresponding number and order of lines!" << endl;
    }

    // The sizes in voxels follow from the input stack (setupSampling)
}

ParameterSetup::~ParameterSetup()
{}

novaCTF::Vec3ui ParameterSetup::VolumeDimensions()
{
    return volumeDimensions;
}

novaCTF::Vec2ui ParameterSetup::AlignedImageDimensions()
{
    return alignedImageDimensions;
}

string ParameterSetup::InputStackName()
{
    return inputStackName;
}

string ParameterSetup::TiltAnglesFilename()
{
    return tiltAnglesFilename;
}

string ParameterSetup::OutputFilename()
{
    return outputFilename;
}

float ParameterSetup::XAxisTilt()
{
    return xAxisTilt;
}

// The axis offset is given in unbinned pixels
novaCTF::Vec2f ParameterSetup::Offset()
{
    return novaCTF::Vec2f(offset.x,offset.y/unbinnedPixelsPerVoxel);
}

std::set<unsigned int> ParameterSetup::ExcludedProjections()
{
    return excludedProjections;
}

novaCTF::Vec2f ParameterSetup::ZShift()
{
    return zShift;
}

novaCTF::Vec2f ParameterSetup::ShiftAsGiven()
{
    return novaCTF::Vec2f(zShiftX,zShiftY);
}

unsigned int ParameterSetup::OutputMode()
{
    return outputMode;
}

bool ParameterSetup::UseRadialFilter()
{
    return useRadialFilter;
}

novaCTF::VolumeThickness ParameterSetup::VolumeThicknessType()
{
    return volumeThicknessType;
}

bool ParameterSetup::UseScaling()
{
    return useScaling;
}

float ParameterSetup::RadialCutOff()
{
    return radialCutOff;
}

float ParameterSetup::RadialFallOff()
{
    return radialFallOff;
}

float ParameterSetup::Scaling()
{
    return scaling;
}

float ParameterSetup::PixelSize()
{
    if(!setPixelSize)
    {
        cout << "PixelSize (in nm) has to be set!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    return pixelSize;
}

// The values below are set by setupSampling
float ParameterSetup::ReconstructionPixelSize()
{
    return reconstructionPixelSize;
}

float ParameterSetup::StackPixelSize()
{
    return stackPixelSize;
}

float ParameterSetup::StackScale()
{
    return stackScale;
}

float ParameterSetup::UnbinnedPixelsPerVoxel()
{
    return unbinnedPixelsPerVoxel;
}

float ParameterSetup::ScalingOffset()
{
    return scalingOffset;
}

string ParameterSetup::DefocusFile()
{
    return defocusFile;
}

string ParameterSetup::DefocusFileFormat()
{
    if(defocusFileFormat.empty())
    {
        cout << "DefocusFileFormat (ctffind4, ctffind5, gctf or text) has to be set!" << endl << endl;
        exit(EXIT_FAILURE);
    }

    return defocusFileFormat;
}

string ParameterSetup::AlignmentFile()
{
    return alignmentFile;
}

string ParameterSetup::DoseFile()
{
    return doseFile;
}

bool ParameterSetup::Use3DCTF()
{
    return use3DCTF;
}

bool ParameterSetup::UseGPU()
{
    return useGPU;
}

bool ParameterSetup::FilterProjections()
{
    return filterProjections;
}
string ParameterSetup::DefocusShiftFile()
{
    return defocusShiftFile;
}
float ParameterSetup::DefocusStep()
{
    return defocusStep;
}

bool ParameterSetup::UseAdditionalShift()
{
    return useAdditionalShift;
}

novaCTF::VolumeRotation ParameterSetup::StackOrientation()
{
    return stackOrientation;
}

int ParameterSetup::Binning()
{
    return binning;
}

float ParameterSetup::Amplitude()
{
    return amplitude;
}

float ParameterSetup::Cs()
{
    return cs;
}

float ParameterSetup::Evk()
{
    return evk;
}

std::string ParameterSetup::CtfCorrectionType()
{
    return ctfCorrectionType;
}

float ParameterSetup::MemoryLimit()
{
    return memoryLimit;
}

bool ParameterSetup::CorrectAstigmatism()
{
    return correctAstigmatism;
}

bool ParameterSetup::UseFakeSirtIterations()
{
    return useFakeSirtIterations;
}
int ParameterSetup::FakeSirtIterations()
{
    return fakeSirtIterations;
}

bool ParameterSetup::UseInputEdgeFill()
{
    return useInputEdgeFill;
}
float ParameterSetup::EdgeFill()
{
    return edgeFill;
}

bool ParameterSetup::UseSteepRampFilter()
{
    return useSteepRampFilter;
}

string ParameterSetup::InputMode()
{
    return inputMode;
}

string ParameterSetup::WarpXml()
{
    return warpXml;
}

int ParameterSetup::GPUBlockSize()
{
    return gpuBlockSize;
}

bool ParameterSetup::UseOverlapWeighting()
{
    return useOverlapWeighting;
}

int ParameterSetup::OverlapWeightingType()
{
    return overlapWeightingType;
}

float ParameterSetup::OverlapWeightingFactor()
{
    return overlapWeightingFactor;
}

string ParameterSetup::DoseWeighting()
{
    return doseWeighting;
}

string ParameterSetup::DenoisingHalves()
{
    return denoisingHalves;
}

string ParameterSetup::InputStackNameEven()
{
    return inputStackNameEven;
}

string ParameterSetup::InputStackNameOdd()
{
    return inputStackNameOdd;
}

int ParameterSetup::LocalModelSpacing()
{
    return localModelSpacing;
}

bool ParameterSetup::UsePixelSizeFromHeader()
{
    return usePixelSizeFromHeader;
}

string ParameterSetup::LocalAlignmentFile()
{
    return localAlignmentFile;
}

string ParameterSetup::ZFactorFile()
{
    return zFactorFile;
}

string ParameterSetup::ParticleFile()
{
    return particleFile;
}

string ParameterSetup::ParticleFileFormat()
{
    return particleFileFormat;
}

float ParameterSetup::CoordinatePixelSize()
{
    return coordinatePixelSize;
}

string ParameterSetup::Tomogram()
{
    return tomogram;
}

int ParameterSetup::SubtomoSize()
{
    return subtomoSize;
}

string ParameterSetup::SubtomoName()
{
    return subtomoName;
}

string ParameterSetup::SubtomoFormat()
{
    return subtomoFormat;
}

int ParameterSetup::JobCount()
{
    return jobCount;
}

int ParameterSetup::JobIndex()
{
    return jobIndex;
}

int ParameterSetup::FlipHandedness()
{
    return flipHandedness;
}
