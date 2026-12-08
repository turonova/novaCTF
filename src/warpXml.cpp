#include "warpXml.h"
#include "tinyxml2.h"
#include "exception.h"
#include <iostream>
#include <sstream>
#include <algorithm>
#include <stdlib.h>

using namespace std;
using namespace tinyxml2;

// First element with the given name anywhere below the element, in document order (Warp reads "//Name")
static XMLElement* findElement(XMLElement* element, const char* name)
{
    for(XMLElement* child = element->FirstChildElement(); child!=nullptr; child = child->NextSiblingElement())
    {
        if(string(child->Name())==name)
            return child;

        XMLElement* found = findElement(child, name);
        if(found!=nullptr)
            return found;
    }

    return nullptr;
}

// Values of a per-tilt element, written as one value per line
static vector<string> splitValues(XMLElement* element)
{
    vector<string> values;

    if(element==nullptr || element->GetText()==nullptr)
        return values;

    stringstream text(element->GetText());
    string value;

    while(text >> value)
        values.push_back(value);

    return values;
}

static vector<float> readFloats(XMLElement* root, const char* name, size_t numberOfTilts, float defaultValue)
{
    XMLElement* element = findElement(root, name);

    if(element==nullptr)
        return vector<float>(numberOfTilts, defaultValue);

    vector<string> values = splitValues(element);

    if(values.size()!=numberOfTilts)
    {
        cout << "The Warp XML element " << name << " has " << values.size() << " values instead of " << numberOfTilts << "!" << endl;
        exit(EXIT_FAILURE);
    }

    vector<float> result;
    for(size_t i=0; i<values.size(); i++)
        result.push_back((float)atof(values[i].c_str()));

    return result;
}

// .NET writes booleans as True/False
static bool parseBool(string value)
{
    std::transform(value.begin(), value.end(), value.begin(), ::tolower);
    return value=="true";
}

// Comma separated floats of an attribute (Warp's float2, float3 and Matrix2 attributes)
static vector<float> parseAttributeFloats(XMLElement* element, const char* name)
{
    vector<float> result;
    const char* attribute = element->Attribute(name);

    if(attribute==nullptr)
        return result;

    string value(attribute);
    std::replace(value.begin(), value.end(), ',', ' ');
    stringstream parts(value);
    string part;

    while(parts >> part)
        result.push_back((float)atof(part.c_str()));

    return result;
}

// CubicGrid.Load: dimensions and margins as attributes, one Node element per value
static CubicGrid loadCubicGrid(XMLElement* element, CubicGrid defaultGrid)
{
    if(element==nullptr)
        return defaultGrid;

    int width = element->IntAttribute("Width", 1);
    int height = element->IntAttribute("Height", 1);
    int depth = element->IntAttribute("Depth", 1);

    vector<float> values((size_t)width*height*depth, 0.0f);

    for(XMLElement* node = element->FirstChildElement("Node"); node!=nullptr; node = node->NextSiblingElement("Node"))
    {
        size_t index = ((size_t)node->IntAttribute("Z")*height + node->IntAttribute("Y"))*width + node->IntAttribute("X");
        if(index < values.size())
            values[index] = node->FloatAttribute("Value");
    }

    return CubicGrid(width, height, depth, values, element->FloatAttribute("MarginX", 0.0f), element->FloatAttribute("MarginY", 0.0f), element->FloatAttribute("MarginZ", 0.0f));
}

// LinearGrid4D.Load
static LinearGrid4D loadLinearGrid(XMLElement* element)
{
    if(element==nullptr)
        return LinearGrid4D();

    int width = element->IntAttribute("Width", 1);
    int height = element->IntAttribute("Height", 1);
    int depth = element->IntAttribute("Depth", 1);
    int duration = element->IntAttribute("Duration", 1);

    vector<float> values((size_t)width*height*depth*duration, 0.0f);

    for(XMLElement* node = element->FirstChildElement("Node"); node!=nullptr; node = node->NextSiblingElement("Node"))
    {
        size_t index = (((size_t)node->IntAttribute("W")*depth + node->IntAttribute("Z"))*height + node->IntAttribute("Y"))*width + node->IntAttribute("X");
        if(index < values.size())
            values[index] = node->FloatAttribute("Value");
    }

    return LinearGrid4D(width, height, depth, duration, values);
}

// Value of <Param Name="name" Value="..."/> in the element (XMLHelper.LoadParamNode)
static bool readParam(XMLElement* element, const char* name, float& value)
{
    if(element==nullptr)
        return false;

    for(XMLElement* param = element->FirstChildElement("Param"); param!=nullptr; param = param->NextSiblingElement("Param"))
    {
        const char* paramName = param->Attribute("Name");
        const char* paramValue = param->Attribute("Value");
        if(paramName!=nullptr && paramValue!=nullptr && string(paramName)==name && paramValue[0]!='\0')
        {
            value = (float)atof(paramValue);
            return true;
        }
    }

    return false;
}

static vector<float> flatValues(const CubicGrid& grid, size_t numberOfTilts)
{
    // TiltSeries.GetTiltDefocus etc.: the flat value with the tilt index, zero if missing
    vector<float> result(numberOfTilts, 0.0f);
    const vector<float>& values = grid.flatValues();

    for(size_t t=0; t<numberOfTilts && t<values.size(); t++)
        result[t] = values[t];

    return result;
}

WarpTiltSeriesXml::WarpTiltSeriesXml(std::string aFileName)
{
    fileName = aFileName;
    read();
}

void WarpTiltSeriesXml::read()
{
    XMLDocument document;

    if(document.LoadFile(fileName.c_str())!=XML_SUCCESS)
    {
        throw ExceptionFileOpen(fileName);
    }

    XMLElement* root = document.RootElement();

    vector<string> angleValues = splitValues(findElement(root, "Angles"));
    if(angleValues.empty())
    {
        cout << "The Warp XML " << fileName << " does not contain tilt angles (Angles)!" << endl;
        exit(EXIT_FAILURE);
    }

    size_t numberOfTilts = angleValues.size();

    angles = readFloats(root, "Angles", numberOfTilts, 0.0f);
    dose = readFloats(root, "Dose", numberOfTilts, 0.0f);
    axisAngles = readFloats(root, "AxisAngle", numberOfTilts, 0.0f);
    axisOffsetsX = readFloats(root, "AxisOffsetX", numberOfTilts, 0.0f);
    axisOffsetsY = readFloats(root, "AxisOffsetY", numberOfTilts, 0.0f);

    useTilt.assign(numberOfTilts, true);
    XMLElement* useTiltElement = findElement(root, "UseTilt");
    if(useTiltElement!=nullptr)
    {
        vector<string> values = splitValues(useTiltElement);
        if(values.size()!=numberOfTilts)
        {
            cout << "The Warp XML element UseTilt has " << values.size() << " values instead of " << numberOfTilts << "!" << endl;
            exit(EXIT_FAILURE);
        }

        for(size_t i=0; i<numberOfTilts; i++)
            useTilt[i] = parseBool(values[i]);
    }

    levelAngleX = root->FloatAttribute("LevelAngleX", 0.0f);
    levelAngleY = root->FloatAttribute("LevelAngleY", 0.0f);

    const char* inverted = root->Attribute("AreAnglesInverted");
    areAnglesInverted = (inverted!=nullptr) && parseBool(inverted);

    vector<float> imageDimensions = parseAttributeFloats(root, "ImageDimensionsAngstrom");
    imageDimensionX = imageDimensions.size()==2 ? imageDimensions[0] : 0.0f;
    imageDimensionY = imageDimensions.size()==2 ? imageDimensions[1] : 0.0f;

    vector<float> volume = parseAttributeFloats(root, "VolumeDimensionsAngstrom");
    for(int i=0; i<3; i++)
        volumeDimensions[i] = volume.size()==3 ? volume[i] : 0.0f;

    // Matrix2 is written as M11, M21, M12, M22
    vector<float> m = parseAttributeFloats(root, "MagnificationCorrection");
    if(m.size()!=4)
        m = {1.0f, 0.0f, 0.0f, 1.0f};
    magnification[0][0] = m[0];
    magnification[1][0] = m[1];
    magnification[0][1] = m[2];
    magnification[1][1] = m[3];

    XMLElement* ctf = findElement(root, "CTF");
    voltageSet = readParam(ctf, "Voltage", voltage);
    csSet = readParam(ctf, "Cs", cs);
    amplitudeSet = readParam(ctf, "Amplitude", amplitude);
    pixelSizeSet = readParam(ctf, "PixelSize", pixelSize);

    // Defaults of Warp for missing grids: zero, except for the weights (one)
    const char* zeroGrids[] = {"GridCTF", "GridCTFDefocusDelta", "GridCTFDefocusAngle", "GridCTFPhase", "GridMovementX", "GridMovementY",
                               "GridDoseBfacs", "GridDoseBfacsDelta", "GridDoseBfacsAngle", "GridLocationBfacs"};
    const char* oneGrids[] = {"GridDoseWeights", "GridLocationWeights"};

    for(const char* name : zeroGrids)
    {
        cubicGridNames.push_back(name);
        cubicGrids.push_back(loadCubicGrid(findElement(root, name), CubicGrid()));
    }

    for(const char* name : oneGrids)
    {
        cubicGridNames.push_back(name);
        cubicGrids.push_back(loadCubicGrid(findElement(root, name), CubicGrid(1, 1, 1, vector<float>{1.0f}, 0.0f, 0.0f, 0.0f)));
    }

    for(const char* name : {"GridVolumeWarpX", "GridVolumeWarpY", "GridVolumeWarpZ"})
    {
        linearGridNames.push_back(name);
        linearGrids.push_back(loadLinearGrid(findElement(root, name)));
    }

    defocus = flatValues(getGrid("GridCTF"), numberOfTilts);
    defocusDelta = flatValues(getGrid("GridCTFDefocusDelta"), numberOfTilts);
    defocusAngle = flatValues(getGrid("GridCTFDefocusAngle"), numberOfTilts);
    phaseShift = flatValues(getGrid("GridCTFPhase"), numberOfTilts);

    for(XMLElement* element = root->FirstChildElement(); element!=nullptr; element = element->NextSiblingElement())
    {
        string name = element->Name();
        if(name.compare(0,4,"Grid")==0)
        {
            GridInfo grid;
            grid.name = name;
            grid.width = element->IntAttribute("Width", 1);
            grid.height = element->IntAttribute("Height", 1);
            grid.depth = element->IntAttribute("Depth", 1);
            grid.duration = element->IntAttribute("Duration", 0);
            grids.push_back(grid);
        }
    }
}

unsigned int WarpTiltSeriesXml::getNumberOfTilts()
{
    return angles.size();
}

std::vector<float>& WarpTiltSeriesXml::getAngles()
{
    return angles;
}

std::vector<float>& WarpTiltSeriesXml::getDose()
{
    return dose;
}

std::vector<bool>& WarpTiltSeriesXml::getUseTilt()
{
    return useTilt;
}

std::vector<float>& WarpTiltSeriesXml::getAxisAngles()
{
    return axisAngles;
}

std::vector<float>& WarpTiltSeriesXml::getAxisOffsetsX()
{
    return axisOffsetsX;
}

std::vector<float>& WarpTiltSeriesXml::getAxisOffsetsY()
{
    return axisOffsetsY;
}

std::vector<float>& WarpTiltSeriesXml::getDefocus()
{
    return defocus;
}

std::vector<float>& WarpTiltSeriesXml::getDefocusDelta()
{
    return defocusDelta;
}

std::vector<float>& WarpTiltSeriesXml::getDefocusAngle()
{
    return defocusAngle;
}

std::vector<float>& WarpTiltSeriesXml::getPhaseShift()
{
    return phaseShift;
}

float WarpTiltSeriesXml::getLevelAngleX()
{
    return levelAngleX;
}

float WarpTiltSeriesXml::getLevelAngleY()
{
    return levelAngleY;
}

bool WarpTiltSeriesXml::getAreAnglesInverted()
{
    return areAnglesInverted;
}

float WarpTiltSeriesXml::getImageDimensionX()
{
    return imageDimensionX;
}

float WarpTiltSeriesXml::getImageDimensionY()
{
    return imageDimensionY;
}

float WarpTiltSeriesXml::getVolumeDimension(int axis)
{
    return volumeDimensions[axis];
}

float WarpTiltSeriesXml::getMagnificationCorrection(int row, int column)
{
    return magnification[row][column];
}

bool WarpTiltSeriesXml::hasVoltage()
{
    return voltageSet;
}

float WarpTiltSeriesXml::getVoltage()
{
    return voltage;
}

bool WarpTiltSeriesXml::hasCs()
{
    return csSet;
}

float WarpTiltSeriesXml::getCs()
{
    return cs;
}

bool WarpTiltSeriesXml::hasAmplitude()
{
    return amplitudeSet;
}

float WarpTiltSeriesXml::getAmplitude()
{
    return amplitude;
}

bool WarpTiltSeriesXml::hasPixelSize()
{
    return pixelSizeSet;
}

float WarpTiltSeriesXml::getPixelSize()
{
    return pixelSize;
}

const CubicGrid& WarpTiltSeriesXml::getGrid(std::string name)
{
    for(size_t i=0; i<cubicGridNames.size(); i++)
        if(cubicGridNames[i]==name)
            return cubicGrids[i];

    cout << "Unknown Warp grid: " << name << endl;
    exit(EXIT_FAILURE);
}

const LinearGrid4D& WarpTiltSeriesXml::getLinearGrid(std::string name)
{
    for(size_t i=0; i<linearGridNames.size(); i++)
        if(linearGridNames[i]==name)
            return linearGrids[i];

    cout << "Unknown Warp grid: " << name << endl;
    exit(EXIT_FAILURE);
}

std::vector<WarpTiltSeriesXml::GridInfo>& WarpTiltSeriesXml::getGrids()
{
    return grids;
}
