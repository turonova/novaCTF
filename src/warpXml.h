#pragma once

#include <string>
#include <vector>
#include "warpGrids.h"

/* Metadata of a tilt series written by Warp/WarpTools or MissAlignment (tilt series XML), read as Warp's
 * TiltSeries.LoadMeta reads it: elements are searched anywhere in the document, unknown elements and attributes are
 * ignored and missing grids get Warp's defaults. All per-tilt arrays are in the order of the XML.
 */
class WarpTiltSeriesXml
{
public:

    struct GridInfo
    {
        std::string name;
        int width;
        int height;
        int depth;
        int duration;       // 0 for 3D grids
    };

    WarpTiltSeriesXml(std::string aFileName);

    unsigned int getNumberOfTilts();

    std::vector<float>& getAngles();            // degrees
    std::vector<float>& getDose();              // accumulated dose in e/A^2
    std::vector<bool>& getUseTilt();
    std::vector<float>& getAxisAngles();        // degrees
    std::vector<float>& getAxisOffsetsX();      // Angstroms, in image space
    std::vector<float>& getAxisOffsetsY();
    std::vector<float>& getDefocus();           // flat values of GridCTF: micrometers, positive for underfocus
    std::vector<float>& getDefocusDelta();      // flat values of GridCTFDefocusDelta: micrometers
    std::vector<float>& getDefocusAngle();      // flat values of GridCTFDefocusAngle: degrees
    std::vector<float>& getPhaseShift();        // flat values of GridCTFPhase: in units of pi

    float getLevelAngleX();                     // degrees
    float getLevelAngleY();                     // degrees
    bool getAreAnglesInverted();
    float getImageDimensionX();                 // Angstroms, 0 if not present
    float getImageDimensionY();
    float getVolumeDimension(int axis);         // Angstroms, 0 if not present
    float getMagnificationCorrection(int row, int column);

    // Values of the CTF node; has... is false if the value is not in the XML
    bool hasVoltage();
    float getVoltage();                         // kV
    bool hasCs();
    float getCs();                              // mm
    bool hasAmplitude();
    float getAmplitude();
    bool hasPixelSize();
    float getPixelSize();                       // Angstroms

    const CubicGrid& getGrid(std::string name);             // CubicGrid by its XML name
    const LinearGrid4D& getLinearGrid(std::string name);    // LinearGrid4D by its XML name

    std::vector<GridInfo>& getGrids();

private:

    void read();

    std::string fileName;

    std::vector<float> angles;
    std::vector<float> dose;
    std::vector<bool> useTilt;
    std::vector<float> axisAngles;
    std::vector<float> axisOffsetsX;
    std::vector<float> axisOffsetsY;
    std::vector<float> defocus;
    std::vector<float> defocusDelta;
    std::vector<float> defocusAngle;
    std::vector<float> phaseShift;

    float levelAngleX;
    float levelAngleY;
    bool areAnglesInverted;
    float imageDimensionX;
    float imageDimensionY;
    float volumeDimensions[3];
    float magnification[2][2];

    bool voltageSet;
    float voltage;
    bool csSet;
    float cs;
    bool amplitudeSet;
    float amplitude;
    bool pixelSizeSet;
    float pixelSize;

    std::vector<std::string> cubicGridNames;
    std::vector<CubicGrid> cubicGrids;
    std::vector<std::string> linearGridNames;
    std::vector<LinearGrid4D> linearGrids;

    std::vector<GridInfo> grids;
};
