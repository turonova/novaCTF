#pragma once

#include <string>
#include <vector>
#include "localModel.h"

/* Local alignment of etomo (tiltalign LocalOutputFile, tilt.com LOCALFILE) applied as the IMOD program tilt applies it
 * (tilt.cpp: reading in inputParameters, localFactors, localProjFactors). The volume is covered by a grid of local areas
 * in the aligned image; each area has, for each view, a change of the tilt angle, optionally a change of the x-axis
 * tilt, and a 2D transform of the aligned image. A voxel is projected with the angles of the four areas around it, each
 * projection is transformed by the transform of its area, and the four positions are combined bilinearly. The
 * position in the aligned image is mapped to the raw image by the global model (as tilt does with the transforms of
 * the raw stack), its depth along the beam is combined in the same way.
 */
class ImodLocalModel : public LocalModel
{
public:

    struct Setup
    {
        std::string fileName;
        unsigned int numberOfProjections;
        std::vector<float> tiltAngles;      // degrees, without OFFSET
        float angleOffset;                  // OFFSET, degrees
        float xAxisTilt;                    // degrees
        float binning;                      // unbinned pixels per voxel (the former IMAGEBINNED), the file is in unbinned pixels
        float unbinnedPixelSize;            // Angstroms, with the pixel size of the file it gives the local scale
        bool useZFactors;                   // ZFACTORFILE was given: the z factors of the file are applied
        float volumeCenter[3];              // voxel at the center of the reconstructed volume (reference of the depth)
    };

    ImodLocalModel(Setup aSetup);

    LatticeValue evaluate(unsigned int projIndex, const novaCTF::TiltModel& globalModel, float x, float y, float z) const override;

private:

    // Angles and transform of one area for one view, with the conventions of tilt
    struct AreaView
    {
        float cosBeta;
        float sinBeta;      // sine of the negative tilt angle
        float cosAlpha;
        float sinAlpha;     // negative sine of the x-axis tilt
        float a11;          // transform of the aligned image around its center, shifts in reconstruction pixels
        float a12;
        float a21;
        float a22;
        float dx;
        float dy;
        float zFactorX;     // shift per unit of z, negated as in tilt
        float zFactorY;
    };

    struct Position
    {
        float x;            // relative to the center of the aligned image (reconstruction pixels)
        float y;
        float w;            // along the beam (reconstruction pixels)
    };

    void read();
    void localFactors(float x, float y, int indices[4], float factors[4]) const;
    Position position(unsigned int projIndex, const novaCTF::TiltModel& globalModel, float x, float y, float z) const;

    Setup setup;

    int numberOfAreasX;
    int numberOfAreasY;
    int startX;             // position of the first area and the spacing of the areas in the aligned image
    int startY;             // (IMOD coordinates, reconstruction pixels)
    int spacingX;
    int spacingY;

    std::vector<AreaView> areaViews;    // area (x fastest) * numberOfProjections + projection
};
