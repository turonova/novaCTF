#pragma once

#include <vector>
#include "common.h"
#include "localModel.h"
#include "warpGrids.h"
#include "warpXml.h"

/* Projection model of Warp (TiltSeries.GetPositionInAllTilts) for the sections of the input stack, including the
 * volume warp grids, the image movement grids, the defocus grid and the size rounding of the tilt images
 * (MagnificationCorrection is not applied). Voxel (x, y, z) of the reconstruction is the point volumeCenter + (voxel - centerVoxel) * pixel size in
 * Warp's volume coordinates (Angstroms).
 */
class WarpModel : public LocalModel
{
public:

    struct Setup
    {
        std::vector<unsigned int> tiltOfSection;    // tilt of the XML for each section of the stack
        float stackPixelSize;                       // Angstroms
        float reconstructionPixelSize;              // Angstroms
        novaCTF::Vec3f centerVoxel;                 // voxel at the volume center of Warp
        novaCTF::Vec3f referenceVoxel;              // center of the reconstructed volume (reference of the defocus planes)
        float axisOffset;                           // tilt axis offset (OFFSET), reconstruction pixels
        float angleOffset;                          // OFFSET, degrees
        float alignedWidth;                         // aligned image (FULLIMAGE), reconstruction pixels
        float alignedHeight;
        int stackWidth;
        int stackHeight;
        float defaultVolumeDimensions[3];           // Angstroms, used if the XML has no VolumeDimensionsAngstrom
    };

    struct DoseWeights
    {
        float scale;
        float bfactor;          // A^2
        float bfactorDelta;     // A^2
        float bfactorAngle;     // degrees
    };

    WarpModel(WarpTiltSeriesXml& aXml, Setup aSetup);

    LatticeValue evaluate(unsigned int projIndex, const novaCTF::TiltModel& globalModel, float x, float y, float z) const override;

    // Defocus (micrometers) at the voxel: GridCTF at the unwarped point plus the depth
    float defocusAt(unsigned int projIndex, float x, float y, float z) const;

    // TiltSeries.GetCTFsForOneParticle with weighted = true, useglobalweights = false, at the voxel (x, y)
    DoseWeights doseWeights(unsigned int projIndex, float x, float y) const;

    // True if any grid changes the positions or the defocus within a tilt
    bool hasLocalGrids() const;

    // True if the location dose grids vary in x/y (they are evaluated at the chunk center)
    bool locationDoseGridsVary() const;

    // Size rounding factors of the tilt images (TiltSeries.SetScaledImageGeometry)
    float getSizeRoundingX() const;
    float getSizeRoundingY() const;

    // Center of the tilt images in raw pixels
    novaCTF::Vec2f getImageCenter() const;

    float getMagnification(int row, int column) const;

    // Defocus at the reference voxel for each section (Angstroms)
    float getReferenceDefocus(unsigned int projIndex) const;

private:

    struct Matrix3
    {
        float m[3][3];
    };

    struct Point
    {
        float alignedX;     // after the tilt, before the in-plane rotation (Angstroms)
        float alignedY;
        float imageX;       // position in the tilt image (Angstroms) before the movement grids
        float imageY;
        float depth;        // position along the beam (Angstroms)
        float gridX;        // normalized volume coordinates of the unwarped point
        float gridY;
    };

    static Matrix3 euler(float rot, float tilt, float psi);
    static Matrix3 rotateX(float angle);
    static Matrix3 multiply(const Matrix3& a, const Matrix3& b);

    Point transform(unsigned int projIndex, float x, float y, float z) const;

    Setup setup;

    std::vector<float> angles;          // XML angles (without LevelAngleY)
    std::vector<float> dose;
    std::vector<bool> useTilt;
    std::vector<float> axisOffsetsX;
    std::vector<float> axisOffsetsY;
    std::vector<Matrix3> tiltMatrices;
    std::vector<Matrix3> tiltMatricesFlipped;
    std::vector<Matrix3> inPlaneRotations;
    bool areAnglesInverted;

    float volumeDimensions[3];          // Angstroms
    float imageDimensions[2];           // Angstroms
    float sizeRounding[2];
    float magnification[2][2];
    float gridStep;
    float minDose;
    float doseStep;

    CubicGrid gridCTF;
    CubicGrid gridMovementX;
    CubicGrid gridMovementY;
    LinearGrid4D gridVolumeWarpX;
    LinearGrid4D gridVolumeWarpY;
    LinearGrid4D gridVolumeWarpZ;
    CubicGrid gridDoseWeights;
    CubicGrid gridDoseBfacs;
    CubicGrid gridDoseBfacsDelta;
    CubicGrid gridDoseBfacsAngle;
    CubicGrid gridLocationWeights;
    CubicGrid gridLocationBfacs;

    std::vector<float> referenceDefocus;    // defocus at the volume center for each section (Angstroms)
};
