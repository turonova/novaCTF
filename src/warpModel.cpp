#include "warpModel.h"
#include <math.h>
#include <algorithm>
#include <iostream>

using namespace std;

static const float degreesToRadians = (float)(M_PI/180.0);

WarpModel::WarpModel(WarpTiltSeriesXml& aXml, Setup aSetup)
{
    setup = aSetup;

    angles = aXml.getAngles();
    dose = aXml.getDose();
    useTilt = aXml.getUseTilt();
    axisOffsetsX = aXml.getAxisOffsetsX();
    axisOffsetsY = aXml.getAxisOffsetsY();
    areAnglesInverted = aXml.getAreAnglesInverted();

    for(int i=0; i<3; i++)
        volumeDimensions[i] = aXml.getVolumeDimension(i) > 0.0f ? aXml.getVolumeDimension(i) : setup.defaultVolumeDimensions[i];

    imageDimensions[0] = aXml.getImageDimensionX() > 0.0f ? aXml.getImageDimensionX() : setup.stackWidth*setup.stackPixelSize;
    imageDimensions[1] = aXml.getImageDimensionY() > 0.0f ? aXml.getImageDimensionY() : setup.stackHeight*setup.stackPixelSize;

    // TiltSeries.SetScaledImageGeometry: the tilt images are scaled to even sizes, positions are scaled with them
    sizeRounding[0] = setup.stackWidth/(imageDimensions[0]/setup.stackPixelSize);
    sizeRounding[1] = setup.stackHeight/(imageDimensions[1]/setup.stackPixelSize);

    for(int r=0; r<2; r++)
        for(int c=0; c<2; c++)
            magnification[r][c] = aXml.getMagnificationCorrection(r,c);

    unsigned int numberOfTilts = angles.size();
    gridStep = 1.0f/(numberOfTilts - 1);
    minDose = *std::min_element(dose.begin(), dose.end());
    float maxDose = *std::max_element(dose.begin(), dose.end());
    doseStep = (maxDose > minDose) ? 1.0f/(maxDose - minDose) : 0.0f;

    // Tilt matrices of GetPositionInAllTilts (angles in degrees as in the XML, LevelAngleY and OFFSET added)
    for(unsigned int t=0; t<numberOfTilts; t++)
    {
        float tilt = (angles[t] + aXml.getLevelAngleY() + setup.angleOffset)*degreesToRadians;
        float axis = -aXml.getAxisAngles()[t]*degreesToRadians;
        float levelX = aXml.getLevelAngleX()*degreesToRadians;

        tiltMatrices.push_back(multiply(euler(0.0f, tilt, axis), rotateX(levelX)));
        tiltMatricesFlipped.push_back(multiply(euler(0.0f, -tilt, axis), rotateX(-levelX)));
        inPlaneRotations.push_back(euler(0.0f, 0.0f, axis));
    }

    gridCTF = aXml.getGrid("GridCTF");
    gridMovementX = aXml.getGrid("GridMovementX");
    gridMovementY = aXml.getGrid("GridMovementY");
    gridVolumeWarpX = aXml.getLinearGrid("GridVolumeWarpX");
    gridVolumeWarpY = aXml.getLinearGrid("GridVolumeWarpY");
    gridVolumeWarpZ = aXml.getLinearGrid("GridVolumeWarpZ");
    gridDoseWeights = aXml.getGrid("GridDoseWeights");
    gridDoseBfacs = aXml.getGrid("GridDoseBfacs");
    gridDoseBfacsDelta = aXml.getGrid("GridDoseBfacsDelta");
    gridDoseBfacsAngle = aXml.getGrid("GridDoseBfacsAngle");
    gridLocationWeights = aXml.getGrid("GridLocationWeights");
    gridLocationBfacs = aXml.getGrid("GridLocationBfacs");

    referenceDefocus.resize(setup.tiltOfSection.size());
    for(size_t i=0; i<referenceDefocus.size(); i++)
        referenceDefocus[i] = defocusAt(i,setup.referenceVoxel.x,setup.referenceVoxel.y,setup.referenceVoxel.z)*1.0e4f;
}

// Matrix3.Euler of Warp (RELION convention)
WarpModel::Matrix3 WarpModel::euler(float rot, float tilt, float psi)
{
    float ca = cos(rot);
    float cb = cos(tilt);
    float cg = cos(psi);
    float sa = sin(rot);
    float sb = sin(tilt);
    float sg = sin(psi);
    float cc = cb*ca;
    float cs = cb*sa;
    float sc = sb*ca;
    float ss = sb*sa;

    Matrix3 a;
    a.m[0][0] = cg*cc - sg*sa;
    a.m[0][1] = cg*cs + sg*ca;
    a.m[0][2] = -cg*sb;
    a.m[1][0] = -sg*cc - cg*sa;
    a.m[1][1] = -sg*cs + cg*ca;
    a.m[1][2] = sg*sb;
    a.m[2][0] = sc;
    a.m[2][1] = ss;
    a.m[2][2] = cb;

    return a;
}

// Matrix3.RotateX of Warp
WarpModel::Matrix3 WarpModel::rotateX(float angle)
{
    float c = cos(angle);
    float s = sin(angle);

    Matrix3 a = {{{1.0f, 0.0f, 0.0f}, {0.0f, c, -s}, {0.0f, s, c}}};
    return a;
}

WarpModel::Matrix3 WarpModel::multiply(const Matrix3& a, const Matrix3& b)
{
    Matrix3 r;
    for(int i=0; i<3; i++)
        for(int j=0; j<3; j++)
            r.m[i][j] = a.m[i][0]*b.m[0][j] + a.m[i][1]*b.m[1][j] + a.m[i][2]*b.m[2][j];

    return r;
}

/* Steps 1 and 2 of GetPositionInAllTilts: the voxel in Warp's volume coordinates, plus the volume warp at the dose of
 * the tilt, rotated by the tilt matrix; the tilt axis offset and the image center are added. The tilt axis offset of
 * novaCTF (OFFSET) shifts the volume and the aligned image as in the IMOD model.
 */
WarpModel::Point WarpModel::transform(unsigned int projIndex, float x, float y, float z) const
{
    unsigned int t = setup.tiltOfSection[projIndex];
    float pixelSize = setup.reconstructionPixelSize;

    float centeredX = (x - setup.centerVoxel.x - setup.axisOffset)*pixelSize;
    float centeredY = (y - setup.centerVoxel.y)*pixelSize;
    float centeredZ = (z - setup.centerVoxel.z)*pixelSize;

    Point point;
    point.gridX = (volumeDimensions[0]*0.5f + centeredX)/volumeDimensions[0];
    point.gridY = (volumeDimensions[1]*0.5f + centeredY)/volumeDimensions[1];
    float gridZ = (volumeDimensions[2]*0.5f + centeredZ)/volumeDimensions[2];
    float doseCoordinate = (dose[t] - minDose)*doseStep;

    centeredX += gridVolumeWarpX.evaluate(point.gridX,point.gridY,gridZ,doseCoordinate);
    centeredY += gridVolumeWarpY.evaluate(point.gridX,point.gridY,gridZ,doseCoordinate);
    centeredZ += gridVolumeWarpZ.evaluate(point.gridX,point.gridY,gridZ,doseCoordinate);

    const Matrix3& rotation = tiltMatrices[t];
    float transformedX = rotation.m[0][0]*centeredX + rotation.m[0][1]*centeredY + rotation.m[0][2]*centeredZ;
    float transformedY = rotation.m[1][0]*centeredX + rotation.m[1][1]*centeredY + rotation.m[1][2]*centeredZ;
    point.depth = rotation.m[2][0]*centeredX + rotation.m[2][1]*centeredY + rotation.m[2][2]*centeredZ;

    // Do the same, but now with Z coordinate and tilt angle flipped
    if(areAnglesInverted)
    {
        const Matrix3& flipped = tiltMatricesFlipped[t];
        point.depth = flipped.m[2][0]*centeredX + flipped.m[2][1]*centeredY - flipped.m[2][2]*centeredZ;
    }

    // Position in the aligned image: the tilt without the in-plane rotation (AxisAngle)
    const Matrix3& inPlane = inPlaneRotations[t];
    float alignedX = inPlane.m[0][0]*transformedX + inPlane.m[1][0]*transformedY + setup.axisOffset*pixelSize;
    float alignedY = inPlane.m[0][1]*transformedX + inPlane.m[1][1]*transformedY;
    point.alignedX = alignedX;
    point.alignedY = alignedY;

    // The axis offset of novaCTF is added before the in-plane rotation
    transformedX += inPlane.m[0][0]*setup.axisOffset*pixelSize;
    transformedY += inPlane.m[1][0]*setup.axisOffset*pixelSize;

    point.imageX = transformedX + axisOffsetsX[t] + imageDimensions[0]*0.5f;
    point.imageY = transformedY + axisOffsetsY[t] + imageDimensions[1]*0.5f;

    return point;
}

/* Steps 3 and 4 of GetPositionInAllTilts: the movement grids are subtracted at the image position, the defocus is
 * GridCTF at the unwarped volume point plus the depth. The size rounding factors scale the image position.
 * MagnificationCorrection is not applied. The global model of the projection is not needed.
 */
LatticeValue WarpModel::evaluate(unsigned int projIndex, const novaCTF::TiltModel&, float x, float y, float z) const
{
    unsigned int t = setup.tiltOfSection[projIndex];
    Point point = transform(projIndex,x,y,z);

    float gridT = t*gridStep;
    float movementX = gridMovementX.evaluate(point.imageX/imageDimensions[0],point.imageY/imageDimensions[1],gridT);
    float movementY = gridMovementY.evaluate(point.imageX/imageDimensions[0],point.imageY/imageDimensions[1],gridT);

    float positionX = point.imageX - movementX;
    float positionY = point.imageY - movementY;

    positionX *= sizeRounding[0];
    positionY *= sizeRounding[1];

    float defocus = gridCTF.evaluate(point.gridX,point.gridY,gridT) + 1e-4f*point.depth;

    LatticeValue value;
    value.u = positionX/setup.stackPixelSize;
    value.v = positionY/setup.stackPixelSize;
    value.w = (defocus*1.0e4f - referenceDefocus[projIndex])/setup.reconstructionPixelSize;
    value.uAligned = point.alignedX/setup.reconstructionPixelSize + (setup.alignedWidth - 1.0f)*0.5f;
    value.vAligned = point.alignedY/setup.reconstructionPixelSize + (setup.alignedHeight - 1.0f)*0.5f;

    return value;
}

float WarpModel::defocusAt(unsigned int projIndex, float x, float y, float z) const
{
    unsigned int t = setup.tiltOfSection[projIndex];
    Point point = transform(projIndex,x,y,z);

    return gridCTF.evaluate(point.gridX,point.gridY,t*gridStep) + 1e-4f*point.depth;
}

WarpModel::DoseWeights WarpModel::doseWeights(unsigned int projIndex, float x, float y) const
{
    unsigned int t = setup.tiltOfSection[projIndex];
    float gridT = t*gridStep;
    float pixelSize = setup.reconstructionPixelSize;

    float interpolateX = (volumeDimensions[0]*0.5f + (x - setup.centerVoxel.x - setup.axisOffset)*pixelSize)/volumeDimensions[0];
    float interpolateY = (volumeDimensions[1]*0.5f + (y - setup.centerVoxel.y)*pixelSize)/volumeDimensions[1];

    DoseWeights weights;

    if(gridDoseWeights.numberOfElements() <= 1)
        weights.scale = cos(angles[t]*degreesToRadians);
    else
        weights.scale = gridDoseWeights.evaluate(0.5f,0.5f,gridT)*gridLocationWeights.evaluate(interpolateX,interpolateY,gridT);

    weights.scale *= useTilt[t] ? 1.0f : 0.0001f;

    if(gridDoseBfacs.numberOfElements() <= 1)
        weights.bfactor = -dose[t]*4.0f;
    else
        weights.bfactor = std::min(gridDoseBfacs.evaluate(0.5f,0.5f,gridT),-dose[t]*3.0f) + gridLocationBfacs.evaluate(interpolateX,interpolateY,gridT);

    weights.bfactorDelta = gridDoseBfacsDelta.evaluate(0.5f,0.5f,gridT);
    weights.bfactorAngle = gridDoseBfacsAngle.evaluate(0.5f,0.5f,gridT);

    return weights;
}

bool WarpModel::hasLocalGrids() const
{
    bool movement = !(gridMovementX.isConstantZero() && gridMovementY.isConstantZero());
    bool volumeWarp = !(gridVolumeWarpX.isConstantZero() && gridVolumeWarpY.isConstantZero() && gridVolumeWarpZ.isConstantZero());
    bool spatialDefocus = gridCTF.dims[0]*gridCTF.dims[1] > 1;

    return movement || volumeWarp || spatialDefocus;
}

// True if GridLocationWeights or GridLocationBfacs have different values at different x/y positions of a tilt
bool WarpModel::locationDoseGridsVary() const
{
    for(const CubicGrid* grid : {&gridLocationWeights, &gridLocationBfacs})
    {
        int width = grid->dims[0];
        int height = grid->dims[1];
        const std::vector<float>& values = grid->flatValues();

        if(width*height <= 1)
            continue;

        for(int t = 0; t < grid->dims[2]; t++)
        {
            const float* tilt = &values[(size_t)t*width*height];
            for(int i = 1; i < width*height; i++)
                if(tilt[i]!=tilt[0])
                    return true;
        }
    }

    return false;
}

float WarpModel::getSizeRoundingX() const
{
    return sizeRounding[0];
}

float WarpModel::getSizeRoundingY() const
{
    return sizeRounding[1];
}

novaCTF::Vec2f WarpModel::getImageCenter() const
{
    return novaCTF::Vec2f(imageDimensions[0]*0.5f*sizeRounding[0]/setup.stackPixelSize, imageDimensions[1]*0.5f*sizeRounding[1]/setup.stackPixelSize);
}

float WarpModel::getMagnification(int row, int column) const
{
    return magnification[row][column];
}

float WarpModel::getReferenceDefocus(unsigned int projIndex) const
{
    return referenceDefocus[projIndex];
}
