#pragma once

#include "projectionModel.h"

/* Projection model with local deformations, evaluated exactly at single volume points (host only). The reconstruction
 * evaluates it on a regular lattice of volume points and interpolates linearly between them (see LocalModelSpacing).
 */
struct LatticeValue
{
    float u;            // position in the raw image (raw pixels)
    float v;
    float w;            // position along the beam relative to the volume center (reconstruction pixels)
    float uAligned;     // position in the aligned image (reconstruction pixels, 0 is the center of the first pixel)
    float vAligned;
};

class LocalModel
{
public:
    virtual ~LocalModel() {}

    /* Model of the projection (section of the input stack) at the voxel (x, y, z). globalModel is the global model of
     * the projection: its rotation center and its mapping from the aligned to the raw image.
     */
    virtual LatticeValue evaluate(unsigned int projIndex, const novaCTF::TiltModel& globalModel, float x, float y, float z) const = 0;
};
