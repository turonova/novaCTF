#pragma once

#include "hostDevice.h"
#include <math.h>

namespace novaCTF
{
    /* Global IMOD projection model of one tilt.
     * A volume point is given by its voxel indices (x, y, z in reconstruction pixels). It is tilted around the x axis
     * (XAXISTILT) and then around the tilt axis (tilt angle + OFFSET), around the rotation center and with the tilt axis
     * offset (OFFSET) as in the IMOD tilt program. The projected point is scaled to unbinned pixels (IMAGEBINNED),
     * mapped by the inverse IMOD .xf transform into the raw tilt image and scaled to raw image pixels.
     */
    struct TiltModel
    {
        float cosBeta;              // cosine of the tilt angle (angle + OFFSET)
        float sinBeta;              // negative sine of the tilt angle (IMOD tilt convention)
        float cosAlpha;             // cosine of the x-axis tilt
        float sinAlpha;             // sine of the x-axis tilt
        float zFactorX;             // shift of the projection per unit of z (ZFACTORFILE, negated as in tilt)
        float zFactorY;
        float centerX;              // voxel coordinates of the rotation center
        float centerY;
        float centerZ;
        float projectedOffsetX;     // tilt axis offset, added to the projected x
        float alignedWidth;         // aligned image (FULLIMAGE) in reconstruction pixels
        float alignedHeight;
        float beamDirection;        // 1, or -1 if the defocus changes in the opposite direction along the beam
        float binning;              // unbinned pixels per reconstruction pixel (ReconstructionPixelSize / PixelSize)
        float invA11;               // inverse of the .xf matrix
        float invA12;
        float invA21;
        float invA22;
        float shiftX;               // .xf translation in unbinned pixels
        float shiftY;
        float rawScale;             // raw image pixels per unbinned pixel
        float rawCenterX;           // center of the raw image in raw pixels (0 is the center of the first pixel)
        float rawCenterY;
    };

    // The previous backprojection used the projection values for 0 <= x < width - 1 of each aligned image row
    NOVACTF_HD inline bool insideAlignedImage(float uAligned, float vAligned, float alignedWidth, float alignedHeight)
    {
        return uAligned >= 0.0f && uAligned < alignedWidth - 1.0f && vAligned >= 0.0f && vAligned <= alignedHeight - 1.0f;
    }

    /* Raw image position (raw pixels) of the aligned image position (xAligned, yAligned) given relative to the center of
     * the aligned image in reconstruction pixels: scaled to unbinned pixels and mapped by the inverse .xf transform
     */
    NOVACTF_HD inline void rawPosition(const TiltModel& m, float xAligned, float yAligned, float& u, float& v)
    {
        float x = xAligned*m.binning - m.shiftX;
        float y = yAligned*m.binning - m.shiftY;

        u = (m.invA11*x + m.invA12*y)*m.rawScale + m.rawCenterX;
        v = (m.invA21*x + m.invA22*y)*m.rawScale + m.rawCenterY;
    }

    struct ProjectedPoint
    {
        float u;        // position in the raw image (raw pixels)
        float v;
        float w;        // position along the beam in reconstruction pixels, increasing towards the source
        bool inside;    // the point projects inside the aligned image
    };

    NOVACTF_HD inline ProjectedPoint projectPoint(const TiltModel& m, float x, float y, float z)
    {
        float xc = x - m.centerX;
        float yc = y - m.centerY;
        float zc = z - m.centerZ;

        // Tilt around the x axis followed by the tilt around the tilt axis
        float zTilted = yc*m.sinAlpha + zc*m.cosAlpha;
        float xProjected = xc*m.cosBeta + zTilted*m.sinBeta + zc*m.zFactorX;
        float yProjected = yc*m.cosAlpha - zc*m.sinAlpha + zc*m.zFactorY;

        // Aligned image -> raw image
        ProjectedPoint point;
        rawPosition(m, xProjected + m.projectedOffsetX, yProjected, point.u, point.v);
        point.w = (-xc*m.sinBeta + zTilted*m.cosBeta)*m.beamDirection;

        // Position in the aligned image (0 is the center of the first pixel); the previous backprojection used the
        // projection values for 0 <= x < width - 1
        float uAligned = xProjected + m.projectedOffsetX + (m.alignedWidth - 1.0f)*0.5f;
        float vAligned = yProjected + (m.alignedHeight - 1.0f)*0.5f;
        point.inside = insideAlignedImage(uAligned, vAligned, m.alignedWidth, m.alignedHeight);

        return point;
    }

    // Position in the aligned image (reconstruction pixels) of the raw image position (u, v), inverse of projectPoint
    NOVACTF_HD inline void alignedPosition(const TiltModel& m, float u, float v, float& uAligned, float& vAligned)
    {
        float determinant = m.invA11*m.invA22 - m.invA12*m.invA21;
        float rawX = (u - m.rawCenterX)/m.rawScale;
        float rawY = (v - m.rawCenterY)/m.rawScale;

        float xAligned = (m.invA22*rawX - m.invA12*rawY)/determinant;
        float yAligned = (-m.invA21*rawX + m.invA11*rawY)/determinant;

        uAligned = (xAligned + m.shiftX)/m.binning + (m.alignedWidth - 1.0f)*0.5f;
        vAligned = (yAligned + m.shiftY)/m.binning + (m.alignedHeight - 1.0f)*0.5f;
    }

    /* Displacement in the raw image (raw pixels) caused by one reconstruction pixel along the x axis of the aligned
     * image, i.e. perpendicular to the tilt axis. It orients the radial filter in the raw image.
     */
    NOVACTF_HD inline void alignedXAxis(const TiltModel& m, float& dx, float& dy)
    {
        float scale = m.binning*m.rawScale;
        dx = m.invA11*scale;
        dy = m.invA21*scale;
    }
}
