#pragma once

#include "hostDevice.h"
#include "projectionModel.h"
#include <math.h>
#include <stddef.h>

/* Per-pixel and per-voxel functions of the reconstruction. They are shared by the CPU backend (OpenMP loops) and the
 * GPU backend (CUDA kernels).
 */
namespace novaCTF
{
    // Defocus planes of the 3D-CTF correction (closed form of the focus grid from Geometry::generateFocusGrid)
    struct PlaneGrid
    {
        int numberOfPlanes;
        float stripeSize;       // distance between plane boundaries in reconstruction pixels
        int startBoundary;      // index of the first plane boundary
        float centerShift;      // 0.5 for an odd number of planes (middle plane centered on the volume), 0 otherwise
    };

    enum DoseWeightingType
    {
        DOSE_WEIGHTING_GG   = 0,
        DOSE_WEIGHTING_WARP = 1
    };

    // Values of a lattice node: raw position (u, v), position along the beam (w) and position in the aligned image
    const int LATTICE_VALUES = 5;

    enum CTFCorrectionType
    {
        CTF_PHASEFLIP       = 0,
        CTF_MULTIPLICATION  = 1,
        CTF_NONE            = 2
    };

    struct CTFParameters
    {
        float lambda;           // electron wavelength in Angstroms
        float cs;               // spherical aberration in Angstroms
        float amplitude;        // amplitude contrast
        float phaseContrast;    // sqrt(1 - amplitude^2)
        int correctionType;     // CTFCorrectionType
        bool correctAstigmatism;
    };

    struct PlaneDefocus
    {
        float defocus1;         // Angstroms
        float defocus2;         // Angstroms
        float astigmatism;      // degrees
        float phaseShift;       // radians
    };

    struct PipelineConstants
    {
        PlaneGrid grid;
        CTFParameters ctf;
        int doseWeighting;              // DOSE_WEIGHTING_GG or DOSE_WEIGHTING_WARP
        float doseVoltageScale;         // scaling of the critical exposure for the acceleration voltage
        int radialTableLength;          // complex values per view in the radial filter table
        float radialReferenceLength;    // length of the padded line the radial filter table was computed for
        float scale;                    // SCALE divided by the number of views
        float addition;                 // SCALE offset multiplied by the number of views
        int volumeWidth;
        int volumeThickness;
    };

    /* Work for one view of one box of a chunk: the region of the raw image, its FFT sizes and the defocus planes it
     * needs. A chunk is one or more boxes of the volume (a slab of slices, or the boxes of subtomograms); the values of
     * each box are stored in the chunk buffer x fastest, then z, then y.
     */
    struct ViewJob
    {
        TiltModel model;
        int viewIndex;              // index among the used views (radial filter table)
        int imageWidth;             // raw image size
        int imageHeight;
        int regionX;                // region read from the raw image
        int regionY;
        int regionWidth;
        int regionHeight;
        int padWidth;               // FFT size of the padded region (raw pixels)
        int padHeight;
        int cropWidth;              // FFT size after Fourier cropping
        int cropHeight;
        float cropScaleX;           // cropped samples per raw pixel
        float cropScaleY;
        int firstPlane;             // defocus planes covered by the chunk
        int planeCount;
        float beamCenter;           // position of the volume center along the beam
        float pixelSize;            // raw pixel size in Angstroms
        float dose;                 // accumulated dose in e/A^2
        float doseScale;            // Warp dose weighting: scale, B-factor (A^2), its anisotropy (A^2) and angle (degrees)
        float bfactor;
        float bfactorDelta;
        float bfactorAngle;
        float latticeSpacing;       // spacing of the model lattice in voxels, 0 if the model is evaluated per voxel
        int latticeWidth;           // lattice nodes of this job along x, the layers along y and the nodes along z
        int latticeLayers;
        int latticeDepth;
        int latticeFirstX;          // index of the first node along x, the first layer along y, the first node along z
        int latticeFirstLayer;
        int latticeFirstZ;
        float edgeFill;
        int boxX;                   // first voxel of the box the job backprojects into
        int boxY;
        int boxZ;
        int boxWidth;               // size of the box along x, y and z
        int boxHeight;
        int boxDepth;
        size_t boxOffset;           // position of the box in the chunk buffer
    };

    /* Index of the defocus plane for a point at the given distance from the volume center along the ray direction
     * (from the source to the detector). Same boundaries as Geometry::getDefocusID.
     */
    NOVACTF_HD inline int planeIndex(const PlaneGrid& grid, float rayDistance)
    {
        if(grid.numberOfPlanes <= 1)
            return 0;

        int index = (int)ceilf(rayDistance/grid.stripeSize + grid.centerShift - (float)grid.startBoundary);

        if(index < 0)
            return 0;

        if(index > grid.numberOfPlanes - 1)
            return grid.numberOfPlanes - 1;

        return index;
    }

    /* Existing edge handling (FilterProjections::taperEndToStart): the padding ramps linearly from the mean of the last
     * three values of the line to the mean of the first three, so the padded line is continuous when wrapped around.
     */
    NOVACTF_HD inline float taperedValue(const float* line, size_t stride, int length, int paddedLength, int position)
    {
        if(position < length)
            return line[position*stride];

        int meanSize = length < 3 ? length : 3;
        float startMean = 0.0f;
        float endMean = 0.0f;

        for(int i = 0; i < meanSize; i++)
        {
            startMean += line[i*stride];
            endMean += line[(length - meanSize + i)*stride];
        }

        startMean /= (float)meanSize;
        endMean /= (float)meanSize;

        float value = (float)(position - length + 1)/(float)(paddedLength - length + 1);

        return value*startMean + (1.0f - value)*endMean;
    }

    // Row of the padded spectrum and frequency (cycles per raw pixel) of a sample of the cropped half spectrum
    NOVACTF_HD inline void croppedFrequency(const ViewJob& job, int cx, int cy, int& sourceRow, float& fx, float& fy)
    {
        int ky = (cy <= job.cropHeight/2) ? cy : cy - job.cropHeight;
        sourceRow = (ky >= 0) ? ky : ky + job.padHeight;
        fx = (float)cx/(float)job.padWidth;
        fy = (float)ky/(float)job.padHeight;
    }

    // Exposure filter of Grant & Grigorieff (2015), frequency in 1/A and dose in e/A^2
    NOVACTF_HD inline float doseWeight(float frequency, float dose, float voltageScale)
    {
        float criticalExposure = (0.245f*powf(frequency, -1.665f) + 2.81f)*voltageScale;
        return expf(-0.5f*dose/criticalExposure);
    }

    // Radial filter of one view (FilterProjections::radialWeighting) at a fractional index of its padded line
    NOVACTF_HD inline Complex32 radialWeight(const Complex32* table, int length, float index)
    {
        if(index >= (float)(length - 1))
            return table[length - 1];

        int i = (int)index;
        float fraction = index - (float)i;

        Complex32 weight;
        weight.re = (1.0f - fraction)*table[i].re + fraction*table[i + 1].re;
        weight.im = (1.0f - fraction)*table[i].im + fraction*table[i + 1].im;
        return weight;
    }

    // CTF correction (CTFCorrection::computeCTF), frequency components in 1/A
    NOVACTF_HD inline float ctfWeight(const CTFParameters& ctf, const PlaneDefocus& defocus, float fx, float fy)
    {
        if(ctf.correctionType == CTF_NONE)
            return 1.0f;

        float frequency2 = fx*fx + fy*fy;
        float defocusValue = defocus.defocus1;

        if(ctf.correctAstigmatism)
        {
            float angle = atan2f(fy, fx)*180.0f/PI_F;
            defocusValue = (defocus.defocus1 + defocus.defocus2 + (defocus.defocus1 - defocus.defocus2)*cosf(2.0f*(angle - defocus.astigmatism)*PI_F/180.0f))*0.5f;
        }

        float phase = PI_F*ctf.lambda*frequency2*(defocusValue - 0.5f*ctf.lambda*ctf.lambda*frequency2*ctf.cs) + defocus.phaseShift;
        float value = ctf.phaseContrast*sinf(phase) + ctf.amplitude*cosf(phase);

        if(ctf.correctionType == CTF_PHASEFLIP)
            return value <= 0.0f ? -1.0f : 1.0f;

        return value;
    }

    /* Dose weighting of Warp (TiltSeries.GetCTFsForOneParticle with weighted = true): scale and B-factor of the tilt,
     * applied as in the CTF of Warp (exp(B/4 k^2), B anisotropic with BfactorDelta and BfactorAngle), frequency in 1/A
     */
    NOVACTF_HD inline float warpDoseWeight(const ViewJob& job, float fx, float fy)
    {
        float bfactor = job.bfactor;
        if(job.bfactorDelta != 0.0f)
            bfactor += job.bfactorDelta*cosf(2.0f*(atan2f(fy, fx) - job.bfactorAngle*PI_F/180.0f));

        return job.doseScale*expf(0.25f*bfactor*(fx*fx + fy*fy));
    }

    /* Sample (cx, cy) of the cropped half spectrum shared by all defocus planes: the padded region spectrum weighted by
     * the dose filter and the radial filter and normalized for the inverse FFT.
     */
    NOVACTF_HD inline Complex32 filteredSpectrumValue(const ViewJob& job, const PipelineConstants& constants, const Complex32* spectrum, const Complex32* radialTables, int cx, int cy)
    {
        int sourceRow;
        float fx, fy;
        croppedFrequency(job, cx, cy, sourceRow, fx, fy);

        Complex32 value = spectrum[(size_t)sourceRow*(job.padWidth/2 + 1) + cx];

        float dose;
        if(constants.doseWeighting == DOSE_WEIGHTING_WARP)
            dose = warpDoseWeight(job, fx/job.pixelSize, fy/job.pixelSize);
        else
            dose = doseWeight(sqrtf(fx*fx + fy*fy)/job.pixelSize, job.dose, constants.doseVoltageScale);

        float axisX, axisY;
        alignedXAxis(job.model, axisX, axisY);
        float radialIndex = fabsf(axisX*fx + axisY*fy)*constants.radialReferenceLength;
        Complex32 radial = radialWeight(radialTables + (size_t)job.viewIndex*constants.radialTableLength, constants.radialTableLength, radialIndex);

        float weight = dose/((float)job.padWidth*(float)job.padHeight);
        value.re *= radial.re*weight;
        value.im *= radial.im*weight;

        return value;
    }

    // Sample (cx, cy) of the cropped half spectrum of one defocus plane
    NOVACTF_HD inline Complex32 planeSpectrumValue(const ViewJob& job, const CTFParameters& ctf, const PlaneDefocus& defocus, Complex32 value, int cx, int cy)
    {
        int sourceRow;
        float fx, fy;
        croppedFrequency(job, cx, cy, sourceRow, fx, fy);

        float weight = ctfWeight(ctf, defocus, fx/job.pixelSize, fy/job.pixelSize);
        value.re *= weight;
        value.im *= weight;

        return value;
    }

    // Lattice cell and position in it along one axis (the outer cells are extrapolated)
    NOVACTF_HD inline int latticeCell(float position, int nodes, float& fraction)
    {
        int cell = (int)floorf(position);
        cell = cell < 0 ? 0 : (cell > nodes - 2 ? nodes - 2 : cell);
        fraction = position - (float)cell;
        return cell;
    }

    /* Model of the voxel interpolated linearly between the lattice nodes of the job (LATTICE_VALUES per node, x fastest,
     * then z, then the layers along y)
     */
    NOVACTF_HD inline ProjectedPoint latticePoint(const ViewJob& job, const float* lattice, float x, float y, float z)
    {
        float fx, fy, fz;
        int ix = latticeCell(x/job.latticeSpacing - (float)job.latticeFirstX, job.latticeWidth, fx);
        int iy = latticeCell(y/job.latticeSpacing - (float)job.latticeFirstLayer, job.latticeLayers, fy);
        int iz = latticeCell(z/job.latticeSpacing - (float)job.latticeFirstZ, job.latticeDepth, fz);

        float values[LATTICE_VALUES];
        for(int c = 0; c < LATTICE_VALUES; c++)
            values[c] = 0.0f;

        for(int corner = 0; corner < 8; corner++)
        {
            int dx = corner & 1;
            int dz = (corner >> 1) & 1;
            int dy = (corner >> 2) & 1;
            float weight = (dx ? fx : 1.0f - fx)*(dz ? fz : 1.0f - fz)*(dy ? fy : 1.0f - fy);

            const float* node = lattice + (((size_t)(iy + dy)*job.latticeDepth + (iz + dz))*job.latticeWidth + (ix + dx))*LATTICE_VALUES;
            for(int c = 0; c < LATTICE_VALUES; c++)
                values[c] += weight*node[c];
        }

        ProjectedPoint point;
        point.u = values[0];
        point.v = values[1];
        point.w = values[2];
        point.inside = insideAlignedImage(values[3], values[4], job.model.alignedWidth, job.model.alignedHeight);

        return point;
    }

    /* Contribution of one view to the voxel (x, y, z): the voxel is mapped into the raw image by the projection model
     * (per voxel, or interpolated between the nodes of the model lattice), the defocus plane is chosen from its position
     * along the beam and the plane is interpolated linearly. Voxels that project outside of the aligned image or outside
     * of the raw image get the edge fill value.
     */
    template<class Model>
    NOVACTF_HD inline float backprojectedValue(const Model& model, const ViewJob& job, const PlaneGrid& grid, const float* planes, const float* lattice, float x, float y, float z)
    {
        ProjectedPoint point = (job.latticeSpacing > 0.0f) ? latticePoint(job, lattice, x, y, z) : projectPoint(model, x, y, z);

        if(job.planeCount == 0 || !point.inside || point.u < 0.0f || point.v < 0.0f || point.u > (float)(job.imageWidth - 1) || point.v > (float)(job.imageHeight - 1))
            return job.edgeFill;

        int plane = planeIndex(grid, job.beamCenter - point.w) - job.firstPlane;
        plane = plane < 0 ? 0 : (plane > job.planeCount - 1 ? job.planeCount - 1 : plane);

        const float* image = planes + (size_t)plane*job.cropWidth*job.cropHeight;

        float cu = fmaxf((point.u - (float)job.regionX)*job.cropScaleX, 0.0f);
        float cv = fmaxf((point.v - (float)job.regionY)*job.cropScaleY, 0.0f);

        int u0 = (int)cu;
        int v0 = (int)cv;
        float fu = cu - (float)u0;
        float fv = cv - (float)v0;

        int u1 = u0 + 1 < job.cropWidth ? u0 + 1 : job.cropWidth - 1;
        int v1 = v0 + 1 < job.cropHeight ? v0 + 1 : job.cropHeight - 1;
        u0 = u0 < job.cropWidth ? u0 : job.cropWidth - 1;
        v0 = v0 < job.cropHeight ? v0 : job.cropHeight - 1;

        const float* row0 = image + (size_t)v0*job.cropWidth;
        const float* row1 = image + (size_t)v1*job.cropWidth;

        return (1.0f - fv)*((1.0f - fu)*row0[u0] + fu*row0[u1]) + fv*((1.0f - fu)*row1[u0] + fu*row1[u1]);
    }

    // Samples of the cropped image that cover the region read from the raw image (without the padding)
    NOVACTF_HD inline void croppedRegionSize(const ViewJob& job, int& width, int& height)
    {
        width = (int)((float)(job.regionWidth - 1)*job.cropScaleX) + 1;
        height = (int)((float)(job.regionHeight - 1)*job.cropScaleY) + 1;
        width = width < job.cropWidth ? width : job.cropWidth;
        height = height < job.cropHeight ? height : job.cropHeight;
    }

    // True if the sample (cx, cy) of the cropped image maps inside the aligned image (global model)
    NOVACTF_HD inline bool croppedSampleInsideAligned(const ViewJob& job, int cx, int cy)
    {
        float uAligned, vAligned;
        alignedPosition(job.model, (float)job.regionX + (float)cx/job.cropScaleX, (float)job.regionY + (float)cy/job.cropScaleY, uAligned, vAligned);
        return insideAlignedImage(uAligned, vAligned, job.model.alignedWidth, job.model.alignedHeight);
    }

    // Existing scaling of the backprojected sum (SCALE)
    NOVACTF_HD inline float scaledValue(float value, float scale, float addition)
    {
        return value*scale + addition;
    }
}
