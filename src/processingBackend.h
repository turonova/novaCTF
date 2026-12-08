#pragma once

#include <memory>
#include <vector>
#include <stddef.h>
#include "pipelineKernels.h"

// Number of elements of the per-chunk buffers, sized for the largest chunk and view
struct BufferSizes
{
    size_t chunk = 0;           // floats, all boxes of the chunk
    size_t region = 0;          // floats
    size_t padded = 0;          // floats
    size_t spectrum = 0;        // complex values
    size_t base = 0;            // complex values
    size_t planeSpectra = 0;    // complex values, all planes of one view
    size_t planes = 0;          // floats, all planes of one view
    size_t lattice = 0;         // floats, model lattice of one view for the chunk
    int maxPlanes = 0;

    size_t bytes() const
    {
        return (chunk + region + padded + planes + lattice)*sizeof(float) + (spectrum + base + planeSpectra)*sizeof(novaCTF::Complex32);
    }
};

struct BackendSetup
{
    novaCTF::PipelineConstants constants;
    std::vector<novaCTF::Complex32> radialTables;   // all used views, constants.radialTableLength values each
    BufferSizes sizes;
    int gpuBlockSize;                               // threads per block of the CUDA kernels
};

/* Processing of one chunk of the volume (one or more boxes, see ViewJob): for each view and box the region of the raw
 * image is filtered into the defocus planes it needs and backprojected into the box. Implemented with OpenMP loops
 * (CPU) and CUDA kernels (GPU).
 */
class ProcessingBackend
{
public:
    virtual ~ProcessingBackend() {}

    // Starts a chunk of the given number of voxels (all its boxes) with all voxels set to zero
    virtual void beginChunk(size_t voxels) = 0;

    // Region holds job.regionWidth x job.regionHeight raw pixels, defocus the values of the job.planeCount planes and
    // lattice the model lattice of the job (if job.latticeSpacing > 0); the result is added to the box of the job
    virtual void processView(const novaCTF::ViewJob& job, const float* region, const novaCTF::PlaneDefocus* defocus, const float* lattice) = 0;

    // Applies the scaling and returns the chunk in host memory (the boxes one after the other, see ViewJob)
    virtual const float* finishChunk() = 0;

    // Runs the Fourier step for the first plane of the job and returns the mean of the filtered region over the samples
    // that map inside the aligned image
    virtual double planeMean(const novaCTF::ViewJob& job, const float* region, const novaCTF::PlaneDefocus* defocus) = 0;
};

std::unique_ptr<ProcessingBackend> createCPUBackend(const BackendSetup& setup);

#ifdef NOVACTF_USE_CUDA
std::unique_ptr<ProcessingBackend> createGPUBackend(const BackendSetup& setup);
#endif
