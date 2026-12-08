#include "processingBackend.h"
#include "fftRoutines.h"
#include <map>
#include <tuple>
#include <algorithm>

using namespace novaCTF;

namespace
{
    class ProcessingCPU : public ProcessingBackend
    {
    public:
        ProcessingCPU(const BackendSetup& aSetup);

        void beginChunk(size_t voxels) override;
        void processView(const ViewJob& job, const float* region, const PlaneDefocus* defocus, const float* lattice) override;
        const float* finishChunk() override;
        double planeMean(const ViewJob& job, const float* region, const PlaneDefocus* defocus) override;

    private:
        FFTPlan& plan(FFTPlan::Direction direction, int width, int height, float* real, Complex32* spectrum);
        void filterView(const ViewJob& job, const float* region, const PlaneDefocus* defocus);

        BackendSetup setup;
        size_t chunkVoxels;

        std::vector<float> chunk;
        std::vector<float> padded;
        std::vector<Complex32> spectrum;
        std::vector<Complex32> base;
        std::vector<Complex32> planeSpectra;
        std::vector<float> planes;

        std::map<std::tuple<int,int,int>, std::unique_ptr<FFTPlan>> plans;
    };

    ProcessingCPU::ProcessingCPU(const BackendSetup& aSetup)
        : setup(aSetup), chunkVoxels(0)
    {
        chunk.resize(setup.sizes.chunk);
        padded.resize(setup.sizes.padded);
        spectrum.resize(setup.sizes.spectrum);
        base.resize(setup.sizes.base);
        planeSpectra.resize(setup.sizes.planeSpectra);
        planes.resize(setup.sizes.planes);
    }

    /* Plans are created outside of the parallel loops of the backend; several backends can be used from different
     * threads (subtomograms), so the FFTW planner is entered by one thread at a time
     */
    FFTPlan& ProcessingCPU::plan(FFTPlan::Direction direction, int width, int height, float* real, Complex32* spectrum)
    {
        std::tuple<int,int,int> key((int)direction, width, height);

        auto it = plans.find(key);
        if(it==plans.end())
        {
            FFTPlan* newPlan;
            #pragma omp critical(fftwPlanner)
            newPlan = new FFTPlan(FFTPlan::Backend::FFTW, direction, width, height, 1, real, spectrum);
            it = plans.emplace(key, std::unique_ptr<FFTPlan>(newPlan)).first;
        }

        return *it->second;
    }

    void ProcessingCPU::beginChunk(size_t voxels)
    {
        chunkVoxels = voxels;
        std::fill(chunk.begin(), chunk.begin() + chunkVoxels, 0.0f);
    }

    void ProcessingCPU::filterView(const ViewJob& job, const float* region, const PlaneDefocus* defocus)
    {
        const int padWidth = job.padWidth;

        // Pad the rows of the region, then the columns
        #pragma omp parallel for schedule(static)
        for(int y = 0; y < job.regionHeight; y++)
        {
            for(int x = 0; x < padWidth; x++)
                padded[(size_t)y*padWidth + x] = taperedValue(region + (size_t)y*job.regionWidth, 1, job.regionWidth, padWidth, x);
        }

        #pragma omp parallel for schedule(static)
        for(int y = job.regionHeight; y < job.padHeight; y++)
        {
            for(int x = 0; x < padWidth; x++)
                padded[(size_t)y*padWidth + x] = taperedValue(&padded[x], padWidth, job.regionHeight, job.padHeight, y);
        }

        plan(FFTPlan::Direction::RealToComplex, padWidth, job.padHeight, padded.data(), spectrum.data()).execute(padded.data(), spectrum.data());

        // Dose and radial filter, Fourier cropping
        const int complexWidth = job.cropWidth/2 + 1;
        const size_t planeComplexSize = (size_t)complexWidth*job.cropHeight;
        const size_t planeSize = (size_t)job.cropWidth*job.cropHeight;
        const Complex32* radialTables = setup.radialTables.data();

        #pragma omp parallel for schedule(static)
        for(int cy = 0; cy < job.cropHeight; cy++)
        {
            for(int cx = 0; cx < complexWidth; cx++)
                base[(size_t)cy*complexWidth + cx] = filteredSpectrumValue(job, setup.constants, spectrum.data(), radialTables, cx, cy);
        }

        // CTF correction of each defocus plane
        #pragma omp parallel for collapse(2) schedule(static)
        for(int plane = 0; plane < job.planeCount; plane++)
        {
            for(int cy = 0; cy < job.cropHeight; cy++)
            {
                for(int cx = 0; cx < complexWidth; cx++)
                {
                    size_t index = (size_t)cy*complexWidth + cx;
                    planeSpectra[plane*planeComplexSize + index] = planeSpectrumValue(job, setup.constants.ctf, defocus[plane], base[index], cx, cy);
                }
            }
        }

        FFTPlan& inversePlan = plan(FFTPlan::Direction::ComplexToReal, job.cropWidth, job.cropHeight, planes.data(), planeSpectra.data());

        #pragma omp parallel for schedule(dynamic)
        for(int plane = 0; plane < job.planeCount; plane++)
            inversePlan.execute(&planes[plane*planeSize], &planeSpectra[plane*planeComplexSize]);
    }

    void ProcessingCPU::processView(const ViewJob& job, const float* region, const PlaneDefocus* defocus, const float* lattice)
    {
        if(job.planeCount > 0)
            filterView(job, region, defocus);

        const PlaneGrid grid = setup.constants.grid;
        const float* planeData = planes.data();
        float* box = &chunk[job.boxOffset];

        #pragma omp parallel for collapse(2) schedule(static)
        for(int r = 0; r < job.boxHeight; r++)
        {
            for(int z = 0; z < job.boxDepth; z++)
            {
                float* line = &box[((size_t)r*job.boxDepth + z)*job.boxWidth];
                for(int x = 0; x < job.boxWidth; x++)
                    line[x] += backprojectedValue(job.model, job, grid, planeData, lattice, (float)(job.boxX + x), (float)(job.boxY + r), (float)(job.boxZ + z));
            }
        }
    }

    const float* ProcessingCPU::finishChunk()
    {
        const long long count = (long long)chunkVoxels;
        const float scale = setup.constants.scale;
        const float addition = setup.constants.addition;

        #pragma omp parallel for schedule(static)
        for(long long i = 0; i < count; i++)
            chunk[i] = scaledValue(chunk[i], scale, addition);

        return chunk.data();
    }

    double ProcessingCPU::planeMean(const ViewJob& job, const float* region, const PlaneDefocus* defocus)
    {
        filterView(job, region, defocus);

        int width, height;
        croppedRegionSize(job, width, height);

        double sum = 0.0;
        long long count = 0;

        #pragma omp parallel for reduction(+:sum,count) schedule(static)
        for(int y = 0; y < height; y++)
        {
            for(int x = 0; x < width; x++)
            {
                if(croppedSampleInsideAligned(job, x, y))
                {
                    sum += planes[(size_t)y*job.cropWidth + x];
                    count++;
                }
            }
        }

        return count > 0 ? sum/(double)count : 0.0;
    }
}

std::unique_ptr<ProcessingBackend> createCPUBackend(const BackendSetup& setup)
{
    return std::unique_ptr<ProcessingBackend>(new ProcessingCPU(setup));
}
