#include "processingBackend.h"
#include "fftRoutines.h"
#include <cuda_runtime.h>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>

using namespace novaCTF;

namespace
{
    void checkCuda(cudaError_t error, const char* operation)
    {
        if(error!=cudaSuccess)
            throw std::runtime_error(std::string("CUDA error in ") + operation + ": " + cudaGetErrorString(error));
    }

    unsigned int numberOfBlocks(size_t numberOfThreads, unsigned int threadsPerBlock)
    {
        return (unsigned int)((numberOfThreads + threadsPerBlock - 1)/threadsPerBlock);
    }

    template<class T>
    class DeviceBuffer
    {
    public:
        DeviceBuffer() : data(nullptr), size(0) {}
        ~DeviceBuffer() { cudaFree(data); }

        DeviceBuffer(const DeviceBuffer&) = delete;
        DeviceBuffer& operator=(const DeviceBuffer&) = delete;

        void allocate(size_t aSize)
        {
            cudaFree(data);
            data = nullptr;
            size = aSize;
            if(size > 0)
                checkCuda(cudaMalloc(&data, size*sizeof(T)), "cudaMalloc");
        }

        T* data;
        size_t size;
    };

    __global__ void padRowsKernel(float* padded, const float* region, ViewJob job)
    {
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index >= (size_t)job.regionHeight*job.padWidth)
            return;

        int y = (int)(index/job.padWidth);
        int x = (int)(index%job.padWidth);
        padded[index] = taperedValue(region + (size_t)y*job.regionWidth, 1, job.regionWidth, job.padWidth, x);
    }

    __global__ void padColumnsKernel(float* padded, ViewJob job)
    {
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index >= (size_t)(job.padHeight - job.regionHeight)*job.padWidth)
            return;

        int y = job.regionHeight + (int)(index/job.padWidth);
        int x = (int)(index%job.padWidth);
        padded[(size_t)y*job.padWidth + x] = taperedValue(padded + x, job.padWidth, job.regionHeight, job.padHeight, y);
    }

    __global__ void filterSpectrumKernel(Complex32* base, const Complex32* spectrum, const Complex32* radialTables, ViewJob job, PipelineConstants constants)
    {
        int complexWidth = job.cropWidth/2 + 1;
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index >= (size_t)complexWidth*job.cropHeight)
            return;

        int cy = (int)(index/complexWidth);
        int cx = (int)(index%complexWidth);
        base[index] = filteredSpectrumValue(job, constants, spectrum, radialTables, cx, cy);
    }

    __global__ void planeSpectraKernel(Complex32* planeSpectra, const Complex32* base, const PlaneDefocus* defocus, ViewJob job, CTFParameters ctf)
    {
        int complexWidth = job.cropWidth/2 + 1;
        size_t planeSize = (size_t)complexWidth*job.cropHeight;
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index >= planeSize*job.planeCount)
            return;

        int plane = (int)(index/planeSize);
        size_t baseIndex = index%planeSize;
        int cy = (int)(baseIndex/complexWidth);
        int cx = (int)(baseIndex%complexWidth);
        planeSpectra[index] = planeSpectrumValue(job, ctf, defocus[plane], base[baseIndex], cx, cy);
    }

    __global__ void backprojectKernel(float* chunk, const float* planes, const float* lattice, ViewJob job, PlaneGrid grid)
    {
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index >= (size_t)job.boxWidth*job.boxDepth*job.boxHeight)
            return;

        int x = (int)(index%job.boxWidth);
        int z = (int)((index/job.boxWidth)%job.boxDepth);
        int r = (int)(index/((size_t)job.boxWidth*job.boxDepth));
        chunk[job.boxOffset + index] += backprojectedValue(job.model, job, grid, planes, lattice, (float)(job.boxX + x), (float)(job.boxY + r), (float)(job.boxZ + z));
    }

    __global__ void scaleKernel(float* chunk, size_t count, float scale, float addition)
    {
        size_t index = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
        if(index < count)
            chunk[index] = scaledValue(chunk[index], scale, addition);
    }

    class ProcessingGPU : public ProcessingBackend
    {
    public:
        ProcessingGPU(const BackendSetup& aSetup);

        void beginChunk(size_t voxels) override;
        void processView(const ViewJob& job, const float* region, const PlaneDefocus* defocus, const float* lattice) override;
        const float* finishChunk() override;
        double planeMean(const ViewJob& job, const float* region, const PlaneDefocus* defocus) override;

    private:
        void filterView(const ViewJob& job, const float* hostRegion, const PlaneDefocus* defocus);
        void executePlan(FFTPlan::Direction direction, int width, int height, int batch, float* real, Complex32* spectrum);
        void checkKernel(const char* kernelName);

        BackendSetup setup;
        size_t chunkVoxels;

        DeviceBuffer<float> chunk;
        DeviceBuffer<float> region;
        DeviceBuffer<float> padded;
        DeviceBuffer<Complex32> spectrum;
        DeviceBuffer<Complex32> base;
        DeviceBuffer<Complex32> planeSpectra;
        DeviceBuffer<float> planes;
        DeviceBuffer<Complex32> radialTables;
        DeviceBuffer<PlaneDefocus> defocusValues;
        DeviceBuffer<float> latticeValues;
        DeviceBuffer<char> workArea;

        std::vector<float> hostChunk;
        std::map<std::tuple<int,int,int,int>, std::unique_ptr<FFTPlan>> plans;
    };

    ProcessingGPU::ProcessingGPU(const BackendSetup& aSetup)
        : setup(aSetup), chunkVoxels(0)
    {
        int device;
        cudaDeviceProp properties;
        checkCuda(cudaGetDevice(&device), "cudaGetDevice");
        checkCuda(cudaGetDeviceProperties(&properties, device), "cudaGetDeviceProperties");
        std::cout << "Using GPU: " << properties.name << std::endl;

        chunk.allocate(setup.sizes.chunk);
        region.allocate(setup.sizes.region);
        padded.allocate(setup.sizes.padded);
        spectrum.allocate(setup.sizes.spectrum);
        base.allocate(setup.sizes.base);
        planeSpectra.allocate(setup.sizes.planeSpectra);
        planes.allocate(setup.sizes.planes);
        defocusValues.allocate(setup.sizes.maxPlanes);
        latticeValues.allocate(setup.sizes.lattice);

        radialTables.allocate(setup.radialTables.size());
        checkCuda(cudaMemcpy(radialTables.data, setup.radialTables.data(), setup.radialTables.size()*sizeof(Complex32), cudaMemcpyHostToDevice), "cudaMemcpy (radial filter)");

        hostChunk.resize(setup.sizes.chunk);
    }

    // All plans share one work area that grows to the largest one needed
    void ProcessingGPU::executePlan(FFTPlan::Direction direction, int width, int height, int batch, float* real, Complex32* spectrum)
    {
        std::tuple<int,int,int,int> key((int)direction, width, height, batch);

        auto it = plans.find(key);
        if(it==plans.end())
            it = plans.emplace(key, std::unique_ptr<FFTPlan>(new FFTPlan(FFTPlan::Backend::CUFFT, direction, width, height, batch, real, spectrum))).first;

        FFTPlan& fftPlan = *it->second;

        if(fftPlan.workAreaSize() > workArea.size)
            workArea.allocate(fftPlan.workAreaSize());

        fftPlan.setWorkArea(workArea.data);
        fftPlan.execute(real, spectrum);
    }

    void ProcessingGPU::checkKernel(const char* kernelName)
    {
        checkCuda(cudaGetLastError(), kernelName);
    }

    void ProcessingGPU::beginChunk(size_t voxels)
    {
        chunkVoxels = voxels;
        checkCuda(cudaMemset(chunk.data, 0, chunkVoxels*sizeof(float)), "cudaMemset (chunk)");
    }

    void ProcessingGPU::filterView(const ViewJob& job, const float* hostRegion, const PlaneDefocus* defocus)
    {
        const unsigned int blockSize = setup.gpuBlockSize;

        size_t regionSize = (size_t)job.regionWidth*job.regionHeight;
        checkCuda(cudaMemcpy(region.data, hostRegion, regionSize*sizeof(float), cudaMemcpyHostToDevice), "cudaMemcpy (region)");
        checkCuda(cudaMemcpy(defocusValues.data, defocus, job.planeCount*sizeof(PlaneDefocus), cudaMemcpyHostToDevice), "cudaMemcpy (defocus)");

        padRowsKernel<<<numberOfBlocks((size_t)job.regionHeight*job.padWidth, blockSize), blockSize>>>(padded.data, region.data, job);
        checkKernel("padRowsKernel");

        size_t paddedRows = (size_t)(job.padHeight - job.regionHeight)*job.padWidth;
        if(paddedRows > 0)
        {
            padColumnsKernel<<<numberOfBlocks(paddedRows, blockSize), blockSize>>>(padded.data, job);
            checkKernel("padColumnsKernel");
        }

        executePlan(FFTPlan::Direction::RealToComplex, job.padWidth, job.padHeight, 1, padded.data, spectrum.data);

        size_t complexSize = (size_t)(job.cropWidth/2 + 1)*job.cropHeight;
        filterSpectrumKernel<<<numberOfBlocks(complexSize, blockSize), blockSize>>>(base.data, spectrum.data, radialTables.data, job, setup.constants);
        checkKernel("filterSpectrumKernel");

        planeSpectraKernel<<<numberOfBlocks(complexSize*job.planeCount, blockSize), blockSize>>>(planeSpectra.data, base.data, defocusValues.data, job, setup.constants.ctf);
        checkKernel("planeSpectraKernel");

        executePlan(FFTPlan::Direction::ComplexToReal, job.cropWidth, job.cropHeight, job.planeCount, planes.data, planeSpectra.data);
    }

    void ProcessingGPU::processView(const ViewJob& job, const float* hostRegion, const PlaneDefocus* defocus, const float* lattice)
    {
        const unsigned int blockSize = setup.gpuBlockSize;

        if(job.planeCount > 0)
            filterView(job, hostRegion, defocus);

        if(job.latticeSpacing > 0.0f)
        {
            size_t latticeSize = (size_t)job.latticeWidth*job.latticeLayers*job.latticeDepth*LATTICE_VALUES;
            checkCuda(cudaMemcpy(latticeValues.data, lattice, latticeSize*sizeof(float), cudaMemcpyHostToDevice), "cudaMemcpy (lattice)");
        }

        size_t voxels = (size_t)job.boxWidth*job.boxDepth*job.boxHeight;

        backprojectKernel<<<numberOfBlocks(voxels, blockSize), blockSize>>>(chunk.data, planes.data, latticeValues.data, job, setup.constants.grid);
        checkKernel("backprojectKernel");
    }

    const float* ProcessingGPU::finishChunk()
    {
        const unsigned int blockSize = setup.gpuBlockSize;
        size_t voxels = chunkVoxels;

        scaleKernel<<<numberOfBlocks(voxels, blockSize), blockSize>>>(chunk.data, voxels, setup.constants.scale, setup.constants.addition);
        checkKernel("scaleKernel");

        checkCuda(cudaMemcpy(hostChunk.data(), chunk.data, voxels*sizeof(float), cudaMemcpyDeviceToHost), "cudaMemcpy (chunk)");

        return hostChunk.data();
    }

    // The filtered plane is copied to the host, where the mean is computed
    double ProcessingGPU::planeMean(const ViewJob& job, const float* hostRegion, const PlaneDefocus* defocus)
    {
        filterView(job, hostRegion, defocus);

        int width, height;
        croppedRegionSize(job, width, height);

        std::vector<float> plane((size_t)job.cropWidth*job.cropHeight);
        checkCuda(cudaMemcpy(plane.data(), planes.data, plane.size()*sizeof(float), cudaMemcpyDeviceToHost), "cudaMemcpy (plane)");

        double sum = 0.0;
        long long count = 0;
        for(int y = 0; y < height; y++)
        {
            for(int x = 0; x < width; x++)
            {
                if(croppedSampleInsideAligned(job, x, y))
                {
                    sum += plane[(size_t)y*job.cropWidth + x];
                    count++;
                }
            }
        }

        return count > 0 ? sum/(double)count : 0.0;
    }
}

std::unique_ptr<ProcessingBackend> createGPUBackend(const BackendSetup& setup)
{
    return std::unique_ptr<ProcessingBackend>(new ProcessingGPU(setup));
}
