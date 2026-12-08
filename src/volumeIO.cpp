#include "volumeIO.h"
#include "parameterSetup.h"
#include "mrcHeader.h"
#include "geomHeader.h"
#include <fstream>
#include <iostream>
#include "exception.h"
#include <stdio.h>
#include <cstring>
#include <cstdio>
#include <stdint.h>
#include <math.h>
#include <float.h>
#include <ctime>

using namespace std;

static const float largestHalf = 65504.0f;

/* IEEE 754 half precision of a float in the half range, rounded to the nearest value (ties to even); subnormal half
 * values are kept
 */
static uint16_t floatToHalf(float value)
{
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));

    uint32_t sign = (bits >> 16) & 0x8000u;
    uint32_t absBits = bits & 0x7fffffffu;

    // Normal half values (from 2^-14)
    if(absBits >= 0x38800000u)
    {
        uint32_t mantissa = absBits & 0x7fffffu;
        uint32_t exponent = (absBits >> 23) - 127 + 15;
        uint32_t half = (exponent << 10) | (mantissa >> 13);
        uint32_t rest = mantissa & 0x1fffu;

        if(rest > 0x1000u || (rest==0x1000u && (half & 1u)))
            half++;

        return (uint16_t)(sign | half);
    }

    // Below half of the smallest subnormal half value
    if(absBits < 0x33000000u)
        return (uint16_t)sign;

    // Subnormal half values
    uint32_t mantissa = (absBits & 0x7fffffu) | 0x800000u;
    int shift = 126 - (int)(absBits >> 23);
    uint32_t half = mantissa >> shift;
    uint32_t rest = mantissa & ((1u << shift) - 1u);
    uint32_t halfway = 1u << (shift - 1);

    if(rest > halfway || (rest==halfway && (half & 1u)))
        half++;

    return (uint16_t)(sign | half);
}

void VolumeIO::checkHalfRange(float min, float max, std::string fileName)
{
    if(!(min >= -largestHalf && max <= largestHalf))
    {
        cout << "The values of " << fileName << " (" << min << " ... " << max << ") are outside of the range of MODE 12 (half precision, +-" << largestHalf << ")!" << endl;
        exit(EXIT_FAILURE);
    }
}

// MRC2014 version (NVERSION, bytes 109-112 of the header)
static void setMRC2014Version(MRCHeader& header)
{
    int32_t version = 20141;
    memcpy(header.extraData + 10, &version, sizeof(version));
}

/* Subtomogram: EM with float data and no pixel size (as novaSTA writes them) or MRC with mode 2 (float) or 12 (half
 * precision) and the pixel size (nm)
 */
void VolumeIO::writeSubtomogram(std::string fileName, const std::vector<float>& data, int size, std::string format, int mode, float pixelSize)
{
    float min = FLT_MAX;
    float max = -FLT_MAX;
    double sum = 0.0;
    for(size_t i=0; i<data.size(); i++)
    {
        min = std::min(min,data[i]);
        max = std::max(max,data[i]);
        sum += data[i];
    }

    std::ofstream outfile(fileName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);
    if(!outfile.good())
    {
        throw ExceptionFileOpen(fileName);
    }

    if(format=="em")
    {
        char header[512];
        memset(header, 0, sizeof(header));
        header[0] = 6;      // PC (little endian)
        header[3] = 5;      // float
        int32_t dimensions[3] = {size, size, size};
        memcpy(header + 4, dimensions, sizeof(dimensions));

        outfile.write(header, sizeof(header));
        outfile.write((const char*)data.data(), data.size()*sizeof(float));
    }
    else
    {
        if(mode==12)
            checkHalfRange(min,max,fileName);

        MRCHeader header;
        memset(&header, 0, sizeof(MRCHeader));

        header.nx = size;
        header.ny = size;
        header.nz = size;
        header.mode = mode;
        header.mx = size;
        header.my = size;
        header.mz = size;
        header.cellDimX = (float)size*pixelSize*10.0f;
        header.cellDimY = (float)size*pixelSize*10.0f;
        header.cellDimZ = (float)size*pixelSize*10.0f;
        header.cellAngleX = 90.0f;
        header.cellAngleY = 90.0f;
        header.cellAngleZ = 90.0f;
        header.mapC = 1;
        header.mapR = 2;
        header.mapS = 3;
        header.dMin = min;
        header.dMax = max;
        header.dMean = (float)(sum/(double)data.size());
        header.map[0] = 'M';
        header.map[1] = 'A';
        header.map[2] = 'P';
        header.map[3] = ' ';
        header.machST[0] = 0x44;
        header.machST[1] = 0x44;
        setMRC2014Version(header);

        outfile.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));

        if(mode==12)
        {
            std::vector<uint16_t> halfData(data.size());
            for(size_t i=0; i<data.size(); i++)
                halfData[i] = floatToHalf(data[i]);
            outfile.write((const char*)halfData.data(), halfData.size()*sizeof(uint16_t));
        }
        else
            outfile.write((const char*)data.data(), data.size()*sizeof(float));
    }

    if(!outfile.good())
    {
        throw ExceptionFileOpen(fileName);
    }
}


    void VolumeIO::writeMRCStack(MRCHeader header, std::vector<std::vector<float>>& data, string outputName, char* extraData)
    {
    std::vector<float> linearData;
    linearData.resize(data.size()*data[0].size());
    size_t k=0;

    for(size_t i=0; i<data.size(); i++)
    {
        for (size_t j=0; j<data[0].size(); j++)
        {
            linearData[k]=data[i][j];
            k++;
        }
    }

    writeMRCStack(header, linearData, outputName,extraData);
    }

void VolumeIO::writeMRCStack(MRCHeader header, std::vector<float>& data, string outputName, char* extraData)
{
    std::ofstream outfile;

    try
    {
        outfile.open(outputName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);

        if(!outfile.good())
        {
            throw new ExceptionFileOpen(outputName);
        }

        header.mode=2;
        computeMinMaxMean(data,data.size(),header.dMin,header.dMax,header.dMean);

        outfile.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));

        if(header.extra!=0)
        {
            outfile.write(reinterpret_cast<char*>(extraData), header.extra);
        }

        writeProjections(outfile,data,header.nx*header.ny, header.nz);

        outfile.close();

    }
    catch(ExceptionFileOpen& e)
    {
            cout << e.what() << endl;
    }
    catch(ExceptionFileFormat& e)
    {
                cout << e.what() << endl;
    }
    catch(...)
    {
        cout << "Error while writing volume to disk!" << endl;
    }
}

void VolumeIO::writeProjections(std::ofstream& outfile, std::vector<float>& data, size_t projectionSize, unsigned int numberOfProjections)
{
    float* currentProjection = new float[projectionSize];

    for(unsigned int z = 0; z < numberOfProjections; z++)
    {
        for(size_t i= 0; i < projectionSize; i++)
        {
            currentProjection[i] = data[i+z*projectionSize];
        }

        outfile.write((const char*)currentProjection, projectionSize*sizeof(float));
    }

    delete[] currentProjection;

}


void VolumeIO::write(std::vector<float>& data, novaCTF::Vec3ui resolution, std::string outputVolumeFileName, int mode)
{
    novaCTF::VolumeRotation rotation = novaCTF::VolumeRotation::ALONG_XZ;
    write( data, resolution, outputVolumeFileName, mode, rotation );
}


// Adds a label as IMOD's mrc_head_label does: the last label is replaced if all are used, the date and time are appended
static void addLabel(MRCHeader& header, std::string label)
{
    if(header.nLabel < 0)
        header.nLabel = 0;
    if(header.nLabel >= 10)
        header.nLabel = 9;

    char* outLabel = header.labels[header.nLabel];
    int dateLength = 25;
    int i;
    for(i = 0; i < 80 - dateLength; i++)
        outLabel[i] = (i < (int)label.size()) ? label[i] : ' ';

    time_t now = time(NULL);
    strftime(&outLabel[i], dateLength, " %d-%b-%y  %H:%M:%S    ", localtime(&now));

    header.nLabel++;
}

/* Writes the header of the output volume (x, y and z as columns, rows and sections) based on the header of the input
 * stack; the cell dimensions follow from the pixel size (Angstroms). With imodRotation it is the header of the tilt
 * layout (sections along y, as tilt writes it) converted as IMOD's clip rotx (trimvol -rx) does, which also moves the
 * origin and the tilt angles; otherwise (Warp) the origin is 0 as in the tomograms WarpTools writes. The label marks
 * the file as already rotated. The data follow directly after the header (as before, correctHeader sets the size of
 * the extended header to zero at the end).
 */
void VolumeIO::writeHeader(std::string inputStackFileName, std::string outputVolumeFileName, novaCTF::Vec3ui volumeDimensions, int mode, bool imodRotation, std::string label, float pixelSize)
{
    ifstream infile;
    infile.open(inputStackFileName.c_str(), std::ios::binary);

    if (!infile.good())
    {
         throw ExceptionFileOpen(inputStackFileName);
    }

    MRCHeader header;

    infile.read((char*)&header, sizeof(MRCHeader));

    // Tilt layout: rows along z, sections along y
    int tiltNy = volumeDimensions.z;
    int tiltNz = volumeDimensions.y;
    float tiltYlen = (float)tiltNy*pixelSize;
    float tiltZlen = (float)tiltNz*pixelSize;

    header.nx = volumeDimensions.x;
    header.ny = volumeDimensions.y;
    header.nz = volumeDimensions.z;

    header.mx = volumeDimensions.x;
    header.my = volumeDimensions.y;
    header.mz = volumeDimensions.z;

    header.cellDimX = (float)header.mx*pixelSize;
    header.cellDimY = tiltZlen;
    header.cellDimZ = tiltYlen;

    // clip_flip (clip/processing.cpp) for rotx, "try to adjust the header as in rotatevol"
    if(imodRotation)
    {
        if(tiltNy && tiltYlen && tiltNz && tiltZlen)
        {
            for(int i = 0; i < 3; i++)
                header.tiltangles[i] = header.tiltangles[i + 3];
            header.tiltangles[3] -= 90.;
            float ycen = tiltNy / 2. - header.originY * tiltNy / tiltYlen;
            float zcen = tiltNz / 2. - header.originZ * tiltNz / tiltZlen;
            header.originY = (header.ny / 2. - zcen) * header.cellDimY / header.my;
            header.originZ = (header.nz / 2. + ycen) * header.cellDimZ / header.mz;
        }
    }
    else
    {
        header.originX = 0.0f;
        header.originY = 0.0f;
        header.originZ = 0.0f;
    }

    addLabel(header,label);

    std::ofstream outfile;
    outfile.open(generateTempName(outputVolumeFileName, mode).c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);

    if(!outfile.good())
    {
        throw new ExceptionFileOpen(generateTempName(outputVolumeFileName, mode));
    }

    outfile.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));
    outfile.close();
    infile.close();
}

std::string VolumeIO::generateTempName(std::string filename, int mode)
{
    std::stringstream newFilename;

    newFilename << filename;

    if(mode!=2)
        newFilename << "_temp";

    return newFilename.str();

}

void VolumeIO::convertVolumeValues(std::string outputVolumeFileName, float min, float max, float mean, int mode)
{
    float newMin;
    float newMax;

    switch(mode)
    {
        case 0: newMin = 0.f;
                newMax = 255.f;
                break;
        case 1: newMin = -32768.f;
                newMax = 32767.f;
                break;
        case 2: newMin = min;
                newMax = max;
                break;
        case 6: newMin = 0.f;
                newMax = 65535.f;
                break;
        case 12: checkHalfRange(min,max,outputVolumeFileName);
                newMin = min;
                newMax = max;
                break;
        default:	throw new ExceptionFileFormat();
                break;
    }

    // Half precision keeps the values, only the representation changes
    float newMean = (mode==12) ? mean : novaCTF::convertRange(mean,min, max,newMin, newMax);

    MRCHeader header;
    correctHeader(outputVolumeFileName,header,newMin,newMax,newMean,mode);

    size_t sliceSize = header.nx * header.ny;

    switch(mode)
    {
        case 0: convertSliceData<unsigned char>(outputVolumeFileName, sliceSize, header.nz, min, max, newMin, newMax);
                break;
        case 1: convertSliceData<signed short>(outputVolumeFileName, sliceSize, header.nz, min, max, newMin, newMax);
                break;
        case 2: break;
        case 6: convertSliceData<unsigned short>(outputVolumeFileName, sliceSize, header.nz, min, max, newMin, newMax);
                break;
        case 12: convertSliceDataToHalf(outputVolumeFileName, sliceSize, header.nz);
                break;
        default:	throw new ExceptionFileFormat();
                break;
    }
}

// The float values of the temporary file are written as half precision values (range checked before)
void VolumeIO::convertSliceDataToHalf(std::string outputVolumeFileName, size_t sliceSize, unsigned int sliceNumber)
{
    ifstream originalFile;
    ofstream newFile;

    originalFile.open(generateTempName(outputVolumeFileName, 12).c_str(), std::ios_base::in | std::ios_base::binary);
    newFile.open(outputVolumeFileName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::app);

    if (!newFile.good())
    {
        throw ExceptionFileOpen(outputVolumeFileName);
    }

    if (!originalFile.good())
    {
        throw ExceptionFileOpen(generateTempName(outputVolumeFileName, 12).c_str());
    }

    originalFile.seekg(sizeof(MRCHeader));
    newFile.seekp(sizeof(MRCHeader));

    std::vector<uint16_t> convertedData(sliceSize);
    std::vector<float> floatData(sliceSize);

    for(unsigned int slice = 0; slice < sliceNumber; slice++)
    {
        originalFile.read((char*)floatData.data(), sliceSize*sizeof(float));

        for(size_t i = 0; i < sliceSize; i++)
            convertedData[i] = floatToHalf(floatData[i]);

        newFile.write((const char*)convertedData.data(), sliceSize*sizeof(uint16_t));
    }

    newFile.close();
    originalFile.close();

    std::remove(generateTempName(outputVolumeFileName, 12).c_str());
}

template <typename voxelType>
void VolumeIO::convertSliceData(std::string outputVolumeFileName, size_t sliceSize, unsigned int sliceNumber, float min, float max, float newMin, float newMax)
{
    ifstream originalFile;
    ofstream newFile;

    originalFile.open(generateTempName(outputVolumeFileName, 1).c_str(), std::ios_base::in | std::ios_base::binary);
    newFile.open(outputVolumeFileName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::app);

    if (!newFile.good())
    {
        throw ExceptionFileOpen(outputVolumeFileName);
    }

    if (!originalFile.good())
    {
        throw ExceptionFileOpen(generateTempName(outputVolumeFileName, 1).c_str());
    }

    originalFile.seekg(sizeof(MRCHeader));
    newFile.seekp(sizeof(MRCHeader));

    voxelType* convertedData = new voxelType[sliceSize];
    float* floatData = new float[sliceSize];

    for(unsigned int slice = 0; slice <sliceNumber; slice++)
    {
        originalFile.read((char*)(floatData), sliceSize * sizeof(float));

        for(size_t i =0; i<sliceSize;i++)
        {
            convertedData[i]=static_cast<voxelType>(novaCTF::convertRange(floatData[i],min,max,newMin, newMax));
        }

        newFile.write((const char*)convertedData, sliceSize*sizeof(voxelType));
    }

    delete[] floatData;
    delete[] convertedData;

    newFile.close();
    originalFile.close();

    std::remove(generateTempName(outputVolumeFileName, 1).c_str());
}

void VolumeIO::correctHeader(std::string outputVolumeFileName, MRCHeader& header, float min, float max, float mean, int mode)
{
    fstream file;

    file.open(generateTempName(outputVolumeFileName, mode).c_str(), std::ios_base::in | std::ios_base::out | std::ios::binary);

    if (!file.good())
    {
         throw ExceptionFileOpen(generateTempName(outputVolumeFileName, mode));
    }

    file.seekg(0);
    file.read((char*)&header, sizeof(MRCHeader));

    header.dMin = min;
    header.dMax = max;
    header.dMean = mean;

    header.mode = mode;
    header.extra = 0;

    if(mode==12)
        setMRC2014Version(header);

    if(mode==2)
    {
        file.seekp(0);
        file.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));
    }
    else
    {
        ofstream newFile;
        newFile.open(outputVolumeFileName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);

        if (!newFile.good())
        {
            throw ExceptionFileOpen(outputVolumeFileName);
        }

        newFile.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));
        newFile.close();
    }

    file.close();
}

// Writes float values in blocks at the given offsets (in values) after the header of the (temporary) output file
void VolumeIO::writeVolumeChunk(std::string outputVolumeFileName, const float* data, size_t valuesPerBlock, size_t numberOfBlocks, size_t offset, size_t blockStride, int mode)
{
    std::fstream outfile;
    outfile.open(generateTempName(outputVolumeFileName.c_str(),mode), fstream::in | fstream::out | fstream::binary);

    if(!outfile.good())
    {
        throw ExceptionFileOpen(generateTempName(outputVolumeFileName, mode));
    }

    for(size_t b = 0; b < numberOfBlocks; b++)
    {
        outfile.seekp(sizeof(MRCHeader) + (offset + b*blockStride)*sizeof(float));
        outfile.write((const char*)(data + b*valuesPerBlock), valuesPerBlock*sizeof(float));
    }

    if(!outfile.good())
    {
        throw ExceptionFileOpen(generateTempName(outputVolumeFileName, mode));
    }

    outfile.close();
}

void VolumeIO::writeVolumeSliceInFloat(std::string outputVolumeFileName, std::vector<float> data,  size_t sliceSize, int mode)
{
    std::ofstream outfile;
    outfile.open(generateTempName(outputVolumeFileName.c_str(),mode), fstream::out | fstream::binary | fstream::app);

    if(!outfile.good())
    {
        throw new ExceptionFileOpen(outputVolumeFileName);
    }

    outfile.write((const char*)&data[0], sliceSize*sizeof(float));
    outfile.close();
}

void VolumeIO::writeVolumeSliceInFloat(std::string outputVolumeFileName, float& data,  size_t sliceSize, int mode)
{
    std::ofstream outfile;
    outfile.open(generateTempName(outputVolumeFileName.c_str(),mode), fstream::out | fstream::binary | fstream::app);

    if(!outfile.good())
    {
        throw new ExceptionFileOpen(outputVolumeFileName);
    }

    outfile.write((const char*)(&data), sliceSize*sizeof(float));
    outfile.close();
}


void VolumeIO::computeMinMaxMean(std::vector<float>& data, size_t dataSize, float& min, float& max, float& mean)
{
    min=FLT_MAX;
    max=-FLT_MAX;
    mean=0.0f;

    for(size_t i=0; i<dataSize; i++)
    {
        min=std::min(min,data[i]);
        max=std::max(max,data[i]);
        mean+=data[i];
    }

    mean/=dataSize;
}

void VolumeIO::write(std::vector<float>& data, novaCTF::Vec3ui resolution, std::string outputVolumeFileName, int mode, novaCTF::VolumeRotation rotation)
{
    std::ofstream outfile;

    try
    {
        outfile.open(outputVolumeFileName.c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);

        if(!outfile.good())
        {
            throw new ExceptionFileOpen(outputVolumeFileName);
        }

        MRCHeader header;
        memset(&header, '\0', sizeof(MRCHeader));

        header.mode = mode;

        if(rotation==novaCTF::VolumeRotation::ALONG_XZ)
        {
            header.nx = resolution.x;
            header.ny = resolution.z;
            header.nz = resolution.y;

            header.mx = resolution.x;
            header.my = resolution.z;
            header.mz = resolution.y;

            header.cellDimX = (float) resolution.x;
            header.cellDimY = (float) resolution.z;
            header.cellDimZ = (float) resolution.y;
        }
        else //if (rotation==ALONG_XY)
        {
            header.nx = resolution.x;
            header.ny = resolution.y;
            header.nz = resolution.z;

            header.mx = resolution.x;
            header.my = resolution.y;
            header.mz = resolution.z;

            header.cellDimX = (float) resolution.x;
            header.cellDimY = (float) resolution.y;
            header.cellDimZ = (float) resolution.z;
        }

        header.map[0] = 'M';
        header.map[1] = 'A';
        header.map[2] = 'P';
        header.map[3] = ' ';

        header.mapC = 1;
        header.mapR = 2;
        header.mapS = 3;
        header.extra = 0;
        header.nint = 0;
        header.nreal = 0;

        float min, max, mean;

        computeMinMaxMean(data,(size_t)(resolution.x*resolution.y*resolution.z),min, max, mean);

        switch(header.mode)
        {
            case 0: header.dMin = 0.f;
                    header.dMax = 255.f;
                    header.dMean = novaCTF::convertRange(mean,min,max,header.dMin, header.dMax);
                    break;
            case 1: header.dMin = -32768.f;
                    header.dMax = 32767.f;
                    header.dMean = novaCTF::convertRange(mean,min,max,header.dMin, header.dMax);
                    break;
            case 2: header.dMin = min;
                    header.dMax = max;
                    header.dMean = mean;
                    break;
            case 6: header.dMin = 0.f;
                    header.dMax = 65535.f;
                    header.dMean = novaCTF::convertRange(mean,min,max,header.dMin, header.dMax);
                    break;
            default:	throw new ExceptionFileFormat();
                    break;
        }

        outfile.write(reinterpret_cast<char*>(&header), sizeof(MRCHeader));

        switch( mode )
        {
        case 0: writeData<unsigned char>(data, resolution, outfile, rotation, min, max, header.dMin, header.dMax);
            break;
        case 1: writeData<signed short>(data, resolution, outfile, rotation, min, max,  header.dMin, header.dMax);
            break;
        case 2: writeData<float>(data, resolution, outfile, rotation, min, max, header.dMin, header.dMax);
            break;
        case 6: writeData<unsigned short>(data, resolution, outfile, rotation, min, max, header.dMin, header.dMax);
            break;
        default:
            throw new ExceptionFileFormat();
            break;
        }

        outfile.close();

    }
    catch(ExceptionFileOpen& e)
    {
            cout << e.what() << endl;
    }
    catch(ExceptionFileFormat& e)
    {
                cout << e.what() << endl;
    }
    catch(...)
    {
        cout << "Error while writing volume to disk!" << endl;
    }
}


template <typename voxelType>
void VolumeIO::writeData(std::vector<float>& data, novaCTF::Vec3ui resolution, std::ofstream& outfile, novaCTF::VolumeRotation rotation, float oldMin, float oldMax,float newMin, float newMax )
{
    cout << "Writing the data..."<< endl;
    if(rotation==novaCTF::VolumeRotation::ALONG_XZ)
       writeDataAlongXZPlane<voxelType>(data, resolution, outfile, oldMin, oldMax, newMin, newMax);
    else
       writeDataAlongXYPlane<voxelType>(data, resolution, outfile, oldMin, oldMax, newMin, newMax);
}

// slices along xz plane - classic eTomo reconstruction output
template <typename voxelType>
void VolumeIO::writeDataAlongXZPlane(std::vector<float>& data, novaCTF::Vec3ui resolution, std::ofstream&  outfile ,float oldMin, float oldMax,float newMin, float newMax)
{

    voxelType* dataToWrite = new voxelType[resolution.x * resolution.z];

    for(unsigned int y = 0; y < resolution.y; y++)
    {
        size_t bufferIndex = 0;

        for(size_t z = 0; z < resolution.z; z++)
        {
            for (size_t x = 0; x < resolution.x; x++)
            {
                dataToWrite[bufferIndex] = static_cast<voxelType>(novaCTF::convertRange(data[x+y*resolution.x+z*resolution.x*resolution.y],oldMin,oldMax,newMin, newMax));
                ++bufferIndex;
            }
        }

        outfile.write((const char*)dataToWrite, (size_t)resolution.x * (size_t)resolution.z*sizeof(voxelType));
    }

    delete[] dataToWrite;
}

template <typename voxelType>
void VolumeIO::writeDataAlongXYPlane(std::vector<float>& data, novaCTF::Vec3ui resolution, std::ofstream&  outfile, float oldMin, float oldMax, float newMin, float newMax)
{

    voxelType* dataToWrite = new voxelType[resolution.x * resolution.y];

    for(size_t z = 0; z < resolution.z; z++)
    {
        size_t bufferIndex = 0;

        for(size_t y= 0; y < resolution.y; y++)
        {
            for (size_t x = 0; x < resolution.x; x++)
            {
                dataToWrite[bufferIndex] = static_cast<voxelType>(novaCTF::convertRange(data[x+y*resolution.x+z*resolution.x*resolution.y],oldMin,oldMax,newMin, newMax));
                ++bufferIndex;
            }
        }

        outfile.write((const char*)dataToWrite, (size_t)resolution.x * (size_t)resolution.y*sizeof(voxelType));
    }

    delete[] dataToWrite;
}

std::ostream& operator<<(std::ostream& oss, int mode)
{
    switch (mode)
    {
    case 2:
        oss << "gray scale (32 bit float)";
        break;
    case 0:
        oss << "gray scale (8 bit unsigned)";
        break;
    case 6:
        oss << "gray scale (16 bit unsigned)";
        break;
    case 1:
        oss << "gray scale (16 bit signed)";
        break;
    case 12:
        oss << "gray scale (16 bit float)";
        break;
    }
    return oss;
}
