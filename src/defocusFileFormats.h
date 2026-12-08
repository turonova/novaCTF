#pragma once

#include "parameterSetup.h"
#include "projectionSet.h"
#include "microscopeGeometry.h"


using namespace std;
using namespace novaCTF;


/* Reads defocus files. getValues returns for each projection: defocus #1, defocus #2 (in the given units),
 * azimuth of astigmatism in degrees and phase shift in radians.
 */
class DefocusFileFormat
{
public:

    static DefocusFileFormat* createFileFormat(string fileFormatName);
    virtual ~DefocusFileFormat() {}
    virtual void read(string fileName, ProjectionSet& projSet) = 0;
    virtual void getValues(std::vector<std::vector<float>>& values, ProjectionSet& projSet, std::string units) = 0;
};


// Output of CTFFIND4 and CTFFIND5 (same first five columns, CTFFIND5 adds further columns)
class CTFFind: public DefocusFileFormat
{
public:
    CTFFind(unsigned int aMinimumNumberOfColumns);
    void read(string fileName, ProjectionSet& projSet);
    void getValues(std::vector<std::vector<float>>& values, ProjectionSet& projSet, std::string units);
    void writeWithShiftedDefocii(std::vector<std::vector<float>>& newValues, string fileName, ProjectionSet& projSet, std::string units);
private:
    unsigned int minimumNumberOfColumns;
    std::vector<std::vector<float>> originalValues;
};

class ImodCTFPlotter: public DefocusFileFormat
{
public:
    void read(string fileName, ProjectionSet& projSet);
    void getValues(std::vector<std::vector<float>>& values, ProjectionSet& projSet, std::string units);
    void writeWithShiftedDefocii(std::vector<std::vector<float>>& newValues, string fileName, ProjectionSet& projSet, std::string units);
private:

    int parseHeader(ifstream& infile);

    bool hasAstigmatismValues;
    int formatFlag;
    unsigned int numberOfColumns;
    bool containsHeader;
    std::string originalHeader;
    std::vector<std::vector<float>> originalValues;
};

class GCTF: public DefocusFileFormat
{
public:
    void read(string fileName, ProjectionSet& projSet);
    void getValues(std::vector<std::vector<float>>& values, ProjectionSet& projSet, std::string units);
    void writeWithShiftedDefocii(std::vector<std::vector<float>>& newValues, string fileName, ProjectionSet& projSet, std::string units);
private:
    void parseAndSaveHeader(ifstream& infile);

    std::vector<std::vector<string>> originalValues;
    std::vector<std::string> originalHeader;
    unsigned int numberOfColumns;
    std::vector<unsigned int> columnIndices;
    bool containsPhaseShift;
};

// Plain text: one line per projection with defocus #1, defocus #2 (Angstroms) and astigmatism angle (degrees), or only one defocus value
class TextDefocus: public DefocusFileFormat
{
public:
    void read(string fileName, ProjectionSet& projSet);
    void getValues(std::vector<std::vector<float>>& values, ProjectionSet& projSet, std::string units);
private:
    std::vector<std::vector<float>> originalValues;
};
