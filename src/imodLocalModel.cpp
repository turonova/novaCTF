#include "imodLocalModel.h"
#include "exception.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <math.h>

using namespace std;

static const float degreesToRadians = (float)(M_PI/180.0);

// B3DNINT of IMOD
static int nearestInteger(float value)
{
    return (int)floor(value + 0.5);
}

// Next count values of the stream, independent of the line breaks (as readLinesForValues of IMOD)
static vector<float> readValues(stringstream& stream, size_t count, string fileName)
{
    vector<float> values(count);
    for(size_t i = 0; i < count; i++)
    {
        if(!(stream >> values[i]))
        {
            cout << "The local alignment file " << fileName << " contains fewer values than expected!" << endl;
            exit(EXIT_FAILURE);
        }
    }

    return values;
}

ImodLocalModel::ImodLocalModel(Setup aSetup)
{
    setup = aSetup;
    read();
}

/* The file as tilt reads it: the top line holds the number of areas in x and y, the position of the first area and the
 * spacing of the areas in x and y (unbinned pixels of the aligned image), optionally a flag for x-axis tilt changes, the
 * pixel size (Angstroms) and a flag for z factors. Then for each area (x fastest): the changes of the tilt angles of all
 * views (degrees), the changes of the x-axis tilt if flagged, the z factor pairs if flagged, and the transforms
 * a11 a12 a21 a22 dx dy of all views.
 */
void ImodLocalModel::read()
{
    ifstream infile(setup.fileName.c_str());

    if(!infile.good())
    {
        throw ExceptionFileOpen(setup.fileName);
    }

    string line;
    getline(infile,line);
    replace(line.begin(),line.end(),',',' ');

    stringstream header(line);
    vector<float> headerValues;
    float headerValue;
    while(header >> headerValue)
        headerValues.push_back(headerValue);

    if(headerValues.size() < 6)
    {
        cout << "Getting values from the top line of the local alignment file " << setup.fileName << " failed!" << endl;
        exit(EXIT_FAILURE);
    }

    int withXAxisTilt = (headerValues.size() > 6) ? nearestInteger(headerValues[6]) : 0;
    float filePixelSize = (headerValues.size() > 7) ? headerValues[7] : 0.0f;
    int withZFactors = (headerValues.size() > 8) ? (int)headerValues[8] : 0;

    numberOfAreasX = nearestInteger(headerValues[0]);
    numberOfAreasY = nearestInteger(headerValues[1]);
    startX = nearestInteger(headerValues[2]);
    startY = nearestInteger(headerValues[3]);
    spacingX = nearestInteger(headerValues[4]);
    spacingY = nearestInteger(headerValues[5]);

    if(numberOfAreasX < 2 || numberOfAreasY < 2)
    {
        cout << "There must be at least two local alignment areas in X and in Y (" << setup.fileName << ")!" << endl;
        exit(EXIT_FAILURE);
    }

    string remainder((istreambuf_iterator<char>(infile)),istreambuf_iterator<char>());
    replace(remainder.begin(),remainder.end(),',',' ');
    stringstream values(remainder);

    /* Local scale of tilt: the pixel size of the file divided by the pixel size of the binned aligned image (the
     * reconstruction pixel size, the unbinned pixel size times the former IMAGEBINNED); without a pixel size in the
     * file 1/binning. The positions and spacings of the areas are scaled and rounded and the shifts of the transforms
     * are scaled, as tilt does.
     */
    float scale = 1.0f/setup.binning;
    if(filePixelSize > 0.0f)
        scale = filePixelSize/(setup.unbinnedPixelSize*setup.binning);
    if(scale!=1.0f)
    {
        startX = nearestInteger(startX*scale);
        startY = nearestInteger(startY*scale);
        spacingX = nearestInteger(spacingX*scale);
        spacingY = nearestInteger(spacingY*scale);
    }

    unsigned int views = setup.numberOfProjections;
    int numberOfAreas = numberOfAreasX*numberOfAreasY;
    areaViews.resize((size_t)numberOfAreas*views);

    for(int area = 0; area < numberOfAreas; area++)
    {
        vector<float> deltaBeta = readValues(values,views,setup.fileName);
        vector<float> deltaAlpha(views,0.0f);
        if(withXAxisTilt > 0)
            deltaAlpha = readValues(values,views,setup.fileName);

        // Without a ZFACTORFILE tilt sets the z factors of the local alignments to zero
        vector<float> zFactors(2*(size_t)views,0.0f);
        if(withZFactors > 0)
        {
            vector<float> fileZFactors = readValues(values,2*(size_t)views,setup.fileName);
            if(setup.useZFactors)
                zFactors = fileZFactors;
        }

        vector<float> transforms = readValues(values,6*(size_t)views,setup.fileName);

        for(unsigned int v = 0; v < views; v++)
        {
            AreaView& areaView = areaViews[(size_t)area*views + v];

            // Angles in radians with the signs of tilt: negative tilt angle, negative sine of the x-axis tilt
            float beta = -degreesToRadians*(setup.tiltAngles[v] + setup.angleOffset);
            float betaChange = -degreesToRadians*deltaBeta[v];
            areaView.cosBeta = cos(beta + betaChange);
            areaView.sinBeta = sin(beta + betaChange);
            areaView.cosAlpha = cos(degreesToRadians*(setup.xAxisTilt + deltaAlpha[v]));
            areaView.sinAlpha = -sin(degreesToRadians*(setup.xAxisTilt + deltaAlpha[v]));

            const float* xf = &transforms[6*(size_t)v];
            areaView.a11 = xf[0];
            areaView.a12 = xf[1];
            areaView.a21 = xf[2];
            areaView.a22 = xf[3];
            areaView.dx = xf[4]*scale;
            areaView.dy = xf[5]*scale;
            areaView.zFactorX = -zFactors[2*(size_t)v];
            areaView.zFactorY = -zFactors[2*(size_t)v + 1];
        }
    }

    cout << "Local alignments read from " << setup.fileName << ": " << numberOfAreasX << " x " << numberOfAreasY << " areas, first area at ("
         << startX << ", " << startY << "), spacing (" << spacingX << ", " << spacingY << ") in reconstruction pixels" << endl;

    if(scale!=1.0f)
        cout << "Local alignment positions and shifts reduced by " << scale << (filePixelSize > 0.0f ? " (from the pixel sizes)" : " (IMAGEBINNED)") << endl;

    if(withXAxisTilt > 0)
        cout << "The local alignments contain changes of the x-axis tilt, they are applied." << endl;

    if(withZFactors > 0)
    {
        if(setup.useZFactors)
            cout << "The z factors of the local alignments are applied (ZFACTORFILE)." << endl;
        else
            cout << "The z factors of the local alignments are not used (as in tilt without ZFACTORFILE)." << endl;
    }
}

/* localFactors of tilt: the four areas around the position (x, y) of the aligned image (IMOD coordinates, 1 is the
 * center of the first pixel) and their bilinear weights; positions outside of the areas use the outer areas.
 */
void ImodLocalModel::localFactors(float x, float y, int indices[4], float factors[4]) const
{
    float xt = min(max(x - (float)startX, 0.0f), (float)((numberOfAreasX - 1)*spacingX));
    int ixPos = (int)min(xt/spacingX + 1.0f, (float)(numberOfAreasX - 1));
    float fx = (xt - (ixPos - 1)*spacingX)/spacingX;

    float yt = min(max(y - (float)startY, 0.0f), (float)((numberOfAreasY - 1)*spacingY));
    int iyPos = (int)min(yt/spacingY + 1.0f, (float)(numberOfAreasY - 1));
    float fy = (yt - (iyPos - 1)*spacingY)/spacingY;

    indices[0] = numberOfAreasX*(iyPos - 1) + ixPos - 1;
    indices[1] = numberOfAreasX*(iyPos - 1) + ixPos;
    indices[2] = numberOfAreasX*iyPos + ixPos - 1;
    indices[3] = numberOfAreasX*iyPos + ixPos;
    factors[0] = (1.0f - fy)*(1.0f - fx);
    factors[1] = (1.0f - fy)*fx;
    factors[2] = fy*(1.0f - fx);
    factors[3] = fy*fx;
}

/* localProjFactors of tilt: the voxel, relative to the rotation center, is projected with the angles of each of the
 * four areas, the projection is transformed by the transform of the area around the center of the aligned image, and
 * the results are combined with the bilinear weights. The depth along the beam is combined in the same way.
 */
ImodLocalModel::Position ImodLocalModel::position(unsigned int projIndex, const novaCTF::TiltModel& m, float x, float y, float z) const
{
    float xx = x - m.centerX;
    float yy = y - m.centerY;
    float zz = z - m.centerZ;

    // Center of the aligned image and the slice in IMOD coordinates
    float xCenterIn = m.alignedWidth*0.5f + 0.5f;
    float centerSlice = m.alignedHeight*0.5f + 0.5f;

    int indices[4];
    float factors[4];
    localFactors(xx + xCenterIn + m.projectedOffsetX,yy + centerSlice,indices,factors);

    Position p = {0.0f, 0.0f, 0.0f};

    for(int k = 0; k < 4; k++)
    {
        const AreaView& a = areaViews[(size_t)indices[k]*setup.numberOfProjections + projIndex];

        float zTilted = yy*a.sinAlpha + zz*a.cosAlpha;
        float xProjected = xx*a.cosBeta + zTilted*a.sinBeta + zz*a.zFactorX + m.projectedOffsetX;
        float yProjected = yy*a.cosAlpha - zz*a.sinAlpha + zz*a.zFactorY;

        p.x += factors[k]*(a.a11*xProjected + a.a12*yProjected + a.dx);
        p.y += factors[k]*(a.a21*xProjected + a.a22*yProjected + a.dy);
        p.w += factors[k]*(-xx*a.sinBeta + zTilted*a.cosBeta);
    }

    p.w *= m.beamDirection;

    return p;
}

LatticeValue ImodLocalModel::evaluate(unsigned int projIndex, const novaCTF::TiltModel& globalModel, float x, float y, float z) const
{
    Position p = position(projIndex,globalModel,x,y,z);
    Position center = position(projIndex,globalModel,setup.volumeCenter[0],setup.volumeCenter[1],setup.volumeCenter[2]);

    LatticeValue value;
    novaCTF::rawPosition(globalModel,p.x,p.y,value.u,value.v);
    value.w = p.w - center.w;
    value.uAligned = p.x + (globalModel.alignedWidth - 1.0f)*0.5f;
    value.vAligned = p.y + (globalModel.alignedHeight - 1.0f)*0.5f;

    return value;
}
