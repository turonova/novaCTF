#pragma once

#include <vector>
#include "hostDevice.h"
#include <math.h>

/* Ports of Warp's grid interpolation (github.com/warpem/warp):
 * - CubicGrid: the interpolating cubic B-spline of einspline with natural boundaries on a uniform grid from the margin
 *   to 1 - margin per axis, as WarpLib/Tools/ManagedEinspline.cs builds and evaluates it (single precision, end cells
 *   extrapolated beyond the outer nodes). A grid with all dimensions 1 returns its only value.
 * - LinearGrid4D: the multilinear interpolation of WarpLib/LinearGrid4D.cs (GetInterpolatedWithGradient).
 * Coordinates are normalized to 0 ... 1 along each axis.
 */
namespace novaCTF
{
    // Coefficients of a CubicGrid spline; the axes are ordered as einspline stores them (slowest first, grid X last)
    struct CubicGridSpline
    {
        int numberOfAxes;           // 0 for a grid without any dimension larger than 1
        int axisCoordinate[3];      // 0 = X, 1 = Y, 2 = Z of the normalized coordinates
        int axisNodes[3];
        double axisStart[3];
        double axisDeltaInv[3];
        int coefStrides[3];
        float constantValue;        // value of a grid without any dimension larger than 1
        const float* coefs;
    };

    struct LinearGrid4DData
    {
        int dims[4];                // X, Y, Z, W
        const float* values;
    };

    NOVACTF_HD inline void splitFraction(const CubicGridSpline& s, int axis, float coordinate, float& t, int& cell)
    {
        float u = (float)(((double)coordinate - s.axisStart[axis]) * s.axisDeltaInv[axis]);
        if(u >= 0.0f && u < (float)(s.axisNodes[axis] - 2))
        {
            float integer = truncf(u);
            t = u - integer;
            cell = (int)integer;
        }
        else if(u < 0.0f)
        {
            t = u;
            cell = 0;
        }
        else
        {
            t = u - (float)s.axisNodes[axis] + 2.0f;
            cell = s.axisNodes[axis] - 2;
        }
    }

    // Basis weights of einspline (rows of Af evaluated at t)
    NOVACTF_HD inline void splineWeights(float t, float w[4])
    {
        const float a[16] = { (float)(-1.0/6.0), (float)(3.0/6.0), (float)(-3.0/6.0), (float)(1.0/6.0),
                              (float)(3.0/6.0), (float)(-6.0/6.0), (float)(0.0/6.0), (float)(4.0/6.0),
                              (float)(-3.0/6.0), (float)(3.0/6.0), (float)(3.0/6.0), (float)(1.0/6.0),
                              (float)(1.0/6.0), (float)(0.0/6.0), (float)(0.0/6.0), (float)(0.0/6.0) };

        float t3 = t*t*t;
        float t2 = t*t;
        for(int r = 0; r < 4; r++)
            w[r] = a[4*r]*t3 + a[4*r + 1]*t2 + a[4*r + 2]*t + a[4*r + 3]*1.0f;
    }

    // ManagedEinspline.Evaluate: sum over the four cells of the slowest axis of the weighted sums of the faster axes
    NOVACTF_HD inline float evaluateCubicGrid(const CubicGridSpline& s, float x, float y, float z)
    {
        if(s.numberOfAxes == 0)
            return s.constantValue;

        float position[3] = {x, y, z};
        float w0[4], w1[4], w2[4];
        float t;
        int c0, c1 = 0, c2 = 0;

        splitFraction(s, 0, position[s.axisCoordinate[0]], t, c0);
        splineWeights(t, w0);

        if(s.numberOfAxes == 1)
            return s.coefs[c0]*w0[0] + s.coefs[c0 + 1]*w0[1] + s.coefs[c0 + 2]*w0[2] + s.coefs[c0 + 3]*w0[3];

        splitFraction(s, 1, position[s.axisCoordinate[1]], t, c1);
        splineWeights(t, w1);

        float rows[4];

        if(s.numberOfAxes == 2)
        {
            int o = c0*s.coefStrides[0] + c1;
            for(int r = 0; r < 4; r++)
            {
                const float* lane = s.coefs + o + r*s.coefStrides[0];
                rows[r] = lane[0]*w1[0] + lane[1]*w1[1] + lane[2]*w1[2] + lane[3]*w1[3];
            }
        }
        else
        {
            splitFraction(s, 2, position[s.axisCoordinate[2]], t, c2);
            splineWeights(t, w2);

            int o = c0*s.coefStrides[0] + c1*s.coefStrides[1] + c2;
            for(int r = 0; r < 4; r++)
            {
                float sum = 0.0f;
                for(int j = 0; j < 4; j++)
                {
                    const float* lane = s.coefs + o + j*s.coefStrides[1] + r*s.coefStrides[0];
                    float run = lane[0]*w2[0] + lane[1]*w2[1] + lane[2]*w2[2] + lane[3]*w2[3];
                    sum = (j == 0) ? run*w1[0] : sum + run*w1[j];
                }
                rows[r] = sum;
            }
        }

        float terms[4];
        for(int r = 0; r < 4; r++)
            terms[r] = w0[r]*rows[r];

        return terms[0] + terms[1] + terms[2] + terms[3];
    }

    // LinearGrid4D.GetInterpolatedWithGradient (value only)
    NOVACTF_HD inline float evaluateLinearGrid4D(const LinearGrid4DData& g, float x, float y, float z, float w)
    {
        float position[4] = {x, y, z, w};
        int lo[4], hi[4];
        float fraction[4];

        for(int d = 0; d < 4; d++)
        {
            float p = position[d]*(float)(g.dims[d] - 1);
            int l = (int)p;
            l = l < 0 ? 0 : (l > g.dims[d] - 1 ? g.dims[d] - 1 : l);
            lo[d] = l;
            hi[d] = (l + 1 < g.dims[d] - 1) ? l + 1 : g.dims[d] - 1;
            fraction[d] = p - (float)l;
        }

        double value = 0.0;
        for(int corner = 0; corner < 16; corner++)
        {
            int index = 0;
            double weight = 1.0;
            for(int d = 3; d >= 0; d--)
            {
                bool upper = (corner & (1 << d)) != 0;
                index = index*g.dims[d] + (upper ? hi[d] : lo[d]);
                weight *= upper ? fraction[d] : 1.0f - fraction[d];
            }
            value += g.values[index]*weight;
        }

        return (float)value;
    }
}

// Host side owners of the grid data
class CubicGrid
{
public:
    CubicGrid();
    CubicGrid(int width, int height, int depth, std::vector<float> values, float marginX, float marginY, float marginZ);

    float evaluate(float x, float y, float z) const;
    size_t numberOfElements() const;
    const std::vector<float>& flatValues() const;
    bool isConstantZero() const;

    int dims[3];

private:
    void findCoefs(int axis, const float* data, int dataOffset, int dataStride, float* coefs, int coefOffset, int coefStride);

    std::vector<float> values;
    std::vector<float> coefs;
    novaCTF::CubicGridSpline spline;
};

class LinearGrid4D
{
public:
    LinearGrid4D();
    LinearGrid4D(int width, int height, int depth, int duration, std::vector<float> values);

    float evaluate(float x, float y, float z, float w) const;
    size_t numberOfElements() const;
    bool isConstantZero() const;

    int dims[4];

private:
    std::vector<float> values;
};
