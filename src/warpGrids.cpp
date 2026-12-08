#include "warpGrids.h"
#include <algorithm>

using namespace novaCTF;

CubicGrid::CubicGrid()
    : CubicGrid(1, 1, 1, std::vector<float>{0.0f}, 0.0f, 0.0f, 0.0f)
{
}

/* Builds the spline as ManagedEinspline does: the axes larger than 1 are solved one after the other, slowest first,
 * each with einspline's natural boundary conditions.
 */
CubicGrid::CubicGrid(int width, int height, int depth, std::vector<float> aValues, float marginX, float marginY, float marginZ)
{
    dims[0] = width;
    dims[1] = height;
    dims[2] = depth;
    values = aValues;

    float margins[3] = {marginX, marginY, marginZ};

    spline.numberOfAxes = 0;
    spline.constantValue = values.empty() ? 0.0f : values[0];
    spline.coefs = nullptr;

    // Axes larger than 1, slowest first (Z, Y, X)
    for(int coordinate = 2; coordinate >= 0; coordinate--)
    {
        if(dims[coordinate] > 1)
        {
            int a = spline.numberOfAxes;
            spline.axisCoordinate[a] = coordinate;
            spline.axisNodes[a] = dims[coordinate];
            spline.axisStart[a] = margins[coordinate];
            double end = 1.0f - margins[coordinate];    // computed in single precision, as the native code does
            spline.axisDeltaInv[a] = 1.0/((end - spline.axisStart[a])/(dims[coordinate] - 1));
            spline.numberOfAxes++;
        }
    }

    int n = spline.numberOfAxes;
    if(n==0)
        return;

    // Strides of the coefficients (Num + 2 per axis) and of the values in the grid
    int dataStrides[3];
    int coefCount = 1;
    for(int a = n - 1; a >= 0; a--)
    {
        spline.coefStrides[a] = coefCount;
        coefCount *= spline.axisNodes[a] + 2;
    }

    int gridStrides[3] = {1, dims[0], dims[0]*dims[1]};
    for(int a = 0; a < n; a++)
        dataStrides[a] = gridStrides[spline.axisCoordinate[a]];

    coefs.assign(coefCount, 0.0f);

    // Solve along each axis in turn: the first pass reads the values, later passes work in place on the coefficients
    for(int a = 0; a < n; a++)
    {
        int extent[3];
        for(int b = 0; b < n; b++)
            extent[b] = (b == a) ? 1 : (b < a ? spline.axisNodes[b] + 2 : spline.axisNodes[b]);

        int index[3] = {0, 0, 0};
        while(true)
        {
            int coefOffset = 0;
            int dataOffset = 0;
            for(int b = 0; b < n; b++)
            {
                coefOffset += index[b]*spline.coefStrides[b];
                dataOffset += index[b]*dataStrides[b];
            }

            if(a == 0)
                findCoefs(a, values.data(), dataOffset, dataStrides[a], coefs.data(), coefOffset, spline.coefStrides[a]);
            else
                findCoefs(a, coefs.data(), coefOffset, spline.coefStrides[a], coefs.data(), coefOffset, spline.coefStrides[a]);

            int d = n - 1;
            while(d >= 0 && ++index[d] >= extent[d])
                index[d--] = 0;
            if(d < 0)
                break;
        }
    }
}

// einspline's find_coefs_1d_s with natural boundaries (ManagedEinspline.FindCoefs)
void CubicGrid::findCoefs(int axis, const float* data, int dataOffset, int dataStride, float* c, int coefOffset, int coefStride)
{
    int M = spline.axisNodes[axis];
    double deltaInv = spline.axisDeltaInv[axis];
    std::vector<float> bands(4*(M + 2), 0.0f);
    float boundary[4] = { (float)(1.0*deltaInv*deltaInv), (float)(-2.0*deltaInv*deltaInv), (float)(1.0*deltaInv*deltaInv), 0.0f };

    for(int i = 0; i < 4; i++)
    {
        bands[i] = boundary[i];
        bands[4*(M + 1) + i] = boundary[i];
    }

    float basis[3] = { (float)(1.0/6.0), (float)(2.0/3.0), (float)(1.0/6.0) };
    for(int i = 0; i < M; i++)
    {
        for(int j = 0; j < 3; j++)
            bands[4*(i + 1) + j] = basis[j];
        bands[4*(i + 1) + 3] = data[dataOffset + i*dataStride];
    }

    // einspline's solve_deriv_interp_1d_s: the first and last rows carry the boundary conditions
    bands[1] /= bands[0];
    bands[2] /= bands[0];
    bands[3] /= bands[0];
    bands[0] = 1;
    bands[4 + 1] -= bands[4 + 0]*bands[1];
    bands[4 + 2] -= bands[4 + 0]*bands[2];
    bands[4 + 3] -= bands[4 + 0]*bands[3];
    bands[0] = 0;
    bands[4 + 2] /= bands[4 + 1];
    bands[4 + 3] /= bands[4 + 1];
    bands[4 + 1] = 1;

    for(int row = 2; row < M + 1; row++)
    {
        bands[4*row + 1] -= bands[4*row + 0]*bands[4*(row - 1) + 2];
        bands[4*row + 3] -= bands[4*row + 0]*bands[4*(row - 1) + 3];
        bands[4*row + 2] /= bands[4*row + 1];
        bands[4*row + 3] /= bands[4*row + 1];
        bands[4*row + 0] = 0;
        bands[4*row + 1] = 1;
    }

    bands[4*(M + 1) + 1] -= bands[4*(M + 1) + 0]*bands[4*(M - 1) + 2];
    bands[4*(M + 1) + 3] -= bands[4*(M + 1) + 0]*bands[4*(M - 1) + 3];
    bands[4*(M + 1) + 2] -= bands[4*(M + 1) + 1]*bands[4*M + 2];
    bands[4*(M + 1) + 3] -= bands[4*(M + 1) + 1]*bands[4*M + 3];
    bands[4*(M + 1) + 3] /= bands[4*(M + 1) + 2];
    bands[4*(M + 1) + 2] = 1;

    c[coefOffset + (M + 1)*coefStride] = bands[4*(M + 1) + 3];
    for(int row = M; row > 0; row--)
        c[coefOffset + row*coefStride] = bands[4*row + 3] - bands[4*row + 2]*c[coefOffset + coefStride*(row + 1)];
    c[coefOffset] = bands[3] - bands[1]*c[coefOffset + coefStride] - bands[2]*c[coefOffset + 2*coefStride];
}

// The coefficient pointer is set here, so copies of the grid stay valid
float CubicGrid::evaluate(float x, float y, float z) const
{
    CubicGridSpline current = spline;
    current.coefs = coefs.data();
    return evaluateCubicGrid(current, x, y, z);
}

size_t CubicGrid::numberOfElements() const
{
    return (size_t)dims[0]*dims[1]*dims[2];
}

const std::vector<float>& CubicGrid::flatValues() const
{
    return values;
}

bool CubicGrid::isConstantZero() const
{
    return std::all_of(values.begin(), values.end(), [](float v) { return v == 0.0f; });
}

LinearGrid4D::LinearGrid4D()
    : LinearGrid4D(1, 1, 1, 1, std::vector<float>{0.0f})
{
}

LinearGrid4D::LinearGrid4D(int width, int height, int depth, int duration, std::vector<float> aValues)
{
    dims[0] = width;
    dims[1] = height;
    dims[2] = depth;
    dims[3] = duration;
    values = aValues;
}

float LinearGrid4D::evaluate(float x, float y, float z, float w) const
{
    LinearGrid4DData data;
    for(int d = 0; d < 4; d++)
        data.dims[d] = dims[d];
    data.values = values.data();

    return evaluateLinearGrid4D(data, x, y, z, w);
}

size_t LinearGrid4D::numberOfElements() const
{
    return (size_t)dims[0]*dims[1]*dims[2]*dims[3];
}

bool LinearGrid4D::isConstantZero() const
{
    return std::all_of(values.begin(), values.end(), [](float v) { return v == 0.0f; });
}
