//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <list>
#include <vector>

namespace Kratos
{

/**
 * @class SmallestEnclosingBall
 * @ingroup StructuralMechanicsApplication
 * @brief The smallest ball (a circle in two dimensions) that has a set of points inside
 * @details E. Welzl, Smallest enclosing disks, balls and ellipsoids, LNCS 555, 1991, with the choice of the farthest point of B. Gartner, Fast and robust smallest enclosing balls, LNCS 1643, 1999
 * @tparam TDim Dimension of the space
 */
template<std::size_t TDim>
class SmallestEnclosingBall
{
public:
    using PointType = std::array<double, TDim>;

    explicit SmallestEnclosingBall(const std::vector<PointType>& rPoints)
    {
        if (rPoints.empty()) return;
        for (const auto& r_point : rPoints) mPoints.push_back(&r_point);
        mCenter = rPoints.front();
        double previous = -1.0;
        while (mSquaredRadius > previous) {
            previous = mSquaredRadius;
            auto it_farthest = mPoints.begin();
            double distance = -1.0;
            for (auto it = mPoints.begin(); it != mPoints.end(); ++it) {
                const double value = SquaredDistance(**it, mCenter);
                if (value > distance) {
                    distance = value;
                    it_farthest = it;
                }
            }
            if (distance <= mSquaredRadius * (1.0 + 1.0e-14)) break;
            const PointType center = mCenter;
            if (Push(**it_farthest)) {
                Solve(mSupportEnd);
                --mSize;
                if (mSupportEnd == it_farthest) ++mSupportEnd;
                mPoints.splice(mPoints.begin(), mPoints, it_farthest);
            }
            if (!(mSquaredRadius > previous)) {
                mSquaredRadius = previous; // Only rounding errors
                mCenter = center;
            }
        }
        // The points of the boundary can be out because of the rounding errors
        for (const auto p_point : mPoints) mSquaredRadius = std::max(mSquaredRadius, SquaredDistance(*p_point, mCenter));
    }

    const PointType& Center() const { return mCenter; }

    double Radius() const { return std::sqrt(mSquaredRadius); }

private:
    using ListType = std::list<const PointType*>;

    ListType mPoints;
    typename ListType::iterator mSupportEnd = mPoints.begin();
    PointType mCenter{};
    double mSquaredRadius = 0.0;

    /// Balls with the points of the support in the boundary
    std::size_t mSize = 0;
    std::array<PointType, TDim + 1> mDirections{}, mCenters{};
    std::array<double, TDim + 1> mSquaredRadii{};

    static double SquaredDistance(const PointType& rA, const PointType& rB)
    {
        double result = 0.0;
        for (std::size_t i = 0; i < TDim; ++i) result += (rA[i] - rB[i]) * (rA[i] - rB[i]);
        return result;
    }

    /// Adds a point to the boundary. Returns false if it is not independent of the other ones
    bool Push(const PointType& rPoint)
    {
        if (mSize == 0) {
            mCenters[0] = rPoint;
            mSquaredRadii[0] = 0.0;
        } else {
            PointType& r_direction = mDirections[mSize];
            for (std::size_t i = 0; i < TDim; ++i) r_direction[i] = rPoint[i] - mCenters[0][i];
            for (std::size_t j = 1; j < mSize; ++j) {
                double product = 0.0, square = 0.0;
                for (std::size_t i = 0; i < TDim; ++i) {
                    product += r_direction[i] * mDirections[j][i];
                    square += mDirections[j][i] * mDirections[j][i];
                }
                for (std::size_t i = 0; i < TDim; ++i) r_direction[i] -= product / square * mDirections[j][i];
            }
            double square = 0.0;
            for (const double value : r_direction) square += value * value;
            if (!(square > 1.0e-24 * std::max(mSquaredRadius, SquaredDistance(rPoint, mCenters[0])))) return false;
            const double excess = SquaredDistance(rPoint, mCenters[mSize - 1]) - mSquaredRadii[mSize - 1], factor = 0.5 * excess / square;
            for (std::size_t i = 0; i < TDim; ++i) mCenters[mSize][i] = mCenters[mSize - 1][i] + factor * r_direction[i];
            mSquaredRadii[mSize] = mSquaredRadii[mSize - 1] + 0.5 * excess * factor;
        }
        mCenter = mCenters[mSize];
        mSquaredRadius = mSquaredRadii[mSize];
        ++mSize;
        return true;
    }

    /// Smallest ball with the first points of the list inside, and the ones of the support in the boundary
    void Solve(const typename ListType::iterator End)
    {
        mSupportEnd = mPoints.begin();
        if (mSize == TDim + 1) return;
        for (auto it = mPoints.begin(); it != End; ) {
            const auto it_current = it++;
            if (SquaredDistance(**it_current, mCenter) <= mSquaredRadius * (1.0 + 1.0e-14)) continue;
            if (Push(**it_current)) {
                Solve(it_current);
                --mSize;
                if (mSupportEnd == it_current) ++mSupportEnd;
                mPoints.splice(mPoints.begin(), mPoints, it_current);
            }
        }
    }
};

} // namespace Kratos
