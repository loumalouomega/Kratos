// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>
#include <vector>

// Project includes
#include "includes/serializer.h"

namespace Kratos
{

/**
 * @class RainflowCounter
 * @ingroup StructuralMechanicsApplication
 * @brief Counts the cycles of a history that arrives value by value
 * @details A cycle between the turning points b and c is closed by the next one when its range is not larger than the two around it, |b - c| <= |a - b| and
 * |b - c| <= |c - d|. Then b and c are removed. The points that are left, the residue, are ranges that first grow and then decrease. There are two options for
 * them: half cycles, which gives the same as the ASTM E1049 standard, or the closed cycles of the residue followed by itself, for a history that is repeated.
 *
 * Only the residue is stored, so the memory does not depend on the length of the history, except if the ranges always decrease.
 */
class RainflowCounter
{
public:
    /// Closed cycle, or half cycle if Count is 0.5
    struct Cycle
    {
        double Minimum;
        double Maximum;
        double Count;
        double Range() const { return Maximum - Minimum; }
        double Mean() const { return 0.5 * (Maximum + Minimum); }
    };

    enum class Residue {HalfCycles, Repeat};

    RainflowCounter() = default;

    /// The changes of direction that are not larger than MinimumRange are ignored
    explicit RainflowCounter(const double MinimumRange) : mMinimumRange(MinimumRange) {}

    /// Adds a value. rFunction is called with each cycle that it closes
    template<class TFunction>
    void AddValue(const double Value, const TFunction& rFunction)
    {
        const std::size_t size = mPoints.size();
        if (size == 0) {
            mPoints.push_back(Value);
            return;
        }
        double& r_last = mPoints.back();
        if (size == 1) {
            if (std::abs(Value - r_last) > mMinimumRange) mPoints.push_back(Value);
            return;
        }
        if ((Value - r_last) * (r_last - mPoints[size - 2]) >= 0.0) {
            r_last = Value;
        } else if (std::abs(Value - r_last) > mMinimumRange) {
            mPoints.push_back(Value);
        } else {
            return;
        }

        while (mPoints.size() > 3) {
            const auto it = mPoints.end() - 4;
            const double range = std::abs(it[1] - it[2]);
            // The tolerance is for the cycles of constant amplitude with rounding errors
            const double limit = range * (1.0 - 1.0e-12);
            if (limit > std::abs(it[0] - it[1]) || limit > std::abs(it[2] - it[3])) break;
            rFunction(Cycle{std::min(it[1], it[2]), std::max(it[1], it[2]), 1.0});
            mPoints.erase(it + 1, it + 3);
        }
    }

    /// Calls the function with the cycles of the residue, which does not change, so the history can go on
    template<class TFunction>
    void CountResidue(const Residue Option, const TFunction& rFunction) const
    {
        if (Option == Residue::HalfCycles) {
            for (std::size_t i = 1; i < mPoints.size(); ++i) {
                rFunction(Cycle{std::min(mPoints[i - 1], mPoints[i]), std::max(mPoints[i - 1], mPoints[i]), 0.5});
            }
        } else {
            RainflowCounter repeated = *this;
            for (const double value : mPoints) repeated.AddValue(value, rFunction);
        }
    }

    const std::vector<double>& GetResidue() const { return mPoints; }

    void Clear() { mPoints.clear(); }

private:
    std::vector<double> mPoints;        /// Turning points that are not in any closed cycle. The last one can still move
    double mMinimumRange = 0.0;

    friend class Serializer;

    void save(Serializer& rSerializer) const
    {
        rSerializer.save("Points", mPoints);
        rSerializer.save("MinimumRange", mMinimumRange);
    }

    void load(Serializer& rSerializer)
    {
        rSerializer.load("Points", mPoints);
        rSerializer.load("MinimumRange", mMinimumRange);
    }
};

} // namespace Kratos
