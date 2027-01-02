// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once

// System includes
#include <cmath>

// Project includes
#include "includes/kratos_parameters.h"

namespace Kratos::DiscreteLawInternals
{

inline double ReadPositive(Parameters Settings, const std::string& rName)
{
    KRATOS_ERROR_IF_NOT(Settings[rName].GetDouble() > 0.0) << "\"" << rName << "\" must be positive." << std::endl;
    return Settings[rName].GetDouble();
}

inline double ReadNotNegative(Parameters Settings, const std::string& rName)
{
    KRATOS_ERROR_IF(Settings[rName].GetDouble() < 0.0) << "\"" << rName << "\" is negative." << std::endl;
    return Settings[rName].GetDouble();
}

/// Root of a function that decreases, from positive values in Lower. It returns it with its derivatives with respect to the variables of the function
template<class TDual, class TFunction>
TDual SolveDecreasing(const TFunction& rFunction, double Lower, double Increment)
{
    double upper = Lower + Increment;
    for (int i = 0; rFunction(TDual(upper)).Value > 0.0; ++i) {
        KRATOS_ERROR_IF(i == 200) << "The equation of a discrete law does not have a solution." << std::endl;
        Lower = upper;
        Increment *= 2.0;
        upper += Increment;
    }
    double x = 0.5 * (Lower + upper);
    for (int i = 0; i < 200; ++i) {
        const double value = rFunction(TDual(x)).Value;
        if (value > 0.0) Lower = x;
        else upper = x;
        // Secant inside of the interval, and bisection every three steps
        const double f_lower = rFunction(TDual(Lower)).Value, f_upper = rFunction(TDual(upper)).Value;
        double next = i % 3 == 2 || f_lower == f_upper ? 0.5 * (Lower + upper) : Lower + (upper - Lower) * f_lower / (f_lower - f_upper);
        if (!(next > Lower && next < upper)) next = 0.5 * (Lower + upper);
        const bool is_finished = value == 0.0 || std::abs(next - x) <= 1.0e-15 * std::abs(x) || upper - Lower <= 1.0e-15 * std::abs(upper);
        x = value == 0.0 ? x : next;
        if (is_finished) break;
    }
    // Implicit derivation: dx = -df / (df/dx), with df/dx by differences of the linear pieces
    const double step = 1.0e-7 * std::max(std::abs(x), std::abs(upper) + 1.0e-300);
    const double slope = (rFunction(TDual(x + step)).Value - rFunction(TDual(x - step)).Value) / (2.0 * step);
    TDual result = rFunction(TDual(x)) / (-slope);
    result.Value = x;
    return result;
}

} // namespace Kratos::DiscreteLawInternals
