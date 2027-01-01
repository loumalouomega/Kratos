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
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace Kratos
{

/**
 * @class DualNumber
 * @ingroup ConstitutiveLawsApplication
 * @brief Number that carries its derivatives with respect to TSize variables (forward automatic differentiation)
 * @details The functions must be called without the std:: prefix so they work with both double and DualNumber:
 *     using std::sqrt;
 *     y = sqrt(x);
 * The comparisons only use the value. The derivative of abs at zero is the one of the positive side.
 * See A. Griewank, A. Walther, Evaluating Derivatives, SIAM, 2008.
 * @tparam TSize The number of independent variables
 */
template<std::size_t TSize>
class DualNumber
{
public:
    double Value = 0.0;
    std::array<double, TSize> Derivatives{};

    DualNumber() = default;

    DualNumber(const double NewValue) : Value(NewValue) {}

    /// Independent variable
    static DualNumber Variable(const double Value, const std::size_t Index)
    {
        DualNumber result(Value);
        result.Derivatives[Index] = 1.0;
        return result;
    }

    DualNumber& operator+=(const DualNumber& rOther)
    {
        Value += rOther.Value;
        for (std::size_t i = 0; i < TSize; ++i) Derivatives[i] += rOther.Derivatives[i];
        return *this;
    }

    DualNumber& operator-=(const DualNumber& rOther)
    {
        Value -= rOther.Value;
        for (std::size_t i = 0; i < TSize; ++i) Derivatives[i] -= rOther.Derivatives[i];
        return *this;
    }

    DualNumber& operator*=(const DualNumber& rOther)
    {
        for (std::size_t i = 0; i < TSize; ++i) Derivatives[i] = Derivatives[i] * rOther.Value + Value * rOther.Derivatives[i];
        Value *= rOther.Value;
        return *this;
    }

    DualNumber& operator/=(const DualNumber& rOther)
    {
        const double inverse = 1.0 / rOther.Value;
        Value *= inverse;
        for (std::size_t i = 0; i < TSize; ++i) Derivatives[i] = (Derivatives[i] - Value * rOther.Derivatives[i]) * inverse;
        return *this;
    }

    DualNumber& operator+=(const double Other) { Value += Other; return *this; }

    DualNumber& operator-=(const double Other) { Value -= Other; return *this; }

    DualNumber& operator*=(const double Other)
    {
        Value *= Other;
        for (auto& r_derivative : Derivatives) r_derivative *= Other;
        return *this;
    }

    DualNumber& operator/=(const double Other) { return *this *= 1.0 / Other; }

    /// Function of this number, given its value and its derivative
    DualNumber Compose(const double NewValue, const double Derivative) const
    {
        DualNumber result(NewValue);
        for (std::size_t i = 0; i < TSize; ++i) result.Derivatives[i] = Derivative * Derivatives[i];
        return result;
    }

    friend DualNumber operator-(const DualNumber& rA) { return rA.Compose(-rA.Value, -1.0); }
    friend DualNumber operator+(const DualNumber& rA) { return rA; }

    friend DualNumber operator+(DualNumber A, const DualNumber& rB) { return A += rB; }
    friend DualNumber operator-(DualNumber A, const DualNumber& rB) { return A -= rB; }
    friend DualNumber operator*(DualNumber A, const DualNumber& rB) { return A *= rB; }
    friend DualNumber operator/(DualNumber A, const DualNumber& rB) { return A /= rB; }

    friend DualNumber operator+(DualNumber A, const double B) { return A += B; }
    friend DualNumber operator-(DualNumber A, const double B) { return A -= B; }
    friend DualNumber operator*(DualNumber A, const double B) { return A *= B; }
    friend DualNumber operator/(DualNumber A, const double B) { return A /= B; }

    friend DualNumber operator+(const double A, DualNumber B) { return B += A; }
    friend DualNumber operator-(const double A, const DualNumber& rB) { return rB.Compose(A - rB.Value, -1.0); }
    friend DualNumber operator*(const double A, DualNumber B) { return B *= A; }
    friend DualNumber operator/(const double A, const DualNumber& rB) { return rB.Compose(A / rB.Value, -A / (rB.Value * rB.Value)); }

    friend bool operator<(const DualNumber& rA, const DualNumber& rB) { return rA.Value < rB.Value; }
    friend bool operator>(const DualNumber& rA, const DualNumber& rB) { return rA.Value > rB.Value; }
    friend bool operator<=(const DualNumber& rA, const DualNumber& rB) { return rA.Value <= rB.Value; }
    friend bool operator>=(const DualNumber& rA, const DualNumber& rB) { return rA.Value >= rB.Value; }
    friend bool operator==(const DualNumber& rA, const DualNumber& rB) { return rA.Value == rB.Value; }
    friend bool operator!=(const DualNumber& rA, const DualNumber& rB) { return rA.Value != rB.Value; }

    friend DualNumber sqrt(const DualNumber& rA) { const double value = std::sqrt(rA.Value); return rA.Compose(value, 0.5 / value); }
    friend DualNumber cbrt(const DualNumber& rA) { const double value = std::cbrt(rA.Value); return rA.Compose(value, 1.0 / (3.0 * value * value)); }
    friend DualNumber exp(const DualNumber& rA) { const double value = std::exp(rA.Value); return rA.Compose(value, value); }
    friend DualNumber log(const DualNumber& rA) { return rA.Compose(std::log(rA.Value), 1.0 / rA.Value); }
    friend DualNumber sin(const DualNumber& rA) { return rA.Compose(std::sin(rA.Value), std::cos(rA.Value)); }
    friend DualNumber cos(const DualNumber& rA) { return rA.Compose(std::cos(rA.Value), -std::sin(rA.Value)); }
    friend DualNumber tanh(const DualNumber& rA) { const double value = std::tanh(rA.Value); return rA.Compose(value, 1.0 - value * value); }
    friend DualNumber sinh(const DualNumber& rA) { return rA.Compose(std::sinh(rA.Value), std::cosh(rA.Value)); }
    friend DualNumber cosh(const DualNumber& rA) { return rA.Compose(std::cosh(rA.Value), std::sinh(rA.Value)); }
    friend DualNumber asin(const DualNumber& rA) { return rA.Compose(std::asin(rA.Value), 1.0 / std::sqrt(1.0 - rA.Value * rA.Value)); }
    friend DualNumber acos(const DualNumber& rA) { return rA.Compose(std::acos(rA.Value), -1.0 / std::sqrt(1.0 - rA.Value * rA.Value)); }
    friend DualNumber atan(const DualNumber& rA) { return rA.Compose(std::atan(rA.Value), 1.0 / (1.0 + rA.Value * rA.Value)); }
    friend DualNumber abs(const DualNumber& rA) { return rA.Value < 0.0 ? -rA : rA; }

    friend DualNumber pow(const DualNumber& rA, const double Exponent)
    {
        return rA.Compose(std::pow(rA.Value, Exponent), Exponent == 0.0 ? 0.0 : Exponent * std::pow(rA.Value, Exponent - 1.0));
    }

    friend DualNumber pow(const DualNumber& rA, const DualNumber& rExponent)
    {
        return exp(rExponent * log(rA));
    }

    friend DualNumber max(const DualNumber& rA, const DualNumber& rB) { return rA.Value < rB.Value ? rB : rA; }
    friend DualNumber min(const DualNumber& rA, const DualNumber& rB) { return rB.Value < rA.Value ? rB : rA; }

}; // Class DualNumber

/// Value of a number, without its derivatives
inline double GetScalarValue(const double Value)
{
    return Value;
}

template<std::size_t TSize>
double GetScalarValue(const DualNumber<TSize>& rValue)
{
    return rValue.Value;
}

} // namespace Kratos
