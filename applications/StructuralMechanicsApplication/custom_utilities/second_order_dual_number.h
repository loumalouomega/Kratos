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
#include <array>
#include <cmath>

namespace Kratos
{

/**
 * @class SecondOrderDualNumber
 * @ingroup StructuralMechanicsApplication
 * @brief A number with its first and second derivatives with respect to TSize variables
 * @details For small functions whose second derivatives are long by hand, such as the geometric stiffness of a local frame
 */
template<std::size_t TSize>
class SecondOrderDualNumber
{
public:
    double Value = 0.0;
    std::array<double, TSize> Gradient{};
    std::array<std::array<double, TSize>, TSize> Hessian{};

    SecondOrderDualNumber() = default;

    SecondOrderDualNumber(const double ThisValue) : Value(ThisValue) {}

    static SecondOrderDualNumber Variable(const double ThisValue, const std::size_t Index)
    {
        SecondOrderDualNumber result(ThisValue);
        result.Gradient[Index] = 1.0;
        return result;
    }

    friend SecondOrderDualNumber operator+(const SecondOrderDualNumber& rA, const SecondOrderDualNumber& rB) { return Combine(rA, rB, rA.Value + rB.Value, 1.0, 1.0, 0.0); }
    friend SecondOrderDualNumber operator-(const SecondOrderDualNumber& rA, const SecondOrderDualNumber& rB) { return Combine(rA, rB, rA.Value - rB.Value, 1.0, -1.0, 0.0); }
    friend SecondOrderDualNumber operator*(const SecondOrderDualNumber& rA, const SecondOrderDualNumber& rB) { return Combine(rA, rB, rA.Value * rB.Value, rB.Value, rA.Value, 1.0); }

    /// f(a), with the value and the two derivatives of f
    SecondOrderDualNumber Compose(const double FunctionValue, const double First, const double Second) const
    {
        SecondOrderDualNumber result(FunctionValue);
        for (std::size_t i = 0; i < TSize; ++i) {
            result.Gradient[i] = First * Gradient[i];
            for (std::size_t j = 0; j < TSize; ++j) result.Hessian[i][j] = First * Hessian[i][j] + Second * Gradient[i] * Gradient[j];
        }
        return result;
    }

    /// 1 / sqrt(a)
    friend SecondOrderDualNumber InverseSquareRoot(const SecondOrderDualNumber& rA)
    {
        const double value = 1.0 / std::sqrt(rA.Value), first = -0.5 * value / rA.Value, second = -1.5 * first / rA.Value;
        return rA.Compose(value, first, second);
    }

private:
    /// Function of two numbers, whose only second derivative that is not zero is the mixed one
    static SecondOrderDualNumber Combine(const SecondOrderDualNumber& rA, const SecondOrderDualNumber& rB, const double Value, const double DerivativeA, const double DerivativeB, const double MixedDerivative)
    {
        SecondOrderDualNumber result(Value);
        for (std::size_t i = 0; i < TSize; ++i) {
            result.Gradient[i] = DerivativeA * rA.Gradient[i] + DerivativeB * rB.Gradient[i];
            for (std::size_t j = 0; j < TSize; ++j) {
                result.Hessian[i][j] = DerivativeA * rA.Hessian[i][j] + DerivativeB * rB.Hessian[i][j] + MixedDerivative * (rA.Gradient[i] * rB.Gradient[j] + rB.Gradient[i] * rA.Gradient[j]);
            }
        }
        return result;
    }
};

} // namespace Kratos
