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
#include <cmath>

// Project includes
#include "includes/global_variables.h"
#include "includes/properties.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/**
 * @class PhaseFieldModel
 * @ingroup StructuralMechanicsApplication
 * @brief The functions of the phase-field models of fracture, for the law and for the element of the phase field
 * @details With d = 0 in the sound material and d = 1 in the crack, the energy is
 *
 *     integral [ g(d) W+ + W- ] + (G_c / c_0) integral [ a(d) / l + l |grad d|^2 ]
 *     AT2:     a = d^2,       c_0 = 2,     g = (1 - d)^2        There is damage from the beginning
 *     AT1:     a = d,         c_0 = 8/3,   g = (1 - d)^2        Elastic until a strength that depends on l
 *     PF_CZM:  a = 2d - d^2,  c_0 = pi,    g = (1 - d)^p / ((1 - d)^p + Q),   Q = a_1 d (1 + a_2 d + a_3 d^2),   a_1 = 4 E G_c / (pi l f_t^2)
 *
 * In the last one the strength and the softening do not depend on l. The softening is "linear" (p = 2, a_2 = -1/2, a_3 = 0), "exponential" (p = 5/2, a_2 = 2^(5/3) - 3, a_3 = 0)
 * or "cornelissen" (p = 2, a_2 = 1.3868, a_3 = 0.6567), which is the one of concrete.
 *
 * Properties: PHASE_FIELD_MODEL ("PF_CZM" by default), PHASE_FIELD_LENGTH_SCALE, FRACTURE_ENERGY, PHASE_FIELD_RESIDUAL_STIFFNESS (1e-7 by default), and for PF_CZM YOUNG_MODULUS,
 * PHASE_FIELD_TENSILE_STRENGTH and PHASE_FIELD_SOFTENING ("linear" by default).
 *
 * References: B. Bourdin, G.A. Francfort, J.-J. Marigo, Numerical experiments in revisited brittle fracture, J. Mech. Phys. Solids 48, 2000.
 *             J.-Y. Wu, A unified phase-field theory for the mechanics of damage and quasi-brittle failure, J. Mech. Phys. Solids 103, 2017.
 */
class PhaseFieldModel
{
public:
    /// A function of the phase field with its derivatives
    struct FunctionValues
    {
        double Value;
        double FirstDerivative;
        double SecondDerivative;
    };

    explicit PhaseFieldModel(const Properties& rProperties)
        : mLengthScale(rProperties[PHASE_FIELD_LENGTH_SCALE])
        , mFractureEnergy(rProperties[FRACTURE_ENERGY])
        , mResidualStiffness(rProperties.Has(PHASE_FIELD_RESIDUAL_STIFFNESS) ? rProperties[PHASE_FIELD_RESIDUAL_STIFFNESS] : 1.0e-7)
    {
        KRATOS_ERROR_IF_NOT(mLengthScale > 0.0) << "PHASE_FIELD_LENGTH_SCALE must be positive in the properties " << rProperties.Id() << "." << std::endl;
        KRATOS_ERROR_IF_NOT(mFractureEnergy > 0.0) << "FRACTURE_ENERGY must be positive in the properties " << rProperties.Id() << "." << std::endl;

        const std::string& r_name = rProperties.Has(PHASE_FIELD_MODEL) ? rProperties[PHASE_FIELD_MODEL] : GetDefaultName();
        if (r_name == "AT1") {
            mType = Type::AT1;
            mNormalisation = 8.0 / 3.0;
        } else if (r_name == "AT2") {
            mType = Type::AT2;
            mNormalisation = 2.0;
        } else if (r_name == "PF_CZM") {
            mType = Type::Cohesive;
            mNormalisation = Globals::Pi;
            const double strength = rProperties[PHASE_FIELD_TENSILE_STRENGTH];
            KRATOS_ERROR_IF_NOT(strength > 0.0) << "PHASE_FIELD_TENSILE_STRENGTH must be positive in the properties " << rProperties.Id() << " with PF_CZM." << std::endl;
            const double irwin_length = rProperties[YOUNG_MODULUS] * mFractureEnergy / (strength * strength);
            mA1 = 4.0 * irwin_length / (Globals::Pi * mLengthScale);
            const std::string softening = rProperties.Has(PHASE_FIELD_SOFTENING) ? rProperties[PHASE_FIELD_SOFTENING] : "linear";
            if (softening == "linear") {
                mExponent = 2.0; mA2 = -0.5; mA3 = 0.0;
            } else if (softening == "exponential") {
                mExponent = 2.5; mA2 = std::pow(2.0, 5.0 / 3.0) - 3.0; mA3 = 0.0;
            } else if (softening == "cornelissen") {
                mExponent = 2.0; mA2 = 1.3868; mA3 = 0.6567;
            } else {
                KRATOS_ERROR << "PHASE_FIELD_SOFTENING must be \"linear\", \"exponential\" or \"cornelissen\", and not \"" << softening << "\"." << std::endl;
            }
            // Below this value the phase field grows without load where the driving energy is the one of the threshold: g'(d) / g'(0) must be less than a'(d) / a'(0) = 1 - d
            const double minimum_a1 = mExponent + mA2 + 0.5;
            KRATOS_ERROR_IF(mA1 < minimum_a1) << "PHASE_FIELD_LENGTH_SCALE " << mLengthScale << " is too large for the strength and the fracture energy. The largest one is "
                << mLengthScale * mA1 / minimum_a1 << "." << std::endl;
        } else {
            KRATOS_ERROR << "PHASE_FIELD_MODEL must be \"AT1\", \"AT2\" or \"PF_CZM\", and not \"" << r_name << "\"." << std::endl;
        }
    }

    /// g(d), with the residual stiffness. In PF_CZM, for d < 0 it is the parabola with the values of d = 0, and for d > 1 it is constant
    FunctionValues CalculateDegradation(const double PhaseField) const
    {
        const double factor = 1.0 - mResidualStiffness;
        if (mType != Type::Cohesive) {
            const double sound = 1.0 - PhaseField;
            return {mResidualStiffness + factor * sound * sound, -2.0 * factor * sound, 2.0 * factor};
        }
        const double value = std::clamp(PhaseField, 0.0, 1.0), sound = 1.0 - value;
        const double n = std::pow(sound, mExponent), dn = -mExponent * std::pow(sound, mExponent - 1.0), ddn = mExponent * (mExponent - 1.0) * std::pow(sound, mExponent - 2.0);
        const double q = mA1 * value * (1.0 + value * (mA2 + value * mA3)), dq = mA1 * (1.0 + value * (2.0 * mA2 + 3.0 * value * mA3)), ddq = mA1 * (2.0 * mA2 + 6.0 * value * mA3);
        const double sum = n + q, numerator = dn * q - n * dq;
        FunctionValues result{n / sum, numerator / (sum * sum), ((ddn * q - n * ddq) * sum - 2.0 * numerator * (dn + dq)) / (sum * sum * sum)};
        if (PhaseField < 0.0) {
            result.Value += PhaseField * (result.FirstDerivative + 0.5 * PhaseField * result.SecondDerivative);
            result.FirstDerivative += PhaseField * result.SecondDerivative;
        }
        return {mResidualStiffness + factor * result.Value, factor * result.FirstDerivative, factor * result.SecondDerivative};
    }

    /// a(d)
    FunctionValues CalculateGeometricFunction(const double PhaseField) const
    {
        switch (mType) {
            case Type::AT1: return {PhaseField, 1.0, 0.0};
            case Type::AT2: return {PhaseField * PhaseField, 2.0 * PhaseField, 2.0};
            default: return {PhaseField * (2.0 - PhaseField), 2.0 - 2.0 * PhaseField, -2.0};
        }
    }

    /// G_c / c_0
    double GetSurfaceFactor() const { return mFractureEnergy / mNormalisation; }

    double GetLengthScale() const { return mLengthScale; }

    /// The driving energy W+ from which a sound material starts to have damage
    double CalculateThresholdEnergy() const
    {
        return -GetSurfaceFactor() * CalculateGeometricFunction(0.0).FirstDerivative / (mLengthScale * CalculateDegradation(0.0).FirstDerivative);
    }

    /// The equation of the phase field is linear
    bool IsLinear() const { return mType != Type::Cohesive; }

private:
    enum class Type { AT1, AT2, Cohesive };

    Type mType;
    double mLengthScale, mFractureEnergy, mResidualStiffness;
    double mNormalisation;
    double mA1 = 0.0, mA2 = 0.0, mA3 = 0.0, mExponent = 2.0;

    static const std::string& GetDefaultName()
    {
        static const std::string name = "PF_CZM";
        return name;
    }
};

} // namespace Kratos
