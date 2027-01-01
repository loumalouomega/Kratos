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

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/uniaxial/uniaxial_law.h"

namespace Kratos
{

/**
 * @class KentParkConcreteModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Cyclic law of concrete fibres, for UniaxialLaw
 * @details With compression positive, the envelope is
 *
 *     sig = fc (2 e/e_c - (e/e_c)^2)   up to e_c, and then a linear softening until the residual stress
 *
 * The unloading and the reloading follow the straight line to a plastic strain, which depends on the largest strain e_m with r = e_m / e_c:
 *
 *     e_p = e_c (0.145 r^2 + 0.13 r)   if r < 2,      e_p = e_c (0.707 (r - 2) + 0.834)   if r >= 2
 *
 * but not with more stiffness than the initial one, E = 2 fc / e_c. Tension is measured from that plastic strain, where the cracks close:
 * linear until ft, and then sig = ft exp(-(e - ft/E) / e_f). The unloading goes to the origin.
 *
 * Parameters: YIELD_STRESS_COMPRESSION (fc), YIELD_STRAIN_COMPRESSION (e_c, the strain of the peak), RESIDUAL_STRESS_COMPRESSION (0 by default) and
 * YIELD_STRESS_TENSION (ft, 0 by default). Both compressive values are positive. For confined concrete fc and e_c are the ones of the
 * confined material, for example with the expressions of Mander. The softening is given by
 * - FRACTURE_ENERGY_COMPRESSION, the energy per unit area dissipated after the peak without residual stress. Or CRUSHING_STRAIN, where the line of the
 *   softening has zero stress, for any length.
 * - FRACTURE_ENERGY_TENSION (or FRACTURE_ENERGY), the one of a crack, with the elastic energy at the peak.
 * The energies are divided by the length of the bar or fibre: the one of the element, or REGULARIZATION_LENGTH if it is in the properties.
 *
 * References: D.C. Kent, R. Park, Flexural members with confined concrete, J. Struct. Div. ASCE 97, 1971.
 * I.D. Karsan, J.O. Jirsa, Behavior of concrete under compressive loadings, J. Struct. Div. ASCE 95, 1969.
 */
class KentParkConcreteModel
{
public:
    static constexpr std::size_t StateSize = 2;
    using StateType = std::array<double, StateSize>;

    /// Components of the state: largest compressive strain, and largest tensile strain from the plastic one
    enum Component : std::size_t {COMPRESSIVE_STRAIN, TENSILE_STRAIN};

    explicit KentParkConcreteModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        const Properties& r_properties = rValues.GetMaterialProperties();
        mPeakStress = Utilities::GetParameter(YIELD_STRESS_COMPRESSION, rValues);
        mPeakStrain = Utilities::GetParameter(YIELD_STRAIN_COMPRESSION, rValues);
        mResidualStress = Utilities::GetParameter(RESIDUAL_STRESS_COMPRESSION, rValues, 0.0);
        mTensileStrength = Utilities::GetParameter(YIELD_STRESS_TENSION, rValues, 0.0);

        const double length = r_properties.Has(REGULARIZATION_LENGTH) ? r_properties[REGULARIZATION_LENGTH] : CalculateLength(rValues.GetElementGeometry());
        if (Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, r_properties)) {
            // The energy has the part that is elastic at the peak
            const double elastic_strain = mPeakStrain - CalculatePlasticStrain(mPeakStrain, mPeakStress);
            mCrushingStrain = mPeakStrain - elastic_strain + 2.0 * Utilities::GetParameter(FRACTURE_ENERGY_COMPRESSION, rValues) / (length * mPeakStress);
            KRATOS_ERROR_IF_NOT(mCrushingStrain > mPeakStrain) << "The length " << length << " is too large for FRACTURE_ENERGY_COMPRESSION. It must be smaller than "
                << 2.0 * Utilities::GetParameter(FRACTURE_ENERGY_COMPRESSION, rValues) / (elastic_strain * mPeakStress) << "." << std::endl;
        } else {
            mCrushingStrain = Utilities::GetParameter(CRUSHING_STRAIN, rValues);
        }
        if (mTensileStrength > 0.0) {
            const auto& r_variable = Utilities::HasParameter(FRACTURE_ENERGY_TENSION, r_properties) ? FRACTURE_ENERGY_TENSION : FRACTURE_ENERGY;
            const double energy = Utilities::GetParameter(r_variable, rValues);
            mSofteningStrain = energy / (length * mTensileStrength) - 0.5 * mTensileStrength / GetYoungModulus();
            KRATOS_ERROR_IF_NOT(mSofteningStrain > 0.0) << "The length " << length << " is too large for " << r_variable.Name() << ". It must be smaller than "
                << 2.0 * GetYoungModulus() * energy / (mTensileStrength * mTensileStrength) << "." << std::endl;
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckPositive(YIELD_STRESS_COMPRESSION, rMaterialProperties);
        Utilities::CheckPositive(YIELD_STRAIN_COMPRESSION, rMaterialProperties);
        if (Utilities::HasParameter(FRACTURE_ENERGY_COMPRESSION, rMaterialProperties)) {
            Utilities::CheckPositive(FRACTURE_ENERGY_COMPRESSION, rMaterialProperties);
        } else {
            Utilities::CheckDefined(CRUSHING_STRAIN, rMaterialProperties);
            KRATOS_ERROR_IF(rMaterialProperties.Has(CRUSHING_STRAIN) && !(rMaterialProperties[CRUSHING_STRAIN] > rMaterialProperties[YIELD_STRAIN_COMPRESSION]))
                << "CRUSHING_STRAIN must be larger than YIELD_STRAIN_COMPRESSION." << std::endl;
        }
        if (Utilities::HasParameter(RESIDUAL_STRESS_COMPRESSION, rMaterialProperties)) {
            Utilities::CheckNotNegative(RESIDUAL_STRESS_COMPRESSION, rMaterialProperties);
            KRATOS_ERROR_IF(rMaterialProperties.Has(RESIDUAL_STRESS_COMPRESSION) && rMaterialProperties[RESIDUAL_STRESS_COMPRESSION] > rMaterialProperties[YIELD_STRESS_COMPRESSION])
                << "RESIDUAL_STRESS_COMPRESSION is larger than the strength." << std::endl;
        }
        if (Utilities::HasParameter(YIELD_STRESS_TENSION, rMaterialProperties)) {
            Utilities::CheckNotNegative(YIELD_STRESS_TENSION, rMaterialProperties);
            KRATOS_ERROR_IF(rMaterialProperties.Has(YIELD_STRESS_TENSION) && rMaterialProperties[YIELD_STRESS_TENSION] > 0.0
                && !Utilities::HasParameter(FRACTURE_ENERGY_TENSION, rMaterialProperties) && !Utilities::HasParameter(FRACTURE_ENERGY, rMaterialProperties))
                << "FRACTURE_ENERGY_TENSION is not defined." << std::endl;
        }
        return 0;
    }

    double GetYoungModulus() const { return 2.0 * mPeakStress / mPeakStrain; }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        return false;
    }

    UniaxialResponse Calculate(const double Strain, const double DeltaTime, const StateType& rPreviousState, StateType& rState) const
    {
        rState = rPreviousState;
        const double maximum_strain = rPreviousState[COMPRESSIVE_STRAIN];
        const double strain = -Strain;
        if (strain >= maximum_strain && strain > 0.0) {
            rState[COMPRESSIVE_STRAIN] = strain;
            const auto envelope = CalculateCompressiveEnvelope(strain);
            return {-envelope.Stress, envelope.Tangent};
        }

        double plastic_strain = 0.0;
        if (maximum_strain > 0.0) {
            const double maximum_stress = CalculateCompressiveEnvelope(maximum_strain).Stress;
            plastic_strain = CalculatePlasticStrain(maximum_strain, maximum_stress);
            if (strain > plastic_strain) {
                const double modulus = maximum_stress / (maximum_strain - plastic_strain);
                return {-modulus * (strain - plastic_strain), modulus};
            }
        }

        // Tension
        if (mTensileStrength == 0.0) return {0.0, 0.0};
        const double tensile_strain = plastic_strain - strain;
        if (tensile_strain >= rPreviousState[TENSILE_STRAIN]) {
            rState[TENSILE_STRAIN] = tensile_strain;
            return CalculateTensileEnvelope(tensile_strain);
        }
        const double modulus = CalculateTensileEnvelope(rPreviousState[TENSILE_STRAIN]).Stress / rPreviousState[TENSILE_STRAIN];
        return {modulus * tensile_strain, modulus};
    }

private:
    double mPeakStress, mPeakStrain, mResidualStress, mTensileStrength;
    double mCrushingStrain;             /// Strain with zero stress in the line of the softening
    double mSofteningStrain = 0.0;      /// e_f

    /// With compression positive
    UniaxialResponse CalculateCompressiveEnvelope(const double Strain) const
    {
        const double ratio = Strain / mPeakStrain;
        if (ratio <= 1.0) return {mPeakStress * ratio * (2.0 - ratio), 2.0 * mPeakStress / mPeakStrain * (1.0 - ratio)};
        const double slope = -mPeakStress / (mCrushingStrain - mPeakStrain);
        const double stress = mPeakStress + slope * (Strain - mPeakStrain);
        return stress > mResidualStress ? UniaxialResponse{stress, slope} : UniaxialResponse{mResidualStress, 0.0};
    }

    UniaxialResponse CalculateTensileEnvelope(const double Strain) const
    {
        const double young_modulus = GetYoungModulus();
        const double cracking_strain = mTensileStrength / young_modulus;
        if (Strain <= cracking_strain) return {young_modulus * Strain, young_modulus};
        const double stress = mTensileStrength * std::exp(-(Strain - cracking_strain) / mSofteningStrain);
        return {stress, -stress / mSofteningStrain};
    }

    double CalculatePlasticStrain(const double MaximumStrain, const double MaximumStress) const
    {
        const double ratio = MaximumStrain / mPeakStrain;
        const double plastic_strain = mPeakStrain * (ratio < 2.0 ? (0.145 * ratio + 0.13) * ratio : 0.707 * (ratio - 2.0) + 0.834);
        return std::max(0.0, std::min(plastic_strain, MaximumStrain - MaximumStress / GetYoungModulus()));
    }

    /// Length, or the size of a geometry with more dimensions, without deformation
    static double CalculateLength(const ConstitutiveLaw::GeometryType& rGeometry)
    {
        if (rGeometry.LocalSpaceDimension() == 1) {
            return norm_2(rGeometry[1].GetInitialPosition().Coordinates() - rGeometry[0].GetInitialPosition().Coordinates());
        }
        return std::pow(rGeometry.DomainSize(), 1.0 / static_cast<double>(rGeometry.LocalSpaceDimension()));
    }
};

} // namespace Kratos
