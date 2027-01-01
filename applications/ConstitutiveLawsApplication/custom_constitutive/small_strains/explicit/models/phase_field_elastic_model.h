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

// Application includes
#include "custom_utilities/dual_number.h"
#include "custom_utilities/phase_field_model.h"
#include "custom_utilities/voigt_operations.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/**
 * @class PhaseFieldElasticModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Isotropic elasticity with the damage of the phase field of fracture, CRACK_PHASE_FIELD in the nodes
 * @details The stress is g(d) s+ + s-, and CRACK_DRIVING_ENERGY is the energy W+ of s+. Both are functions of the principal strains e_i. PHASE_FIELD_ENERGY_SPLIT is
 *
 * - "none": all the stress has damage, so the cracks also open in compression.
 * - "volumetric_deviatoric": the negative volumetric strain does not have damage. The cracks close, but without resistance in the friction of their faces.
 * - "spectral": the negative principal strains and the negative volumetric strain do not have damage. A crack keeps some stiffness in shear.
 * - "no_tension": s- is the stress of the masonry without tension (Freddi and Royer-Carfagni), the largest negative one that can be reached with cracks.
 * - "rankine" (by default): W+ = <s_1>^2 / (2 E), with the largest principal stress of the sound material, and all the stress has damage. It is the one of Wu for PF_CZM.
 *
 * With PHASE_FIELD_HYBRID_FORMULATION = true all the stress has damage, and the split is only for W+. The equilibrium is then linear, and it does not derive from an energy ("none" is the exception).
 *
 * CRACK_DRIVING_ENERGY is the one of the current strain and CRACK_DRIVING_ENERGY_HISTORY the largest one until the last step. The other parameters are in PhaseFieldModel.
 *
 * References: H. Amor, J.-J. Marigo, C. Maurini, Regularized formulation of the variational brittle fracture with unilateral contact, J. Mech. Phys. Solids 57, 2009.
 *             C. Miehe, M. Hofacker, F. Welschinger, A phase field model for rate-independent crack propagation, Comput. Methods Appl. Mech. Eng. 199, 2010.
 *             F. Freddi, G. Royer-Carfagni, Regularized variational theories of fracture: A unified approach, J. Mech. Phys. Solids 58, 2010.
 *             M. Ambati, T. Gerasimov, L. De Lorenzis, A review on phase-field models of brittle fracture and a new fast hybrid formulation, Comput. Mech. 55, 2015.
 */
class PhaseFieldElasticModel
{
public:
    static constexpr std::size_t StateSize = 1; /// The history of the driving energy

    using StrainType = std::array<double, 6>;
    using StateType = std::array<double, StateSize>;

    PhaseFieldElasticModel(ConstitutiveLaw::Parameters& rValues, const double)
    {
        const Properties& r_properties = rValues.GetMaterialProperties();
        ImplicitModelUtilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        mYoungModulus = 9.0 * mBulkModulus * mShearModulus / (3.0 * mBulkModulus + mShearModulus);
        mPoissonRatio = 0.5 * mYoungModulus / mShearModulus - 1.0;
        mSplit = GetSplit(r_properties);
        mIsHybrid = IsHybrid(r_properties);

        const auto& r_geometry = rValues.GetElementGeometry();
        if (r_geometry[0].SolutionStepsDataHas(CRACK_PHASE_FIELD)) {
            const Vector& r_N = rValues.GetShapeFunctionsValues();
            double phase_field = 0.0;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) phase_field += r_N[i] * r_geometry[i].FastGetSolutionStepValue(CRACK_PHASE_FIELD);
            if (phase_field != 0.0) mDegradation = PhaseFieldModel(r_properties).CalculateDegradation(std::clamp(phase_field, 0.0, 1.0)).Value;
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        GetSplit(rMaterialProperties);
        // It checks its parameters
        PhaseFieldModel model(rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable != CRACK_DRIVING_ENERGY_HISTORY) return false;
        rValue = rState[0];
        return true;
    }

    template<class T>
    void CalculateStress(
        const std::array<T, 6>& rStrain,
        const StateType& rPreviousState,
        const double,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        rStress = VoigtOperations::IsotropicStress(rStrain, [this](const std::array<DualNumber<3>, 3>& rPrincipalStrains) { return CalculatePrincipalStresses(rPrincipalStrains); });
        StrainType strain;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = GetScalarValue(rStrain[i]);
        rState[0] = T(std::max(rPreviousState[0], CalculateDrivingEnergy(strain)));
    }

    /// For a given phase field the stress is homogeneous of degree one, so the secant matrix is the tangent one. Without strain it is the one of the sound material, for the initial stress
    void CalculateSecantMatrix(const StrainType& rStrain, const StateType& rState, std::array<StrainType, 6>& rMatrix) const
    {
        if (std::all_of(rStrain.begin(), rStrain.end(), [](const double Value) { return Value == 0.0; })) {
            for (auto& r_row : rMatrix) r_row.fill(0.0);
            for (std::size_t j = 0; j < 6; ++j) {
                StrainType strain{};
                strain[j] = 1.0;
                const StrainType stress = VoigtOperations::ElasticStress(strain, mBulkModulus, mShearModulus);
                for (std::size_t i = 0; i < 6; ++i) rMatrix[i][j] = stress[i];
            }
            return;
        }
        using DualType = DualNumber<6>;
        std::array<DualType, 6> strain, stress;
        std::array<DualType, StateSize> state;
        for (std::size_t i = 0; i < 6; ++i) strain[i] = DualType::Variable(rStrain[i], i);
        CalculateStress(strain, rState, 0.0, stress, state);
        for (std::size_t i = 0; i < 6; ++i) rMatrix[i] = stress[i].Derivatives;
    }

    bool CalculateResponseValue(const StrainType& rStrain, const Variable<double>& rVariable, double& rValue) const
    {
        if (rVariable == CRACK_DRIVING_ENERGY) rValue = CalculateDrivingEnergy(rStrain);
        else if (rVariable == DAMAGE) rValue = 1.0 - mDegradation;
        else return false;
        return true;
    }

private:
    enum class EnergySplit { None, VolumetricDeviatoric, Spectral, NoTension, Rankine };

    double mBulkModulus, mShearModulus, mYoungModulus, mPoissonRatio;
    double mDegradation = 1.0;
    EnergySplit mSplit;
    bool mIsHybrid;

    static EnergySplit GetSplit(const Properties& rProperties)
    {
        if (!rProperties.Has(PHASE_FIELD_ENERGY_SPLIT)) return EnergySplit::Rankine;
        const std::string& r_name = rProperties[PHASE_FIELD_ENERGY_SPLIT];
        if (r_name == "none") return EnergySplit::None;
        if (r_name == "volumetric_deviatoric") return EnergySplit::VolumetricDeviatoric;
        if (r_name == "spectral") return EnergySplit::Spectral;
        if (r_name == "no_tension") return EnergySplit::NoTension;
        KRATOS_ERROR_IF(r_name != "rankine") << "PHASE_FIELD_ENERGY_SPLIT must be \"none\", \"volumetric_deviatoric\", \"spectral\", \"no_tension\" or \"rankine\", and not \"" << r_name << "\"." << std::endl;
        return EnergySplit::Rankine;
    }

    static bool IsHybrid(const Properties& rProperties)
    {
        return GetSplit(rProperties) == EnergySplit::Rankine || (rProperties.Has(PHASE_FIELD_HYBRID_FORMULATION) && rProperties[PHASE_FIELD_HYBRID_FORMULATION]);
    }

    template<class T>
    std::array<T, 3> CalculateElasticStresses(const std::array<T, 3>& rStrains) const
    {
        const T volumetric = (mBulkModulus - 2.0 * mShearModulus / 3.0) * (rStrains[0] + rStrains[1] + rStrains[2]);
        return {volumetric + 2.0 * mShearModulus * rStrains[0], volumetric + 2.0 * mShearModulus * rStrains[1], volumetric + 2.0 * mShearModulus * rStrains[2]};
    }

    /// The principal stresses without damage, s-
    template<class T>
    std::array<T, 3> CalculateNegativeStresses(const std::array<T, 3>& rStrains) const
    {
        std::array<T, 3> result{T(0.0), T(0.0), T(0.0)};
        const T trace = rStrains[0] + rStrains[1] + rStrains[2];
        if (mSplit == EnergySplit::VolumetricDeviatoric) {
            if (!(trace > 0.0)) result.fill(mBulkModulus * trace);
        } else if (mSplit == EnergySplit::Spectral) {
            const double lame = mBulkModulus - 2.0 * mShearModulus / 3.0;
            for (std::size_t i = 0; i < 3; ++i) {
                if (!(trace > 0.0)) result[i] += lame * trace;
                if (!(rStrains[i] > 0.0)) result[i] += 2.0 * mShearModulus * rStrains[i];
            }
        } else if (mSplit == EnergySplit::NoTension) {
            std::array<std::size_t, 3> order{0, 1, 2};
            std::sort(order.begin(), order.end(), [&rStrains](const std::size_t A, const std::size_t B) { return GetScalarValue(rStrains[A]) > GetScalarValue(rStrains[B]); });
            const T &r_first = rStrains[order[0]], &r_second = rStrains[order[1]], &r_third = rStrains[order[2]];
            if (r_third > 0.0) {
                // Cracks in the three directions
            } else if (r_second + mPoissonRatio * r_third > 0.0) {
                result[order[2]] = mYoungModulus * r_third;
            } else if ((1.0 - mPoissonRatio) * r_first + mPoissonRatio * (r_second + r_third) > 0.0) {
                const double modulus = mYoungModulus / (1.0 - mPoissonRatio * mPoissonRatio);
                result[order[1]] = modulus * (r_second + mPoissonRatio * r_third);
                result[order[2]] = modulus * (r_third + mPoissonRatio * r_second);
            } else {
                return CalculateElasticStresses(rStrains);
            }
        }
        return result;
    }

    template<class T>
    std::array<T, 3> CalculatePrincipalStresses(const std::array<T, 3>& rStrains) const
    {
        std::array<T, 3> stresses = CalculateElasticStresses(rStrains);
        if (mIsHybrid || mSplit == EnergySplit::None) {
            for (auto& r_stress : stresses) r_stress *= mDegradation;
        } else {
            const std::array<T, 3> negative = CalculateNegativeStresses(rStrains);
            for (std::size_t i = 0; i < 3; ++i) stresses[i] = mDegradation * (stresses[i] - negative[i]) + negative[i];
        }
        return stresses;
    }

    /// W+, without damage
    double CalculateDrivingEnergy(const StrainType& rStrain) const
    {
        const std::array<double, 3> strains = VoigtOperations::PrincipalValues(rStrain, true);
        const std::array<double, 3> stresses = CalculateElasticStresses(strains);
        if (mSplit == EnergySplit::Rankine) {
            const double largest = std::max({stresses[0], stresses[1], stresses[2], 0.0});
            return 0.5 * largest * largest / mYoungModulus;
        }
        const std::array<double, 3> negative = CalculateNegativeStresses(strains);
        double energy = 0.0;
        for (std::size_t i = 0; i < 3; ++i) energy += 0.5 * (stresses[i] - negative[i]) * strains[i];
        return std::max(energy, 0.0);
    }
};

} // namespace Kratos
