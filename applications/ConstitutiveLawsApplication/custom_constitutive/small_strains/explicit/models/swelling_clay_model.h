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
#include <array>
#include <cmath>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class SwellingClayModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Elastic law for the net stress of swelling clays, such as the bentonite, for SmallStrainExplicitLaw
 * @details With the net stress (the total one plus the pressure of the air) positive in tension and the suction s,
 *
 *     dsig = C deps + b (1 + s / A) exp(-beta (s / A)^2) ds I
 *
 * so wetting creates compression if the strain is restrained. From a very dry state to saturation the swelling pressure is b A (sqrt(pi / beta) / 2 + 1 / (2 beta)).
 *
 * Parameters: YOUNG_MODULUS and POISSON_RATIO, or other pair, SWELLING_COEFFICIENT (b), SWELLING_REFERENCE_SUCTION (A), SWELLING_EXPONENT (beta) and INITIAL_SUCTION. The suction is the nodal historical
 * variable SUCTION, or the value given to the law with SetValue.
 */
class SwellingClayModel
{
public:
    static constexpr std::size_t StateSize = 0;

    using StateType = std::array<double, StateSize>;

    SwellingClayModel(ConstitutiveLaw::Parameters& rValues, const double CharacteristicLength)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
        mCoefficient = Utilities::GetParameter(SWELLING_COEFFICIENT, rValues);
        mReferenceSuction = Utilities::GetParameter(SWELLING_REFERENCE_SUCTION, rValues);
        mExponent = Utilities::GetParameter(SWELLING_EXPONENT, rValues);
        mInitialSuction = Utilities::GetParameter(INITIAL_SUCTION, rValues);
        mSuction = mInitialSuction;
        const auto& r_geometry = rValues.GetElementGeometry();
        if (r_geometry[0].SolutionStepsDataHas(SUCTION)) {
            const Vector& r_N = rValues.GetShapeFunctionsValues();
            double suction = 0.0;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) suction += r_N[i] * r_geometry[i].FastGetSolutionStepValue(SUCTION);
            SetSuction(suction);
        }
    }

    static int Check(const Properties& rMaterialProperties)
    {
        namespace Utilities = ImplicitModelUtilities;
        Utilities::CheckElasticModuli(rMaterialProperties);
        Utilities::CheckNotNegative(SWELLING_COEFFICIENT, rMaterialProperties);
        Utilities::CheckPositive(SWELLING_REFERENCE_SUCTION, rMaterialProperties);
        Utilities::CheckPositive(SWELLING_EXPONENT, rMaterialProperties);
        Utilities::CheckNotNegative(INITIAL_SUCTION, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        return false;
    }

    void SetSuction(const double Suction)
    {
        mSuction = std::max(Suction, 0.0);
    }

    void SetInitialSuction(const double Suction)
    {
        mInitialSuction = Suction;
    }

    template<class T>
    void CalculateStress(
        const std::array<T, 6>& rStrain,
        const StateType& rPreviousState,
        const double DeltaTime,
        std::array<T, 6>& rStress,
        std::array<T, StateSize>& rState) const
    {
        rStress = VoigtOperations::ElasticStress(rStrain, mBulkModulus, mShearModulus);
        const double swelling = CalculateIntegral(mSuction) - CalculateIntegral(mInitialSuction);
        for (std::size_t i = 0; i < 3; ++i) rStress[i] += swelling;
    }

    void CalculateSecantMatrix(const std::array<double, 6>& rStrain, const StateType& rState, std::array<std::array<double, 6>, 6>& rMatrix) const
    {
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, 6> strain{};
            strain[j] = 1.0;
            const auto stress = VoigtOperations::ElasticStress(strain, mBulkModulus, mShearModulus);
            for (std::size_t i = 0; i < 6; ++i) rMatrix[i][j] = stress[i];
        }
    }

private:
    double mBulkModulus, mShearModulus, mCoefficient, mReferenceSuction, mExponent, mInitialSuction, mSuction;

    /// Integral of the swelling term from zero suction
    double CalculateIntegral(const double Suction) const
    {
        const double x = Suction / mReferenceSuction;
        return mCoefficient * mReferenceSuction * (0.5 * std::sqrt(Globals::Pi / mExponent) * std::erf(std::sqrt(mExponent) * x) - std::expm1(-mExponent * x * x) / (2.0 * mExponent));
    }
};

} // namespace Kratos
