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

#pragma once

// Application includes
#include "custom_constitutive/small_strains/implicit/models/chaboche_equations.h"

namespace Kratos
{

/**
 * @class ChabocheModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Isotropic elasticity with ChabocheEquations, for ModelIntegrator
 * @details The state has the elastic strain, with engineering shear components, and the variables of ChabocheEquations
 */
class ChabocheModel
{
public:
    using EquationsType = ChabocheEquations<ChabocheTensorSpace>;

    static constexpr bool IntegratesItself = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = StrainSize + EquationsType::VariablesSize;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit ChabocheModel(ConstitutiveLaw::Parameters& rValues) : mEquations(rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        return EquationsType::Check(rMaterialProperties);
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[StrainSize];
        else if (rVariable == PLASTIC_STRAIN_MEMORY) rValue = rState[StrainSize + 3];
        else return false;
        return true;
    }

    template<class T>
    void CalculateElasticStress(const std::array<T, StrainSize>& rElasticStrain, std::array<T, StrainSize>& rStress) const
    {
        rStress = VoigtOperations::ElasticStress(rElasticStrain, mBulkModulus, mShearModulus);
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        using DualType = DualNumber<StrainSize>;
        std::array<DualType, StrainSize> elastic_strain, stress, plastic_increment;
        for (std::size_t i = 0; i < StrainSize; ++i) elastic_strain[i] = DualType::Variable(rPreviousState[i] + rStrainIncrement[i], i);
        CalculateElasticStress(elastic_strain, stress);

        EquationsType::Variables<double> previous;
        EquationsType::ReadVariables(rPreviousState, StrainSize, previous);
        EquationsType::Variables<DualType> variables;
        if (!mEquations.Solve(VoigtOperations::Deviator(stress), previous, 3.0 * mShearModulus, DeltaTime, pStateDerivative != nullptr, plastic_increment, variables, rIterations)) return false;

        std::array<DualType, StateSize> state;
        for (std::size_t i = 0; i < StrainSize; ++i) state[i] = elastic_strain[i] - (i < 3 ? 1.0 : 2.0) * plastic_increment[i];
        EquationsType::WriteVariables(variables, StrainSize, state);
        for (std::size_t i = 0; i < StateSize; ++i) {
            rState[i] = state[i].Value;
            if (pStateDerivative) (*pStateDerivative)[i] = state[i].Derivatives;
        }
        return true;
    }

private:
    EquationsType mEquations;
    double mBulkModulus = 0.0, mShearModulus = 0.0;
};

} // namespace Kratos
