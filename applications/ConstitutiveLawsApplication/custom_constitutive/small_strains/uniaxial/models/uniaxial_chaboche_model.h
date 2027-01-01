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
#include "custom_constitutive/small_strains/uniaxial/uniaxial_law.h"

namespace Kratos
{

/**
 * @class UniaxialChabocheModel
 * @ingroup ConstitutiveLawsApplication
 * @brief ChabocheEquations with an uniaxial stress state, for UniaxialLaw
 * @details The state has the total strain, the elastic strain and the variables of ChabocheEquations
 */
class UniaxialChabocheModel
{
public:
    using EquationsType = ChabocheEquations<ChabocheUniaxialSpace>;

    static constexpr std::size_t StateSize = 2 + EquationsType::VariablesSize;
    using StateType = std::array<double, StateSize>;

    explicit UniaxialChabocheModel(ConstitutiveLaw::Parameters& rValues)
        : mEquations(rValues), mYoungModulus(ImplicitModelUtilities::GetParameter(YOUNG_MODULUS, rValues))
    {
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckPositive(YOUNG_MODULUS, rMaterialProperties);
        return EquationsType::Check(rMaterialProperties);
    }

    double GetYoungModulus() const { return mYoungModulus; }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable == ACCUMULATED_PLASTIC_STRAIN || rVariable == EQUIVALENT_PLASTIC_STRAIN) rValue = rState[2];
        else if (rVariable == PLASTIC_STRAIN_MEMORY) rValue = rState[5];
        else return false;
        return true;
    }

    UniaxialResponse Calculate(const double Strain, const double DeltaTime, const StateType& rPreviousState, StateType& rState) const
    {
        using DualType = DualNumber<1>;
        const DualType elastic_strain = DualType::Variable(rPreviousState[1] + Strain - rPreviousState[0], 0);
        EquationsType::Variables<double> previous;
        EquationsType::ReadVariables(rPreviousState, 2, previous);
        EquationsType::Variables<DualType> variables;
        std::array<DualType, 1> plastic_increment;
        std::size_t iterations;
        KRATOS_ERROR_IF_NOT(mEquations.Solve(std::array<DualType, 1>{mYoungModulus * elastic_strain}, previous, mYoungModulus, DeltaTime, true, plastic_increment, variables, iterations))
            << "The equations of the law do not have a solution with the strain " << Strain << ". Use smaller steps." << std::endl;

        const DualType final_elastic_strain = elastic_strain - plastic_increment[0];
        std::array<DualType, StateSize> state;
        state[0] = Strain;
        state[1] = final_elastic_strain;
        EquationsType::WriteVariables(variables, 2, state);
        for (std::size_t i = 0; i < StateSize; ++i) rState[i] = state[i].Value;
        return {mYoungModulus * final_elastic_strain.Value, mYoungModulus * final_elastic_strain.Derivatives[0]};
    }

private:
    EquationsType mEquations;
    double mYoungModulus;
};

} // namespace Kratos
