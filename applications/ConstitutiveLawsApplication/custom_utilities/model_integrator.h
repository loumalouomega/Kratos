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

// System includes
#include <array>
#include <cstddef>
#include <type_traits>

// Application includes
#include "custom_utilities/dual_number.h"
#include "custom_utilities/implicit_integrator.h"

namespace Kratos
{

/**
 * @class ModelIntegrator
 * @ingroup ConstitutiveLawsApplication
 * @brief The interface of ImplicitIntegrator for the models that solve their own local problem
 * @details It is for the laws whose equations can be reduced by hand to a few unknowns. The model must have
 *     static constexpr bool IntegratesItself = true;
 *     static constexpr std::size_t StrainSize, StateSize;
 *     bool Integrate(const State& rPreviousState, const Strain& rStrainIncrement, double DeltaTime, State& rState,
 *         StateStrainMatrix* pStateDerivative, std::size_t& rIterations) const;
 *     template<class T> void CalculateElasticStress(const std::array<T, StrainSize>& rElasticStrain, std::array<T, StrainSize>& rStress) const;
 * where Integrate gives the derivative of the state with respect to the strain increment if the pointer is not null, and returns false
 * if it has not found a solution. The first components of the state are the elastic strain. If the stress also depends on the rest of the state, such as with damage, it must have
 *     template<class T> void CalculateStress(const std::array<T, StateSize>& rState, std::array<T, StrainSize>& rStress) const;
 */
template<class TModel>
class ModelIntegrator
{
public:
    static constexpr std::size_t StrainSize = TModel::StrainSize;
    static constexpr std::size_t StateSize = TModel::StateSize;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;    /// [i][j] = dy_i / d_eps_j
    using TangentType = std::array<StrainType, StrainSize>;             /// [i][j] = d_sigma_i / d_eps_j
    using Settings = typename ImplicitIntegrator<TModel>::Settings;
    using Result = typename ImplicitIntegrator<TModel>::Result;

    static Result Integrate(
        const TModel& rModel,
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        const Settings& rSettings,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative = nullptr)
    {
        Result result;
        result.Substeps = 1;
        StateType state;
        if (rModel.Integrate(rPreviousState, rStrainIncrement, DeltaTime, state, pStateDerivative, result.Iterations)) {
            rState = state;
        } else {
            result.Status = LocalSolverStatus::MaximumIterations;
        }
        result.IsElastic = result.Iterations == 0;
        return result;
    }

    static constexpr bool StressDependsOnState = requires(const TModel& rModel, const StateType& rState, StrainType& rStress) { rModel.CalculateStress(rState, rStress); };

    static StrainType CalculateStress(const TModel& rModel, const StateType& rState)
    {
        if constexpr (StressDependsOnState) {
            StrainType result;
            rModel.CalculateStress(rState, result);
            return result;
        } else {
            StrainType elastic_strain, stress;
            for (std::size_t i = 0; i < StrainSize; ++i) elastic_strain[i] = rState[i];
            rModel.CalculateElasticStress(elastic_strain, stress);
            return stress;
        }
    }

    static TangentType CalculateTangent(
        const TModel& rModel,
        const StateType& rState,
        const StateStrainMatrixType& rStateDerivative)
    {
        using DualType = DualNumber<StrainSize>;
        if constexpr (StressDependsOnState) {
            std::array<DualType, StateSize> state;
            for (std::size_t i = 0; i < StateSize; ++i) {
                state[i].Value = rState[i];
                state[i].Derivatives = rStateDerivative[i];
            }
            std::array<DualType, StrainSize> dual_stress;
            rModel.CalculateStress(state, dual_stress);
            TangentType result;
            for (std::size_t i = 0; i < StrainSize; ++i) result[i] = dual_stress[i].Derivatives;
            return result;
        } else {
            std::array<DualType, StrainSize> elastic_strain, stress;
            for (std::size_t i = 0; i < StrainSize; ++i) {
                elastic_strain[i].Value = rState[i];
                elastic_strain[i].Derivatives = rStateDerivative[i];
            }
            rModel.CalculateElasticStress(elastic_strain, stress);
            TangentType tangent;
            for (std::size_t i = 0; i < StrainSize; ++i) tangent[i] = stress[i].Derivatives;
            return tangent;
        }
    }
};

/// The integrator of a model: ModelIntegrator if it solves its own equations, and ImplicitIntegrator otherwise
template<class TModel>
struct IntegratorSelector
{
    static constexpr bool IntegratesItself = requires { TModel::IntegratesItself; };
    using Type = std::conditional_t<IntegratesItself, ModelIntegrator<TModel>, ImplicitIntegrator<TModel>>;
};

} // namespace Kratos
