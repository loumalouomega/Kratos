// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

#pragma once

// System includes
#include <deque>
#include <functional>
#include <vector>

// External includes

// Project includes
#include "includes/model_part.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class ActiveSetAntiCycling
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Detects that the semi-smooth Newton repeats an active set, and freezes the set some iterations
 * @details If the set (ACTIVE and SLIP flags of the slave nodes) computed in an iteration is equal to any of the ones of the previous Window iterations, but not to the last one, the iterations are cycling. Then the set is kept during the next Window iterations at most, so the rest of the nonlinearities can converge
 * The changes that would be done with the set not frozen are always returned, therefore a solution is accepted only if its active set is the right one
 * The exception is the Uzawa outer loop. There the solution of the inner problem with the frozen set is enough to update the multiplier, so the changes are not returned and ACTIVE_SET_IS_FROZEN is true. The outer loop can not finish with that solution
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ActiveSetAntiCycling
{
public:
    ///@name Operations
    ///@{

    /**
     * @brief Computes the active set, if it is not frozen
     * @param rModelPart The model part, which must contain the Contact submodelpart. The history is cleared in the first nonlinear iteration
     * @param Window The number of previous sets considered. If it is less than one, the active set is just computed
     * @param rComputeActiveSet The function that computes the active set, and returns the number of changes
     * @return The number of changes of the active set, as if it was not frozen (except in the Uzawa outer loop)
     */
    std::size_t Compute(
        ModelPart& rModelPart,
        const int Window,
        const std::function<std::size_t()>& rComputeActiveSet
        );

    /**
     * @brief If the active set is kept in the following iteration
     */
    bool IsFrozen() const
    {
        return mRemainingFrozenIterations > 0;
    }

    ///@}

private:
    ///@name Member Variables
    ///@{

    std::deque<std::vector<char>> mPreviousSets; /// The last active sets, the last one at the back
    int mRemainingFrozenIterations = 0;          /// The number of iterations that the set is still kept

    ///@}
}; // class ActiveSetAntiCycling

///@}

} // namespace Kratos
