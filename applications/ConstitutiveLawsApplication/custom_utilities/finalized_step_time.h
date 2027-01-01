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
#include <limits>

// Project includes
#include "includes/process_info.h"
#include "includes/variables.h"
#include "includes/serializer.h"

namespace Kratos
{

/**
 * @class FinalizedStepTime
 * @ingroup ConstitutiveLawsApplication
 * @brief Time increment of the rate-dependent laws, which is zero after the end of the step
 * @details The elements compute the results again after FinalizeMaterialResponse. Then the state is already the one of the end of the step, and with DELTA_TIME the law would add the creep or the relaxation of one more step.
 */
class FinalizedStepTime
{
public:
    double GetDeltaTime(const ProcessInfo& rProcessInfo) const
    {
        if (!rProcessInfo.Has(DELTA_TIME)) return 0.0;
        // Without time in the process info, or if nobody updates it, each call is a new step
        if (rProcessInfo.Has(TIME) && rProcessInfo[TIME] != 0.0 && rProcessInfo[TIME] == mTime) return 0.0;
        return rProcessInfo[DELTA_TIME];
    }

    void Finish(const ProcessInfo& rProcessInfo)
    {
        if (rProcessInfo.Has(TIME)) mTime = rProcessInfo[TIME];
    }

    void Reset() { mTime = std::numeric_limits<double>::lowest(); }

private:
    double mTime = std::numeric_limits<double>::lowest();

    friend class Serializer;

    void save(Serializer& rSerializer) const { rSerializer.save("Time", mTime); }

    void load(Serializer& rSerializer) { rSerializer.load("Time", mTime); }
};

} // namespace Kratos
