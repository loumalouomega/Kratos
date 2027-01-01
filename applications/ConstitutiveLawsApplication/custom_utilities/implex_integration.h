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
#include <cmath>

// Project includes
#include "includes/process_info.h"
#include "includes/properties.h"
#include "includes/serializer.h"

// Application includes
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @class ImplexIntegration
 * @ingroup ConstitutiveLawsApplication
 * @brief The IMPL-EX integration for the laws with one variable that makes them nonlinear, such as the damage. It is a member of the law
 * @details During the step the increment of the variable is an extrapolation of the one of the last step, a~ = a_n + d_a_n dt / dt_n, so the stress is linear with the strain and the matrix is constant and symmetric. At the end of the step the
 * usual integration gives the variable of the next one. The stress has an error that decreases with the size of the step: IMPLEX_ERROR is the difference between both increments, and IMPLEX_INCREMENT the absolute increment, which gives the
 * size of the next step: the event_step_controller of the Structural Mechanics Application with the limit {"variable" : "IMPLEX_INCREMENT", "location" : "integration_points", "target" : Tol} makes dt_new = Tol dt / max d_a.
 *
 * It is activated with IMPLEX_INTEGRATION in the properties. Only between InitializeMaterialResponse and FinalizeMaterialResponse, so the results after a step are the ones of the usual integration.
 *
 * J. Oliver, A.E. Huespe, J.C. Cante, An implicit/explicit integration scheme to increase computability of non-linear material and contact/friction problems, Comput. Methods Appl. Mech. Eng. 197, 2008.
 */
class ImplexIntegration
{
public:
    static bool IsRequired(const Properties& rProperties) { return rProperties.Has(IMPLEX_INTEGRATION) && rProperties[IMPLEX_INTEGRATION]; }

    bool IsActive(const Properties& rProperties) const { return mIsStepStarted && IsRequired(rProperties); }

    bool IsStepStarted() const { return mIsStepStarted; }

    void Reset() { *this = ImplexIntegration(); }

    void StartStep() { mIsStepStarted = true; }

    /// The increment of the variable in this step
    double Extrapolate(const ProcessInfo& rProcessInfo) const { return mRate * GetDeltaTime(rProcessInfo); }

    /// IMPLEX_INCREMENT or IMPLEX_ERROR of a step that has not finished
    double CalculateValue(const Variable<double>& rVariable, const double Increment, const ProcessInfo& rProcessInfo) const { return rVariable == IMPLEX_INCREMENT ? std::abs(Increment) : Increment - Extrapolate(rProcessInfo); }

    void FinishStep(const double Increment, const ProcessInfo& rProcessInfo)
    {
        mError = Increment - Extrapolate(rProcessInfo);
        mIncrement = std::abs(Increment);
        mRate = Increment / GetDeltaTime(rProcessInfo);
        mIsStepStarted = false;
    }

    static bool Has(const Variable<double>& rVariable) { return rVariable == IMPLEX_INCREMENT || rVariable == IMPLEX_ERROR; }

    double GetValue(const Variable<double>& rVariable) const { return rVariable == IMPLEX_INCREMENT ? mIncrement : mError; }

    void save(Serializer& rSerializer) const
    {
        rSerializer.save("Rate", mRate);
        rSerializer.save("Increment", mIncrement);
        rSerializer.save("Error", mError);
        rSerializer.save("IsStepStarted", mIsStepStarted);
    }

    void load(Serializer& rSerializer)
    {
        rSerializer.load("Rate", mRate);
        rSerializer.load("Increment", mIncrement);
        rSerializer.load("Error", mError);
        rSerializer.load("IsStepStarted", mIsStepStarted);
    }

private:
    double mRate = 0.0;       /// Of the last step
    double mIncrement = 0.0;  /// Of the last step
    double mError = 0.0;
    bool mIsStepStarted = false;

    /// In static problems without time, all the steps are equal
    static double GetDeltaTime(const ProcessInfo& rProcessInfo) { return rProcessInfo.Has(DELTA_TIME) && rProcessInfo[DELTA_TIME] > 0.0 ? rProcessInfo[DELTA_TIME] : 1.0; }
};

} // namespace Kratos
