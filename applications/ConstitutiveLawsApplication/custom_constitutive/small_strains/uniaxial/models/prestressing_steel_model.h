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
#include "custom_utilities/dual_number.h"

namespace Kratos
{

/**
 * @class PrestressingSteelModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Elastic prestressing steel with the relaxation of EN 1992-1-1, for UniaxialLaw
 * @details With a constant strain, the loss of the stress after the time t is the one of 3.3.2(7)
 *
 *     L = k1 rho_1000 exp(k2 mu) (t / 1000 h)^(0.75 (1 - mu)) 1e-5 s,        mu = s / f_pk
 *
 * with k1 = 5.39, 0.66, 1.98 and k2 = 6.7, 9.1, 8.0 for the classes 1 (wires and strands with ordinary relaxation), 2 (with low relaxation) and 3 (bars). If the strain changes, as with the creep of the concrete or other
 * tendons, the loss of each step uses the equivalent time of the annex D: the one that gives the previous loss with the present stress. s is the stress without the loss, E e, so the steps do not change the
 * response with a constant strain. The loss does not decrease.
 *
 * Parameters: YOUNG_MODULUS, PRESTRESSING_STEEL_STRENGTH (f_pk), RELAXATION_LOSS_1000H (rho_1000, in percentage, at 20 degrees), RELAXATION_CLASS (1, 2 or 3; 2 by default) and RELAXATION_REFERENCE_TIME, which is 1000 h in the
 * units of time of the model (3.6e6 by default, for seconds). The prestress is the one of the initial state. The standard uses 500000 h for the final loss. There is no plasticity.
 *
 * Reference: EN 1992-1-1:2004, Eurocode 2: Design of concrete structures, 3.3.2 and annex D.
 */
class PrestressingSteelModel
{
public:
    static constexpr std::size_t StateSize = 1;
    using StateType = std::array<double, StateSize>;

    explicit PrestressingSteelModel(ConstitutiveLaw::Parameters& rValues)
    {
        namespace Utilities = ImplicitModelUtilities;
        mYoungModulus = Utilities::GetParameter(YOUNG_MODULUS, rValues);
        mStrength = Utilities::GetParameter(PRESTRESSING_STEEL_STRENGTH, rValues);
        mLoss = Utilities::GetParameter(RELAXATION_LOSS_1000H, rValues);
        mReferenceTime = Utilities::GetParameter(RELAXATION_REFERENCE_TIME, rValues, 3.6e6);
        const Properties& r_properties = rValues.GetMaterialProperties();
        mClass = r_properties.Has(RELAXATION_CLASS) ? r_properties[RELAXATION_CLASS] : 2;
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckPositive(YOUNG_MODULUS, rMaterialProperties);
        ImplicitModelUtilities::CheckPositive(PRESTRESSING_STEEL_STRENGTH, rMaterialProperties);
        ImplicitModelUtilities::CheckNotNegative(RELAXATION_LOSS_1000H, rMaterialProperties);
        if (rMaterialProperties.Has(RELAXATION_REFERENCE_TIME)) ImplicitModelUtilities::CheckPositive(RELAXATION_REFERENCE_TIME, rMaterialProperties);
        if (rMaterialProperties.Has(RELAXATION_CLASS)) {
            const int relaxation_class = rMaterialProperties[RELAXATION_CLASS];
            KRATOS_ERROR_IF(relaxation_class < 1 || relaxation_class > 3) << "RELAXATION_CLASS must be 1, 2 or 3." << std::endl;
        }
        return 0;
    }

    double GetYoungModulus() const { return mYoungModulus; }

    UniaxialResponse Calculate(
        const double Strain,
        const double DeltaTime,
        const StateType& rPreviousState,
        StateType& rState) const
    {
        using Dual = DualNumber<1>;
        const Dual stress = mYoungModulus * Dual::Variable(Strain, 0);
        Dual loss(rPreviousState[0]);
        if (stress.Value > 0.0 && DeltaTime > 0.0 && mLoss > 0.0) {
            constexpr std::array<double, 3> factors = {5.39, 0.66, 1.98}, exponents = {6.7, 9.1, 8.0};
            const Dual ratio = stress / mStrength;
            // Over the strength the law has no meaning. The exponent must remain positive
            const Dual exponent = 0.75 * (1.0 - min(ratio, Dual(0.95)));
            const Dual size = 1.0e-5 * factors[mClass - 1] * mLoss * exp(exponents[mClass - 1] * ratio) * stress;
            // The equivalent time. A very long one means that there is no more relaxation with this stress
            Dual time(0.0);
            if (loss.Value > 0.0) time = exp(min(log(loss / size) / exponent, Dual(200.0)));
            loss = max(loss, size * pow(time + DeltaTime / mReferenceTime, exponent));
        }
        rState[0] = loss.Value;
        const Dual result = stress - loss;
        return {result.Value, result.Derivatives[0]};
    }

    static bool GetInternalVariable(
        const StateType& rState,
        const Variable<double>& rVariable,
        double& rValue)
    {
        if (rVariable == PRESTRESS_RELAXATION_LOSS) {
            rValue = rState[0];
            return true;
        }
        return false;
    }

private:
    double mYoungModulus, mStrength, mLoss, mReferenceTime;
    int mClass;
};

} // namespace Kratos
