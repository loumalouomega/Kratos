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

// Application includes
#include "custom_constitutive/discrete/discrete_law.h"
#include "custom_utilities/dual_number.h"

namespace Kratos
{

/**
 * @class FootingComponent
 * @ingroup ConstitutiveLawsApplication
 * @brief Macro-element of a shallow rectangular footing: sliding, bearing failure of the soil and uplift, in the forces and moments of its centre
 * @details Component "footing" of DiscreteLaw. X is the vertical axis and the compression N is positive here (so the force of the element is -N), the footing has the sides "length_y" and "length_z". H is the horizontal force, M_y and M_z the
 * moments, with the lengths L_y = length_z and L_z = length_y, and m_i = 2 |M_i| / (L_i N), which is one if N is in the edge.
 *
 * - Uplift, elastic. It is the one of a strip on springs without tension, with the complementary energy
 *       W = N^2 / (2 K_v) + H^2 / (2 K_h) + sum_i N^2 L_i^2 / (12 K_i) G(m_i),     G' = g,     g(m) = 3 m if m < 1/3,   4 / (9 (1 - m)^2) in the rest
 *   so the rotation is M / K until M = N L / 6, and then M = N L / 2 (1 - 2/3 sqrt(r / rotation)), r = N L / (6 K). The derivative with N gives the rise of the centre. With K_i = K_v L_i^2 / 12 it is exact for the strip. There is not any
 *   loss of energy, and in two directions the energies are added, which is an approximation.
 * - Sliding:  |H - q| - N tan(friction_angle) - cohesion A' <= 0. A' is the part of the area in contact, prod_i min(1, 3 (1 - m_i) / 2). The sliding does not change the settlement. q / N = "sliding_hardening" x slip.
 * - Bearing:  N - V (1 - |H*| / N)^3 (1 - m*_y) (1 - m*_z) <= 0. V = V_ult - (V_ult - V_lim) exp(-k p / (V_ult - V_lim)), where p is the sum of the multipliers, the settlement with a centred load, and k is "bearing_hardening".
 *   The flow is the one of a smooth potential, because the surface has edges, and the associated flow takes combined loads to only one of them. For h = H* / N and m_i alone it is the associated one, and with both it is the
 *   direction of (3 (1 - |h|)^2)^2 h and m_i. The dissipation, N x multiplier without shifts, is never negative.
 *   H* / N and m* have the shift of a linear kinematic hardening, "horizontal_hardening" x slip and
 *   "rotational_hardening" x rotation, zero by default.
 *   All the shifts are of H / N and M / N, and not of the loads, because without compression the footing cannot have any load. With them there is not a limit load.
 *
 * The two multipliers are found at the same time, with implicit steps, which are divided if they are large or do not converge. In the bearing surface |x| is sqrt(x^2 + e^2) - e, e = 0.001, because it has corners.
 *
 * R. Nova, L. Montrasio, Settlements of shallow foundations on sand, Geotechnique 41, 1991. S. Grange, P. Kotronis, J. Mazars, A macro-element to simulate 3D soil-structure interaction considering plasticity and uplift, International
 * Journal of Solids and Structures 46, 2009. The manual R5.03.31 of Code_Aster has the same mechanisms.
 *
 * The state has the 5 plastic displacements (settlement, slips along Y and Z, rotations around Y and Z) and p.
 */
class FootingComponent
    : public DiscreteComponent
{
public:
    explicit FootingComponent(Parameters Settings);

    static Parameters GetDefaults();

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<FootingComponent>(*this); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override;

private:
    /// N, H_y, H_z, M_y, M_z
    static constexpr std::size_t Size = 5;

    /// With the derivatives with respect to the displacements
    using Dual = DualNumber<Size>;

    template<class TNumber>
    using Array = std::array<TNumber, Size>;

    /// The values of the last step, or of a part of the step
    template<class TNumber>
    struct State
    {
        Array<TNumber> Plastic;
        TNumber Multiplier;
    };

    /// Forces, multipliers of the sliding and the bearing, and increments of the plastic displacements. The last ones are multiplied by stiffnesses
    static constexpr std::size_t NumberOfUnknowns = 2 * Size + 2;

    using Unknowns = std::array<double, NumberOfUnknowns>;

    Array<double> mStiffness, mLengths;
    double mTorsionalStiffness, mTangent, mCohesion, mInitialCapacity, mCapacity, mBearingHardening, mSlidingHardening, mHorizontalHardening, mRotationalHardening;
    bool mCanSlide, mCanSink;
    std::array<std::size_t, Size> mDirections{0, 1, 2, 4, 5};

    template<class TNumber>
    TNumber SmoothAbsolute(const TNumber& rSquare) const;

    /// Elastic displacements of some forces, with N > 0
    template<class TNumber>
    Array<TNumber> CalculateElasticDisplacement(const Array<TNumber>& rForce) const;

    /// Forces of some elastic displacements. Zero without contact
    Array<Dual> CalculateElasticForce(const Array<Dual>& rDisplacement) const;

    template<class TNumber>
    TNumber CalculateSliding(const Array<TNumber>& rForce, const State<TNumber>& rState, Array<TNumber>& rFlow) const;

    template<class TNumber>
    TNumber CalculateBearing(const Array<TNumber>& rForce, const State<TNumber>& rState, Array<TNumber>& rFlow) const;

    /// Stiffness that changes a displacement to a force
    double GetScale(const std::size_t Index) const { return mStiffness[Index] / (Index < 3 ? 1.0 : mLengths[Index]); }

    template<class TNumber>
    State<TNumber> GetState(const State<TNumber>& rOld, const std::array<TNumber, NumberOfUnknowns>& rUnknowns) const;

    template<class TNumber>
    std::array<TNumber, NumberOfUnknowns> CalculateResiduals(const Array<TNumber>& rDisplacement, const State<TNumber>& rOld, const std::array<TNumber, NumberOfUnknowns>& rUnknowns, const std::array<bool, 2>& rIsActive) const;

    bool SolvePlastic(const Array<double>& rDisplacement, const State<double>& rOld, const std::array<bool, 2>& rIsActive, Unknowns& rX) const;

    /// A part of the step. rForce has the forces of its start. Returns false if it has to be divided
    bool Integrate(const Array<Dual>& rDisplacement, State<Dual>& rState, Array<Dual>& rForce) const;
};

} // namespace Kratos
