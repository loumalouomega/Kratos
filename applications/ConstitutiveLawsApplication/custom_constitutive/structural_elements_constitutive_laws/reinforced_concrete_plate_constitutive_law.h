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

// Project includes
#include "custom_constitutive/reissner_mindlin_shell_elastic_constitutive_law.h"

namespace Kratos
{

/**
 * @class ReinforcedConcretePlateConstitutiveLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Global law of reinforced concrete plates, for the shells with 8 generalised strains: cracking with two damage variables, and yielding of the reinforcement
 * @details The membrane forces and the moments come from an energy of the membrane strain E and the curvature K, without integration in the thickness:
 *
 *     W = l_m/2 (tr E + E_zz)^2 x_m(tr E) + m_m (|E|_+^2 x_m(+) + |E|_-^2 x_m(-) + E_zz^2) + l_f/2 (tr K)^2 x_f(tr K) + m_f (|K|_+^2 x_f(+) + |K|_-^2 x_f(-))
 *
 * where |.|_+ and |.|_- are the norms of the parts with positive and negative principal values, E_zz makes W minimum, and d_1 and d_2 are the damages of the faces with z > 0 and z < 0:
 *
 *     x_m(+) = 1/2 sum_j (1 + g_t d_j) / (1 + d_j),     x_m(-) = 1/2 sum_j (a_c + g_c d_j) / (a_c + d_j)
 *     x_f(+) = (a_f + g_f d_1) / (a_f + d_1),           x_f(-) = (a_f + g_f d_2) / (a_f + d_2)
 *
 * The damage d_j grows when -dW/dd_j = k_0, so the dissipated energy is k_0 (d_1 + d_2), and the slopes after cracking are g_t, g_c and g_f multiplied by the elastic ones. Parameters:
 *
 * - THICKNESS, YOUNG_MODULUS and POISSON_RATIO of the membrane. BENDING_YOUNG_MODULUS (optional) for the bending.
 * - CRACKING_FORCE and CRACKING_MOMENT: per unit of length, in tension and bending in one direction with free lateral strain. They give k_0 and a_f.
 * - CRACKED_TENSION_RATIO (g_t) and CRACKED_BENDING_RATIO (g_f): between 0 and 1.
 * - CRACKED_COMPRESSION_RATIO (g_c, optional) and COMPRESSION_DAMAGE_FORCE, which gives a_c. By default there is no damage in compression. With a large compression the lateral
 *   extension also cracks the plate, at a force of about 1 / POISSON_RATIO times CRACKING_FORCE.
 *
 * The plasticity of the reinforcement is optional. Each face i has the membrane force n_i = N/2 +- M/z, with z = STEEL_LEVER_ARM, and the criterion of Johansen for tension:
 *
 *     the largest principal value of n_i - C P_i - diag(A_x, A_y) STEEL_YIELD_STRESS is not positive
 *
 * with the plastic strain P_i of the face, associated flow, and the kinematic hardening C = STEEL_HARDENING_MODULUS (A_x + A_y) / 2. A_x and A_y are STEEL_AREA_X_TOP (z > 0),
 * STEEL_AREA_X_BOTTOM and the same with Y, in the local axes of the shell. So the plastic moment in the direction x is about A_x f_y z. The steel does not yield in compression, and the concrete is not crushed.
 *
 * The transverse shear is elastic, as in the base class. The forces do not fall after cracking, so there is no localisation and no length is needed.
 *
 * The energy is the one of the model GLRC_DM of the manual R7.01.32 of Code_Aster.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) ReinforcedConcretePlateConstitutiveLaw
    : public ReissnerMindlinShellElasticConstitutiveLaw
{
public:
    using BaseType = ReissnerMindlinShellElasticConstitutiveLaw;
    using BaseType::GetValue;
    using BaseType::Has;
    using BaseType::CalculateValue;

    /// The damages, and the plastic strains xx, yy, xy (tensor components) of the faces with z > 0 and z < 0
    using StateType = std::array<double, 8>;

    KRATOS_CLASS_POINTER_DEFINITION(ReinforcedConcretePlateConstitutiveLaw);

    ReinforcedConcretePlateConstitutiveLaw() = default;

    ConstitutiveLaw::Pointer Clone() const override;

    SizeType WorkingSpaceDimension() override
    {
        return 3;
    }

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool RequiresFinalizeMaterialResponse() override
    {
        return true;
    }

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    /// DAMAGE_TOP_FACE and DAMAGE_BOTTOM_FACE
    double& GetValue(
        const Variable<double>& rThisVariable,
        double& rValue) override;

    /// PLASTIC_STRAIN_VECTOR: the plastic strains xx, yy and xy (engineering) of the reinforcement of the faces with z > 0 and z < 0
    Vector& GetValue(
        const Variable<Vector>& rThisVariable,
        Vector& rValue) override;

    /// Also STRAIN_ENERGY, per unit of area and with the energy of the hardening. Other variables are zero: the stresses are not known in the thickness
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

private:
    StateType mState{};

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
