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
#include "custom_constitutive/wrappers/wrapper_3d_law.h"
#include "custom_utilities/finalized_step_time.h"

namespace Kratos
{

/**
 * @class ConcreteSwellingLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Internal swelling reactions of concrete, on top of any law: alkali-aggregate reaction (AAR) and delayed ettringite formation (DEF)
 * @details The base law receives the strain without the swelling one. So creep, damage or plasticity come from it:
 *
 *     "constitutive_law" : {"name" : "ConcreteSwelling3DLaw", "base_law" : "SmallStrainKelvinChainCreep3DLaw"}
 *
 * In plane strain and axisymmetric problems use PlaneStrainReduction2DLaw or AxisymmetricReduction2DLaw, with this law and its settings as "base_law".
 *
 * Both reactions have the kinetics of Larive, with a degree x from 0 to 1, integrated exactly in the step for the temperature T at its end:
 *
 *     dx/dt = (1 - x) (1 + a x) / (tc (1 + a)),   a = exp(tl / tc),   tc = tc0 exp(Uc (1/T - 1/T0)),   tl = tl0 exp(Ul (1/T - 1/T0)) (1 + alpha <-mean(sig)> / fc)
 *
 * The ettringite needs that the early temperature was high. While T > DEF_THRESHOLD_TEMPERATURE the primary ettringite dissolves, dS/dt = (1 - S) / td, and its reaction is stopped. Below it the expansion is proportional to S.
 *
 * Expansion as an imposed strain, for a step with the increments dx, after Saouma and Perotti:
 *
 *     d_eps = (dx_aar eps_aar h^m + dx_def S eps_def) gc gt sum_i W_i n_i n_i
 *     gc = 1 - e^k s / (1 + (e^k - 1) s),  s = <-mean(sig)> / fc              less expansion with compression on the three directions
 *     gt = r + (1 - r) st / max(sig_1, st)                                     part of the gel goes to the cracks
 *     W_i = c_i / sum(c),  c_i = <1 - <-sig_i> / sb>                           a compressed direction gives its expansion to the others. W_i is 1/3 if the three are blocked
 *
 * n_i are the principal directions of the stress at the start of the step: the swelling strain is constant in the iterations and the tangent is the one of the base law. The steps must be small compared with tc. The weights are simpler than the
 * ones of the publication, which interpolates a table: they agree when the stresses are zero or block the expansion.
 *
 * Expansion as a pressure of the gel in the pores. It is used for the AAR, instead of AAR_EXPANSION, if GEL_STIFFNESS is defined:
 *
 *     P = Mg <x Vg - <x0 Vg + b tr(eps)>>,     sig = sig_base - b P I
 *
 * where x0 Vg is the gel that fills the empty space around the aggregates.
 *
 * The concrete deteriorates with x, the highest of the degrees: the modulus is gE = 1 - (1 - SWELLING_STIFFNESS_RATIO) x and the strength gs = 1 - (1 - SWELLING_STRENGTH_RATIO) x times the initial ones, with
 * sig = gs sig_base(eps gE / gs). The energy of fracture is multiplied by gs^2 / gE. So it does not need to know the parameters of the base law.
 *
 * TEMPERATURE (absolute) and RELATIVE_HUMIDITY (0 to 1) are nodal historical variables. Without them there are not their effects.
 *
 * Parameters. AAR_EXPANSION (volumetric) or GEL_STIFFNESS (Mg), GEL_VOLUME (Vg), GEL_BIOT_COEFFICIENT (b) and GEL_FILLING_DEGREE (x0); DEF_EXPANSION, DEF_THRESHOLD_TEMPERATURE and DEF_DISSOLUTION_TIME (td). With the prefixes AAR_ and DEF_:
 * CHARACTERISTIC_TIME (tc0), LATENCY_TIME (tl0), CHARACTERISTIC_ACTIVATION and LATENCY_ACTIVATION (Uc and Ul, in kelvin. They need REFERENCE_TEMPERATURE). Optional: AAR_HUMIDITY_EXPONENT (m), SWELLING_BLOCKING_STRESS (sb),
 * SWELLING_COMPRESSIVE_STRENGTH (fc), SWELLING_COMPRESSION_EXPONENT (k), SWELLING_LATENCY_COMPRESSION (alpha), SWELLING_TENSION_LIMIT (st), SWELLING_TENSION_RESIDUAL (r), SWELLING_STIFFNESS_RATIO and SWELLING_STRENGTH_RATIO.
 *
 * Results: AAR_REACTION_DEGREE, DEF_REACTION_DEGREE, DEF_POTENTIAL (S), GEL_PRESSURE and SWELLING_STRAIN (Vector), and the ones of the base law.
 *
 * C. Larive, Apports combines de l'experimentation et de la modelisation a la comprehension de l'alcali-reaction et de ses effets mecaniques, LCPC, 1998.
 * V. Saouma, L. Perotti, Constitutive model for alkali-aggregate reactions, ACI Materials Journal 103, 2006.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) ConcreteSwellingLaw
    : public Wrapper3DLaw<6>
{
public:
    using BaseType = Wrapper3DLaw<6>;
    using Parameters = ConstitutiveLaw::Parameters;

    KRATOS_CLASS_POINTER_DEFINITION(ConcreteSwellingLaw);

    ConcreteSwellingLaw() = default;

    explicit ConcreteSwellingLaw(ConstitutiveLaw::Pointer pBaseLaw) : BaseType(pBaseLaw) {}

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    StressMeasure GetStressMeasure() override { return ConstitutiveLaw::StressMeasure_Cauchy; }

    StrainMeasure GetStrainMeasure() override { return ConstitutiveLaw::StrainMeasure_Infinitesimal; }

    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    bool RequiresFinalizeMaterialResponse() override { return true; }

    // The strains are small, so all the stress measures are the same
    void InitializeMaterialResponsePK1(Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponsePK2(Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponseKirchhoff(Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponseCauchy(Parameters& rValues) override;

    void CalculateMaterialResponsePK1(Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseCauchy(Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;

    using BaseType::Has;
    using BaseType::GetValue;
    using BaseType::CalculateValue;

    bool Has(const Variable<double>& rVariable) override;
    bool Has(const Variable<Vector>& rVariable) override;

    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;

    double& CalculateValue(Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;
    Vector& CalculateValue(Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;
    Matrix& CalculateValue(Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    using ComponentsType = std::array<double, 6>;

    struct StateType
    {
        double AlkaliDegree = 0.0;
        double EttringiteDegree = 0.0;
        double EttringitePotential = 0.0;
        double GelPressure = 0.0;
        ComponentsType SwellingStrain{};    /// With the shear components of a strain
        ComponentsType Stress{};
    };

    /// What the base law receives in the step
    struct BaseData
    {
        Vector Strain = Vector(6);
        Vector Stress = ZeroVector(6);
        Matrix Tangent = ZeroMatrix(6, 6);
    };

    StateType mState;               /// At the end of the last step
    FinalizedStepTime mStepTime;

    /// The state at the end of the step, without the stress and the gel pressure
    StateType CalculateState(Parameters& rValues) const;

    /// Ratios of the stiffness and the strength to the initial ones
    static std::array<double, 2> CalculateDeterioration(const Properties& rProperties, const StateType& rState);

    /// Strain of the element
    static ComponentsType CalculateStrain(Parameters& rValues);

    /// Parameters with the strain of the base law
    Parameters CreateBaseParameters(
        Parameters& rValues,
        const StateType& rState,
        BaseData& rData) const;

    /// Pressure of the gel, and its derivative with respect to the volumetric strain
    static std::array<double, 2> CalculateGelPressure(
        Parameters& rValues,
        const double Degree,
        const double VolumetricStrain);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class ConcreteSwellingLaw

} // namespace Kratos
