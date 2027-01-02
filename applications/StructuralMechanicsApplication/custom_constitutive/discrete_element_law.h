//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class DiscreteElementLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Base of the laws of DiscreteElement: forces and moments from the relative displacements, rotations and velocities
 * @details The strain has 6 components, the relative displacements and rotations in the local axes of the element, and the stress has the 3 forces and the 3 moments. The velocities are optional. Without them they are the increments of the
 * step divided by the time step, and then this is as any other constitutive law: CalculateMaterialResponse does it, for the tools that work with a material point.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) DiscreteElementLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(DiscreteElementLaw);

    using VectorType = array_1d<double, 6>;

    struct Response
    {
        VectorType Force = ZeroVector(6);
        BoundedMatrix<double, 6, 6> Stiffness = ZeroMatrix(6, 6);   /// Derivatives with respect to the displacements
        BoundedMatrix<double, 6, 6> Damping = ZeroMatrix(6, 6);     /// Derivatives with respect to the velocities
    };

    /**
     * @param rValues With the relative displacements in the strain vector
     * @param pVelocity The relative velocities, or a null pointer to use the increments of the step. Then the damping is zero, and its effect is in the stiffness
     * @param Finalize If it is the end of the step, and the state of the law has to be updated
     */
    virtual void CalculateResponse(
        ConstitutiveLaw::Parameters& rValues,
        const VectorType* pVelocity,
        Response& rResponse,
        const bool Finalize) = 0;

    SizeType WorkingSpaceDimension() override { return 3; }

    SizeType GetStrainSize() const override { return 6; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    void GetLawFeatures(Features& rFeatures) override
    {
        rFeatures.mOptions.Set(THREE_DIMENSIONAL_LAW);
        rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
        rFeatures.mOptions.Set(ANISOTROPIC);
        rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
        rFeatures.mStrainSize = 6;
        rFeatures.mSpaceDimension = 3;
    }

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override
    {
        Response response;
        CalculateResponse(rValues, nullptr, response, false);
        if (rValues.GetOptions().Is(COMPUTE_STRESS)) rValues.GetStressVector() = response.Force;
        if (rValues.GetOptions().Is(COMPUTE_CONSTITUTIVE_TENSOR)) rValues.GetConstitutiveMatrix() = response.Stiffness;
    }

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override
    {
        Response response;
        CalculateResponse(rValues, nullptr, response, true);
    }

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override { KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw) }

    void load(Serializer& rSerializer) override { KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw) }
};

} // namespace Kratos
