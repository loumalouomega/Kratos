// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <array>

// External includes

// Project includes
#include "custom_constitutive/linear_plane_strain.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class GenericSmallStrainPlaneStrainLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Plane strain version of a small strain 3D law
 * @details The 3D law is evaluated without strain through the thickness and the in-plane components are returned.
 * So the stress and the internal variables through the thickness are taken into account in the yield and damage criteria.
 * An initial stress through the thickness can not be given with three components, so it is considered zero
 * @tparam TLaw3D The 3D law
 */
template <class TLaw3D>
class GenericSmallStrainPlaneStrainLaw
    : public LinearPlaneStrain
{
public:
    ///@name Type Definitions
    ///@{

    /// Definition of the base class
    using BaseType = LinearPlaneStrain;

    /// The size of the vectors in the 3D law
    static constexpr SizeType VoigtSize3D = 6;

    /// The in-plane components (XX, YY and XY) in the vectors of the 3D law
    static constexpr std::array<IndexType, 3> InPlaneComponents = {0, 1, 3};

    /// Counted pointer of GenericSmallStrainPlaneStrainLaw
    KRATOS_CLASS_POINTER_DEFINITION(GenericSmallStrainPlaneStrainLaw);

    ///@}
    ///@name Life Cycle
    ///@{

    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<GenericSmallStrainPlaneStrainLaw<TLaw3D>>(*this);
    }

    ///@}
    ///@name Operations
    ///@{

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
        ) override
    {
        mLaw3D.InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    }

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override
    {
        CalculateMaterialResponseCauchy(rValues);
    }

    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override
    {
        CalculateMaterialResponseCauchy(rValues);
    }

    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override
    {
        CalculateMaterialResponseCauchy(rValues);
    }

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override
    {
        EvaluateLaw3D(rValues, [&](ConstitutiveLaw::Parameters& rValues3D) {
            mLaw3D.CalculateMaterialResponseCauchy(rValues3D);
        });
    }

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override
    {
        FinalizeMaterialResponseCauchy(rValues);
    }

    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override
    {
        FinalizeMaterialResponseCauchy(rValues);
    }

    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override
    {
        FinalizeMaterialResponseCauchy(rValues);
    }

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override
    {
        EvaluateLaw3D(rValues, [&](ConstitutiveLaw::Parameters& rValues3D) {
            mLaw3D.FinalizeMaterialResponseCauchy(rValues3D);
        });
    }

    bool RequiresInitializeMaterialResponse() override
    {
        return false;
    }

    bool RequiresFinalizeMaterialResponse() override
    {
        return true;
    }

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo
        ) const override
    {
        return mLaw3D.Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    }

    ///@}
    ///@name Access
    ///@{

    using BaseType::Has;
    using BaseType::GetValue;
    using BaseType::SetValue;
    using BaseType::CalculateValue;

    bool Has(const Variable<double>& rThisVariable) override
    {
        return GetLaw3D().Has(rThisVariable);
    }

    bool Has(const Variable<Vector>& rThisVariable) override
    {
        return GetLaw3D().Has(rThisVariable);
    }

    bool Has(const Variable<Matrix>& rThisVariable) override
    {
        return GetLaw3D().Has(rThisVariable);
    }

    void SetValue(
        const Variable<double>& rThisVariable,
        const double& rValue,
        const ProcessInfo& rCurrentProcessInfo
        ) override
    {
        GetLaw3D().SetValue(rThisVariable, rValue, rCurrentProcessInfo);
    }

    /**
     * @brief Sets the value of a specified variable (Vector)
     * @details If only the in-plane components are given, the other ones are kept
     */
    void SetValue(
        const Variable<Vector>& rThisVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo
        ) override
    {
        if (rThisVariable != INTERNAL_VARIABLES && rValue.size() == VoigtSize) {
            Vector value_3d = ZeroVector(VoigtSize3D);
            GetLaw3D().GetValue(rThisVariable, value_3d);
            for (IndexType i = 0; i < VoigtSize; ++i) {
                value_3d[InPlaneComponents[i]] = rValue[i];
            }
            GetLaw3D().SetValue(rThisVariable, value_3d, rCurrentProcessInfo);
        } else {
            GetLaw3D().SetValue(rThisVariable, rValue, rCurrentProcessInfo);
        }
    }

    double& GetValue(
        const Variable<double>& rThisVariable,
        double& rValue
        ) override
    {
        return GetLaw3D().GetValue(rThisVariable, rValue);
    }

    /**
     * @brief Returns the value of a specified variable (Vector)
     * @details INTERNAL_VARIABLES contains all the components of the 3D law, so it can be used to transfer the state
     */
    Vector& GetValue(
        const Variable<Vector>& rThisVariable,
        Vector& rValue
        ) override
    {
        GetLaw3D().GetValue(rThisVariable, rValue);
        if (rThisVariable != INTERNAL_VARIABLES) {
            ReduceVector(rValue);
        }
        return rValue;
    }

    Matrix& GetValue(
        const Variable<Matrix>& rThisVariable,
        Matrix& rValue
        ) override
    {
        GetLaw3D().GetValue(rThisVariable, rValue);
        ReduceMatrix(rValue);
        return rValue;
    }

    double& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<double>& rThisVariable,
        double& rValue
        ) override
    {
        EvaluateLaw3D(rParameterValues, [&](ConstitutiveLaw::Parameters& rValues3D) {
            GetLaw3D().CalculateValue(rValues3D, rThisVariable, rValue);
        });
        return rValue;
    }

    Vector& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<Vector>& rThisVariable,
        Vector& rValue
        ) override
    {
        EvaluateLaw3D(rParameterValues, [&](ConstitutiveLaw::Parameters& rValues3D) {
            GetLaw3D().CalculateValue(rValues3D, rThisVariable, rValue);
        });
        if (rThisVariable != INTERNAL_VARIABLES) {
            ReduceVector(rValue);
        }
        return rValue;
    }

    Matrix& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<Matrix>& rThisVariable,
        Matrix& rValue
        ) override
    {
        EvaluateLaw3D(rParameterValues, [&](ConstitutiveLaw::Parameters& rValues3D) {
            GetLaw3D().CalculateValue(rValues3D, rThisVariable, rValue);
        });
        ReduceMatrix(rValue);
        return rValue;
    }

    ///@}

private:
    ///@name Member Variables
    ///@{

    TLaw3D mLaw3D; /// The 3D law, with the state of the material

    ///@}
    ///@name Private Operations
    ///@{

    /// The 3D law as base class, since the derived classes can hide some of the overloads
    ConstitutiveLaw& GetLaw3D()
    {
        return mLaw3D;
    }

    /// Adds the components out of the plane, equal to zero
    static Vector ExpandVector(const Vector& rVector)
    {
        KRATOS_ERROR_IF_NOT(rVector.size() == VoigtSize) << "The plane strain laws need vectors of size " << VoigtSize << ", the given size is " << rVector.size() << std::endl;
        Vector vector_3d = ZeroVector(VoigtSize3D);
        for (IndexType i = 0; i < VoigtSize; ++i) {
            vector_3d[InPlaneComponents[i]] = rVector[i];
        }
        return vector_3d;
    }

    /// Keeps the in-plane components of the vectors of the 3D law
    static void ReduceVector(Vector& rVector)
    {
        if (rVector.size() == VoigtSize3D) {
            Vector reduced_vector(VoigtSize);
            for (IndexType i = 0; i < VoigtSize; ++i) {
                reduced_vector[i] = rVector[InPlaneComponents[i]];
            }
            rVector = reduced_vector;
        }
    }

    /// Keeps the in-plane components of the tensors and constitutive matrices of the 3D law
    static void ReduceMatrix(Matrix& rMatrix)
    {
        if (rMatrix.size1() == VoigtSize3D && rMatrix.size2() == VoigtSize3D) {
            Matrix reduced_matrix(VoigtSize, VoigtSize);
            for (IndexType i = 0; i < VoigtSize; ++i) {
                for (IndexType j = 0; j < VoigtSize; ++j) {
                    reduced_matrix(i, j) = rMatrix(InPlaneComponents[i], InPlaneComponents[j]);
                }
            }
            rMatrix = reduced_matrix;
        } else if (rMatrix.size1() == 3 && rMatrix.size2() == 3) {
            const Matrix reduced_matrix = project(rMatrix, range(0, Dimension), range(0, Dimension));
            rMatrix = reduced_matrix;
        }
    }

    /**
     * @brief Calls the 3D law with the 3D strain, and copies the in-plane results
     * @param rValues The parameters in plane strain
     * @param rFunction The function which calls the 3D law, its argument are the 3D parameters
     */
    template <class TFunctionType>
    void EvaluateLaw3D(
        ConstitutiveLaw::Parameters& rValues,
        const TFunctionType& rFunction
        )
    {
        KRATOS_ERROR_IF(rValues.GetOptions().Is(ConstitutiveLaw::U_P_LAW)) << "U_P_LAW is not available in the plane strain laws, the stress through the thickness is not given" << std::endl;

        Vector& r_strain_vector = rValues.GetStrainVector();
        if (rValues.GetOptions().IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
            this->CalculateCauchyGreenStrain(rValues, r_strain_vector);
        }

        // The state is not shared with the clones of this law
        if (this->HasInitialState()) {
            const InitialState& r_initial_state = this->GetInitialState();
            mLaw3D.SetInitialState(Kratos::make_intrusive<InitialState>(
                ExpandVector(r_initial_state.GetInitialStrainVector()),
                ExpandVector(r_initial_state.GetInitialStressVector())));
        } else {
            mLaw3D.SetInitialState(nullptr);
        }

        Vector strain_vector_3d = ExpandVector(r_strain_vector);
        Vector stress_vector_3d = ZeroVector(VoigtSize3D);
        Matrix constitutive_matrix_3d = ZeroMatrix(VoigtSize3D, VoigtSize3D);

        ConstitutiveLaw::Parameters values_3d(rValues);
        values_3d.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        values_3d.SetStrainVector(strain_vector_3d);
        values_3d.SetStressVector(stress_vector_3d);
        values_3d.SetConstitutiveMatrix(constitutive_matrix_3d);

        rFunction(values_3d);

        ReduceVector(strain_vector_3d);
        noalias(r_strain_vector) = strain_vector_3d;
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS) && rValues.IsSetStressVector()) {
            ReduceVector(stress_vector_3d);
            rValues.GetStressVector() = stress_vector_3d;
        }
        if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR) && rValues.IsSetConstitutiveMatrix()) {
            ReduceMatrix(constitutive_matrix_3d);
            rValues.GetConstitutiveMatrix() = constitutive_matrix_3d;
        }
    }

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
        rSerializer.save("Law3D", mLaw3D);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
        rSerializer.load("Law3D", mLaw3D);
    }

    ///@}

}; // Class GenericSmallStrainPlaneStrainLaw

///@}

} // namespace Kratos
