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
//  Main authors:    Ruben Zorrilla
//

// System includes
#include <iostream>

// External includes

// Project includes
#include "structural_mechanics_application_variables.h"

// Application includes
#include "hyper_elastic_simo_taylor_neo_hookean_plane_strain_2d.h"
#include "constitutive_laws_application_variables.h"

namespace Kratos
{
/******************************CONSTRUCTOR******************************************/
/***********************************************************************************/

HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::HyperElasticSimoTaylorNeoHookeanPlaneStrain2D()
    : BaseType()
{
}

/******************************COPY CONSTRUCTOR*************************************/
/***********************************************************************************/

HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::HyperElasticSimoTaylorNeoHookeanPlaneStrain2D(const HyperElasticSimoTaylorNeoHookeanPlaneStrain2D& rOther)
    : BaseType(rOther)
{
}

/********************************CLONE**********************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::Clone() const
{
    return Kratos::make_shared<HyperElasticSimoTaylorNeoHookeanPlaneStrain2D>(*this);
}

/*******************************DESTRUCTOR******************************************/
/***********************************************************************************/

HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::~HyperElasticSimoTaylorNeoHookeanPlaneStrain2D()
{
};

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::CalculateGreenLagrangianStrain(
    ConstitutiveLaw::Parameters& rValues,
    Vector& rStrainVector)
{
    // Get the total deformation gradient
    const auto& rF = rValues.GetDeformationGradientF();

    // E = 0.5*(C - I)
    const SizeType dim = WorkingSpaceDimension();
    Matrix C_tensor(dim, dim);
    noalias(C_tensor) = prod(trans(rF), rF);

    rStrainVector[0] = 0.5 * (C_tensor(0,0) - 1.0);
    rStrainVector[1] = 0.5 * (C_tensor(1,1) - 1.0);
    rStrainVector[2] = C_tensor(0, 1);
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::CalculateAlmansiStrain(
    ConstitutiveLaw::Parameters& rValues,
    Vector& rStrainVector)
{
    // Get the total deformation gradient
    const auto& rF = rValues.GetDeformationGradientF();

    // e = 0.5*(I - inv(B))
    const SizeType dim = WorkingSpaceDimension();
    Matrix B_tensor(dim, dim), inverse_B_tensor(dim, dim);
    noalias(B_tensor) = prod(rF, trans(rF));
    double det_B;
    MathUtils<double>::InvertMatrix(B_tensor, inverse_B_tensor, det_B);

    rStrainVector[0] = 0.5 * (1.0 - inverse_B_tensor(0,0));
    rStrainVector[1] = 0.5 * (1.0 - inverse_B_tensor(1,1));
    rStrainVector[2] = -inverse_B_tensor(0,1);
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::AuxiliaryCalculateConstitutiveMatrixPK2(
    Matrix& rConstitutiveMatrix,
    const Vector& rStrain,
    const double Kappa,
    const double Mu)
{
    rConstitutiveMatrix.clear();

    const double crConstitutiveMatrix0 = 2*rStrain[0];
    const double crConstitutiveMatrix1 = rStrain[2]*rStrain[2];
    const double crConstitutiveMatrix2 = 4*rStrain[0];
    const double crConstitutiveMatrix3 = 2*rStrain[1];
    const double crConstitutiveMatrix4 = crConstitutiveMatrix3 + 1;
    const double crConstitutiveMatrix5 = crConstitutiveMatrix0 - crConstitutiveMatrix1 + crConstitutiveMatrix2*rStrain[1] + crConstitutiveMatrix4;
    const double crConstitutiveMatrix6 = std::pow(crConstitutiveMatrix5, 7.0/3.0);
    const double crConstitutiveMatrix7 = 1.0/crConstitutiveMatrix6;
    const double crConstitutiveMatrix8 = Kappa*std::cbrt(crConstitutiveMatrix5);
    const double crConstitutiveMatrix9 = crConstitutiveMatrix4*crConstitutiveMatrix8;
    const double crConstitutiveMatrix10 = 9*crConstitutiveMatrix9;
    const double crConstitutiveMatrix11 = crConstitutiveMatrix0 + crConstitutiveMatrix3 + 3;
    const double crConstitutiveMatrix12 = 12*rStrain[0]*rStrain[1] + 6*rStrain[0] + 6*rStrain[1] + 3;
    const double crConstitutiveMatrix13 = -3*crConstitutiveMatrix1 + crConstitutiveMatrix12;
    const double crConstitutiveMatrix14 = 4*Mu;
    const double crConstitutiveMatrix15 = Kappa*crConstitutiveMatrix6;
    const double crConstitutiveMatrix16 = Kappa*std::pow(crConstitutiveMatrix5, 4.0/3.0);
    const double crConstitutiveMatrix17 = crConstitutiveMatrix0 + 1;
    const double crConstitutiveMatrix18 = 4*crConstitutiveMatrix11*crConstitutiveMatrix4;
    const double crConstitutiveMatrix19 = crConstitutiveMatrix7*((2.0/9.0)*Mu*(crConstitutiveMatrix17*crConstitutiveMatrix18 - 3*crConstitutiveMatrix5*(crConstitutiveMatrix2 + 4*rStrain[1] + 5)) + crConstitutiveMatrix15 - crConstitutiveMatrix16 + crConstitutiveMatrix17*crConstitutiveMatrix9);
    const double crConstitutiveMatrix20 = 2*Mu;
    const double crConstitutiveMatrix21 = (1.0/9.0)*crConstitutiveMatrix7*rStrain[2];
    const double crConstitutiveMatrix22 = -crConstitutiveMatrix21*(crConstitutiveMatrix10 - crConstitutiveMatrix20*(crConstitutiveMatrix13 - crConstitutiveMatrix18));
    const double crConstitutiveMatrix23 = 9*crConstitutiveMatrix17*crConstitutiveMatrix8;
    const double crConstitutiveMatrix24 = -crConstitutiveMatrix21*(-crConstitutiveMatrix20*(-4*crConstitutiveMatrix11*crConstitutiveMatrix17 + crConstitutiveMatrix13) + crConstitutiveMatrix23);
    rConstitutiveMatrix(0,0)=crConstitutiveMatrix7*(crConstitutiveMatrix10 + crConstitutiveMatrix14*(2*crConstitutiveMatrix11*crConstitutiveMatrix4 - crConstitutiveMatrix13))*((2.0/9.0)*rStrain[1] + 1.0/9.0);
    rConstitutiveMatrix(0,1)=crConstitutiveMatrix19;
    rConstitutiveMatrix(0,2)=crConstitutiveMatrix22;
    rConstitutiveMatrix(1,0)=crConstitutiveMatrix19;
    rConstitutiveMatrix(1,1)=crConstitutiveMatrix7*((2.0/9.0)*rStrain[0] + 1.0/9.0)*(crConstitutiveMatrix14*(2*crConstitutiveMatrix11*crConstitutiveMatrix17 - crConstitutiveMatrix13) + crConstitutiveMatrix23);
    rConstitutiveMatrix(1,2)=crConstitutiveMatrix24;
    rConstitutiveMatrix(2,0)=crConstitutiveMatrix22;
    rConstitutiveMatrix(2,1)=crConstitutiveMatrix24;
    rConstitutiveMatrix(2,2)=crConstitutiveMatrix7*((1.0/9.0)*Mu*crConstitutiveMatrix11*(5*crConstitutiveMatrix1 + crConstitutiveMatrix12) + crConstitutiveMatrix1*crConstitutiveMatrix8 - 1.0/2.0*crConstitutiveMatrix15 + (1.0/2.0)*crConstitutiveMatrix16);
}

/***********************************************************************************/
/***********************************************************************************/

void HyperElasticSimoTaylorNeoHookeanPlaneStrain2D::AuxiliaryCalculatePK2Stress(
    Vector& rStressVector,
    const Vector& rStrain,
    const double Kappa,
    const double Mu)
{
    rStressVector.clear();

    const double crStressVector0 = 2*rStrain[1];
    const double crStressVector1 = crStressVector0 + 1;
    const double crStressVector2 = 2*rStrain[0];
    const double crStressVector3 = crStressVector1 + crStressVector2 + 4*rStrain[0]*rStrain[1] - (rStrain[2]*rStrain[2]);
    const double crStressVector4 = 1.0/crStressVector3;
    const double crStressVector5 = crStressVector1*crStressVector4;
    const double crStressVector6 = 3*Kappa;
    const double crStressVector7 = crStressVector2 + 1;
    const double crStressVector8 = crStressVector5*crStressVector7 - 3;
    const double crStressVector9 = 2*Mu;
    const double crStressVector10 = crStressVector9/std::cbrt(crStressVector3);
    const double crStressVector11 = crStressVector4*crStressVector7;
    rStressVector[0]=(1.0/2.0)*Kappa*crStressVector1 - 1.0/6.0*crStressVector10*(crStressVector4*(crStressVector1*crStressVector1) + crStressVector5 + crStressVector8) - 1.0/6.0*crStressVector5*crStressVector6;
    rStressVector[1]=(1.0/2.0)*Kappa*crStressVector7 - 1.0/6.0*crStressVector10*(crStressVector11 + crStressVector4*(crStressVector7*crStressVector7) + crStressVector8) - 1.0/6.0*crStressVector11*crStressVector6;
    rStressVector[2]=(1.0/6.0)*rStrain[2]*(crStressVector4*crStressVector6 - crStressVector6 + crStressVector9*(crStressVector0 + crStressVector2 + 3)/std::pow(crStressVector3, 4.0/3.0));
}

} // Namespace Kratos
