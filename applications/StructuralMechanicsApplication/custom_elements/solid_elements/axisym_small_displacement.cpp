// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "axisym_small_displacement.h"
#include "custom_utilities/structural_mechanics_math_utilities.hpp"

namespace Kratos
{

//******************************* CONSTRUCTOR ****************************************
//************************************************************************************

AxisymSmallDisplacement::AxisymSmallDisplacement(
    IndexType NewId,
    GeometryType::Pointer pGeometry
    )
        : SmallDisplacement( NewId, pGeometry )
{
    //DO NOT ADD DOFS HERE!!!
}

//************************************************************************************
//************************************************************************************

AxisymSmallDisplacement::AxisymSmallDisplacement(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties
    )
        : SmallDisplacement( NewId, pGeometry, pProperties )
{
}

//********************************* CREATE *******************************************
//************************************************************************************

Element::Pointer AxisymSmallDisplacement::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymSmallDisplacement>( NewId, GetGeometry().Create( ThisNodes ), pProperties );
}

//************************************************************************************
//************************************************************************************

Element::Pointer AxisymSmallDisplacement::Create(
    IndexType NewId,
        GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymSmallDisplacement>( NewId, pGeom, pProperties );
}

//******************************* DESTRUCTOR *****************************************
//************************************************************************************

AxisymSmallDisplacement::~AxisymSmallDisplacement()
{
}

//************************************************************************************
//************************************************************************************

Element::Pointer AxisymSmallDisplacement::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes
    ) const
{
    KRATOS_TRY

    AxisymSmallDisplacement::Pointer p_new_elem = Kratos::make_intrusive<AxisymSmallDisplacement>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));

    // Currently selected integration methods
    p_new_elem->SetIntegrationMethod(mThisIntegrationMethod);

    // The vector containing the constitutive laws
    p_new_elem->SetConstitutiveLawVector(mConstitutiveLawVector);

    return p_new_elem;

    KRATOS_CATCH("");
}

//************************************************************************************
//************************************************************************************

int AxisymSmallDisplacement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int check = SmallDisplacement::Check(rCurrentProcessInfo);

    const SizeType strain_size = GetProperties().GetValue(CONSTITUTIVE_LAW)->GetStrainSize();
    KRATOS_ERROR_IF_NOT(strain_size == 4) << "Wrong constitutive law used. This is an axisymmetric element! expected strain size is 4 (e.g. LinearElasticAxisym2DLaw), but it is " << strain_size << " (el id = " << this->Id() << ")" << std::endl;

    return check;

    KRATOS_CATCH("");
}

//************************************************************************************
//********************************* PROTECTED ****************************************
//************************************************************************************

void AxisymSmallDisplacement::CalculateB(
    Matrix& rB,
    const Matrix& DN_DX,
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
    const IndexType PointNumber
    ) const
{
    KRATOS_TRY;

    const unsigned int NumberOfNodes = GetGeometry().PointsNumber();

    Vector N;
    N = GetGeometry().ShapeFunctionsValues( N, IntegrationPoints[PointNumber].Coordinates() );
    const double Radius = StructuralMechanicsMathUtilities::CalculateRadius(N, GetGeometry(), Initial);

    rB.clear();

    for ( unsigned int i = 0; i < NumberOfNodes; i++ )
    {
        const unsigned int index = 2 * i;

        rB(0, index + 0) = DN_DX(i, 0);
        rB(1, index + 1) = DN_DX(i, 1);
        rB(2, index + 0) = N[i]/Radius;
        rB(3, index + 0) = DN_DX(i, 1);
        rB(3, index + 1) = DN_DX(i, 0);
    }

    KRATOS_CATCH( "" )
}


//************************************************************************************
//************************************************************************************

void AxisymSmallDisplacement::ComputeEquivalentF(
    Matrix& rF,
    const Vector& rStrainVector
    ) const
{
    if (rF.size1() != 3 || rF.size2() != 3) {
        rF.resize(3, 3, false);
    }
    noalias(rF) = IdentityMatrix(3);
    rF(0,0) = 1.0 + rStrainVector[0];
    rF(0,1) = 0.5 * rStrainVector[3];
    rF(1,0) = 0.5 * rStrainVector[3];
    rF(1,1) = 1.0 + rStrainVector[1];
    rF(2,2) = 1.0 + rStrainVector[2];
}

//************************************************************************************
//************************************************************************************

double AxisymSmallDisplacement::GetIntegrationWeight(
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
    const IndexType PointNumber,
    const double detJ
    ) const
{
    // We calculate the axisymmetric coefficient
    Vector N;
    N = GetGeometry().ShapeFunctionsValues( N, IntegrationPoints[PointNumber].Coordinates() );
    const double radius = StructuralMechanicsMathUtilities::CalculateRadius(N, GetGeometry(), Initial);
    const double thickness = (GetProperties().Has( THICKNESS ) == true) ? this->GetProperties()[THICKNESS] : 1.0;
    const double axi_sym_coefficient = 2.0 * Globals::Pi * radius/thickness;

    return axi_sym_coefficient * IntegrationPoints[PointNumber].Weight() * detJ;
}

//************************************************************************************
//************************************************************************************

void AxisymSmallDisplacement::CalculateLumpedMassVector(
    VectorType& rLumpedMassVector,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CalculateAxisymmetricLumpedMassVector(rLumpedMassVector);
}


//************************************************************************************
//************************************************************************************

void AxisymSmallDisplacement::save( Serializer& rSerializer ) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, SmallDisplacement );
}

//************************************************************************************
//************************************************************************************

void AxisymSmallDisplacement::load( Serializer& rSerializer )
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, SmallDisplacement );
}

} // Namespace Kratos


