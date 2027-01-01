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
#include "axisym_updated_lagrangian.h"
#include "custom_utilities/structural_mechanics_math_utilities.hpp"

namespace Kratos
{
//******************************* CONSTRUCTOR ****************************************
//************************************************************************************

AxisymUpdatedLagrangian::AxisymUpdatedLagrangian(
    IndexType NewId,
    GeometryType::Pointer pGeometry
    )
        : UpdatedLagrangian( NewId, pGeometry )
{
    //DO NOT ADD DOFS HERE!!!
}

//************************************************************************************
//************************************************************************************

AxisymUpdatedLagrangian::AxisymUpdatedLagrangian(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties
    )
        : UpdatedLagrangian( NewId, pGeometry, pProperties )
{
}

//********************************* CREATE *******************************************
//************************************************************************************

Element::Pointer AxisymUpdatedLagrangian::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymUpdatedLagrangian>( NewId, GetGeometry().Create( ThisNodes ), pProperties );
}

//************************************************************************************
//************************************************************************************

Element::Pointer AxisymUpdatedLagrangian::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymUpdatedLagrangian>( NewId, pGeom, pProperties );
}

//******************************* DESTRUCTOR *****************************************
//************************************************************************************

AxisymUpdatedLagrangian::~AxisymUpdatedLagrangian()
{
}

//************************************************************************************
//************************************************************************************

Element::Pointer AxisymUpdatedLagrangian::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes
    ) const
{
    KRATOS_TRY

    AxisymUpdatedLagrangian::Pointer p_new_elem = Kratos::make_intrusive<AxisymUpdatedLagrangian>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));

    // Currently selected integration methods
    p_new_elem->SetIntegrationMethod(mThisIntegrationMethod);

    // The vector containing the constitutive laws
    p_new_elem->SetConstitutiveLawVector(mConstitutiveLawVector);

    // Cloning updated lagrangian database
    p_new_elem->CloneUpdatedLagrangianDatabase(mF0Computed, mDetF0, mF0);

    return p_new_elem;

    KRATOS_CATCH("");
}

//************************************************************************************
//************************************************************************************

int AxisymUpdatedLagrangian::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int check = UpdatedLagrangian::Check(rCurrentProcessInfo);

    const SizeType strain_size = GetProperties().GetValue(CONSTITUTIVE_LAW)->GetStrainSize();
    KRATOS_ERROR_IF_NOT(strain_size == 4) << "Wrong constitutive law used. This is an axisymmetric element! expected strain size is 4 (e.g. LinearElasticAxisym2DLaw), but it is " << strain_size << " (el id = " << this->Id() << ")" << std::endl;

    return check;

    KRATOS_CATCH("");
}

//************************************************************************************
//********************************* PROTECTED ****************************************
//************************************************************************************

double AxisymUpdatedLagrangian::GetIntegrationWeight(
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
    const IndexType PointNumber,
    const double detJ
    ) const
{
    // We calculate the axisymmetric coefficient
    Vector N;
    N = GetGeometry().ShapeFunctionsValues( N, IntegrationPoints[PointNumber].Coordinates() );
    const double radius = StructuralMechanicsMathUtilities::CalculateRadius(N, GetGeometry());
    const double thickness = (GetProperties().Has( THICKNESS ) == true) ? this->GetProperties()[THICKNESS] : 1.0;
    const double axi_sym_coefficient = 2.0 * Globals::Pi * radius/thickness;

    return axi_sym_coefficient * IntegrationPoints[PointNumber].Weight() * detJ;
}

//************************************************************************************
//************************************************************************************

double AxisymUpdatedLagrangian::GetReferenceIntegrationWeight(
    const GeometryType::IntegrationPointsArrayType& rThisIntegrationPoints,
    const IndexType PointNumber,
    const double detJ0
    ) const
{
    Vector N;
    N = GetGeometry().ShapeFunctionsValues( N, rThisIntegrationPoints[PointNumber].Coordinates() );
    const double radius = StructuralMechanicsMathUtilities::CalculateRadius(N, GetGeometry(), Initial);
    const double thickness = GetProperties().Has( THICKNESS ) ? GetProperties()[THICKNESS] : 1.0;

    return 2.0 * Globals::Pi * radius/thickness * rThisIntegrationPoints[PointNumber].Weight() * detJ0;
}

//************************************************************************************
//************************************************************************************

void AxisymUpdatedLagrangian::CalculateLumpedMassVector(
    VectorType& rLumpedMassVector,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    CalculateAxisymmetricLumpedMassVector(rLumpedMassVector);
}

//************************************************************************************
//************************************************************************************

void AxisymUpdatedLagrangian::save( Serializer& rSerializer ) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, UpdatedLagrangian );
}

//************************************************************************************
//************************************************************************************

void AxisymUpdatedLagrangian::load( Serializer& rSerializer )
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, UpdatedLagrangian );
}

} // Namespace Kratos


