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
#include "axisym_total_lagrangian.h"
#include "custom_utilities/structural_mechanics_math_utilities.hpp"

namespace Kratos
{
//******************************* CONSTRUCTOR ****************************************
//************************************************************************************

AxisymTotalLagrangian::AxisymTotalLagrangian(
    IndexType NewId,
    GeometryType::Pointer pGeometry
    )
        : TotalLagrangian( NewId, pGeometry )
{
    //DO NOT ADD DOFS HERE!!!
}

//************************************************************************************
//************************************************************************************

AxisymTotalLagrangian::AxisymTotalLagrangian(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties
    )
        : TotalLagrangian( NewId, pGeometry, pProperties )
{
}

//********************************* CREATE *******************************************
//************************************************************************************

Element::Pointer AxisymTotalLagrangian::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymTotalLagrangian>( NewId, GetGeometry().Create( ThisNodes ), pProperties );
}

//************************************************************************************
//************************************************************************************

Element::Pointer AxisymTotalLagrangian::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<AxisymTotalLagrangian>( NewId, pGeom, pProperties );
}

//******************************* DESTRUCTOR *****************************************
//************************************************************************************

AxisymTotalLagrangian::~AxisymTotalLagrangian()
{
}

//************************************************************************************
//********************************* PROTECTED ****************************************
//************************************************************************************

double AxisymTotalLagrangian::GetIntegrationWeight(
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
    const IndexType PointNumber,
    const double detJ
    ) const
{
    // We calculate the axisymmetric coefficient in the original configuration
    Vector N;
    N = GetGeometry().ShapeFunctionsValues( N, IntegrationPoints[PointNumber].Coordinates() );
    const double radius = StructuralMechanicsMathUtilities::CalculateOriginalRadius(N, GetGeometry());
    const double thickness = (GetProperties().Has( THICKNESS ) == true) ? this->GetProperties()[THICKNESS] : 1.0;
    const double axi_sym_coefficient = 2.0 * Globals::Pi * radius/thickness;

    return axi_sym_coefficient * IntegrationPoints[PointNumber].Weight() * detJ;
}

//************************************************************************************
//************************************************************************************

double AxisymTotalLagrangian::GetIntegrationWeightDerivative(
    const GeometryType::IntegrationPointsArrayType& rThisIntegrationPoints,
    const IndexType PointNumber,
    const double detJ0,
    const double detJ0Deriv,
    const ShapeParameter Deriv
    ) const
{
    double weight_derivative = GetIntegrationWeight(rThisIntegrationPoints, PointNumber, detJ0Deriv);
    if (Deriv.Direction == 0) {
        // The weight is proportional to the radius
        Vector N;
        N = GetGeometry().ShapeFunctionsValues(N, rThisIntegrationPoints[PointNumber].Coordinates());
        const double radius = StructuralMechanicsMathUtilities::CalculateOriginalRadius(N, GetGeometry());
        weight_derivative += GetIntegrationWeight(rThisIntegrationPoints, PointNumber, detJ0) * N[Deriv.NodeIndex] / radius;
    }
    return weight_derivative;
}

//************************************************************************************
//************************************************************************************

bool AxisymTotalLagrangian::IsAxisymmetric() const
{
    return GetProperties().GetValue(CONSTITUTIVE_LAW)->GetStrainSize() == 4;
}

//************************************************************************************
//************************************************************************************

void AxisymTotalLagrangian::save( Serializer& rSerializer ) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, TotalLagrangian );
}

//************************************************************************************
//************************************************************************************

void AxisymTotalLagrangian::load( Serializer& rSerializer )
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, TotalLagrangian );
}

} // Namespace Kratos


