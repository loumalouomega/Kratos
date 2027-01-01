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


// System includes
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "linear_solvers/linear_solver.h"
#include "spaces/default_spaces.h"

namespace Kratos
{

/**
 * @class PeriodicCellHomogenizationUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Equivalent properties of a periodic cell of linear materials, and recovery of its local fields
 * @details The cell is the box of the nodes of the model part. It can have voids, and the opposite faces must have the same mesh. The problem of each load case k, with the free strain E_k, is
 *
 *     < e(v) : C : (E_k + e(X_k)) > = 0    for all the periodic v
 *
 * and the equivalent stiffness is < (E_k + e(X_k)) : C : (E_l + e(X_l)) >, where <.> is the integral divided by the volume of the whole box. It is symmetric, and in the solution it is equal to the average of the stress.
 * "cell_type" is:
 *
 *   - "solid": 2D or 3D cell, periodic in all the directions. The strains are the unit ones.
 *   - "plate": 3D cell, periodic in X and Y, with the faces in Z free. The strains are E_k (membrane) and z E_k (bending), with z from the centre of the box, and the averages are divided by the area. The order is
 *     XX, YY, XY, KXX, KYY, KXY, and the shear forces are YZ, XZ. The transverse shear stiffness comes from the energy of the body forces made with the stresses of bending, f_1 = 2/3 s(M11) e1 + 1/3 s(M12) e2 and
 *     f_2 = 2/3 s(M22) e2 + 1/3 s(M12) e1, where s(M) is the stress of a unit moment. In a uniform plate it is 5/6 mu h.
 *
 * With "symmetry_planes" the model part is the part of a solid cell between its planes of symmetry (one eighth in 3D), and there are simple supports in the faces instead of the periodicity.
 * The thermal expansion, the conductivity and the pressure of the fluid in the voids are optional.
 * The stiffness of the materials is the CONSTITUTIVE_MATRIX of the integration points of the elements, and the other parameters are THERMAL_EXPANSION_COEFFICIENT, CONDUCTIVITY, DENSITY and SPECIFIC_HEAT of the properties.
 *
 * References: R. Hill, Proceedings of the Royal Society A 326 (1972) 131-147; D. Caillerie, Mathematical Methods in the Applied Sciences 6 (1984) 159-191
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) PeriodicCellHomogenizationUtility
{
public:
    using IndexType = std::size_t;

    using SparseSpaceType = TDefaultSparseSpace<double>;

    using LocalSpaceType = TDefaultDenseSpace<double>;

    using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;

    KRATOS_CLASS_POINTER_DEFINITION(PeriodicCellHomogenizationUtility);

    /**
     * @param rModelPart The cell
     * @param ThisParameters See GetDefaultParameters
     * @param pLinearSolver By default it is a direct solver that is only efficient for small cells. The other solvers make one factorisation for all the cases
     */
    PeriodicCellHomogenizationUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters,
        LinearSolverType::Pointer pLinearSolver = nullptr);

    /// It solves the problems of the cell with the current temperature of the nodes
    void Calculate();

    /// Equivalent stiffness. In the plates it is 8x8
    const Matrix& GetStiffness() const { return mStiffness; }

    /// Averages of the stresses of each case, one for each column. They are equal to the first 3 or 6 columns of the stiffness
    const Matrix& GetAveragedStresses() const { return mAveragedStresses; }

    /// Free strain by degree, or zeros if there is no expansion
    const Vector& GetThermalExpansion() const { return mThermalExpansion; }

    /// The macroscopic stress is C E - p b, where p is the pressure in the voids
    const Vector& GetPressureCoefficients() const { return mPressureCoefficients; }

    const Matrix& GetConductivity() const { return mConductivity; }

    /// Mass by unit of volume, or of area in the plates
    double GetDensity() const { return mDensity; }

    /// Product of the density and the specific heat, by unit of volume or area
    double GetHeatCapacity() const { return mHeatCapacity; }

    /// Volume of the material divided by the volume of the box
    double GetVolumeFraction() const { return mVolumeFraction; }

    double GetThickness() const { return mUpperCorner[2] - mLowerCorner[2]; }

    /**
     * @brief Displacements and stresses of the cell from the macroscopic stresses
     * @details They are DISPLACEMENT in the nodes and CAUCHY_STRESS_VECTOR (the average of the element) in the non historical database of the elements
     * @param rStress Macroscopic stresses. In the plates they are the 8 forces and moments
     * @param TemperatureIncrement From the temperature without thermal strains
     * @param Pressure In the voids
     * @return The stress of each integration point, one for each row, with the elements in the order of the model part
     */
    Matrix Recover(
        const Vector& rStress,
        const double TemperatureIncrement = 0.0,
        const double Pressure = 0.0);

    /// Coordinates and weight of the integration points, in the same order of Recover
    Matrix GetIntegrationPoints() const;

    static Parameters GetDefaultParameters();

private:
    using GeometryType = Geometry<Node>;

    using PointStrainsType = std::function<void(const IndexType, const array_1d<double, 3>&, Matrix&)>;

    ModelPart& mrModelPart;
    LinearSolverType::Pointer mpLinearSolver;
    bool mIsPlate, mHasSymmetryPlanes, mReuseFactorization;
    std::string mVoidModelPartName;
    IndexType mDimension, mStrainSize;
    array_1d<double, 3> mLowerCorner, mUpperCorner, mCentre;
    double mVolume;                                     /// Of the box. In the plates it is the area
    std::unordered_map<IndexType, IndexType> mNodeIndices;
    std::vector<IndexType> mMasters;                    /// Node that has the displacements of each node
    std::vector<const Element*> mElements;
    std::vector<IndexType> mOffsets;                    /// First integration point of each element

    std::vector<Matrix> mPointStiffness;
    Matrix mStrainCorrectors, mThermalCorrector, mPressureCorrector, mShearCorrectors;  /// One column for each case
    Matrix mFreeShearStrains;                           /// Strains of the plate without forces in the cases of shear
    Matrix mStiffness, mAveragedStresses, mConductivity;
    Vector mThermalExpansion, mPressureCoefficients;
    double mDensity = 0.0, mHeatCapacity = 0.0, mVolumeFraction = 0.0;
    bool mHasExpansion = false;

    void FindMasters(const double Tolerance);

    IndexType GetNumberOfStrains() const { return mIsPlate ? 6 : mStrainSize; }

    /// Strains of the unit cases in a point
    void CalculateUnitStrains(
        const array_1d<double, 3>& rCoordinates,
        Matrix& rStrains) const;

    double GetExpansionCoefficient(const Element& rElement) const;

    /// Component of the displacement that is zero in the faces of a direction
    bool IsFixedInSymmetryFaces(
        const IndexType Component,
        const IndexType Direction,
        const std::optional<std::pair<IndexType, IndexType>>& rShear) const;

    /// Solution for several cases. The result has one row for each component of each node
    Matrix Solve(
        const IndexType NumberOfComponents,
        const std::function<bool(const IndexType, const IndexType)>& rIsFixedInFace,
        const std::function<void(const IndexType, Matrix&)>& rPointMatrix,
        const IndexType NumberOfCases,
        const PointStrainsType& rPointStrains,
        const Matrix* pForces) const;

    void CalculateOperator(
        const IndexType NumberOfComponents,
        const Matrix& rDN_DX,
        Matrix& rB) const;

    /// Loop in the integration points, in parallel in the elements: (point, element index, N, B, weight, coordinates)
    template<class TFunction>
    void ForEachPoint(
        const IndexType NumberOfComponents,
        const IndexType ElementIndex,
        const TFunction& rFunction) const;

    /// Values of the nodes of an element
    Matrix GetElementValues(
        const IndexType NumberOfComponents,
        const GeometryType& rGeometry,
        const Matrix& rValues) const;

    Matrix CalculateVoidForces() const;

    /// Strains of all the cases: unit strains, thermal, pressure and shear
    void CalculateTotalStrains(
        const IndexType ElementIndex,
        const array_1d<double, 3>& rCoordinates,
        const Matrix& rB,
        Matrix& rStrains) const;

    void CalculateConductivity();

    void CalculateShearStiffness();
};

} // namespace Kratos
