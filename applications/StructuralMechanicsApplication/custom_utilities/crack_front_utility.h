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
#include <array>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class CrackFrontUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Energy release rate G, stress intensity factors and T-stress of a crack, from the results of any solid element
 * @details With theta an extension of the crack, equal to the direction b of propagation in the front and zero out of a ring, the domain integral is
 *
 *     G(theta) = int [ S : (grad u . grad theta) - W div theta ] dV                          elasticity
 *              + int [ (grad f . theta) . u + f . u div theta ] dV + the same in the lips    body forces f and loads t of the lips
 *              + int [ alpha tr(S) grad T . theta + rho a . (grad u . theta) ] dV            temperature and inertia
 *
 * It is linear in theta, so the integrals of each node are computed only once (they are its configurational forces) for all the extensions. In 2D there is only one.
 * In axisymmetric models it is divided by the length of the front. In 3D, theta_i = phi_i(s) b(s), with phi_i polynomials or functions with straight lines, and G(s) is the solution of
 *
 *     sum_j ( int phi_i phi_j ds ) G_j = G(theta_i)
 *
 * The intensity factors come from the interaction integral with the asymptotic solution of each mode, in the local basis of the front, and the T-stress with the one of a force in the tip,
 * which gives the strain in the direction b. The loads of the lips and the temperature in the front are subtracted from it.
 * These solutions are the ones of a straight front. In curved fronts they are used in the curvilinear axes of the front, and the terms of the equilibrium and of the compatibility that
 * they do not satisfy are added to the integral (M. Gosz, B. Moran, Eng. Fract. Mech. 69, 2002). The change of the intensity factors along the front is not in these terms.
 *
 * In G there is no term of the ends of the front, which must be free or in a plane of symmetry. In the intensity factors there is one, with the elastic stress.
 *
 * The material must be isotropic for the intensity factors. With plasticity, the integral is the J of Rice if W is the accumulated work, see Update. It only has
 * its meaning with loads that always increase, which can be checked with GetNonProportionality.
 *
 * With an initial state, as the residual stress of a weld, SetInitialState must be called before the crack is opened. Then eps_0 is the part of the strain at that moment that does not come from the
 * stress (plastic, thermal...), W = s_0 : eps_e0 / 2 + int s : d eps, and the integral has the term that Lei, O'Dowd and Webster (2000) propose, without which it changes with the ring:
 *
 *     + int [ S : (grad eps_0 . theta) ] dV
 *
 * The same one is in the interaction integrals. Its gradient comes from the values in the nodes, which are the mean of the linear functions that fit each element.
 *
 * Settings:
 * - "crack_front_part": nodes of the front. In 3D they are sorted with its lines, or with the edges of the elements if there are not conditions.
 * - "crack_lips_part": nodes of the two lips. Its conditions are only needed if they have loads.
 * - "ring_radii": [inner, outer], or a list of them. Theta is constant up to the inner radius.
 * - "crack_normal": by default it is the one of the plane that fits the lips near the front. The positive sign of K_II and K_III depends on it. By default it is the one that
 *   has a positive largest component, or the direction b with a turn of 90 degrees in 2D.
 * - "symmetry": the model is only a half, and the crack is in the plane of symmetry.
 * - "smoothing": {"type" : "legendre", "degree" : 5}, or {"type" : "linear", "number_of_points" : 0}, where 0 uses the nodes of the front (without the ones in the middle of the edges).
 *   In the closed fronts the polynomials are replaced by trigonometric functions of the same degree.
 * - "accumulated_work": W is the work given by Update in each step, instead of the linear elastic energy
 * - "initial_strain_inner_radius": the gradient of eps_0 is zero nearer to the front than this distance. It is useful if the initial strain is not smooth there, and about three elements are enough
 * - "finite_strain": the elements use large displacements. The integral is in the initial position, and it needs the accumulated work
 *
 * References: P. Destuynder, M. Djaoua, S. Lescure, J. Mec. Theor. Appl. 2, 1983. J.F. Yau, S.S. Wang, H.T. Corten, J. Appl. Mech. 47, 1980.
 * F.Z. Li, C.F. Shih, A. Needleman, Eng. Fract. Mech. 21, 1985. T. Nakamura, D.M. Parks, Int. J. Solids Struct. 29, 1992 (T-stress).
 * Y. Lei, N.P. O'Dowd, G.A. Webster, Int. J. Fracture 106, 2000 (initial state).
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CrackFrontUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(CrackFrontUtility);

    using Array3 = array_1d<double, 3>;

    /// Local basis of a point of the front: b (propagation), n (normal to the crack) and t = b x n
    struct FrontPoint
    {
        Array3 Coordinates = ZeroVector(3);
        Array3 Direction = ZeroVector(3);
        Array3 Normal = ZeroVector(3);
        Array3 Tangent = ZeroVector(3);
        double Abscissa = 0.0;
        double Curvature = 0.0;     /// In the plane of the crack. It is positive if the center is behind the front, as in a crack with the shape of a coin
    };

    CrackFrontUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    std::size_t GetNumberOfRings() const { return mRings.size(); }

    /// Identifiers of the nodes of the front in order
    const std::vector<std::size_t>& GetNodeIds() const { return mNodeIds; }

    const std::vector<FrontPoint>& GetFront() const { return mFront; }

    double GetLength() const { return mLength; }

    bool IsClosed() const { return mIsClosed; }

    /// If not, the intensity factors are the ones of plane strain
    bool IsPlaneStress() const { return mIsPlaneStress; }

    /**
     * @brief Results in each node of the front
     * @return One row for each node, with s, G, K_I, K_II, K_III and T. Without "compute_modes" the last four are zero
     */
    Matrix Calculate(
        const std::size_t RingIndex,
        const bool ComputeModes);

    /**
     * @brief Results of each vibration mode, from EIGENVECTOR_MATRIX
     * @details The intensity factors of a linear dynamic analysis are the sum of the ones of the modes (columns 2 to 5) multiplied by the modal displacements.
     * G is not linear: it is the one of the mode alone. The sum only has sense while the crack is open, with K_I > 0. DISPLACEMENT and ACCELERATION do not change.
     * @param rEigenvalues Squares of the angular frequencies, for the inertia
     */
    std::vector<Matrix> CalculateModes(
        const Vector& rEigenvalues,
        const std::size_t RingIndex);

    /**
     * @brief Intensity factors from the displacements of the lips
     * @details The displacement with respect to the front, divided by the square root of the distance, is fitted with a straight line, and its value in the front gives K
     * @return One row for each node of the front, with s, K_I, K_II and K_III
     */
    Matrix CalculateWithDisplacementExtrapolation(const double MaximumDistance);

    /// Adds the work of the last step. It must be called at the end of each one if "accumulated_work" is true
    void Update();

    /// The present state is the initial one of the crack, see the class. In the accumulated work it takes the place of Update in this step
    void SetInitialState();

    bool HasInitialState() const { return !mInitialStrains.empty(); }

    /// Largest value in the time of 1 - s : ds / (|s| |ds|), with s the deviator of the stress. It is the average in the rings with the weight |s| |ds|, because in the points with little
    /// stress the value has no meaning. It is 0 with proportional loads, and 2 if all the ring unloads
    double GetNonProportionality() const { return mNonProportionality; }

    /**
     * @brief Moves the nodes in the middle of the edges that start in the front to a quarter of their length
     * @details With quadratic elements, the displacement then has the square root of the distance, R. S. Barsoum, Int. J. Numer. Meth. Eng. 10, 1976
     * @return The number of nodes moved
     */
    static std::size_t MoveMidNodesToQuarterPoints(
        ModelPart& rModelPart,
        const ModelPart& rFrontModelPart);

private:
    static constexpr std::size_t NumberOfIntegrals = 5; /// G, three modes and T

    using NodalIntegralsType = std::array<Array3, NumberOfIntegrals>;
    using Matrix3 = BoundedMatrix<double, 3, 3>;

    /// Closest point of the front
    struct Projection
    {
        double Distance = 0.0;
        FrontPoint Point;
    };

    /// Kinematics and stress of an integration point
    struct PointState
    {
        Matrix3 Stress = ZeroMatrix(3, 3);      /// First Piola-Kirchhoff [direction, face], or Cauchy in small strain
        Matrix3 Gradient = ZeroMatrix(3, 3);    /// [i, j] = d u_i / d x_j
        Matrix3 Deviator = ZeroMatrix(3, 3);
        double Temperature = 0.0;
        double Work = 0.0;
    };

    /// Geometry of an integration point
    struct PointGeometry
    {
        Vector N;
        Matrix DN_DX;
        Array3 Coordinates = ZeroVector(3);
        double Weight = 0.0;
    };

    /// Solution of a mode in a point, with the curvature of the front
    struct AuxiliaryFields
    {
        Array3 Displacement = ZeroVector(3);
        Matrix3 Gradient = ZeroMatrix(3, 3);
        Matrix3 StraightGradient = ZeroMatrix(3, 3);    /// The one of a straight front, related with the stress
        Matrix3 Stress = ZeroMatrix(3, 3);
        Array3 StressDivergence = ZeroVector(3);
        double Curvature = 0.0;                         /// Inverse of the distance to the axis of the front
        Array3 Radial = ZeroVector(3);                  /// Axes of the curvature
        Array3 Hoop = ZeroVector(3);
    };

    /// Face of an element where the front ends
    struct EndFace
    {
        std::size_t ElementIndex;
        Geometry<Node>::Pointer pGeometry;
        Matrix LocalCoordinates;    /// The ones of its nodes in the element
        Array3 Normal;
    };

    /// Elastic constants for the asymptotic solutions
    struct ElasticConstants
    {
        double YoungModulus = 0.0;
        double PoissonRatio = 0.0;
        double ShearModulus = 0.0;
        double Kappa = 0.0;
        double Lambda = 0.0;                    /// The one of the plane problem
        double Expansion = 0.0;
        double ReferenceTemperature = 0.0;
    };

    ModelPart& mrModelPart;
    ModelPart& mrFrontModelPart;
    ModelPart* mpLipsModelPart = nullptr;
    std::vector<std::array<double, 2>> mRings;
    double mMaximumRadius = 0.0;
    bool mSymmetry;
    bool mAccumulatedWork;
    bool mFiniteStrain;
    bool mIsPlaneStress = false;
    bool mIsAxisymmetric = false;
    bool mHasElasticConstants = false;
    std::size_t mDimension;
    std::string mSmoothingType;
    std::size_t mSmoothingDegree;
    std::size_t mSmoothingPoints;

    std::vector<std::size_t> mNodeIds;
    std::vector<FrontPoint> mFront;
    std::vector<bool> mIsCorner;
    bool mIsClosed = false;
    double mLength = 0.0;
    double mThickness = 1.0;
    ElasticConstants mConstants;
    double mNonProportionality = 0.0;
    std::unordered_map<std::size_t, std::array<double, 2>> mFrontNormalStress; /// Sum of the stress that the loads of the lips make in each node of the front, and number of conditions

    std::vector<Element*> mElements;                                /// The ones of the largest ring
    std::unordered_map<std::size_t, std::size_t> mNodeIndices;      /// Position of their nodes in the next vectors
    std::vector<Node*> mNodes;
    std::vector<Projection> mProjections;
    std::vector<EndFace> mEndFaces;
    std::vector<std::vector<PointState>> mHistory;                  /// For the accumulated work
    std::vector<std::vector<Matrix3>> mInitialStrains;              /// eps_0 of the integration points. Empty if there is not an initial state
    std::vector<Matrix3> mNodalInitialStrains;
    std::vector<double> mInitialTemperatures;                       /// In the nodes
    double mInitialStrainRadius;

    void CreateFront(Parameters ThisParameters);

    void SortFrontNodes();

    void CalculateLocalBases(Parameters ThisParameters);

    void SelectElements();

    void ReadMaterial();

    Projection Project(const Array3& rPoint) const;

    static void CalculateGeometry(
        const Geometry<Node>& rGeometry,
        const GeometryData::IntegrationMethod Method,
        const bool IsAxisymmetric,
        std::vector<PointGeometry>& rPoints);

    void CalculateStates(
        Element& rElement,
        const std::vector<PointGeometry>& rGeometry,
        std::vector<PointState>& rStates) const;

    /// Gradient of the displacement of an asymptotic solution of a straight front, and the displacement, in the global axes. Mode 3 is the one of a force in the front
    void CalculateAsymptoticSolution(
        const std::size_t Mode,
        const Projection& rProjection,
        const Array3& rPoint,
        const double Side,
        Array3& rDisplacement,
        Matrix3& rGradient) const;

    void CalculateAuxiliaryFields(
        const std::size_t Mode,
        const Array3& rPoint,
        const double Side,
        AuxiliaryFields& rFields) const;

    /// Faces with a normal near the direction of the front: free surfaces or planes of symmetry
    void FindEndFaces();

    /// The modes do not satisfy the conditions of these faces, so their work is in the integral
    void AddEndFace(
        const EndFace& rFace,
        std::vector<NodalIntegralsType>& rIntegrals) const;

    void AddElement(
        const std::size_t ElementIndex,
        const bool ComputeModes,
        std::vector<NodalIntegralsType>& rIntegrals) const;

    void AddLipLoads(
        Condition& rCondition,
        const bool ComputeModes,
        std::vector<NodalIntegralsType>& rIntegrals);

    /// Values of the functions of the smoothing in a point of the front
    std::vector<double> CalculateSmoothingFunctions(const double Abscissa) const;

    /// Derivative of the displacement along the front, in its direction
    std::vector<double> CalculateTangentStrain() const;

    /// 1 if the nodes of an entity are in the side of the normal, and -1 in the other one
    double CalculateSide(const Geometry<Node>& rGeometry) const;
};

} // namespace Kratos
