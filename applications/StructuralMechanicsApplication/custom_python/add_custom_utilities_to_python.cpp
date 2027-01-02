// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes

// External includes

// Project includes
#include "custom_python/add_custom_utilities_to_python.h"
#include "spaces/default_spaces.h"

//Utilities
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/fatigue_analysis_utility.h"
#include "custom_utilities/multiaxial_fatigue_utility.h"
#include "custom_utilities/smallest_enclosing_ball.h"
#include "custom_utilities/reinforcement_design_utility.h"
#include "custom_utilities/reinforcement_verification_utility.h"
#include "custom_utilities/concrete_section_interaction.h"
#include "custom_utilities/section_properties_utility.h"
#include "custom_utilities/energy_balance_utility.h"
#include "custom_utilities/section_forces_utility.h"
#include "custom_utilities/step_control_utility.h"
#include "custom_utilities/rotating_body_load_utility.h"
#include "custom_utilities/rotor_dynamics_utility.h"
#include "custom_utilities/crack_front_utility.h"
#include "custom_utilities/absorbing_boundary_utility.h"
#include "custom_utilities/crack_insertion_utility.h"
#include "custom_utilities/simplex_mesh_editor.h"
#include "custom_utilities/phase_field_utility.h"
#include "custom_utilities/interface_insertion_utility.h"
#include "custom_utilities/local_approach_fracture_utility.h"
#include "custom_utilities/complex_modulus_utility.h"
#include "custom_utilities/modal_basis_utility.h"
#include "custom_utilities/stability_analysis_utility.h"
#include "custom_utilities/periodic_cell_homogenization_utility.h"
#include "custom_utilities/embedded_entity_utility.h"
#include "custom_utilities/junction_utility.h"
#include "custom_utilities/modal_transient_analysis.h"
#include "custom_utilities/notch_energy_utility.h"
#include "custom_utilities/rayleigh_damping_coefficients_utilities.h"
#include "custom_utilities/explicit_integration_utilities.h"
#include "custom_utilities/project_vector_on_surface_utility.h"
#include "custom_utilities/perturb_geometry_sparse_utility.h"
#include "custom_utilities/perturb_geometry_subgrid_utility.h"

namespace Kratos::Python {

void AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    // The real system space follows the configure-time selected linear-algebra backend
    typedef TDefaultSparseSpace<double> SparseSpaceType;
    typedef TDefaultDenseSpace<double> LocalSpaceType;

    // Base types
    typedef LinearSolver<SparseSpaceType, LocalSpaceType > LinearSolverTypeSparse;
    typedef LinearSolverTypeSparse::Pointer LinearSolverPointerTypeSparse;

    typedef LinearSolver<LocalSpaceType, LocalSpaceType > LinearSolverTypeDense;
    typedef LinearSolverTypeDense::Pointer LinearSolverPointerTypeDense;

    // RayleighDampingCoefficientsUtilities
    m.def("ComputeDampingCoefficients",&RayleighDampingCoefficientsUtilities::ComputeDampingCoefficients);

    // ExplicitIntegrationUtilities
    m.def("CalculateDeltaTime",&ExplicitIntegrationUtilities::CalculateDeltaTime);

    // ElementResultsUtilities
    auto element_results_utilities = m.def_submodule("ElementResultsUtilities", "Integrals of the results of the elements");
    element_results_utilities.def("CalculateIntegral", &ElementResultsUtilities::CalculateIntegral);
    element_results_utilities.def("CalculateStresses", [](Element& rElement, const ProcessInfo& rProcessInfo) {
        std::vector<ElementResultsUtilities::SymmetricTensorType> stresses;
        ElementResultsUtilities::CalculateStresses(rElement, stresses, rProcessInfo);
        return stresses;
    }, py::arg("element"), py::arg("process_info"), "Cauchy stress of each integration point of a solid element: XX, YY, ZZ, XY, YZ, XZ");
    element_results_utilities.def("CalculateWeights", &ElementResultsUtilities::CalculateWeights);
    element_results_utilities.def("GetResults", &ElementResultsUtilities::GetResults<double>);
    element_results_utilities.def("GetResultsLayout", &ElementResultsUtilities::GetResultsLayout<double>);
    element_results_utilities.def("GetResults", &ElementResultsUtilities::GetResults<array_1d<double, 3>>);
    element_results_utilities.def("GetResultsLayout", &ElementResultsUtilities::GetResultsLayout<array_1d<double, 3>>);
    element_results_utilities.def("GetResults", &ElementResultsUtilities::GetResults<Vector>);
    element_results_utilities.def("GetResultsLayout", &ElementResultsUtilities::GetResultsLayout<Vector>);
    element_results_utilities.def("GetResults", &ElementResultsUtilities::GetResults<Matrix>);
    element_results_utilities.def("GetResultsLayout", &ElementResultsUtilities::GetResultsLayout<Matrix>);

    // Energy release rate and stress intensity factors
    py::class_<InterfaceInsertionUtility>(m, "InterfaceInsertionUtility")
        .def_static("Insert", &InterfaceInsertionUtility::Insert);

    const auto get_vectors = [](const CrackFrontUtility& rSelf, const array_1d<double, 3> CrackFrontUtility::FrontPoint::* pMember) {
        const auto& r_front = rSelf.GetFront();
        Matrix values(r_front.size(), 3);
        for (std::size_t i = 0; i < r_front.size(); ++i) for (std::size_t j = 0; j < 3; ++j) values(i, j) = (r_front[i].*pMember)[j];
        return values;
    };
    py::class_<CrackFrontUtility, CrackFrontUtility::Pointer>(m, "CrackFrontUtility")
        .def(py::init<ModelPart&, Parameters>(), py::arg("model_part"), py::arg("settings"))
        .def_static("GetDefaultParameters", &CrackFrontUtility::GetDefaultParameters)
        .def("GetNumberOfRings", &CrackFrontUtility::GetNumberOfRings)
        .def("GetNodeIds", &CrackFrontUtility::GetNodeIds)
        .def("GetLength", &CrackFrontUtility::GetLength)
        .def("IsClosed", &CrackFrontUtility::IsClosed)
        .def("IsPlaneStress", &CrackFrontUtility::IsPlaneStress)
        .def("GetAbscissas", [](const CrackFrontUtility& rSelf) {
            std::vector<double> values;
            for (const auto& r_point : rSelf.GetFront()) values.push_back(r_point.Abscissa);
            return values;
        })
        .def("GetCoordinates", [get_vectors](const CrackFrontUtility& rSelf) { return get_vectors(rSelf, &CrackFrontUtility::FrontPoint::Coordinates); })
        .def("GetDirections", [get_vectors](const CrackFrontUtility& rSelf) { return get_vectors(rSelf, &CrackFrontUtility::FrontPoint::Direction); })
        .def("GetNormals", [get_vectors](const CrackFrontUtility& rSelf) { return get_vectors(rSelf, &CrackFrontUtility::FrontPoint::Normal); })
        .def("GetTangents", [get_vectors](const CrackFrontUtility& rSelf) { return get_vectors(rSelf, &CrackFrontUtility::FrontPoint::Tangent); })
        .def("Calculate", &CrackFrontUtility::Calculate, py::arg("ring_index") = 0, py::arg("compute_modes") = true)
        .def("CalculateModes", &CrackFrontUtility::CalculateModes, py::arg("eigenvalues"), py::arg("ring_index") = 0)
        .def("CalculateWithDisplacementExtrapolation", &CrackFrontUtility::CalculateWithDisplacementExtrapolation)
        .def("Update", &CrackFrontUtility::Update)
        .def("SetInitialState", &CrackFrontUtility::SetInitialState)
        .def("HasInitialState", &CrackFrontUtility::HasInitialState)
        .def("GetNonProportionality", &CrackFrontUtility::GetNonProportionality)
        .def_static("MoveMidNodesToQuarterPoints", &CrackFrontUtility::MoveMidNodesToQuarterPoints);

    py::class_<SimplexMeshEditor>(m, "SimplexMeshEditor")
        .def(py::init<ModelPart&>(), py::arg("model_part"))
        .def("RefineMesh", &SimplexMeshEditor::RefineMesh, py::arg("nodal_sizes"))
        .def("GetMinimumQuality", &SimplexMeshEditor::GetMinimumQuality);

    py::class_<CrackInsertionUtility, SimplexMeshEditor>(m, "CrackInsertionUtility")
        .def(py::init<ModelPart&, const Matrix&, const CrackInsertionUtility::ConnectivitiesType&, const CrackInsertionUtility::ConnectivitiesType&, Parameters>(),
            py::arg("model_part"), py::arg("points"), py::arg("cells"), py::arg("fronts"), py::arg("settings"))
        .def_static("GetDefaultParameters", &CrackInsertionUtility::GetDefaultParameters)
        .def("Locate", [](const CrackInsertionUtility& rSelf, const array_1d<double, 3>& rPoint) {
            const auto location = rSelf.Locate(rPoint);
            return std::make_tuple(location.Phi, location.Psi, location.Front);
        })
        .def("Insert", &CrackInsertionUtility::Insert);

    // Phase field of fracture
    py::class_<PhaseFieldUtility, PhaseFieldUtility::Pointer>(m, "PhaseFieldUtility")
        .def(py::init<ModelPart&, ModelPart&>(), py::arg("solid_model_part"), py::arg("phase_field_model_part"))
        .def_static("CreateElements", &PhaseFieldUtility::CreateElements)
        .def("TransferDrivingEnergy", &PhaseFieldUtility::TransferDrivingEnergy, py::arg("use_history"))
        .def("ApplyActiveSet", &PhaseFieldUtility::ApplyActiveSet)
        .def("CalculateReactions", &PhaseFieldUtility::CalculateReactions)
        .def("UpdateActiveSet", &PhaseFieldUtility::UpdateActiveSet)
        .def("GetActiveSetSize", &PhaseFieldUtility::GetActiveSetSize)
        .def("ReleaseActiveSet", &PhaseFieldUtility::ReleaseActiveSet)
        .def("CalculateNodalSizes", &PhaseFieldUtility::CalculateNodalSizes, py::arg("target_size"), py::arg("phase_field_threshold"), py::arg("driving_energy_ratio"))
        .def("LimitPhaseField", &PhaseFieldUtility::LimitPhaseField)
        .def("CalculateEnergies", &PhaseFieldUtility::CalculateEnergies);

    // Boundaries that absorb waves, and seismic input
    py::class_<FreeFieldMotion, FreeFieldMotion::Pointer>(m, "FreeFieldMotion")
        .def("Calculate", [](const FreeFieldMotion& rSelf, const array_1d<double, 3>& rPoint, const double Time) {
            const auto values = rSelf.Calculate(rPoint, Time);
            return std::make_tuple(values.Displacement, values.Velocity, values.Acceleration, Matrix(values.Gradient));
        }, py::arg("point"), py::arg("time"));
    py::class_<PlaneWavesMotion, PlaneWavesMotion::Pointer, FreeFieldMotion>(m, "PlaneWavesMotion")
        .def(py::init<const Matrix&, const Matrix&, const array_1d<double, 3>&, const double, const Vector&, const double>(), py::arg("polarizations"), py::arg("slownesses"), py::arg("origin"), py::arg("time_step"), py::arg("acceleration"), py::arg("start_time") = 0.0);
    py::class_<LayeredColumnMotion, LayeredColumnMotion::Pointer, FreeFieldMotion>(m, "LayeredColumnMotion")
        .def(py::init<const int, const Vector&, const double, const Matrix&, const Matrix&, const Matrix&>(), py::arg("axis"), py::arg("levels"), py::arg("time_step"), py::arg("displacements"), py::arg("velocities"),
            py::arg("accelerations"));
    m.def_submodule("AbsorbingBoundaryUtility")
        .def("CreateConditions", &AbsorbingBoundaryUtility::CreateConditions, py::arg("boundary"), py::arg("domain"), py::arg("properties") = nullptr)
        .def("SetFreeField", &AbsorbingBoundaryUtility::SetFreeField, py::arg("boundary"), py::arg("motion"), py::arg("time"))
        .def("ReleaseSupports", &AbsorbingBoundaryUtility::ReleaseSupports, py::arg("boundary"), py::arg("keep") = std::vector<ModelPart*>());
    py::class_<DomainReductionUtility>(m, "DomainReductionUtility")
        .def(py::init<ModelPart&, ModelPart&, ModelPart&, const bool>(), py::arg("layer"), py::arg("interior"), py::arg("loads"), py::arg("use_lumped_mass") = false)
        .def("Apply", &DomainReductionUtility::Apply, py::arg("motion"), py::arg("time"));

    // Local approach to fracture
    py::class_<LocalApproachFractureUtility, LocalApproachFractureUtility::Pointer>(m, "LocalApproachFractureUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &LocalApproachFractureUtility::GetDefaultParameters)
        .def("Update", &LocalApproachFractureUtility::Update)
        .def("CalculateWeibullStress", py::overload_cast<>(&LocalApproachFractureUtility::CalculateWeibullStress, py::const_))
        .def("CalculateWeibullStress", py::overload_cast<const double>(&LocalApproachFractureUtility::CalculateWeibullStress, py::const_))
        .def("CalculateWeibullProbability", &LocalApproachFractureUtility::CalculateWeibullProbability)
        .def("CalculateBordetStress", &LocalApproachFractureUtility::CalculateBordetStress)
        .def("CalculateBordetProbability", &LocalApproachFractureUtility::CalculateBordetProbability)
        .def("CalculateMeanVoidGrowthRatio", &LocalApproachFractureUtility::CalculateMeanVoidGrowthRatio)
        .def("CalculateMaximumVoidGrowthRatio", &LocalApproachFractureUtility::CalculateMaximumVoidGrowthRatio)
        .def("CalculateVolume", &LocalApproachFractureUtility::CalculateVolume)
        ;

    m.def("CalculateNotchEnergy", &NotchEnergyUtility::CalculateNotchEnergy);

    // Rotating loads
    m.def_submodule("RotorDynamicsUtility")
        .def("CalculateCirculatoryMatrix", &RotorDynamicsUtility::CalculateCirculatoryMatrix, py::arg("damping"), py::arg("dof_node_ids"), py::arg("dof_names"), py::arg("axis"))
        ;

    m.def_submodule("RotatingBodyLoadUtility")
        .def("SetVolumeAcceleration", &RotatingBodyLoadUtility::SetVolumeAcceleration, py::arg("model_part"), py::arg("angular_velocity"), py::arg("angular_acceleration"), py::arg("center"), py::arg("constant_acceleration"))
        .def("CreateConditions", &RotatingBodyLoadUtility::CreateConditions, py::return_value_policy::reference_internal, py::arg("model_part"), py::arg("sub_model_part_name"))
        .def("SetRotation", &RotatingBodyLoadUtility::SetRotation, py::arg("conditions_model_part"), py::arg("angular_velocity"), py::arg("angular_acceleration"), py::arg("center"))
        ;

    // Size of the steps
    m.def_submodule("StepControlUtility")
        .def("CalculateMaximumNodalIncrement", &StepControlUtility::CalculateMaximumNodalIncrement<double>)
        .def("CalculateMaximumNodalIncrement", &StepControlUtility::CalculateMaximumNodalIncrement<array_1d<double, 3>>)
        .def("CalculateMaximumOnIntegrationPoints", &StepControlUtility::CalculateMaximumOnIntegrationPoints)
        ;

    // Forces in a section
    py::class_<SectionForcesUtility, SectionForcesUtility::Pointer>(m, "SectionForcesUtility")
        .def(py::init<ModelPart&, ModelPart&, Parameters>(), py::arg("side_model_part"), py::arg("nodes_model_part"), py::arg("settings"))
        .def(py::init<ModelPart&, Parameters>(), py::arg("model_part"), py::arg("settings"))
        .def("Calculate", [](const SectionForcesUtility& rUtility) { return Vector(rUtility.Calculate()); })
        .def("CalculateModes", &SectionForcesUtility::CalculateModes, py::arg("eigenvalues"))
        .def("CalculateFields", [](const SectionForcesUtility& rUtility, const ModalBasisUtility& rBasis, const Matrix& rDisplacements, const Matrix& rAccelerations) {
            return rUtility.CalculateFields(rBasis, rDisplacements, rAccelerations); }, py::arg("basis"), py::arg("displacements"), py::arg("accelerations"))
        .def("NumberOfElements", &SectionForcesUtility::NumberOfElements)
        .def("NumberOfNodes", &SectionForcesUtility::NumberOfNodes)
        .def("GetFreeNodeIds", &SectionForcesUtility::GetFreeNodeIds)
        .def("GetSharedSupportNodeIds", &SectionForcesUtility::GetSharedSupportNodeIds)
        .def("GetPoint", &SectionForcesUtility::GetPoint)
        ;

    // Energy balance
    py::class_<EnergyBalanceUtility, EnergyBalanceUtility::Pointer> energy_balance_utility(m, "EnergyBalanceUtility");
    energy_balance_utility
        .def(py::init<ModelPart&, Parameters>())
        .def("Initialize", &EnergyBalanceUtility::Initialize)
        .def("Update", [](EnergyBalanceUtility& rUtility) { return rUtility.Update(); })
        .def("GetEnergies", [](const EnergyBalanceUtility& rUtility) { return rUtility.GetEnergies(); })
        ;
    py::class_<EnergyBalanceUtility::Energies>(energy_balance_utility, "Energies")
        .def_readonly("kinetic", &EnergyBalanceUtility::Energies::Kinetic)
        .def_readonly("internal", &EnergyBalanceUtility::Energies::Internal)
        .def_readonly("strain", &EnergyBalanceUtility::Energies::Strain)
        .def_readonly("dissipated", &EnergyBalanceUtility::Energies::Dissipated)
        .def_readonly("damping", &EnergyBalanceUtility::Energies::Damping)
        .def_readonly("external", &EnergyBalanceUtility::Energies::External)
        .def_readonly("contact", &EnergyBalanceUtility::Energies::Contact)
        .def_property_readonly("residual", &EnergyBalanceUtility::Energies::Residual)
        .def_property_readonly("scale", &EnergyBalanceUtility::Energies::Scale)
        ;

    // Design of reinforced concrete
    py::class_<ConcreteSectionDesign, ConcreteSectionDesign::Pointer>(m, "ConcreteSectionDesign")
        .def(py::init([](Parameters Settings, const double Thickness, const std::string& rLimitState) {
            KRATOS_ERROR_IF(rLimitState != "ultimate" && rLimitState != "service") << "The limit state can be \"ultimate\" or \"service\"." << std::endl;
            return Kratos::make_shared<ConcreteSectionDesign>(Settings, Thickness, rLimitState == "ultimate" ? ConcreteSectionDesign::LimitState::Ultimate : ConcreteSectionDesign::LimitState::Service);
        }), py::arg("settings"), py::arg("thickness"), py::arg("limit_state") = "ultimate")
        .def_static("GetDefaultParameters", &ConcreteSectionDesign::GetDefaultParameters)
        .def("Calculate", [](const ConcreteSectionDesign& rDesign, const double AxialForce, const double Moment) {
            const auto result = rDesign.Calculate(AxialForce, Moment);
            return std::make_tuple(result.Top, result.Bottom, result.IsPossible);
        }, py::arg("axial_force"), py::arg("moment"))
        .def("CalculateInteractionCurve", &ConcreteSectionDesign::CalculateInteractionCurve, py::arg("top_area"), py::arg("bottom_area"))
        .def("CalculateUtilisation", [](const ConcreteSectionDesign& rDesign, const double TopArea, const double BottomArea, const std::array<double, 2>& rPermanentLoad, const std::array<double, 2>& rLoad) {
            return rDesign.CalculateUtilisation(TopArea, BottomArea, rPermanentLoad, rLoad);
        }, py::arg("top_area"), py::arg("bottom_area"), py::arg("permanent_load"), py::arg("load"))
        .def("ConcreteStress", &ConcreteSectionDesign::ConcreteStress)
        .def("SteelStress", &ConcreteSectionDesign::SteelStress)
        ;

    // Constants of beam sections
    py::class_<SectionPropertiesUtility, SectionPropertiesUtility::Pointer>(m, "SectionPropertiesUtility")
        .def(py::init<ModelPart&>())
        .def(py::init<ModelPart&, const double, const double>(), py::arg("model_part"), py::arg("reference_young_modulus"), py::arg("reference_poisson_ratio"))
        .def("GetResults", [](const SectionPropertiesUtility& rUtility) {
            const auto& r_results = rUtility.GetResults();
            py::dict result;
            result["area"] = r_results.Area;
            result["area_shear_modulus"] = r_results.ShearAreaSum;
            result["mass"] = r_results.Mass;
            result["centroid"] = py::make_tuple(r_results.Centroid[0], r_results.Centroid[1]);
            result["I22"] = r_results.Iyy;
            result["I33"] = r_results.Izz;
            result["I23"] = r_results.Iyz;
            result["principal_angle"] = r_results.PrincipalAngle;
            result["largest_inertia"] = r_results.LargestInertia;
            result["smallest_inertia"] = r_results.SmallestInertia;
            result["torsion_constant"] = r_results.TorsionConstant;
            result["shear_center"] = py::make_tuple(r_results.ShearCenter[0], r_results.ShearCenter[1]);
            result["warping_constant"] = r_results.WarpingConstant;
            result["wagner_coefficient_y"] = r_results.WagnerCoefficientY;
            result["wagner_coefficient_z"] = r_results.WagnerCoefficientZ;
            result["shear_area_y"] = r_results.ShearAreaY;
            result["shear_area_z"] = r_results.ShearAreaZ;
            result["shear_coupling"] = r_results.ShearCoupling;
            return result;
        })
        .def("GetFibers", &SectionPropertiesUtility::GetFibers, py::arg("order") = 1, py::arg("with_warping") = false)
        .def("GetWarpingFunction", &SectionPropertiesUtility::GetWarpingFunction)
        .def_static("InterpolateVariable", &SectionPropertiesUtility::InterpolateVariable)
        ;

    py::class_<ReinforcementDesignUtility, ReinforcementDesignUtility::Pointer>(m, "ReinforcementDesignUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &ReinforcementDesignUtility::GetDefaultParameters)
        .def("Calculate", [](const ReinforcementDesignUtility& rUtility, const std::vector<double>& rForces, const double Thickness) {
            KRATOS_ERROR_IF(rForces.size() != 8) << "The forces are Nx, Ny, Nxy, Mx, My, Mxy, Vx and Vy." << std::endl;
            ReinforcementDesignUtility::ForcesType forces;
            std::copy(rForces.begin(), rForces.end(), forces.begin());
            const auto values = rUtility.Calculate(forces, Thickness);
            py::dict result;
            result["x_top"] = values.Areas[0];
            result["y_top"] = values.Areas[1];
            result["x_bottom"] = values.Areas[2];
            result["y_bottom"] = values.Areas[3];
            result["shear"] = values.ShearSteel;
            result["status"] = values.Code;
            result["angle"] = values.Angle;
            return result;
        }, py::arg("forces"), py::arg("thickness"))
        .def("AddCurrentForces", &ReinforcementDesignUtility::AddCurrentForces)
        .def("StoreUnitCase", &ReinforcementDesignUtility::StoreUnitCase)
        .def("AddCombinations", &ReinforcementDesignUtility::AddCombinations)
        .def("GetUnitCase", &ReinforcementDesignUtility::GetUnitCase)
        .def("AddForces", [](ReinforcementDesignUtility& rUtility, const Matrix& rForces) { rUtility.AddForces(rForces); })
        .def("WriteResults", &ReinforcementDesignUtility::WriteResults)
        .def("Clear", &ReinforcementDesignUtility::Clear)
        ;

    // Sections with known steel
    py::class_<ReinforcementVerificationUtility, ReinforcementVerificationUtility::Pointer, ReinforcementDesignUtility>(m, "ReinforcementVerificationUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def("Verify", [](const ReinforcementVerificationUtility& rUtility, const std::array<double, 8>& rPermanentForces, const std::array<double, 8>& rForces, const std::array<double, 4>& rAreas, const double Thickness, const double ShearSteel) {
            ReinforcementDesignUtility::ForcesType permanent_forces, forces;
            array_1d<double, 4> areas;
            std::copy(rPermanentForces.begin(), rPermanentForces.end(), permanent_forces.begin());
            std::copy(rForces.begin(), rForces.end(), forces.begin());
            std::copy(rAreas.begin(), rAreas.end(), areas.begin());
            const auto values = rUtility.Verify(permanent_forces, forces, areas, ShearSteel, Thickness);
            py::dict result;
            result["margin"] = values.Margin;
            result["angle"] = values.Angle;
            result["shear"] = values.ShearSteel;
            result["status"] = values.Code;
            return result;
        }, py::arg("permanent_forces"), py::arg("forces"), py::arg("areas"), py::arg("thickness"), py::arg("shear_steel") = 0.0)
        .def("SetCurrentPermanentForces", &ReinforcementVerificationUtility::SetCurrentPermanentForces)
        .def("SetPermanentForces", &ReinforcementVerificationUtility::SetPermanentForces)
        ;

    py::class_<ConcreteSectionInteraction, ConcreteSectionInteraction::Pointer>(m, "ConcreteSectionInteraction")
        .def(py::init([](Parameters Settings, const std::string& rLimitState) {
            KRATOS_ERROR_IF(rLimitState != "ultimate" && rLimitState != "service") << "The limit state can be \"ultimate\" or \"service\"." << std::endl;
            return Kratos::make_shared<ConcreteSectionInteraction>(Settings, rLimitState == "ultimate" ? ConcreteSectionDesign::LimitState::Ultimate : ConcreteSectionDesign::LimitState::Service);
        }), py::arg("settings"), py::arg("limit_state") = "ultimate")
        .def("CalculateForces", &ConcreteSectionInteraction::CalculateForces, py::arg("angle"), py::arg("coordinate"))
        .def("CalculateUtilisation", [](const ConcreteSectionInteraction& rSection, const array_1d<double, 3>& rPermanentLoad, const array_1d<double, 3>& rLoad) {
            const auto result = rSection.CalculateUtilisation(rPermanentLoad, rLoad);
            return std::make_tuple(result.Value, result.IsInside, result.Angle);
        }, py::arg("permanent_load"), py::arg("load"))
        // For many loads in parallel. Each row of the result has the value, 1 if the permanent load is inside, and the angle
        .def("CalculateUtilisations", [](const ConcreteSectionInteraction& rSection, const Matrix& rPermanentLoads, const Matrix& rLoads) {
            KRATOS_ERROR_IF(rPermanentLoads.size1() != rLoads.size1() || rPermanentLoads.size2() != 3 || rLoads.size2() != 3) << "The loads must be two matrices with the same rows and three columns." << std::endl;
            Matrix result(rLoads.size1(), 3);
            IndexPartition<std::size_t>(rLoads.size1()).for_each([&](const std::size_t Index) {
                const array_1d<double, 3> permanent_load = row(rPermanentLoads, Index), load = row(rLoads, Index);
                const auto values = rSection.CalculateUtilisation(permanent_load, load);
                result(Index, 0) = values.Value;
                result(Index, 1) = values.IsInside;
                result(Index, 2) = values.Angle;
            });
            return result;
        }, py::arg("permanent_loads"), py::arg("loads"))
        ;

    // Fatigue
    const auto get_residue = [](const std::string& rResidue) {
        KRATOS_ERROR_IF(rResidue != "half_cycles" && rResidue != "repeat") << "The residue is \"half_cycles\" or \"repeat\", not \"" << rResidue << "\"." << std::endl;
        return rResidue == "repeat" ? RainflowCounter::Residue::Repeat : RainflowCounter::Residue::HalfCycles;
    };
    m.def("CountRainflowCycles", [get_residue](const std::vector<double>& rHistory, const std::string& rResidue, const double MinimumRange) {
        std::vector<std::tuple<double, double, double>> cycles;
        const auto add_cycle = [&cycles](const RainflowCounter::Cycle& rCycle) { cycles.emplace_back(rCycle.Minimum, rCycle.Maximum, rCycle.Count); };
        RainflowCounter counter(MinimumRange);
        for (const double value : rHistory) counter.AddValue(value, add_cycle);
        counter.CountResidue(get_residue(rResidue), add_cycle);
        return cycles;
    }, py::arg("history"), py::arg("residue") = "half_cycles", py::arg("minimum_range") = 0.0, "Returns the minimum, the maximum and the count (1 or 0.5) of each cycle");

    py::class_<FatigueDamageModel, FatigueDamageModel::Pointer>(m, "FatigueDamageModel")
        .def(py::init<Parameters>())
        .def_static("GetDefaultParameters", &FatigueDamageModel::GetDefaultParameters)
        .def("CalculateCyclesToFailure", &FatigueDamageModel::CalculateCyclesToFailure, py::arg("minimum"), py::arg("maximum"))
        .def("CalculateDamage", [](const FatigueDamageModel& rModel, const std::vector<std::tuple<double, double, double>>& rCycles) {
            double state = 0.0;
            for (const auto& [minimum, maximum, count] : rCycles) rModel.AddCycle(RainflowCounter::Cycle{minimum, maximum, count}, state);
            return rModel.CalculateDamage(state);
        }, py::arg("cycles"), "Damage of a list of cycles (minimum, maximum, count), in order")
        ;

    py::class_<FatigueAnalysisUtility, FatigueAnalysisUtility::Pointer>(m, "FatigueAnalysisUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &FatigueAnalysisUtility::GetDefaultParameters)
        .def("Update", &FatigueAnalysisUtility::Update)
        .def("StoreUnitCase", &FatigueAnalysisUtility::StoreUnitCase)
        .def("AddCombinations", &FatigueAnalysisUtility::AddCombinations)
        .def("CalculateDamage", &FatigueAnalysisUtility::CalculateDamage)
        .def("CalculateSafeVibrationAmplitude", &FatigueAnalysisUtility::CalculateSafeVibrationAmplitude, py::arg("modal_ratios"), py::arg("fatigue_limit"), py::arg("ultimate_stress"), py::arg("rule") = "goodman")
        .def("NumberOfPoints", &FatigueAnalysisUtility::NumberOfPoints)
        .def("GetResidue", [](const FatigueAnalysisUtility& rUtility, const std::size_t Index) { return rUtility.GetCounter(Index).GetResidue(); })
        ;

    m.def("CalculateSmallestEnclosingBall", [](const Matrix& rPoints) {
        const auto calculate = [&rPoints](auto Dimension) {
            constexpr std::size_t size = decltype(Dimension)::value;
            std::vector<std::array<double, size>> points(rPoints.size1());
            for (std::size_t i = 0; i < points.size(); ++i) for (std::size_t j = 0; j < size; ++j) points[i][j] = rPoints(i, j);
            const SmallestEnclosingBall<size> ball(points);
            return std::make_pair(std::vector<double>(ball.Center().begin(), ball.Center().end()), ball.Radius());
        };
        if (rPoints.size2() == 2) return calculate(std::integral_constant<std::size_t, 2>{});
        KRATOS_ERROR_IF(rPoints.size2() != 5) << "The points must have 2 or 5 components." << std::endl;
        return calculate(std::integral_constant<std::size_t, 5>{});
    }, py::arg("points"), "Returns the center and the radius. Each row is a point, with 2 or 5 components");

    py::class_<MultiaxialFatigueCriterion>(m, "MultiaxialFatigueCriterion")
        .def(py::init<Parameters>())
        .def_static("GetDefaultParameters", &MultiaxialFatigueCriterion::GetDefaultParameters)
        .def("Calculate", [](const MultiaxialFatigueCriterion& rCriterion, const std::vector<MultiaxialFatigueCriterion::TensorType>& rStresses, const std::vector<MultiaxialFatigueCriterion::TensorType>& rStrains) {
            const auto result = rCriterion.Calculate(rStresses, rStrains);
            return std::make_tuple(result.Index, result.Damage, result.Normal);
        }, py::arg("stresses"), py::arg("strains") = std::vector<MultiaxialFatigueCriterion::TensorType>(), "Returns the index, the damage and the normal of the critical plane")
        .def("CalculateUpperBound", &MultiaxialFatigueCriterion::CalculateUpperBound, py::arg("stresses"))
        ;

    py::class_<MultiaxialFatigueUtility, MultiaxialFatigueUtility::Pointer>(m, "MultiaxialFatigueUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &MultiaxialFatigueUtility::GetDefaultParameters)
        .def("Update", &MultiaxialFatigueUtility::Update)
        .def("SetCombinations", &MultiaxialFatigueUtility::SetCombinations)
        .def("Calculate", [](MultiaxialFatigueUtility& rUtility) {
            const auto summary = rUtility.Calculate();
            return std::make_tuple(summary.Value, summary.ElementId, summary.EvaluatedPoints);
        }, "Returns the largest damage (or index), its element and the number of evaluated points")
        ;

    py::class_<ProjectVectorOnSurfaceUtility>(m,"ProjectVectorOnSurfaceUtility")
        .def_static("Execute",&ProjectVectorOnSurfaceUtility::Execute);

    py::class_<PerturbGeometrySparseUtility, PerturbGeometrySparseUtility::Pointer>(m,"PerturbGeometrySparseUtility")
        .def(py::init<ModelPart&,LinearSolverPointerTypeSparse, Parameters>())
        .def("CreateRandomFieldVectors", &PerturbGeometrySparseUtility::CreateRandomFieldVectors)
        .def("ApplyRandomFieldVectorsToGeometry", &PerturbGeometrySparseUtility::ApplyRandomFieldVectorsToGeometry)
        ;

    py::class_<PerturbGeometrySubgridUtility, PerturbGeometrySubgridUtility::Pointer>(m,"PerturbGeometrySubgridUtility")
        .def(py::init<ModelPart&, LinearSolverPointerTypeDense, Parameters>())
        .def("CreateRandomFieldVectors", &PerturbGeometrySubgridUtility::CreateRandomFieldVectors)
        .def("ApplyRandomFieldVectorsToGeometry", &PerturbGeometrySubgridUtility::ApplyRandomFieldVectorsToGeometry)
        ;

    py::class_<EmbeddedEntityUtility>(m, "EmbeddedEntityUtility")
        .def_static("TieNodes", &EmbeddedEntityUtility::TieNodes, py::arg("embedded_model_part"), py::arg("host_model_part"), py::arg("tolerance") = 1.0e-4, py::arg("maximum_eccentricity") = 0.0, py::arg("keep_relative_displacement") = false)
        .def_static("FindHostIds", [](const Matrix& rPoints, ModelPart& rHostModelPart, const double Tolerance) {
            // The number of the element that has each point, or zero
            std::vector<array_1d<double, 3>> points(rPoints.size1());
            for (std::size_t i = 0; i < points.size(); ++i) noalias(points[i]) = row(rPoints, i);
            std::vector<std::size_t> ids;
            for (const auto& r_host : EmbeddedEntityUtility::FindHosts(points, rHostModelPart, Tolerance, 0.0, true)) ids.push_back(r_host.pElement ? r_host.pElement->Id() : 0);
            return ids;
        }, py::arg("points"), py::arg("host_model_part"), py::arg("tolerance") = 1.0e-4)
        .def_static("ActivateTrusses", &EmbeddedEntityUtility::ActivateTrusses)
        .def_static("LinkBeamInterfaces", &EmbeddedEntityUtility::LinkBeamInterfaces, py::arg("interface_model_part"), py::arg("host_model_part"), py::arg("radius") = 0.0, py::arg("number_of_points") = 8, py::arg("tolerance") = 1.0e-4)
        .def_static("ResetBeamInterfaces", &EmbeddedEntityUtility::ResetBeamInterfaces)
        ;

    py::class_<JunctionUtility, JunctionUtility::Pointer>(m, "JunctionUtility")
        .def(py::init<ModelPart&>())
        .def("JoinBeam", &JunctionUtility::JoinBeam, py::arg("beam_node"), py::arg("section_model_part"), py::arg("host_model_part"))
        .def("JoinShellToSolid", &JunctionUtility::JoinShellToSolid, py::arg("edge_model_part"), py::arg("shell_model_part"), py::arg("solid_model_part"), py::arg("number_of_divisions") = 4, py::arg("tolerance") = 1.0e-4)
        .def("Update", &JunctionUtility::Update)
        ;

    py::class_<ModalTransientAnalysis, ModalTransientAnalysis::Pointer>(m, "ModalTransientAnalysis")
        .def(py::init<const Vector&, const Vector&, const Vector&>(), py::arg("masses"), py::arg("stiffnesses"), py::arg("dampings"))
        .def("AddLoad", &ModalTransientAnalysis::AddLoad, py::arg("generalised_forces"), py::arg("times"), py::arg("values"))
        .def("AddConnection", &ModalTransientAnalysis::AddConnection, py::arg("relative_modes"), py::arg("settings"))
        .def("SetInitialConditions", &ModalTransientAnalysis::SetInitialConditions, py::arg("displacements"), py::arg("velocities"))
        .def("Solve", &ModalTransientAnalysis::Solve, py::arg("times"), py::arg("settings"))
        .def("GetDisplacements", [](const ModalTransientAnalysis& rAnalysis) { return Matrix(rAnalysis.GetDisplacements()); })
        .def("GetVelocities", [](const ModalTransientAnalysis& rAnalysis) { return Matrix(rAnalysis.GetVelocities()); })
        .def("GetAccelerations", [](const ModalTransientAnalysis& rAnalysis) { return Matrix(rAnalysis.GetAccelerations()); })
        .def("GetConnectionForces", [](const ModalTransientAnalysis& rAnalysis, const std::size_t Index) { return Matrix(rAnalysis.GetConnectionForces(Index)); })
        .def("GetConnectionDisplacements", [](const ModalTransientAnalysis& rAnalysis, const std::size_t Index) { return Matrix(rAnalysis.GetConnectionDisplacements(Index)); })
        .def("GetConnectionIntegrals", [](const ModalTransientAnalysis& rAnalysis, const std::size_t Index) { return Matrix(rAnalysis.GetConnectionIntegrals(Index)); })
        .def("GetConnectionEvents", &ModalTransientAnalysis::GetConnectionEvents)
        .def("GetNumberOfSteps", &ModalTransientAnalysis::GetNumberOfSteps)
        .def("GetNumberOfRejectedSteps", &ModalTransientAnalysis::GetNumberOfRejectedSteps)
        ;

    py::class_<PeriodicCellHomogenizationUtility, PeriodicCellHomogenizationUtility::Pointer>(m,"PeriodicCellHomogenizationUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def(py::init<ModelPart&, Parameters, LinearSolverPointerTypeSparse>())
        .def("Calculate", &PeriodicCellHomogenizationUtility::Calculate)
        .def("GetStiffness", &PeriodicCellHomogenizationUtility::GetStiffness)
        .def("GetAveragedStresses", &PeriodicCellHomogenizationUtility::GetAveragedStresses)
        .def("GetThermalExpansion", &PeriodicCellHomogenizationUtility::GetThermalExpansion)
        .def("GetPressureCoefficients", &PeriodicCellHomogenizationUtility::GetPressureCoefficients)
        .def("GetConductivity", &PeriodicCellHomogenizationUtility::GetConductivity)
        .def("GetDensity", &PeriodicCellHomogenizationUtility::GetDensity)
        .def("GetHeatCapacity", &PeriodicCellHomogenizationUtility::GetHeatCapacity)
        .def("GetVolumeFraction", &PeriodicCellHomogenizationUtility::GetVolumeFraction)
        .def("GetThickness", &PeriodicCellHomogenizationUtility::GetThickness)
        .def("Recover", &PeriodicCellHomogenizationUtility::Recover, py::arg("stress"), py::arg("temperature_increment") = 0.0, py::arg("pressure") = 0.0)
        .def("GetIntegrationPoints", &PeriodicCellHomogenizationUtility::GetIntegrationPoints)
        ;

    py::class_<ComplexModulusUtility, ComplexModulusUtility::Pointer>(m, "ComplexModulusUtility")
        .def(py::init<ModelPart&>())
        .def("NumberOfParts", &ComplexModulusUtility::NumberOfParts)
        .def("GetPart", &ComplexModulusUtility::GetPart, py::return_value_policy::reference_internal)
        .def("GetProperties", &ComplexModulusUtility::GetProperties, py::return_value_policy::reference_internal)
        .def_static("HasComplexModulus", &ComplexModulusUtility::HasComplexModulus)
        .def("CalculateFactor", [](const ComplexModulusUtility& rUtility, const std::size_t Index, const double AngularFrequency) {
            const auto factor = rUtility.CalculateFactor(Index, AngularFrequency);
            return std::make_pair(factor.real(), factor.imag()); }, py::arg("index"), py::arg("angular_frequency"), "Real and imaginary parts")
        ;

    py::class_<ModalBasisUtility, ModalBasisUtility::Pointer>(m,"ModalBasisUtility")
        .def(py::init<ModelPart&>())
        .def(py::init<ModelPart&, LinearSolverPointerTypeSparse>())
        .def("GetModes", &ModalBasisUtility::GetModes)
        .def("MultiplyMass", &ModalBasisUtility::MultiplyMass)
        .def("MultiplyStiffness", &ModalBasisUtility::MultiplyStiffness)
        .def("AssembleMatrix", &ModalBasisUtility::AssembleMatrix, py::arg("model_part"), py::arg("matrix_name"))
        .def("Condense", &ModalBasisUtility::Condense)
        .def_static("CombineMatrices", &ModalBasisUtility::CombineMatrices, py::arg("matrices"), py::arg("factors"))
        .def("CondenseVector", &ModalBasisUtility::CondenseVector)
        .def("ExpandVector", &ModalBasisUtility::ExpandVector)
        .def("SolveStatic", &ModalBasisUtility::SolveStatic)
        .def("SolveSupportMotion", &ModalBasisUtility::SolveSupportMotion)
        .def("SolveMass", &ModalBasisUtility::SolveMass)
        .def("CalculateRigidBodyMotion", &ModalBasisUtility::CalculateRigidBodyMotion)
        .def("CountEigenvaluesBelow", &ModalBasisUtility::CountEigenvaluesBelow)
        .def("CalculateElementProducts", &ModalBasisUtility::CalculateElementProducts, py::arg("elements"), py::arg("left"), py::arg("right"), py::arg("eigenvalues"))
        .def("CalculatePropertySensitivities", &ModalBasisUtility::CalculatePropertySensitivities, py::arg("elements"), py::arg("variable"), py::arg("left"), py::arg("right"), py::arg("eigenvalues"), py::arg("relative_perturbation") = 1.0e-4)
        .def("SetSolution", &ModalBasisUtility::SetSolution)
        .def("GetSolution", &ModalBasisUtility::GetSolution)
        .def("AssignToNodes", &ModalBasisUtility::AssignToNodes)
        .def("GetNumberOfDofs", &ModalBasisUtility::GetNumberOfDofs)
        .def("GetDofIndex", &ModalBasisUtility::GetDofIndex)
        .def("GetDofNodeIds", &ModalBasisUtility::GetDofNodeIds)
        .def("GetDofVariableNames", &ModalBasisUtility::GetDofVariableNames)
        .def("GetFixedDofs", &ModalBasisUtility::GetFixedDofs)
        ;

    // Stability of the current state
    py::class_<StabilityAnalysisUtility, StabilityAnalysisUtility::Pointer>(m,"StabilityAnalysisUtility")
        .def(py::init<ModelPart&, const std::string&>())
        .def(py::init<ModelPart&, const std::string&, LinearSolverPointerTypeSparse, bool>(), py::arg("model_part"), py::arg("formulation"), py::arg("linear_solver"), py::arg("reuse_factorization") = true)
        .def("Update", &StabilityAnalysisUtility::Update)
        .def("GetMatrix", &StabilityAnalysisUtility::GetMatrix, py::return_value_policy::reference_internal)
        .def("GetTangent", &StabilityAnalysisUtility::GetTangent, py::return_value_policy::reference_internal)
        .def("GetAsymmetry", &StabilityAnalysisUtility::GetAsymmetry)
        .def("GetNumberOfSecondaryDofs", &StabilityAnalysisUtility::GetNumberOfSecondaryDofs)
        .def("GetNumberOfDofs", &StabilityAnalysisUtility::GetNumberOfDofs)
        .def("GetEquations", &StabilityAnalysisUtility::GetEquations)
        .def("CalculateModes", &StabilityAnalysisUtility::CalculateModes, py::arg("number_of_modes"), py::arg("tolerance") = 1.0e-6, py::arg("max_iterations") = 200)
        .def("GetModes", &StabilityAnalysisUtility::GetModes)
        .def("AssignMode", &StabilityAnalysisUtility::AssignMode)
        .def("AddMode", &StabilityAnalysisUtility::AddMode)
        .def_static("CountNegativePivots", &StabilityAnalysisUtility::CountNegativePivots)
        .def_static("CalculateIrreversibleStability", &StabilityAnalysisUtility::CalculateIrreversibleStability, py::arg("matrix"), py::arg("equations"), py::arg("linear_solver") = nullptr,
            py::arg("reuse_factorization") = true, py::arg("tolerance") = 1.0e-8, py::arg("max_iterations") = 20000)
        ;
}

}  // namespace Kratos::Python.

