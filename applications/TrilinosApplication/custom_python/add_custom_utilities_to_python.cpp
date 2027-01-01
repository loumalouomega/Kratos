//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes

// External includes

// Project includes
#include "includes/define_python.h"
#include "mpi/includes/mpi_data_communicator.h"

// Application includes
#include "custom_python/add_custom_utilities_to_python.h"
#include "custom_python/trilinos_pointer_wrapper.h"
#include "custom_utilities/trilinos_backend.h"
#include "custom_utilities/trilinos_partitioned_fsi_utilities.h"
#include "custom_utilities/trilinos_solver_utilities.h"
#ifdef HAVE_EPETRA
#include "custom_utilities/trilinos_cutting_app.h"
#include "custom_utilities/trilinos_cutting_iso_app.h"
#include "custom_utilities/trilinos_refine_mesh.h"
#endif

namespace Kratos::Python
{
namespace py = pybind11;

namespace
{

#ifdef HAVE_EPETRA
/**
 * @brief Adds the constructors of the utilities that always use Epetra, whichever the active backend is
 * @tparam TArguments The constructor arguments that are before the communicator
 */
template<class... TArguments, class TUtility>
void AddEpetraUtilityConstructors(py::class_<TUtility>& rClass)
{
    rClass.def(py::init<TArguments..., Epetra_MpiComm&>());
    rClass.def(py::init([](TArguments... Arguments, const DataCommunicator& rDataCommunicator) {
        return std::make_unique<TUtility>(Arguments..., MPIDataCommunicator::GetMPICommunicator(rDataCommunicator));
    }));
#ifdef HAVE_TPETRA
    rClass.def(py::init([](TArguments... Arguments, const Teuchos::MpiComm<int>& rCommunicator) {
        return std::make_unique<TUtility>(Arguments..., TrilinosSolverUtilities::GetMPICommFromTeuchosComm(rCommunicator));
    }));
#endif
}
#endif

template<class TSparseSpace, class TValueType, unsigned int TDim>
void RegisterPartitionedFSIUtilities(pybind11::module& m, const std::string& Suffix)
{
    using VectorWrapperType = AuxiliaryVectorWrapper<TSparseSpace>;

    using BaseUtilitiesType = PartitionedFSIUtilities<TSparseSpace, TValueType, TDim>;
    py::class_<BaseUtilitiesType, typename BaseUtilitiesType::Pointer>(m, ("PartitionedFSIUtilities" + Suffix).c_str())
        .def("CreateCouplingSkin", &BaseUtilitiesType::CreateCouplingSkin)
        .def("InitializeInterfaceVector", [](BaseUtilitiesType& rSelf, const ModelPart& rInterfaceModelPart, const Variable<TValueType>& rOriginVariable, VectorWrapperType& rInterfaceVector){
            rSelf.InitializeInterfaceVector(rInterfaceModelPart, rOriginVariable, rInterfaceVector.GetReference());})
        ;

    using TrilinosUtilitiesType = TrilinosPartitionedFSIUtilities<TSparseSpace, TValueType, TDim>;
    py::class_<TrilinosUtilitiesType, typename TrilinosUtilitiesType::Pointer, BaseUtilitiesType>(m, ("TrilinosPartitionedFSIUtilities" + Suffix).c_str())
        .def(py::init<const typename TSparseSpace::CommunicatorType&>())
        .def("GetInterfaceArea", &TrilinosUtilitiesType::GetInterfaceArea)
        .def("GetInterfaceResidualSize", &TrilinosUtilitiesType::GetInterfaceResidualSize)
        .def("SetUpInterfaceVector", [](TrilinosUtilitiesType& rSelf, ModelPart& rModelPart){
            return VectorWrapperType(rSelf.SetUpInterfaceVector(rModelPart));})
        .def("UpdateInterfaceValues", [](TrilinosUtilitiesType& rSelf, ModelPart& rModelPart, const Variable<TValueType>& rSolutionVariable, VectorWrapperType& rCorrectedGuess){
            rSelf.UpdateInterfaceValues(rModelPart, rSolutionVariable, rCorrectedGuess.GetReference());})
        .def("ComputeInterfaceResidualNorm", &TrilinosUtilitiesType::ComputeInterfaceResidualNorm)
        .def("ComputeInterfaceResidualVector", [](
            TrilinosUtilitiesType& rSelf,
            ModelPart& rInterfaceModelPart,
            const Variable<TValueType>& rOriginalVariable,
            const Variable<TValueType>& rModifiedVariable,
            const Variable<TValueType>& rResidualVariable,
            VectorWrapperType& rInterfaceResidual,
            const std::string ResidualType,
            const Variable<double>& rResidualNormVariable){
            rSelf.ComputeInterfaceResidualVector(rInterfaceModelPart, rOriginalVariable, rModifiedVariable, rResidualVariable, rInterfaceResidual.GetReference(), ResidualType, rResidualNormVariable);})
        .def("ComputeAndPrintFluidInterfaceNorms", &TrilinosUtilitiesType::ComputeAndPrintFluidInterfaceNorms)
        .def("ComputeAndPrintStructureInterfaceNorms", &TrilinosUtilitiesType::ComputeAndPrintStructureInterfaceNorms)
        .def("CheckCurrentCoordinatesFluid", &TrilinosUtilitiesType::CheckCurrentCoordinatesFluid)
        .def("CheckCurrentCoordinatesStructure", &TrilinosUtilitiesType::CheckCurrentCoordinatesStructure)
        ;
}

} // anonymous namespace

void  AddCustomUtilitiesToPython(pybind11::module& m)
{
#ifdef HAVE_EPETRA
    auto cutting_application = py::class_<TrilinosCuttingApplication>(m,"TrilinosCuttingApplication")
        .def("FindSmallestEdge", &TrilinosCuttingApplication::FindSmallestEdge )
        .def("GenerateCut", &TrilinosCuttingApplication::GenerateCut )
        .def("AddSkinConditions", &TrilinosCuttingApplication::AddSkinConditions )
        .def("AddVariablesToCutModelPart", &TrilinosCuttingApplication::AddVariablesToCutModelPart )
        .def("UpdateCutData", &TrilinosCuttingApplication::UpdateCutData )
        ;
    AddEpetraUtilityConstructors(cutting_application);

    auto cutting_isosurface_application = py::class_<TrilinosCuttingIsosurfaceApplication>(m,"TrilinosCuttingIsosurfaceApplication")
        .def("GenerateScalarVarCut", &TrilinosCuttingIsosurfaceApplication::GenerateVariableCut<double>)
        .def("AddSkinConditions", &TrilinosCuttingIsosurfaceApplication::AddSkinConditions)
        .def("UpdateCutData", &TrilinosCuttingIsosurfaceApplication::UpdateCutData)
        .def("DeleteCutData", &TrilinosCuttingIsosurfaceApplication::DeleteCutData)
        ;
    AddEpetraUtilityConstructors(cutting_isosurface_application);

    auto refine_mesh = py::class_<TrilinosRefineMesh>(m,"TrilinosRefineMesh")
        .def("Local_Refine_Mesh", &TrilinosRefineMesh::Local_Refine_Mesh )
        .def("PrintDebugInfo", &TrilinosRefineMesh::PrintDebugInfo )
        ;
    AddEpetraUtilityConstructors<ModelPart&>(refine_mesh);
#endif

    TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() {
        RegisterPartitionedFSIUtilities<TSparseSpace, double, 2>(m, "Double2D");
        RegisterPartitionedFSIUtilities<TSparseSpace, double, 3>(m, "Double3D");
        RegisterPartitionedFSIUtilities<TSparseSpace, array_1d<double,3>, 2>(m, "Array2D");
        RegisterPartitionedFSIUtilities<TSparseSpace, array_1d<double,3>, 3>(m, "Array3D");
    });
}

} // Namespace Kratos::Python.
