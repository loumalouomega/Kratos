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

#if defined(KRATOS_PYTHON)

// System includes

// External includes
#include "Teuchos_ParameterList.hpp"

// Project includes
#include "includes/define_python.h"
#include "mpi/includes/mpi_data_communicator.h"
#include "custom_python/trilinos_pointer_wrapper.h"
#include "custom_python/add_trilinos_space_to_python.h"
#include "custom_utilities/trilinos_backend.h"

namespace Kratos::Python
{
namespace py = pybind11;

void EraseAll(std::string& ThisString, std::string ToBeRemoved)
{
    int position;
    while ((position = ThisString.find_first_of(ToBeRemoved)) >= 0)
    {
        ThisString.erase(position, ToBeRemoved.size());
    }

}

std::string ErrorCleaner(std::string const& Input)
{
    std::string output(Input);

    EraseAll(output, "boost::numeric::");

    return output;
}

namespace // Anonymous namespace: internal-linkage helpers for pybind11 bindings.
{        // This avoids name clashes with identically-named helpers in other
         // translation units that may be merged via unity builds.

//************************************************************************************************
//teuchos paramter list

  void SetDoubleValue(Teuchos::ParameterList& dummy, const std::string &name, double value)
{
    dummy.set(name, value);
}

  void SetIntValue(Teuchos::ParameterList& dummy, const std::string &name, int value)
{
    dummy.set(name, value);
}

  void SetCharValue(Teuchos::ParameterList& dummy, const std::string &name, const char value[])
{
    dummy.set(name, value);
}

  void SetBoolValue(Teuchos::ParameterList& dummy, const std::string &name, int value)
{
    if(value == 0)
        dummy.set(name, false);
    else
        dummy.set(name, true);
}

  void SetSublistIntValue(Teuchos::ParameterList& dummy, const std::string &sublist_name, const std::string &name, int value)
{
    dummy.sublist(sublist_name).set(name, value);
}

  void SetSublistDoubleValue(Teuchos::ParameterList& dummy, const std::string &sublist_name, const std::string &name, double value)
{
    dummy.sublist(sublist_name).set(name, value);
}

  void SetSublistCharValue(Teuchos::ParameterList& dummy, const std::string &sublist_name, const std::string &name, const char value[])
{
    dummy.sublist(sublist_name).set(name, value);
}

  void SetSublistBoolValue(Teuchos::ParameterList& dummy, const std::string &sublist_name, const std::string &name, double value)
{
    dummy.sublist(sublist_name).set(name, value);
}

//************************************************************************************************
//************************************************************************************************

/// Creates the communicator of the given sparse space from a (distributed) Kratos DataCommunicator
template<class TSparseSpace>
typename TSparseSpace::CommunicatorType CreateTrilinosCommunicator(const DataCommunicator& rDataCommunicator)
{
    KRATOS_ERROR_IF_NOT(rDataCommunicator.IsDistributed()) << "Only distributed DataCommunicators can be used!" << std::endl;
    return typename TSparseSpace::CommunicatorType(MPIDataCommunicator::GetMPICommunicator(rDataCommunicator));
}

/// Registers the communicator, matrix and vector types, whose interfaces depend on the linear algebra library
template<class TSparseSpace>
void RegisterLinearAlgebraTypes(pybind11::module& m)
{
    using CommunicatorType = typename TSparseSpace::CommunicatorType;
    using MatrixType = typename TSparseSpace::MatrixType;
    using VectorType = typename TSparseSpace::VectorType;

    //NOTE: deliberatly avoiding defining a Pointer handler for the matrix and the vector, to make them incompatible with the Kratos.
    // All uses should pass through the AuxiliaryMatrixWrapper and the AuxiliaryVectorWrapper
    if constexpr (TSparseSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::EPETRA) {
        py::class_<CommunicatorType>(m, "Epetra_MpiComm")
            .def(py::init<CommunicatorType&>())
            .def("MyPID", &CommunicatorType::MyPID)
            .def("NumProc", &CommunicatorType::NumProc)
            ;
        py::class_<MatrixType>(m, "Epetra_FECrsMatrix")
            .def(py::init<MatrixType&>())
            .def("__str__", PrintObject<MatrixType>)
            ;
        py::class_<VectorType>(m, "Epetra_FEVector")
            .def(py::init<VectorType&>())
            .def("__str__", PrintObject<VectorType>)
            ;
    } else {
        // Same interface as the Epetra communicator
        py::class_<CommunicatorType>(m, "Teuchos_MpiComm")
            .def(py::init<CommunicatorType&>())
            .def("MyPID", &CommunicatorType::getRank)
            .def("NumProc", &CommunicatorType::getSize)
            ;

        const auto describe = [](const auto& rObject) {
            std::stringstream buffer;
            rObject.describe(*Teuchos::getFancyOStream(Teuchos::rcpFromRef(static_cast<std::ostream&>(buffer))), Teuchos::VERB_EXTREME);
            return buffer.str();
        };
        py::class_<MatrixType>(m, "Tpetra_FECrsMatrix")
            .def("__str__", [describe](const MatrixType& rA) { return describe(rA); })
            ;
        py::class_<VectorType>(m, "Tpetra_FEMultiVector")
            .def("__str__", [describe](const VectorType& rX) { return describe(rX); })
            ;
    }
}

/// Registers the sparse space and its auxiliary types. The interface is the same for all the linear algebra libraries
template<class TSparseSpace>
void RegisterSparseSpace(pybind11::module& m)
{
    using CommunicatorType = typename TSparseSpace::CommunicatorType;
    using MatrixType = typename TSparseSpace::MatrixType;
    using VectorType = typename TSparseSpace::VectorType;
    using MatrixWrapperType = AuxiliaryMatrixWrapper<TSparseSpace>;
    using VectorWrapperType = AuxiliaryVectorWrapper<TSparseSpace>;

    py::class_<MatrixWrapperType>(m, "TrilinosMatrixPointer")
        .def("GetReference", &MatrixWrapperType::GetReference, py::return_value_policy::reference_internal)
        ;

    py::class_<VectorWrapperType>(m, "TrilinosVectorPointer")
        .def("GetReference", &VectorWrapperType::GetReference, py::return_value_policy::reference_internal)
        ;

    // NOTE: The methods of the space are static, but in Python they are called from an instance (the first argument)
    auto space = py::class_<TSparseSpace>(m, "TrilinosSparseSpace")
        .def(py::init<>())
        // Creation
        .def("CreateEmptyMatrixPointer", [](TSparseSpace&, CommunicatorType& rComm) { return MatrixWrapperType(TSparseSpace::CreateEmptyMatrixPointer(rComm)); })
        .def("CreateEmptyVectorPointer", [](TSparseSpace&, CommunicatorType& rComm) { return VectorWrapperType(TSparseSpace::CreateEmptyVectorPointer(rComm)); })
        .def("CreateVector", [](TSparseSpace&, typename TSparseSpace::MapPointerType& pMap) { return VectorWrapperType(TSparseSpace::CreateVector(pMap)); })
        .def("CreateMatrix", [](TSparseSpace&, typename TSparseSpace::GraphPointerType& pGraph) { return MatrixWrapperType(TSparseSpace::CreateMatrix(pGraph)); })
        .def("CreateVectorCopy", [](TSparseSpace&, const VectorType& rX) { return VectorWrapperType(TSparseSpace::CreateVectorCopy(rX)); })
        .def("CreateMatrixCopy", [](TSparseSpace&, const MatrixType& rA) { return MatrixWrapperType(TSparseSpace::CreateMatrixCopy(rA)); })
        // Clear, resize and set to zero
        .def("ClearMatrix", [](TSparseSpace&, MatrixWrapperType& rpA) { TSparseSpace::Clear(rpA.GetPointer()); })
        .def("ClearVector", [](TSparseSpace&, VectorWrapperType& rpX) { TSparseSpace::Clear(rpX.GetPointer()); })
        .def("ResizeVector", [](TSparseSpace&, VectorWrapperType& rpX, unsigned int Size) { TSparseSpace::Resize(rpX.GetPointer(), Size); })
        .def("SetToZeroMatrix", [](TSparseSpace&, MatrixType& rA) { TSparseSpace::SetToZero(rA); })
        .def("SetToZeroVector", [](TSparseSpace&, VectorType& rX) { TSparseSpace::SetToZero(rX); })
        // Sizes
        .def("Size", [](TSparseSpace&, const VectorType& rX) { return TSparseSpace::Size(rX); })
        .def("Size1", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::Size1(rA); })
        .def("Size2", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::Size2(rA); })
        // Algebra
        .def("TwoNorm", [](TSparseSpace&, VectorType& rX) { return TSparseSpace::TwoNorm(rX); })
        .def("Dot", [](TSparseSpace&, VectorType& rX, VectorType& rY) { return TSparseSpace::Dot(rX, rY); })
        .def("Mult", [](TSparseSpace&, MatrixType& rA, VectorType& rX, VectorType& rY) { TSparseSpace::Mult(rA, rX, rY); })
        .def("TransposeMult", [](TSparseSpace&, MatrixType& rA, VectorType& rX, VectorType& rY) { TSparseSpace::TransposeMult(rA, rX, rY); })
        .def("UnaliasedAdd", [](TSparseSpace&, VectorType& rX, const double A, const VectorType& rY) { TSparseSpace::UnaliasedAdd(rX, A, rY); })
        .def("ScaleAndAdd", [](TSparseSpace&, const double A, const VectorType& rX, const double B, VectorType& rY) { TSparseSpace::ScaleAndAdd(A, rX, B, rY); })
        .def("ScaleAndAddMatrix", [](TSparseSpace&, const double A, const MatrixType& rX, const double B, MatrixType& rY) { TSparseSpace::ScaleAndAdd(A, rX, B, rY); })
        .def("Assign", [](TSparseSpace&, VectorType& rX, const double A, const VectorType& rY) { TSparseSpace::Assign(rX, A, rY); })
        .def("InplaceMult", [](TSparseSpace&, VectorType& rX, const double A) { TSparseSpace::InplaceMult(rX, A); })
        .def("CopyVector", [](TSparseSpace&, const VectorType& rX, VectorType& rY) { TSparseSpace::Copy(rX, rY); })
        .def("CopyMatrix", [](TSparseSpace&, const MatrixType& rX, MatrixType& rY) { TSparseSpace::Copy(rX, rY); })
        .def("CopyMatrixValues", [](TSparseSpace&, MatrixType& rA, const MatrixType& rB) { TSparseSpace::CopyMatrixValues(rA, rB); })
        .def("GetDiagonalNorm", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::GetDiagonalNorm(rA); })
        .def("GetAveragevalueDiagonal", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::GetAveragevalueDiagonal(rA); })
        .def("GetMaxDiagonal", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::GetMaxDiagonal(rA); })
        .def("GetMinDiagonal", [](TSparseSpace&, const MatrixType& rA) { return TSparseSpace::GetMinDiagonal(rA); })
        // Access to the values
        .def("Set", [](TSparseSpace&, VectorType& rX, const double Value) { TSparseSpace::Set(rX, Value); })
        .def("SetValue", [](TSparseSpace&, VectorType& rX, const std::size_t Index, const double Value) { TSparseSpace::SetValue(rX, Index, Value); })
        //.def("GetValue", GetValue) //deliberately not exposed. Only works for local Ids
        .def("GatherValues", [](TSparseSpace&, VectorType& rX, const std::vector<int>& rIndexArray) {
            Vector values(rIndexArray.size());
            TSparseSpace::GatherValues(rX, rIndexArray, &values[0]);
            return values;
        })
        // Assembly
        .def("GlobalAssembleMatrix", [](TSparseSpace&, MatrixType& rA) { TSparseSpace::GlobalAssemble(rA); })
        .def("GlobalAssembleVector", [](TSparseSpace&, VectorType& rX) { TSparseSpace::GlobalAssemble(rX); })
        .def("ManualFinalize", [](TSparseSpace&, MatrixType& rA) { TSparseSpace::ManualFinalize(rA); })
        // Matrix Market files
        .def("ReadMatrixMarketMatrix", [](TSparseSpace&, const std::string& rFileName, CommunicatorType& rComm) { return MatrixWrapperType(TSparseSpace::ReadMatrixMarket(rFileName, rComm)); })
        .def("ReadMatrixMarketVector", [](TSparseSpace&, const std::string& rFileName, CommunicatorType& rComm, const int Size) { return VectorWrapperType(TSparseSpace::ReadMatrixMarketVector(rFileName, rComm, Size)); })
        .def("WriteMatrixMarketMatrix", [](TSparseSpace&, const char* pFileName, const MatrixType& rA, const bool Symmetric) { return TSparseSpace::WriteMatrixMarketMatrix(pFileName, rA, Symmetric); })
        .def("WriteMatrixMarketVector", [](TSparseSpace&, const char* pFileName, const VectorType& rX) { return TSparseSpace::WriteMatrixMarketVector(pFileName, rX); })
        // Static queries
        .def_static("IsDistributed", &TSparseSpace::IsDistributed)
        .def_static("IsDistributedSpace", &TSparseSpace::IsDistributedSpace)
        .def_static("FastestDirectSolverList", &TSparseSpace::FastestDirectSolverList)
        ;

    // Names of the former ExperimentalTrilinosSparseSpace
    if constexpr (TSparseSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::TPETRA) {
        space.def("GetValue", [](TSparseSpace&, const VectorType& rX, const std::size_t Index) { return TSparseSpace::GetValue(rX, Index); })
            .def("SetValueVector", [](TSparseSpace&, VectorType& rX, const std::size_t Index, const double Value) { TSparseSpace::SetValue(rX, Index, Value); })
            .def("SetValueMatrix", [](TSparseSpace&, MatrixType& rA, const std::size_t I, const std::size_t J, const double Value) { TSparseSpace::SetValue(rA, I, J, Value); })
            .def("ReadMatrixMarket", [](TSparseSpace&, const std::string& rFileName, CommunicatorType& rComm) { return MatrixWrapperType(TSparseSpace::ReadMatrixMarket(rFileName, rComm)); })
            ;
    }
}

/// Registers the functions that create the communicators of the active linear algebra library
template<class TSparseSpace>
void RegisterCommunicatorFunctions(pybind11::module& m)
{
    m.def("CreateTrilinosCommunicator", &CreateTrilinosCommunicator<TSparseSpace>, py::arg("data_communicator"),
        "Creates the communicator that the active Trilinos linear algebra library needs from a distributed Kratos DataCommunicator");

    // Deprecated names. They return the communicator of the active library, whichever it is
    m.def("CreateCommunicator", []() {
        KRATOS_WARNING("Trilinos") << "\"CreateCommunicator\" is deprecated, please use \"CreateTrilinosCommunicator\" instead" << std::endl;
        return typename TSparseSpace::CommunicatorType(MPI_COMM_WORLD);
    });
    for (const std::string name : {"CreateEpetraCommunicator", "CreateTeuchosCommunicator"}) {
        m.def(name.c_str(), [name](const DataCommunicator& rDataCommunicator) {
            KRATOS_WARNING("Trilinos") << "\"" << name << "\" is deprecated, please use \"CreateTrilinosCommunicator\" instead" << std::endl;
            return CreateTrilinosCommunicator<TSparseSpace>(rDataCommunicator);
        });
    }
}

} // anonymous namespace

void  AddBasicOperations(pybind11::module& m)
{
    TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() {
        RegisterLinearAlgebraTypes<TSparseSpace>(m);
        RegisterSparseSpace<TSparseSpace>(m);
        RegisterCommunicatorFunctions<TSparseSpace>(m);
    });

    m.def("GetTrilinosBackend", &TrilinosBackend::GetActiveName,
        "Returns the active Trilinos linear algebra library, either \"tpetra\" or \"epetra\". It can be selected with the environment variable KRATOS_TRILINOS_BACKEND");
    m.def("ErrorCleaner", ErrorCleaner);

    //********************************************************************
    //********************************************************************
    py::class_< Teuchos::ParameterList > (m,"ParameterList").def(py::init<>())
    .def("set", SetDoubleValue)
    .def("set", SetIntValue)
    .def("set", SetCharValue)
    .def("setboolvalue", SetBoolValue)
    .def("SetSublistIntValue", SetSublistIntValue)
    .def("SetSublistDoubleValue", SetSublistDoubleValue)
    .def("SetSublistCharValue", SetSublistCharValue)
    .def("SetSublistBoolValue", SetSublistBoolValue)
//     .def(self_ns::str(self))
    ;
}

} // namespace Kratos::Python.

#endif // KRATOS_PYTHON defined
