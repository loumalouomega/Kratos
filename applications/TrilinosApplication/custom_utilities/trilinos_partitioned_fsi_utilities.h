//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Źorrilla
//                   Jordi Cotela
//

#if !defined(KRATOS_TRILINOS_PARTITIONED_FSI_UTILITIES_H )
#define  KRATOS_TRILINOS_PARTITIONED_FSI_UTILITIES_H



// System includes
#include <string>
#include <iostream>


// External includes

// Project includes
#include "includes/define.h"
#include "utilities/parallel_utilities.h"
#include "trilinos_application.h"

#include "../FSIApplication/custom_utilities/partitioned_fsi_utilities.hpp"

namespace Kratos
{
  ///@addtogroup TrilinosApplication
  ///@{

  ///@name Kratos Globals
  ///@{

  ///@}
  ///@name Type Definitions
  ///@{

  ///@}
  ///@name  Enum's
  ///@{

  ///@}
  ///@name  Functions
  ///@{

  ///@}
  ///@name Kratos Classes
  ///@{

  /// Trilinos version of the partitioned FSI tools
  /** @see PartitionedFSIUtilities */
  template< class TSpace, class TValueType, unsigned int TDim >
  class TrilinosPartitionedFSIUtilities : public PartitionedFSIUtilities<TSpace,TValueType,TDim>
  {
  public:
      ///@name Type Definitions
      ///@{

      /// Pointer definition of TrilinosPartitionedFSIUtilities
      KRATOS_CLASS_POINTER_DEFINITION(TrilinosPartitionedFSIUtilities);

      typedef typename TSpace::VectorType                     VectorType;
      typedef typename TSpace::MatrixType                     MatrixType;

      typedef typename TSpace::VectorPointerType              VectorPointerType;
      typedef typename TSpace::MatrixPointerType              MatrixPointerType;

      typedef typename TSpace::MapType                        MapType;
      typedef typename TSpace::CommunicatorType               CommunicatorType;

      ///@}
      ///@name Life Cycle
      ///@{

      /// Default constructor.
      TrilinosPartitionedFSIUtilities(const CommunicatorType& rCommunicator):
        mrCommunicator(rCommunicator)
      {}

      /// Destructor.
      virtual ~TrilinosPartitionedFSIUtilities() override {}


      ///@}
      ///@name Operators
      ///@{


      ///@}
      ///@name Operations
      ///@{

      VectorPointerType SetUpInterfaceVector(ModelPart& rInterfaceModelPart) override
      {
          // Initialize the map for the vector
          int NumLocalInterfaceDofs = rInterfaceModelPart.GetCommunicator().LocalMesh().NumberOfNodes() * TDim;
          int NumGlobalInterfaceDofs = rInterfaceModelPart.GetCommunicator().GetDataCommunicator().SumAll(NumLocalInterfaceDofs);
          int IndexBase = 0; // 0 for C-style vectors, 1 for Fortran numbering

          // Create new vector using given map
          VectorPointerType p_int_vect;
          if constexpr (TSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::EPETRA) {
              p_int_vect = VectorPointerType(new VectorType(MapType(NumGlobalInterfaceDofs,NumLocalInterfaceDofs,IndexBase,mrCommunicator)));
          } else {
          #ifdef HAVE_TPETRA
              p_int_vect = TSpace::CreateVector(Teuchos::rcp(new MapType(NumGlobalInterfaceDofs,NumLocalInterfaceDofs,IndexBase,TSpace::CopyCommunicator(mrCommunicator))));
          #endif
          }

          // Set interface vector to zero
          TSpace::SetToZero(*p_int_vect);

          return p_int_vect;
      }

      ///@}
      ///@name Access
      ///@{


      ///@}
      ///@name Inquiry
      ///@{


      ///@}
      ///@name Input and output
      ///@{


      ///@}
      ///@name Friends
      ///@{


      ///@}

    protected:
      ///@name Protected static Member Variables
      ///@{


      ///@}
      ///@name Protected member Variables
      ///@{


      ///@}
      ///@name Protected Operators
      ///@{


      ///@}
      ///@name Protected Operations
      ///@{

      virtual void SetLocalValue(VectorType& rVector, int LocalRow, double Value) const override
      {
          // Note: We don't use SetValue because TrilinosSpace forces a GlobalAssemble after each SetValue
          if constexpr (TSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::EPETRA) {
              TSpace::SetLocalVecNoAssemble(rVector,LocalRow,Value);
          } else {
              KRATOS_CRITICAL_SECTION // This is called from parallel regions, and the access to the Tpetra vectors is not thread safe
              TSpace::SetLocalVecNoAssemble(rVector,LocalRow,Value);
          }
      }

      virtual double GetLocalValue(const VectorType& rVector, int LocalRow) const override
      {
          if constexpr (TSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::EPETRA) {
              return rVector[0][LocalRow];
          } else {
              KRATOS_CRITICAL_SECTION // This is called from parallel regions, and the access to the Tpetra vectors is not thread safe
              return rVector.getData(0)[LocalRow];
          }
      }


      ///@}
      ///@name Protected  Access
      ///@{


      ///@}
      ///@name Protected Inquiry
      ///@{


      ///@}
      ///@name Protected LifeCycle
      ///@{


      ///@}

    private:
      ///@name Static Member Variables
      ///@{


      ///@}
      ///@name Member Variables
      ///@{

      const CommunicatorType& mrCommunicator;


      ///@}
      ///@name Private Operators
      ///@{


      ///@}
      ///@name Private Operations
      ///@{


      ///@}
      ///@name Private  Access
      ///@{


      ///@}
      ///@name Private Inquiry
      ///@{


      ///@}
      ///@name Un accessible methods
      ///@{

      /// Assignment operator.
      TrilinosPartitionedFSIUtilities& operator=(TrilinosPartitionedFSIUtilities const& rOther){}

      /// Copy constructor.
      TrilinosPartitionedFSIUtilities(TrilinosPartitionedFSIUtilities const& rOther){}


      ///@}

    }; // Class TrilinosPartitionedFSIUtilities

  ///@}

  ///@name Type Definitions
  ///@{


  ///@}
  ///@name Input and output
  ///@{


  ///@} addtogroup block

}  // namespace Kratos.

#endif // KRATOS_TRILINOS_PARTITIONED_FSI_UTILITIES_H  defined
