
import KratosMultiphysics.TrilinosApplication
from KratosFluidDynamicsTrilinosExtension import *

from KratosMultiphysics.TrilinosApplication.experimental_names import CreateExperimentalNamesGetter
__getattr__ = CreateExperimentalNamesGetter(globals(), KratosMultiphysics.TrilinosApplication.GetTrilinosBackend() == "tpetra")
