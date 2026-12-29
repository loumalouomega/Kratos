# Application dependent names and paths
from KratosMultiphysics import _ImportApplication, python_registry_utilities
from KratosSandboxApplication import *

application = KratosSandboxApplication()
application_name = "KratosSandboxApplication"

_ImportApplication(application, application_name)

from . import python_registry_lists
python_registry_utilities.RegisterModelersList("KratosMultiphysics.SandboxApplication", python_registry_lists)
python_registry_utilities.RegisterOperationsList("KratosMultiphysics.SandboxApplication", python_registry_lists)
python_registry_utilities.RegisterProcessesList("KratosMultiphysics.SandboxApplication", python_registry_lists)