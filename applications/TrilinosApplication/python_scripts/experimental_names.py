import KratosMultiphysics as KM

# The names that do not follow the general rule
_special_names = {
    "Experimental_TeuchosMpiComm" : "Teuchos_MpiComm",
    "Experimental_FECrsMatrix"    : "Tpetra_FECrsMatrix",
    "Experimental_FEMultiVector"  : "Tpetra_FEMultiVector"
}

def CreateExperimentalNamesGetter(module_namespace, is_tpetra_active):
    """Creates the __getattr__ function of a module, which gives access to the deprecated "Experimental" names.

    The Tpetra classes used to have "Experimental" in their names, to distinguish them from the Epetra ones.
    Now only the classes of the active linear algebra library are available, without that distinction. Hence
    the old names only exist if Tpetra is the active one.

    Keyword arguments:
    module_namespace -- the global namespace (globals()) of the module
    is_tpetra_active -- if the active linear algebra library is Tpetra
    """
    def GetExperimentalName(name):
        if is_tpetra_active and "Experimental" in name:
            # E.g. TrilinosExperimentalBlockBuilderAndSolver and TrilinosExperimentalAmesos2Solver are now TrilinosBlockBuilderAndSolver and Amesos2Solver
            for new_name in (_special_names.get(name), name.replace("Experimental", ""), name.replace("TrilinosExperimental", "")):
                if new_name in module_namespace:
                    KM.Logger.PrintWarning("TrilinosApplication", '"{}" is deprecated, please use "{}" instead'.format(name, new_name))
                    return module_namespace[new_name]
        raise AttributeError("module '{}' has no attribute '{}'".format(module_namespace["__name__"], name))

    return GetExperimentalName
