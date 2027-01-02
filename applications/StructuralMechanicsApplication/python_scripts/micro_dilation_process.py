import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import micro_dilation


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return MicroDilationProcess(model, settings["Parameters"])


class MicroDilationProcess(KM.Process):
    """Adds a MicroDilationElement to each solid of a model part, to give a width to the shear bands of dilatant soils and rocks that soften.

    - The elements must be of second order. They can be the ones of StructuralMechanicsApplication or the U-Pw of GeoMechanicsApplication, with any law.
    - The solver needs "auxiliary_variables_list" : ["NONLOCAL_VARIABLE", "REACTION_NONLOCAL_VARIABLE", "NONLOCAL_MULTIPLIER", "REACTION_NONLOCAL_MULTIPLIER"], and a linear solver with pivoting. The process adds the dofs.
    - "gradient_coefficient" is c, a force. "penalty" is a stress. See MicroDilationElement, and micro_dilation.py for the value of c.
    - With "check_band_width" the process looks for the bands that the tangent of the elements predicts in each step: their smallest width goes to band_widths, and there is a warning if it is smaller than six elements, or if the material
      localises without change of volume, where this method does nothing.
    - In the analyses by stages that put the displacements to zero at the start of each one, "reset_displacements" keeps the stresses of the former stage.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model = model
        self.settings = settings
        self.band_widths = []
        self._warnings = set()

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "model_part_name"           : "please_specify_model_part_name",
            "computing_model_part_name" : "porous_computational_model_part",
            "gradient_coefficient"      : 0.0,
            "penalty"                   : 0.0,
            "check_band_width"          : false,
            "reset_displacements"       : false
        }""")

    def ExecuteInitialize(self):
        self.model_part = self.model[self.settings["model_part_name"].GetString()]
        name = "MicroDilation"
        if self.model_part.HasSubModelPart(name):
            self.part = self.model_part.GetSubModelPart(name)
            self._find_solids()
            if self.settings["reset_displacements"].GetBool():
                self._store_reference()
        else:
            self.part = self.model_part.CreateSubModelPart(name)
            self._create_elements()

    def ExecuteInitializeSolutionStep(self):
        for solid, element in self._pairs:
            element.Set(KM.ACTIVE, solid.IsActive())

    def ExecuteBeforeFinalizeSolutionStep(self):
        """After this moment the laws give the tangent of an unloading"""
        if self.settings["check_band_width"].GetBool():
            self._check_band_width()

    def _create_elements(self):
        root = self.model_part.GetRootModelPart()
        for variable in (SMA.NONLOCAL_VARIABLE, SMA.REACTION_NONLOCAL_VARIABLE, SMA.NONLOCAL_MULTIPLIER, SMA.REACTION_NONLOCAL_MULTIPLIER):
            if not root.HasNodalSolutionStepVariable(variable):
                raise RuntimeError(f"MicroDilationProcess: {variable.Name()} must be in the 'auxiliary_variables_list' of the solver")
        solids = list(self.model_part.Elements)
        next_id = max((element.Id for element in root.Elements), default=0) + 1
        next_properties = max((properties.Id for properties in root.Properties), default=0) + 1
        all_properties = {}
        corners = {6: 3, 8: 4, 9: 4, 10: 4, 20: 8, 27: 8}
        self._pairs = []
        for solid in solids:
            geometry = solid.GetGeometry()
            size, dimension = geometry.PointsNumber(), geometry.WorkingSpaceDimension()
            if geometry.LocalSpaceDimension() != dimension or (dimension, size) not in ((2, 6), (2, 8), (2, 9), (3, 10), (3, 20), (3, 27)):
                raise RuntimeError(f"MicroDilationProcess: the element {solid.Id} is not a solid of second order")
            source = solid.Properties
            if source.Id not in all_properties:
                properties = root.CreateNewProperties(next_properties + len(all_properties))
                properties.SetValue(SMA.GRADIENT_COEFFICIENT, self.settings["gradient_coefficient"].GetDouble())
                properties.SetValue(SMA.NONLOCAL_PENALTY, self.settings["penalty"].GetDouble())
                if source.Has(KM.THICKNESS):
                    properties.SetValue(KM.THICKNESS, source[KM.THICKNESS])
                all_properties[source.Id] = properties
                if not self.part.HasProperties(properties.Id):
                    self.part.AddProperties(properties)
            nodes = [node.Id for node in geometry]
            self.part.AddNodes(nodes)
            element = self.part.CreateNewElement(f"MicroDilationElement{dimension}D{size}N", next_id, nodes, all_properties[source.Id])
            next_id += 1
            for node in list(geometry)[:corners[size]]:
                node.AddDof(SMA.NONLOCAL_VARIABLE, SMA.REACTION_NONLOCAL_VARIABLE)
                node.AddDof(SMA.NONLOCAL_MULTIPLIER, SMA.REACTION_NONLOCAL_MULTIPLIER)
            self._pairs.append((solid, element))
        computing_name = self.settings["computing_model_part_name"].GetString()
        if root.HasSubModelPart(computing_name):
            root.GetSubModelPart(computing_name).AddElements([element.Id for _, element in self._pairs])

    def _find_solids(self):
        """The pairs, if the elements come from a former stage"""
        own = {element.Id for element in self.part.Elements}
        solids = {tuple(node.Id for node in element.GetGeometry()): element for element in self.model_part.Elements if element.Id not in own}
        self._pairs = [(solids[tuple(node.Id for node in element.GetGeometry())], element) for element in self.part.Elements]

    def _store_reference(self):
        for node in self.part.Nodes:
            for variable in (SMA.NONLOCAL_VARIABLE, SMA.NONLOCAL_MULTIPLIER):
                node.SetValue(variable, node.GetValue(variable) + node.GetSolutionStepValue(variable))
                for step in range(self.part.GetBufferSize()):
                    node.SetSolutionStepValue(variable, step, 0.0)

    def _check_band_width(self):
        tangents, sizes = [], []
        for solid, element in self._pairs:
            if solid.IsActive():
                geometry = solid.GetGeometry()
                size = geometry.DomainSize()**(1.0 / geometry.LocalSpaceDimension()) * (2.0**0.5 if geometry.PointsNumber() == 6 else 1.0)
                for matrix in solid.CalculateOnIntegrationPoints(KM.CONSTITUTIVE_MATRIX, self.model_part.ProcessInfo):
                    tangents.append(np.array(matrix))
                    sizes.append(size)
        if not tangents:
            return
        moduli, _, is_shear = micro_dilation.CalculateBandModulus(np.array(tangents))
        time = self.model_part.ProcessInfo[KM.TIME]
        if is_shear.any():
            self._warn("shear", f"{np.count_nonzero(is_shear)} points localise without change of volume at time {time}: the regularisation does not act there, and the results depend on the mesh")
        has_band = moduli > 0.0
        width = np.inf
        if has_band.any():
            widths = 2.0 * np.pi * np.sqrt(self.settings["gradient_coefficient"].GetDouble() / moduli[has_band])
            width = widths.min()
            if (widths < 6.0 * np.array(sizes)[has_band]).any():
                self._warn("size", f"there are bands with less than six elements in their width of {width} at time {time}")
        self.band_widths.append((time, width))

    def _warn(self, kind, message):
        if kind not in self._warnings:
            self._warnings.add(kind)
            KM.Logger.PrintWarning("MicroDilationProcess", message)
