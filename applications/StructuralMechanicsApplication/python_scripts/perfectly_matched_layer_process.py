import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.seismic.free_field import ElasticSoil


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("Expected input shall be a Parameters object, encapsulating a json string")
    return PerfectlyMatchedLayerProcess(model, settings["Parameters"])


class PerfectlyMatchedLayerProcess(KM.Process):
    """Changes the elements of a model part into PerfectlyMatchedLayerElement, which absorbs waves of any angle. The layer is out of a box with the model, and its outer sides are fixed. It is only for dynamic analyses that
    start from rest.

    The box is the one of the elements that are not in the layer. In the sides where the layer has thickness L, at the distance x of the box, the attenuation is b_0 (x / L)^"order", with
    b_0 = ("order" + 1) V_p log(1 / R) / (2 L), where R is "reflection", the theoretical reflection of the normal waves. The real one also depends on the mesh: use 5 elements or more in the thickness.
    "stretching" is the largest value of the real stretching, with the same function, for the surface waves and the evanescent ones.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.settings = settings
        self.model_part = model[settings["model_part_name"].GetString()]

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"               : "Layer that absorbs the waves that leave the model.",
            "model_part_name"    : "",
            "order"              : 2,
            "reflection"         : 1.0e-3,
            "stretching"         : 0.0,
            "fix_outer_boundary" : true
        }""")

    def ExecuteInitialize(self):
        root, layer = self.model_part.GetRootModelPart(), self.model_part
        reflection, order, stretching = self.settings["reflection"].GetDouble(), self.settings["order"].GetInt(), self.settings["stretching"].GetDouble()
        if not 0.0 < reflection < 1.0: raise Exception("\"reflection\" must be between 0 and 1, and not {}.".format(reflection))
        if layer.NumberOfElements() == 0: raise Exception("There are not elements in {}.".format(layer.FullName()))

        ids = {element.Id for element in layer.Elements}
        interior = {node.Id for element in root.Elements if element.Id not in ids for node in element.GetNodes()}
        positions = lambda nodes: np.array([[node.X0, node.Y0, node.Z0] for node in nodes])
        inner = positions([node for node in root.Nodes if node.Id in interior])
        if len(inner) == 0: raise Exception("There are not elements out of the layer {}.".format(layer.FullName()))
        outer = positions(layer.Nodes)
        low, high, outer_low, outer_high = inner.min(axis=0), inner.max(axis=0), outer.min(axis=0), outer.max(axis=0)
        tolerance = 1.0e-9 * np.max(outer_high - outer_low)
        velocity = max(ElasticSoil.FromProperties(properties).pressure_velocity for properties in {element.Properties.Id : element.Properties for element in layer.Elements}.values())
        factor = 0.5 * (order + 1) * velocity * math.log(1.0 / reflection)
        components = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z)
        for node, position in zip(layer.Nodes, outer):
            attenuations, stretchings = [0.0] * 3, [0.0] * 3
            for axis in range(3):
                for distance, thickness in ((low[axis] - position[axis], low[axis] - outer_low[axis]), (position[axis] - high[axis], outer_high[axis] - high[axis])):
                    if thickness <= tolerance or distance <= tolerance: continue
                    attenuations[axis] = float(factor / thickness * (distance / thickness)**order)
                    stretchings[axis] = float(stretching * (distance / thickness)**order)
                    if self.settings["fix_outer_boundary"].GetBool() and distance >= thickness - tolerance:
                        for component in components: node.Fix(component)
            node.SetValue(SMA.PML_ATTENUATION, KM.Array3(attenuations))
            node.SetValue(SMA.PML_STRETCHING, KM.Array3(stretchings))
        if root.ProcessInfo[KM.IS_RESTARTED]: return
        geometry = next(iter(layer.Elements)).GetGeometry()
        name = "PerfectlyMatchedLayerElement{}D{}N".format(geometry.WorkingSpaceDimension(), geometry.PointsNumber())
        KM.ReplaceElementsAndConditionsProcess(layer, KM.Parameters('{"element_name" : "%s", "condition_name" : ""}' % name)).Execute()
