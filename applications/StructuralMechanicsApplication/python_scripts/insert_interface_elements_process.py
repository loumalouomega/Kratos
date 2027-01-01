import math

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return InsertInterfaceElementsProcess(model, settings["Parameters"])


def CalculateCohesiveZoneLength(young_modulus, poisson_ratio, fracture_energy, strength):
    """Length of the zone with tractions in front of a crack in a large body, approximately. It is shorter in thin arms"""
    return young_modulus * fracture_energy / ((1.0 - poisson_ratio**2) * strength**2)


class InsertInterfaceElementsProcess(KM.Process):
    """Separates the mesh between two groups of elements, and adds interface elements without thickness there.

    The elements of both groups must share the nodes of the surface. See InterfaceInsertionUtility for the nodes, the conditions and the sub model parts. It is done in the construction of the process or in ExecuteInitialize,
    before the initialization of the elements.

    The process prints the length of the cohesive zone and the size of the elements. At least four or five elements are needed in this length. If the material has a lower strength and the same energy, the length is larger.
    If there is a plane of symmetry in the interface, the model has only one side: then the energy of the material must be half of the one of the crack.
    """

    def __init__(self, model, settings):
        super().__init__()
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.model = model
        self.settings = settings

    @staticmethod
    def GetDefaultParameters():
        return KM.Parameters("""{
            "help"                      : "Separates the mesh between two groups of elements, and adds interface elements without thickness there.",
            "lower_model_part_name"     : "",
            "upper_model_part_name"     : "",
            "interface_model_part_name" : "",
            "element_name"              : "SmallDisplacementCohesiveElement",
            "properties_id"             : 0,
            "material"                  : {}
        }""")

    def ExecuteInitialize(self):
        lower, upper = self.model[self.settings["lower_model_part_name"].GetString()], self.model[self.settings["upper_model_part_name"].GetString()]
        name = self.settings["interface_model_part_name"].GetString()
        root = lower.GetRootModelPart()
        if name.split(".")[0] != root.Name: name = root.Name + "." + name
        self.interface = self.model[name] if self.model.HasModelPart(name) else root.CreateSubModelPart(name[len(root.Name) + 1:])
        properties_id = self.settings["properties_id"].GetInt()
        if properties_id == 0: properties_id = max(properties.Id for properties in root.Properties) + 1
        has_material = self.settings["material"].Has("constitutive_law")
        if has_material:
            materials = KM.Parameters("""{"properties" : [{}]}""")
            materials["properties"][0].AddString("model_part_name", self.interface.FullName())
            materials["properties"][0].AddInt("properties_id", properties_id)
            materials["properties"][0].AddValue("Material", self.settings["material"])
            if not self.settings["material"].Has("Tables"): materials["properties"][0]["Material"].AddValue("Tables", KM.Parameters("{}"))
            KM.ReadMaterialsUtility(self.model).ReadMaterials(materials)
        self.properties = self.interface.GetProperties(properties_id) if self.interface.HasProperties(properties_id) else self.interface.CreateNewProperties(properties_id)
        number_of_elements = SMA.InterfaceInsertionUtility.Insert(lower, upper, self.interface, self.settings["element_name"].GetString(), self.properties)
        KM.Logger.PrintInfo("InsertInterfaceElementsProcess", number_of_elements, "interface elements between", lower.FullName(), "and", upper.FullName())
        if has_material: self._PrintCohesiveZone(lower, upper)

    def _PrintCohesiveZone(self, lower, upper):
        # The materials of the cohesive laws of the ConstitutiveLawsApplication
        if not (KM.KratosGlobals.HasVariable("COHESIVE_NORMAL_STRENGTH") and KM.KratosGlobals.HasVariable("FRACTURE_ENERGY_MODE_I")): return
        values = [KM.KratosGlobals.GetVariable(name) for name in ("FRACTURE_ENERGY_MODE_I", "COHESIVE_NORMAL_STRENGTH")]
        properties = next(iter(self.interface.Elements)).Properties
        if not all(properties.Has(variable) for variable in values): return
        lengths = []
        for model_part in (lower, upper):
            for solid in {element.Properties.Id : element.Properties for element in model_part.Elements}.values():
                if solid.Has(KM.YOUNG_MODULUS) and solid.Has(KM.POISSON_RATIO):
                    lengths.append(CalculateCohesiveZoneLength(solid[KM.YOUNG_MODULUS], solid[KM.POISSON_RATIO], *[properties[variable] for variable in values]))
        if not lengths: return
        self.cohesive_zone_length = min(lengths)
        self.element_size = 0.0
        for element in self.interface.Elements:
            nodes = element.GetGeometry()
            self.element_size = max(self.element_size, math.dist((nodes[0].X0, nodes[0].Y0, nodes[0].Z0), (nodes[1].X0, nodes[1].Y0, nodes[1].Z0)))
        message = "Length of the cohesive zone: {:.4g}. Size of the interface elements: {:.4g}".format(self.cohesive_zone_length, self.element_size)
        if self.cohesive_zone_length < 4.0 * self.element_size: KM.Logger.PrintWarning("InsertInterfaceElementsProcess", message + ". There should be at least four elements in this length")
        else: KM.Logger.PrintInfo("InsertInterfaceElementsProcess", message)
