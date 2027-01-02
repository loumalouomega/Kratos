import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.ContactStructuralMechanicsApplication import replace_properties_process

import json
import os

class TestReplacePropertiesProcess(KratosUnittest.TestCase):
    def setUp(self):
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        self.file_name = "test_replace_properties_process_materials.json"

    def tearDown(self):
        if os.path.isfile(self.file_name):
            os.remove(self.file_name)

    def test_replace_properties(self):
        """ The properties are only replaced inside the interval """
        materials = {"properties" : [{"model_part_name" : "Structure", "properties_id" : 1, "Material" : {"Variables" : {"YOUNG_MODULUS" : 2.0}, "Tables" : {}}}]}
        with open(self.file_name, "w") as materials_file:
            json.dump(materials, materials_file)

        model = KM.Model()
        model_part = model.CreateModelPart("Structure")
        properties = model_part.CreateNewProperties(1)
        properties.SetValue(KM.YOUNG_MODULUS, 1.0)
        settings = KM.Parameters("""{"Parameters" : {"model_part_name" : "Structure", "materials_filename" : "", "interval" : [1.0, "End"]}}""")
        settings["Parameters"]["materials_filename"].SetString(self.file_name)
        process = replace_properties_process.Factory(settings, model)
        for time, young_modulus in ((0.5, 1.0), (1.5, 2.0)):
            model_part.ProcessInfo[KM.TIME] = time
            process.ExecuteInitializeSolutionStep()
            self.assertEqual(model_part.GetProperties()[1].GetValue(KM.YOUNG_MODULUS), young_modulus)

if __name__ == '__main__':
    KratosUnittest.main()
