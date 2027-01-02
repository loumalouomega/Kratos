# System Identification Application

Finds the properties or the loads of a model from measurements, with the sensors of this application and the algorithms of `OptimizationApplication`.

## Measured modes

- `utilities/measured_modes.py`: `MeasuredModes.ReadUNV` reads the nodes and the modes of a Universal File in text format (datasets 15, 2411 and 55), and `ReadCSV` a table with a row for each sensor. `list_of_sensor_parameters` has the sensors of the file for `CreateSensors`.
- `utilities/modal_utils.py`: `CalculateSensorModes` gives the values of any type of sensor in the modes of a `ModalBasis`, to be compared with `CalculateMAC` or expanded with `ModalExpansion`, of `StructuralMechanicsApplication/modal_correlation.py`. `CalculateFrequencySensitivities` gives the derivatives of the frequencies with respect to a property of each element.
- `utilities/modal_updating.py`: `FrequencyUpdating` finds a few factors of the properties from the frequencies, and their covariance.
- `utilities/constitutive_relation_error.py`: error in the constitutive relation of the model with the measured modes, with few sensors and without pairing modes. It gives a map of the elements where the model is wrong, its gradient without adjoint problem, and `ConstitutiveRelationErrorUpdating`, which corrects only the wrong regions. For noisy data use a `measurement_factor` near 1.
- `responses/constitutive_relation_error_response.py`: the same error as a response for the optimization process.
- `responses/eigenfrequency_response.py`: response for the optimization process, when there is an unknown for each element. Its primal analysis is an eigenvalue analysis.

```json
{
    "name": "frequencies",
    "type": "eigenfrequency_response",
    "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
    "settings": {
        "primal_analysis_name"      : "modes",
        "evaluated_model_part_names": ["Structure"],
        "measured_modes_file_name"  : "measured.csv",
        "sensor_group_name"         : "sensors"
    }
}
```

With `measured_modes_file_name` each measured mode is compared with the computed one with the most similar shape. Without shapes, use `measured_frequencies` and, if they are not the first ones, `mode_numbers`. Repeated eigenvalues do not have derivatives, and there is an error.
