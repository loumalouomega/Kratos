from pathlib import Path
import csv

import numpy

import KratosMultiphysics as Kratos


class MeasuredModes:
    """Natural frequencies and mode shapes of a test.

    Attributes:
        frequencies (numpy.ndarray): In Hz.
        damping_ratios (numpy.ndarray): Of each mode.
        shapes (numpy.ndarray): One row per mode and one column per sensor. They can be complex.
        sensor_names (list[str]): Name of the sensor of each column.
        list_of_sensor_parameters (list[Kratos.Parameters]): Displacement sensors of the columns, to be used in CreateSensors. Empty if the locations are not known.
    """
    def __init__(self, frequencies, shapes, sensor_names: 'list[str]', damping_ratios=None, list_of_sensor_parameters: 'list[Kratos.Parameters]' = []) -> None:
        self.frequencies = numpy.array(frequencies, dtype=float)
        self.shapes = numpy.atleast_2d(shapes)
        self.sensor_names = list(sensor_names)
        self.damping_ratios = numpy.zeros(len(self.frequencies)) if damping_ratios is None else numpy.array(damping_ratios, dtype=float)
        self.list_of_sensor_parameters = list(list_of_sensor_parameters)
        if self.shapes.shape != (len(self.frequencies), len(self.sensor_names)):
            raise RuntimeError(f"The mode shapes have the size {self.shapes.shape}, and there are {len(self.frequencies)} frequencies and {len(self.sensor_names)} sensors.")

    def GetShapes(self, sensor_names: 'list[str]') -> numpy.ndarray:
        """Shapes with the columns of the given sensors, in their order."""
        missing = [name for name in sensor_names if name not in self.sensor_names]
        if missing:
            raise RuntimeError(f"The measured modes do not have the sensors {missing}.")
        return self.shapes[:, [self.sensor_names.index(name) for name in sensor_names]]

    @classmethod
    def ReadCSV(cls, file_name: 'str | Path') -> 'MeasuredModes':
        """Reads a table with one row per sensor. The first row is "name" and the frequencies of the modes in Hz, and the first column has the names of the sensors."""
        with open(file_name, "r") as file:
            rows = [[item.strip() for item in row] for row in csv.reader(file) if row]
        if len(rows) < 2 or rows[0][0] != "name":
            raise RuntimeError(f"\"{file_name}\" must have a first row with \"name\" and the frequencies, and a row for each sensor.")
        return cls([float(value) for value in rows[0][1:]], numpy.array([[float(value) for value in row[1:]] for row in rows[1:]]).T, [row[0] for row in rows[1:]])

    def WriteCSV(self, file_name: 'str | Path') -> None:
        if numpy.iscomplexobj(self.shapes):
            raise RuntimeError("Complex modes cannot be written. Use GetRealModes before.")
        with open(file_name, "w") as file:
            file.write(",".join(["name"] + [f"{value:.10g}" for value in self.frequencies]) + "\n")
            for name, values in zip(self.sensor_names, self.shapes.T):
                file.write(",".join([name] + [f"{value:.10e}" for value in values]) + "\n")

    def GetRealModes(self) -> 'MeasuredModes':
        """Modes with the phase removed: the real part after the rotation that makes it as large as possible."""
        shapes = self.shapes
        if numpy.iscomplexobj(shapes):
            angles = -0.5 * numpy.angle(numpy.sum(shapes**2, axis=1))
            shapes = (shapes * numpy.exp(1.0j * angles)[:, None]).real
        return MeasuredModes(self.frequencies, shapes, self.sensor_names, self.damping_ratios, self.list_of_sensor_parameters)

    @classmethod
    def ReadUNV(cls, file_name: 'str | Path', tolerance: float = 1e-12) -> 'MeasuredModes':
        """Reads the nodes (datasets 15 and 2411) and the normal or complex modes (dataset 55) of a Universal File in text format.

        There is a sensor for each node and each translation that is not zero in all the modes, named "node_<id>_<direction>". The translations of the modes are in the local system of the nodes, which is only
        supported when it is the global one.
        """
        nodes: 'dict[int, tuple[numpy.ndarray, int]]' = {}
        modes: 'list[tuple[float, float, dict[int, numpy.ndarray]]]' = []
        for number, lines in _ReadDatasets(file_name):
            if number == 15:
                for line in lines:
                    fields = line.split()
                    nodes[int(fields[0])] = (numpy.array([_Float(value) for value in fields[4:7]]), int(fields[2]))
            elif number == 2411:
                for header, line in zip(lines[::2], lines[1::2]):
                    fields = header.split()
                    nodes[int(fields[0])] = (numpy.array([_Float(value) for value in line.split()]), int(fields[2]))
            elif number == 55:
                mode = _ReadMode(lines)
                if mode is not None:
                    modes.append(mode)
        if not modes:
            raise RuntimeError(f"\"{file_name}\" does not have modes (dataset 55).")

        is_complex = any(numpy.iscomplexobj(values) for _, _, data in modes for values in data.values())
        ids = sorted({node_id for _, _, data in modes for node_id in data})
        table = numpy.zeros((len(modes), len(ids), 3), dtype=complex if is_complex else float)
        for i, (_, _, data) in enumerate(modes):
            for j, node_id in enumerate(ids):
                if node_id in data:
                    table[i, j] = data[node_id][:3]
        names, columns, parameters = [], [], []
        scale = numpy.abs(table).max()
        for j, node_id in enumerate(ids):
            if node_id in nodes and nodes[node_id][1] not in (0, 1):
                raise RuntimeError(f"The displacements of the node {node_id} are in the local system {nodes[node_id][1]}, which is not supported.")
            for k, direction in enumerate("xyz"):
                if numpy.abs(table[:, j, k]).max() <= tolerance * scale:
                    continue
                names.append(f"node_{node_id}_{direction}")
                columns.append(table[:, j, k])
                if node_id in nodes:
                    sensor = Kratos.Parameters("""{"type": "displacement_sensor", "weight": 1.0, "variable_data": {}}""")
                    sensor.AddString("name", names[-1])
                    sensor.AddVector("location", Kratos.Vector(nodes[node_id][0]))
                    sensor.AddVector("direction", Kratos.Vector(numpy.eye(3)[k]))
                    parameters.append(sensor)
        return cls([mode[0] for mode in modes], numpy.array(columns).T, names, [mode[1] for mode in modes], parameters if len(parameters) == len(names) else [])


def _Float(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))

def _ReadDatasets(file_name: 'str | Path') -> 'list[tuple[int, list[str]]]':
    """The datasets are between two lines with -1, and the first line is their number."""
    with open(file_name, "r", errors="replace") as file:
        lines = [line.rstrip("\r\n") for line in file]
    datasets, start = [], None
    for i, line in enumerate(lines):
        if line.strip() == "-1" and line[:6].strip() == "-1":
            if start is None:
                start = i + 1
            else:
                header = lines[start].strip()
                if header.endswith("b") or "b " in header[:8]:
                    raise RuntimeError(f"\"{file_name}\" has binary datasets, which are not supported.")
                datasets.append((int(header.split()[0]), lines[start + 1:i]))
                start = None
    return datasets

def _ReadMode(lines: 'list[str]') -> 'tuple[float, float, dict[int, numpy.ndarray]] | None':
    """Frequency, damping ratio and translations of the nodes, or None if the dataset is another thing."""
    _, analysis, characteristic, _, data_type, size = [int(value) for value in lines[5].split()[:6]]
    if analysis not in (2, 3, 7) or characteristic not in (2, 3):
        return None
    values = [_Float(value) for value in lines[7].split()]
    if analysis == 2: # Normal mode: frequency, modal mass, viscous damping
        frequency, damping = values[0], values[2] if len(values) > 2 else 0.0
    else: # The complex eigenvalue in rad/s
        modulus = float(numpy.hypot(values[0], values[1]))
        frequency, damping = modulus / (2.0 * numpy.pi), -values[0] / modulus
    is_complex = data_type in (5, 6)
    number, data, position = size * (2 if is_complex else 1), {}, 8
    while position < len(lines):
        node_id = int(lines[position].split()[0])
        position += 1
        numbers: 'list[float]' = []
        while len(numbers) < number:
            # The fields have a fixed width, and there can be no space between them
            line = lines[position]
            numbers += [_Float(line[k:k + 13]) for k in range(0, len(line.rstrip()), 13)]
            position += 1
        array = numpy.array(numbers[:number])
        data[node_id] = array[0::2] + 1.0j * array[1::2] if is_complex else array
    return frequency, damping, data
