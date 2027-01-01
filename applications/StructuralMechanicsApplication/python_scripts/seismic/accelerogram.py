import math
import os

import numpy as np

standard_gravity = 9.80665


class Accelerogram:
    """Acceleration of the ground with a constant time step. It is linear between the samples, and the integrals are exact for that function.

    The unit of the acceleration is the one of the model, and gravity is its standard value in that unit, 9.80665 in m/s2. The methods that
    change the record return a new one.
    """

    def __init__(self, time_step, acceleration, gravity=standard_gravity, name=""):
        self.time_step = float(time_step)
        self.acceleration = np.array(acceleration, dtype=float).reshape(-1)
        self.gravity = gravity
        self.name = name
        if not self.time_step > 0.0: raise Exception("The time step must be positive.")
        if len(self.acceleration) < 2: raise Exception("The accelerogram needs at least two values.")

    # Files

    @classmethod
    def ReadAT2(cls, file_name, gravity=standard_gravity):
        """File of the PEER data base: four lines of header, the last one with the number of points and the time step, and the values in g."""
        with open(file_name) as file: lines = file.readlines()
        header = lines[3].replace(",", " ").replace("=", " ").split()
        numbers = []
        for word in header:
            try: numbers.append(float(word))
            except ValueError: pass
        if len(numbers) < 2: raise Exception('The fourth line of "{}" does not have the number of points and the time step.'.format(file_name))
        number_of_points, time_step = int(numbers[0]), numbers[1]
        values = np.array(" ".join(lines[4:]).split(), dtype=float)
        if len(values) != number_of_points: raise Exception('"{}" has {} values, but the header says {}.'.format(file_name, len(values), number_of_points))
        return cls(time_step, values * gravity, gravity, os.path.splitext(os.path.basename(file_name))[0])

    @classmethod
    def ReadTwoColumns(cls, file_name, factor=1.0, gravity=standard_gravity, time_step=None):
        """File with the time and the acceleration in each line, separated by spaces or commas. The lines that start with # are comments.

        factor     -- multiplies the values, for example 9.80665 if they are in g
        time_step  -- needed only if the times are not equidistant. The record is then interpolated
        """
        with open(file_name) as file:
            rows = [[float(x) for x in line.replace(",", " ").split()[:2]] for line in file if line.strip() != "" and not line.strip().startswith("#")]
        times, values = np.array(rows).T
        steps = np.diff(times)
        if (steps <= 0.0).any(): raise Exception('The times of "{}" are not in order.'.format(file_name))
        name = os.path.splitext(os.path.basename(file_name))[0]
        mean_step = (times[-1] - times[0]) / (len(times) - 1)
        if time_step is None:
            # The times of the files are rounded
            if np.abs(times - times[0] - mean_step * np.arange(len(times))).max() > 0.02 * mean_step:
                raise Exception('The times of "{}" are not equidistant. Give a time step to interpolate them.'.format(file_name))
            return cls(mean_step, values * factor, gravity, name)
        new_times = times[0] + time_step * np.arange(int(math.floor((times[-1] - times[0]) / time_step * (1.0 + 1.0e-12))) + 1)
        return cls(time_step, np.interp(new_times, times, values) * factor, gravity, name)

    def WriteTwoColumns(self, file_name):
        np.savetxt(file_name, np.column_stack((self.times, self.acceleration)), fmt="%.12e", header="Time Acceleration")

    def WriteAT2(self, file_name):
        with open(file_name, "w") as file:
            file.write("KRATOS MULTIPHYSICS\n{}\nACCELERATION TIME SERIES IN UNITS OF G\nNPTS= {:6d}, DT= {:.10g} SEC\n".format(self.name, len(self.acceleration), self.time_step))
            values = self.acceleration / self.gravity
            for i in range(0, len(values), 5): file.write("".join("{:22.14E}".format(value) for value in values[i:i + 5]) + "\n")

    # Results

    @property
    def times(self):
        return self.time_step * np.arange(len(self.acceleration))

    @property
    def duration(self):
        return self.time_step * (len(self.acceleration) - 1)

    @property
    def velocity(self):
        a = self.acceleration
        return np.concatenate(([0.0], np.cumsum(0.5 * self.time_step * (a[:-1] + a[1:]))))

    @property
    def displacement(self):
        a, h = self.acceleration, self.time_step
        return np.concatenate(([0.0], np.cumsum(h * self.velocity[:-1] + h**2 * (a[:-1] / 3.0 + a[1:] / 6.0))))

    @property
    def peak_acceleration(self):
        return np.abs(self.acceleration).max()

    @property
    def peak_velocity(self):
        return np.abs(self.velocity).max()

    @property
    def peak_displacement(self):
        return np.abs(self.displacement).max()

    def _CumulativeSquare(self):
        a = self.acceleration
        return np.concatenate(([0.0], np.cumsum(self.time_step / 3.0 * (a[:-1]**2 + a[:-1] * a[1:] + a[1:]**2))))

    @property
    def arias_intensity(self):
        """pi / (2 g) int a^2 dt"""
        return 0.5 * math.pi / self.gravity * self._CumulativeSquare()[-1]

    @property
    def cumulative_absolute_velocity(self):
        """int |a| dt, also right in the steps with a change of sign"""
        a, b = self.acceleration[:-1], self.acceleration[1:]
        total = np.abs(a) + np.abs(b)
        changes = a * b < 0.0
        # Two triangles
        areas = np.where(changes, (a**2 + b**2) / np.where(total > 0.0, total, 1.0), total)
        return 0.5 * self.time_step * areas.sum()

    def CalculateSignificantDuration(self, start=0.05, end=0.95):
        """Time between two fractions of the Arias intensity"""
        cumulative = self._CumulativeSquare()
        return float(np.interp(end * cumulative[-1], cumulative, self.times) - np.interp(start * cumulative[-1], cumulative, self.times))

    # Changes

    def _Create(self, acceleration, time_step=None):
        return Accelerogram(self.time_step if time_step is None else time_step, acceleration, self.gravity, self.name)

    def Scale(self, factor):
        return self._Create(factor * self.acceleration)

    def ScaleToPeak(self, peak_acceleration):
        return self.Scale(peak_acceleration / self.peak_acceleration)

    def Resample(self, time_step):
        """Linear interpolation if the new step is smaller. If it is larger, the frequencies that it can't represent are removed before."""
        record = self if time_step <= self.time_step * (1.0 + 1.0e-12) else self.Filter(maximum_frequency=0.4 / time_step, order=8)
        number_of_points = int(math.floor(self.duration / time_step * (1.0 + 1.0e-12))) + 1
        return self._Create(np.interp(time_step * np.arange(number_of_points), self.times, record.acceleration), time_step)

    def Filter(self, minimum_frequency=None, maximum_frequency=None, order=4):
        """Butterworth filter without phase, as if it were applied forwards and backwards. The gain in the limits is 0.5."""
        n = len(self.acceleration)
        # Zeros before and after, because the filter does not have phase and its response begins before the record
        padding = n if minimum_frequency is None else max(n, int(math.ceil(1.5 * order / (minimum_frequency * self.time_step))))
        size = 2**int(math.ceil(math.log2(n + 2 * padding)))
        values = np.zeros(size)
        values[padding:padding + n] = self.acceleration
        frequencies = np.fft.rfftfreq(size, self.time_step)
        gain = np.ones(len(frequencies))
        if maximum_frequency is not None: gain /= 1.0 + (frequencies / maximum_frequency)**(2 * order)
        if minimum_frequency is not None:
            ratio = (frequencies / minimum_frequency)**(2 * order)
            gain *= ratio / (1.0 + ratio)
        return self._Create(np.fft.irfft(np.fft.rfft(values) * gain, size)[padding:padding + n])

    def CorrectBaseline(self, degree=3, minimum_frequency=None, maximum_frequency=None, order=4, zero_final_values=True):
        """Removes from the velocity its best polynomial without constant term, filters the record, and makes zero the final velocity and displacement.

        The polynomial removes the drift due to small errors of the acceleration. The last correction is a smooth function with zero value at both ends. Use degree = 0 to skip
        the polynomial. The permanent displacements near a fault are also removed.
        """
        acceleration = self.acceleration.copy()
        if degree > 0:
            x = self.times / self.duration
            coefficients = np.linalg.lstsq(np.column_stack([x**k for k in range(1, degree + 1)]), self.velocity, rcond=None)[0]
            acceleration -= sum(k * coefficients[k - 1] * x**(k - 1) for k in range(1, degree + 1)) / self.duration
        record = self._Create(acceleration)
        if minimum_frequency is not None or maximum_frequency is not None: record = record.Filter(minimum_frequency, maximum_frequency, order)
        return record._RemoveFinalValues() if zero_final_values else record

    def _RemoveFinalValues(self):
        x = self.times / self.duration
        shapes = [self._Create(x**2 * (1.0 - x)**2), self._Create(x**2 * (1.0 - x)**2 * (x - 0.5))]
        matrix = np.array([[shape.velocity[-1] for shape in shapes], [shape.displacement[-1] for shape in shapes]])
        factors = np.linalg.solve(matrix, [self.velocity[-1], self.displacement[-1]])
        return self._Create(self.acceleration - factors[0] * shapes[0].acceleration - factors[1] * shapes[1].acceleration)

    def Delay(self, time):
        """The same record, which starts later. The time is rounded to a whole number of steps, and the total duration is larger."""
        return self._Create(np.concatenate((np.zeros(int(round(time / self.time_step))), self.acceleration)))

    def CalculateCorrelation(self, other):
        """Correlation coefficient with another record of the same length, without delay"""
        a, b = self.acceleration - self.acceleration.mean(), other.acceleration - other.acceleration.mean()
        return float(a @ b / math.sqrt((a @ a) * (b @ b)))
