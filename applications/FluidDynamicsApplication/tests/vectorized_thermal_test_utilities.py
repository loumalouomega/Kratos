"""Shared helpers of the vectorized thermal tests: structured meshes, backend scope and a CPU stand-in for RawKernel."""
import contextlib
import ctypes
import json
import os
import subprocess
import sys
import tempfile
import types
import shutil

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication.cfd_utils as cfd_utils
import KratosMultiphysics.FluidDynamicsApplication.vectorized_thermal_solver as vectorized_thermal_solver
from KratosMultiphysics.FluidDynamicsApplication.vectorized_cfd_stage import VectorizedCFDStage

try:
    import cupy
    HAS_CUPY = cupy.cuda.runtime.getDeviceCount() > 0
except Exception: # CuPy missing or installed without a usable device
    HAS_CUPY = False

HAS_COMPILER = shutil.which("g++") is not None


@contextlib.contextmanager
def BackendScope(parallel_type="open_mp", precision="float64"):
    """Configure cfd_utils and restore the previous configuration on exit (other test modules configure it at import)."""
    names = ("xp", "sparse", "sparse_linalg", "asnumpy", "USE_CUPY", "PRECISION", "_configured")
    backup = {name: getattr(cfd_utils, name) for name in names}
    cfd_utils.reset()
    cfd_utils.configure(parallel_type, precision)
    try:
        yield cfd_utils.xp
    finally:
        for name, value in backup.items():
            setattr(cfd_utils, name, value)


class SimplicialMesh:
    """Structured mesh of right triangles (2D) or Kuhn tetrahedra (3D) with the arrays used by the solvers."""

    def __init__(self, divisions, lengths, grading=None):
        self.dim = len(divisions)
        axes = [np.linspace(0.0, 1.0, n + 1) for n in divisions]
        if grading is not None:
            axes = [grading(a) for a in axes]
        axes = [a * l for a, l in zip(axes, lengths)]
        self.lengths = lengths
        self.X = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, self.dim)
        ids = np.arange(len(self.X)).reshape([n + 1 for n in divisions])

        if self.dim == 2:
            a, b, c, d = ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:]
            # Alternate the diagonal so that the mesh has no preferred direction
            even = (np.add.outer(np.arange(divisions[0]), np.arange(divisions[1])) % 2 == 0)
            t1 = np.where(even[..., None], np.stack([a, b, c], -1), np.stack([a, b, d], -1))
            t2 = np.where(even[..., None], np.stack([a, c, d], -1), np.stack([b, c, d], -1))
            self.conn = np.concatenate([t1.reshape(-1, 3), t2.reshape(-1, 3)])
        else:
            corner = lambda i, j, k: ids[i:ids.shape[0] - 1 + i, j:ids.shape[1] - 1 + j, k:ids.shape[2] - 1 + k]
            tets = []
            for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                p = [0, 0, 0]
                vertices = [corner(*p)]
                for axis in order:
                    p[axis] = 1
                    vertices.append(corner(*p))
                if order in ((0, 2, 1), (1, 0, 2), (2, 1, 0)): # odd permutations have negative orientation
                    vertices[1], vertices[2] = vertices[2], vertices[1]
                tets.append(np.stack(vertices, -1).reshape(-1, 4))
            self.conn = np.concatenate(tets)

        self.n_nodes = len(self.X)
        self.DN, self.vol = self._ComputeGeometry(self.X[self.conn])
        self.h = np.mean(1.0 / np.linalg.norm(self.DN, axis=2), axis=1)

    def _ComputeGeometry(self, x):
        J = x[:, 1:, :] - x[:, :1, :]
        volumes = np.linalg.det(J) / (2.0 if self.dim == 2 else 6.0)
        assert volumes.min() > 0.0
        DN = np.empty((len(x), self.dim + 1, self.dim))
        DN[:, 1:, :] = np.linalg.inv(J).swapaxes(1, 2)
        DN[:, 0, :] = -DN[:, 1:, :].sum(axis=1)
        return DN, volumes

    def BoundaryNodes(self, axis, side):
        return np.where(np.abs(self.X[:, axis] - side * self.lengths[axis]) < 1e-12)[0]

    def BoundaryFaces(self, axis, side):
        """Connectivity and areas of the faces on the plane x[axis] = side*length."""
        on_plane = np.zeros(self.n_nodes, dtype=bool)
        on_plane[self.BoundaryNodes(axis, side)] = True
        flags = on_plane[self.conn]
        elements = flags.sum(axis=1) == self.dim
        faces = self.conn[elements][flags[elements]].reshape(-1, self.dim)
        edges = self.X[faces[:, 1:]] - self.X[faces[:, :1]]
        if self.dim == 2:
            areas = np.linalg.norm(edges[:, 0], axis=1)
        else:
            areas = 0.5 * np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
        return faces, areas

    def L2Error(self, field, exact):
        """L2 norm of (field - exact), integrated with a second order Gauss quadrature."""
        a, b = (2.0 / 3.0, 1.0 / 6.0) if self.dim == 2 else (0.5854101966249685, 0.1381966011250105)
        N = np.full((self.dim + 1, self.dim + 1), b) + (a - b) * np.eye(self.dim + 1)
        x_gauss = np.einsum("gn,end->egd", N, self.X[self.conn])
        error = np.asarray(field, dtype=float)[self.conn] @ N.T - exact(x_gauss)
        return np.sqrt(np.sum(self.vol[:, None] * error**2) / (self.dim + 1))


SIDES = {2: ("Left", "Right", "Bottom", "Top"), 3: ("Left", "Right", "Bottom", "Top", "Back", "Front")}


def WriteMdpa(mesh, filename, solid_elements=()):
    """Write the mesh with one sub model part per side, the volume in 'Fluid' and 'Solid' and a single-node 'PressurePoint'."""
    face_name, volume_name = ("Line2D2", "Triangle2D3") if mesh.dim == 2 else ("Triangle3D3", "Tetrahedra3D4")
    sides = {name: mesh.BoundaryFaces(i // 2, i % 2)[0] for i, name in enumerate(SIDES[mesh.dim])}
    lines = ["Begin ModelPartData", "End ModelPartData", "", "Begin Properties 0", "End Properties", "", "Begin Nodes"]
    lines += [f"{i + 1} " + " ".join(f"{c:.12g}" for c in (*x, 0.0)[:3]) for i, x in enumerate(mesh.X)]
    lines += ["End Nodes", "", f"Begin Geometries {volume_name}"]
    lines += [f"{i + 1} " + " ".join(str(n + 1) for n in e) for i, e in enumerate(mesh.conn)]
    lines += ["End Geometries", "", f"Begin Geometries {face_name}"]
    ids, next_id = {}, len(mesh.conn) + 1
    for name, faces in sides.items():
        ids[name] = range(next_id, next_id + len(faces))
        lines += [f"{i} " + " ".join(str(n + 1) for n in f) for i, f in zip(ids[name], faces)]
        next_id += len(faces)
    lines += ["End Geometries", ""]

    def AddSubModelPart(name, nodes, geometries):
        lines.extend([f"Begin SubModelPart {name}", "    Begin SubModelPartNodes"])
        lines.extend(f"    {n}" for n in nodes)
        lines.extend(["    End SubModelPartNodes", "    Begin SubModelPartGeometries"])
        lines.extend(f"    {g}" for g in geometries)
        lines.extend(["    End SubModelPartGeometries", "End SubModelPart"])

    fluid_elements = np.setdiff1d(np.arange(len(mesh.conn)), solid_elements)
    for name, elements in (("Fluid", fluid_elements), ("Solid", np.asarray(solid_elements, dtype=int))):
        if len(elements) > 0:
            AddSubModelPart(name, np.unique(mesh.conn[elements]) + 1, elements + 1)
    for name, faces in sides.items():
        AddSubModelPart(name, np.unique(faces) + 1, ids[name])
    AddSubModelPart("PressurePoint", [1 if len(solid_elements) > 0 else mesh.n_nodes], [])
    with open(filename, "w") as f:
        f.write("\n".join(lines) + "\n")


def CreateThermalSolver(mesh, rho=1.0, cp=1.0, k=1.0, settings="{}"):
    return vectorized_thermal_solver.VectorizedThermalSolver(
        KM.Parameters(settings), mesh.DN, mesh.vol, mesh.conn, mesh.h, mesh.n_nodes, rho, cp, k)


def AdvanceThermal(solver, u, dt, n_steps, tableau, monitor=None):
    """Constant time step integration with a constant nodal velocity (None for pure conduction). The fixed values go from old to new."""
    xp = cfd_utils.xp
    u_el = None
    if u is not None:
        u_el = xp.take(xp.asarray(u, dtype=cfd_utils.PRECISION), solver.connectivity, axis=0)
    for step in range(n_steps):
        solver.BeginSubstep(u_el, dt, step / n_steps, (step + 1) / n_steps, tableau)
        for i in range(len(tableau[1])):
            solver.ComputeStageTemperature(i)
            solver.EvaluateStage(i, u_el)
        solver.FinalizeSubstep(u_el)
        solver.Commit()
        if monitor is not None:
            monitor(solver)
    return cfd_utils.asnumpy(solver.T)


def Report(name, value):
    KM.Logger.PrintInfo("VectorizedThermalTests", f"{name}: {value}")


def Slopes(errors, sizes):
    e, s = np.log(errors), np.log(sizes)
    return (e[:-1] - e[1:]) / (s[:-1] - s[1:])


# ----------------------------------------------------------------------
# Coupled problem
# ----------------------------------------------------------------------
class MeshCFDStage(VectorizedCFDStage):
    """VectorizedCFDStage on a SimplicialMesh. The boundary conditions are set by the caller after Initialize()."""

    def __init__(self, mesh, solver_settings, rho=1.0, mu=1.0, cp=1.0, k=1.0, time_step=0.1, regions=None):
        """regions is a dictionary with the elements of each sub model part of 'Fluid'."""
        self.mesh = mesh
        self.regions = regions or {}
        self.material = {"DENSITY": rho, "DYNAMIC_VISCOSITY": mu, "SPECIFIC_HEAT": cp, "CONDUCTIVITY": k}
        settings = {
            "model_part_name": "Fluid",
            "domain_size": mesh.dim,
            "weak_compressibility": False,
            "linear_solver_settings": {"tolerance": 1.0e-6, "warm_start": True},
            "time_stepping": {"time_step": time_step}}
        settings.update(solver_settings)
        parameters = KM.Parameters(json.dumps({
            "problem_data": {
                "problem_name": "test", "echo_level": 0, "start_time": 0.0, "end_time": 1.0,
                "parallel_type": "gpu" if cfd_utils.USE_CUPY else "open_mp",
                "precision": np.dtype(cfd_utils.PRECISION).name},
            "solver_settings": settings}))
        cfd_utils.reset() # The stage configures the backend by itself
        super().__init__(KM.Model(), parameters)

    def _PrepareModelPart(self):
        for i, x in enumerate(self.mesh.X):
            self.model_part.CreateNewNode(i + 1, *(*x, 0.0)[:3])
        name = "Triangle2D3" if self.dim == 2 else "Tetrahedra3D4"
        for i, nodes in enumerate(self.mesh.conn + 1):
            self.model_part.CreateNewGeometry(name, i + 1, nodes.tolist())
        for region_name, elements in self.regions.items():
            self.model_part.CreateSubModelPart(region_name).AddGeometries([int(e) + 1 for e in elements])
        self.model_part.CreateNewProperties(1)
        with tempfile.TemporaryDirectory() as folder:
            filename = os.path.join(folder, "materials.json")
            with open(filename, "w") as f:
                json.dump({"properties": [{"model_part_name": "Fluid", "properties_id": 1, "Material": {"Variables": self.material}}]}, f)
            self.material_import_settings["materials_filename"].SetString(filename)
            super()._PrepareModelPart()

    def Set(self, variable, values, nodes=None, fix=False):
        """Set a nodal value in the whole buffer (nodes are 0-based), optionally fixing it."""
        nodes = range(self.mesh.n_nodes) if nodes is None else nodes
        for i, value in zip(nodes, np.broadcast_to(values, len(nodes))):
            node = self.model_part.Nodes[int(i) + 1]
            node.SetSolutionStepValue(variable, 0, float(value))
            node.SetSolutionStepValue(variable, 1, float(value))
            if fix:
                node.Fix(variable)

    def Get(self, variable):
        return np.array([node.GetSolutionStepValue(variable) for node in self.model_part.Nodes])

    def Step(self):
        self._AdvanceTime()
        self.SolveSolutionStep()


# ----------------------------------------------------------------------
# CPU stand-in for cupy.RawKernel
# ----------------------------------------------------------------------
_PREAMBLE = """
#include <cmath>
using std::fabs; using std::sqrt; using std::pow;
#define __global__
#define __device__
#define __restrict__
struct Int3Shim { int x; };
static Int3Shim blockIdx, blockDim, threadIdx;
template<class T> static inline T fmax_shim(T a, T b) { return a > b ? a : b; }
template<class T> static inline T fmin_shim(T a, T b) { return a < b ? a : b; }
template<class T> static inline T max(T a, T b) { return a > b ? a : b; }
template<class T> static inline T min(T a, T b) { return a < b ? a : b; }
template<class T> static inline T atomicAdd(T* p, T v) { T old = *p; *p += v; return old; }
extern "C" void shim_set(int b, int d, int t) { blockIdx.x = b; blockDim.x = d; threadIdx.x = t; }
"""


class RawKernelShim:
    """Compile the CUDA source with g++ and run its threads one by one. Checks the kernel logic, not the GPU."""

    def __init__(self, source, name):
        directory = tempfile.mkdtemp()
        cpp, lib = os.path.join(directory, "k.cpp"), os.path.join(directory, "k.so")
        with open(cpp, "w") as f:
            f.write(_PREAMBLE + source)
        subprocess.run(["g++", "-O1", "-ffp-contract=off", "-w", "-shared", "-fPIC", cpp, "-o", lib], check=True)
        self.library = ctypes.CDLL(lib)
        self.function = getattr(self.library, name)
        shutil.rmtree(directory)

    def __call__(self, grid, block, args):
        converted = []
        for a in args:
            if isinstance(a, np.ndarray):
                converted.append(ctypes.c_void_p(a.ctypes.data))
            elif isinstance(a, (np.float32,)):
                converted.append(ctypes.c_float(float(a)))
            elif isinstance(a, (float, np.float64)):
                converted.append(ctypes.c_double(float(a)))
            else:
                converted.append(ctypes.c_int(int(a)))
        for b in range(grid[0]):
            for t in range(block[0]):
                self.library.shim_set(b, block[0], t)
                self.function(*converted)


@contextlib.contextmanager
def KernelShimScope():
    """Run the USE_CUPY branches of cfd_utils on NumPy arrays through RawKernelShim."""
    backup_module, backup_flag = sys.modules.get("cupy"), cfd_utils.USE_CUPY
    caches = [v for k, v in vars(cfd_utils).items() if k.endswith("_KERNELS")]
    backup_caches = [dict(c) for c in caches]
    for c in caches:
        c.clear()
    fake = types.ModuleType("cupy")
    fake.RawKernel = RawKernelShim
    sys.modules["cupy"] = fake
    cfd_utils.USE_CUPY = True
    try:
        yield
    finally:
        cfd_utils.USE_CUPY = backup_flag
        if backup_module is None:
            del sys.modules["cupy"]
        else:
            sys.modules["cupy"] = backup_module
        for c, b in zip(caches, backup_caches):
            c.clear()
            c.update(b)
