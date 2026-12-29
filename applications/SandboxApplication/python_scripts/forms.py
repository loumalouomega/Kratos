"""High-level SandboxForm front end for Kratos Multiphysics."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

import KratosMultiphysics.SandboxApplication as Sandbox

from .geometry_maps import (
    GeometryMapSpec,
    build_facet_lookup,
    link_boundary_conditions,
)


class SandboxForm:
    """Compiles a variational form (UFL/FFCx or SymPy) and registers it with Kratos."""

    def __init__(
        self,
        residual_form,
        unknown=None,
        variables: Optional[Dict[Any, Any]] = None,
        constants: Optional[Dict[Any, Any]] = None,
        jacobian_form=None,
        metadata: Optional[Dict[str, Any]] = None,
        use_current_coordinates: bool = False,
        backend: str = "ffcx",
        cache_dir: Optional[Path] = None,
        name: str = "",
    ):
        self.residual_form = residual_form
        self.unknown = unknown
        self.variables = dict(variables or {})
        self.constants = dict(constants or {})
        self.jacobian_form = jacobian_form
        self.metadata = dict(metadata or {})
        self.use_current_coordinates = use_current_coordinates
        self.backend = backend.lower()
        self.cache_dir = cache_dir
        self.name = name

        self.bundle: Optional[Sandbox.SandboxKernelBundle] = None
        self.geometry_spec: Optional[GeometryMapSpec] = None
        self.kernel_id: int = -1
        self.compile_stats: Dict[str, Any] = {}

    def compile(self, data_communicator=None) -> int:
        """Compile the form into a C shared library and register its KernelBundle."""
        if self.backend == "ffcx":
            from .ffcx_backend import compile_ufl_form_to_bundle

            bundle, spec, stats = compile_ufl_form_to_bundle(
                F=self.residual_form,
                unknown=self.unknown,
                variables=self.variables,
                constants=self.constants,
                J=self.jacobian_form,
                metadata=self.metadata or None,
                use_current_coordinates=self.use_current_coordinates,
                cache_dir=self.cache_dir,
                data_communicator=data_communicator,
                form_name=self.name,
            )
        elif self.backend == "sympy":
            from .sympy_backend import compile_sympy_form_to_bundle

            bundle, spec, stats = compile_sympy_form_to_bundle(
                form_spec=self.residual_form,
                cache_dir=self.cache_dir,
                data_communicator=data_communicator,
                form_name=self.name,
            )
        else:
            raise ValueError(
                f"Unknown SandboxForm backend '{self.backend}'. Supported: 'ffcx', 'sympy'."
            )

        self.bundle = bundle
        self.geometry_spec = spec
        self.compile_stats = stats
        self.kernel_id = Sandbox.KernelRegistry.register(bundle)
        return self.kernel_id

    @property
    def element_name(self) -> str:
        if self.geometry_spec is None:
            raise RuntimeError("Call compile() or register() before accessing element_name.")
        return self.geometry_spec.kratos_element_name

    @property
    def condition_name(self) -> str:
        if self.geometry_spec is None:
            raise RuntimeError("Call compile() or register() before accessing condition_name.")
        return self.geometry_spec.kratos_condition_name

    def register(
        self,
        model_part,
        properties=None,
        element_name: Optional[str] = None,
        condition_name: Optional[str] = None,
        boundary_sub_model_parts: Optional[Dict[int, Any]] = None,
    ) -> int:
        """Compile, register in KernelRegistry, attach kernel metadata to Properties,
        register optional element/condition name aliases, and link any ds conditions.
        """
        data_comm = model_part.GetCommunicator().GetDataCommunicator()
        if self.kernel_id < 0 or not Sandbox.KernelRegistry.has(self.kernel_id):
            self.compile(data_communicator=data_comm)

        assert self.bundle is not None and self.geometry_spec is not None

        if element_name is not None:
            Sandbox.KernelRegistry.register_element_alias(
                element_name, self.geometry_spec.kratos_name
            )
        if condition_name is not None:
            Sandbox.KernelRegistry.register_condition_alias(
                condition_name, self.geometry_spec.boundary_geometry_name
            )

        if properties is not None:
            properties.SetValue(Sandbox.SANDBOX_KERNEL_ID, self.kernel_id)
            properties.SetValue(Sandbox.SANDBOX_KERNEL_KEY, self.bundle.key)
        else:
            for prop in model_part.Properties:
                prop.SetValue(Sandbox.SANDBOX_KERNEL_ID, self.kernel_id)
                prop.SetValue(Sandbox.SANDBOX_KERNEL_KEY, self.bundle.key)

        if boundary_sub_model_parts:
            lookup = build_facet_lookup(model_part, self.geometry_spec)
            for tag, sub_mp in boundary_sub_model_parts.items():
                link_boundary_conditions(
                    model_part=model_part,
                    boundary_sub_model_part=sub_mp,
                    spec=self.geometry_spec,
                    subdomain_id=int(tag),
                    facet_lookup=lookup,
                )

        return self.kernel_id
