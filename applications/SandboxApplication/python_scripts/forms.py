"""High-level SandboxForm front end for Kratos Multiphysics."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

import KratosMultiphysics.SandboxApplication as Sandbox

from .geometry_maps import (
    GeometryMapSpec,
    apply_edge_dof_orientations,
    build_facet_lookup,
    link_boundary_conditions,
    link_interior_facet_conditions,
)


class SandboxForm:
    """Compiles a variational form (pure BSD native DSL, SymPy, or UFL/FFCx fallback) and registers it with Kratos."""

    def __init__(
        self,
        residual_form,
        unknown=None,
        variables: Optional[Dict[Any, Any]] = None,
        constants: Optional[Dict[Any, Any]] = None,
        jacobian_form=None,
        mass_form=None,
        damping_form=None,
        first_derivative_variables=None,
        second_derivative_variables=None,
        metadata: Optional[Dict[str, Any]] = None,
        use_current_coordinates: bool = False,
        scalar_type: str = "float64",
        num_gauss_points: int = 0,
        state_stride: int = 0,
        use_constitutive_law: bool = False,
        gp_state_updates: Optional[Dict[Any, Any]] = None,
        postprocess: Optional[Dict[Any, Any]] = None,
        postprocess_integration_method: Optional[Any] = None,
        parameter_sensitivities: Optional[Any] = None,
        shape_sensitivity: bool = False,
        assemble_transposed_lhs: bool = False,
        allow_custom_quadrature: bool = False,
        backend: str = "auto",
        cache_dir: Optional[Path] = None,
        name: str = "",
    ):
        self.residual_form = residual_form
        self.unknown = unknown
        self.variables = dict(variables or {})
        self.constants = dict(constants or {})
        self.jacobian_form = jacobian_form
        self.mass_form = mass_form
        self.damping_form = damping_form
        self.first_derivative_variables = first_derivative_variables
        self.second_derivative_variables = second_derivative_variables
        self.metadata = dict(metadata or {})
        self.use_current_coordinates = use_current_coordinates
        self.scalar_type = scalar_type
        self.num_gauss_points = num_gauss_points
        self.state_stride = state_stride
        self.use_constitutive_law = use_constitutive_law
        self.gp_state_updates = dict(gp_state_updates or {})
        self.postprocess = dict(postprocess or {})
        self.postprocess_integration_method = postprocess_integration_method
        self.parameter_sensitivities = parameter_sensitivities
        self.shape_sensitivity = bool(shape_sensitivity)
        self.assemble_transposed_lhs = bool(assemble_transposed_lhs)
        self.allow_custom_quadrature = bool(allow_custom_quadrature)
        self.backend = backend.lower()
        self.cache_dir = cache_dir
        self.name = name

        self.bundle: Optional[Sandbox.SandboxKernelBundle] = None
        self.geometry_spec: Optional[GeometryMapSpec] = None
        self.kernel_id: int = -1
        self.compile_stats: Dict[str, Any] = {}

    def _resolve_backend(self) -> str:
        if self.backend != "auto":
            return self.backend
        cls_mod = type(self.residual_form).__module__
        cls_name = type(self.residual_form).__name__
        if cls_name == "SymPyFormSpec" or cls_mod.endswith("sympy_backend"):
            return "sympy"
        if cls_mod.endswith(".dsl") or cls_mod == "dsl":
            return "native"
        return "ffcx"

    def compile(self, data_communicator=None) -> int:
        """Compile the form into a C shared library and register its KernelBundle."""
        selected = self._resolve_backend()
        if selected == "native":
            from .native_backend import compile_native_form_to_bundle

            bundle, spec, stats = compile_native_form_to_bundle(
                F=self.residual_form,
                unknown=self.unknown,
                variables=self.variables,
                constants=self.constants,
                mass_form=self.mass_form,
                damping_form=self.damping_form,
                first_derivative_variables=self.first_derivative_variables,
                second_derivative_variables=self.second_derivative_variables,
                metadata=self.metadata or None,
                use_current_coordinates=self.use_current_coordinates,
                scalar_type=self.scalar_type,
                num_gauss_points=self.num_gauss_points,
                state_stride=self.state_stride,
                use_constitutive_law=self.use_constitutive_law,
                gp_state_updates=self.gp_state_updates or None,
                postprocess=self.postprocess or None,
                postprocess_integration_method=self.postprocess_integration_method,
                parameter_sensitivities=self.parameter_sensitivities,
                shape_sensitivity=self.shape_sensitivity,
                assemble_transposed_lhs=self.assemble_transposed_lhs,
                allow_custom_quadrature=self.allow_custom_quadrature,
                cache_dir=self.cache_dir,
                data_communicator=data_communicator,
                form_name=self.name,
            )
        elif selected == "ffcx":
            from .ffcx_backend import compile_ufl_form_to_bundle

            bundle, spec, stats = compile_ufl_form_to_bundle(
                F=self.residual_form,
                unknown=self.unknown,
                variables=self.variables,
                constants=self.constants,
                J=self.jacobian_form,
                metadata=self.metadata or None,
                use_current_coordinates=self.use_current_coordinates,
                scalar_type=self.scalar_type,
                num_gauss_points=self.num_gauss_points,
                state_stride=self.state_stride,
                use_constitutive_law=self.use_constitutive_law,
                cache_dir=self.cache_dir,
                data_communicator=data_communicator,
                form_name=self.name,
            )
        elif selected == "sympy":
            from .sympy_backend import compile_sympy_form_to_bundle

            bundle, spec, stats = compile_sympy_form_to_bundle(
                form_spec=self.residual_form,
                cache_dir=self.cache_dir,
                data_communicator=data_communicator,
                form_name=self.name,
            )
        else:
            raise ValueError(
                f"Unknown SandboxForm backend '{selected}'. Supported: 'auto', 'native', 'sympy', 'ffcx'."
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
        link_interior_facets: Optional[bool] = None,
        interior_facet_subdomain_id: int = -1,
        apply_edge_orientations: Optional[bool] = None,
    ) -> int:
        """Compile, register in KernelRegistry, attach kernel metadata to Properties,
        register optional element/condition name aliases, link ds/dS conditions,
        and apply H(div)/H(curl) edge DOF orientations when needed.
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
            target_props = properties
        else:
            target_props = None
            for prop in model_part.Properties:
                prop.SetValue(Sandbox.SANDBOX_KERNEL_ID, self.kernel_id)
                prop.SetValue(Sandbox.SANDBOX_KERNEL_KEY, self.bundle.key)
                if target_props is None:
                    target_props = prop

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

        should_link_dS = (
            self.compile_stats.get("has_interior_facets", False)
            if link_interior_facets is None
            else bool(link_interior_facets)
        )
        if should_link_dS and target_props is not None:
            link_interior_facet_conditions(
                model_part=model_part,
                spec=self.geometry_spec,
                properties=target_props,
                subdomain_id=int(interior_facet_subdomain_id),
            )

        should_orient_edges = (
            self.compile_stats.get("needs_dof_transform", False)
            if apply_edge_orientations is None
            else bool(apply_edge_orientations)
        )
        if should_orient_edges:
            apply_edge_dof_orientations(model_part, self.geometry_spec)

        return self.kernel_id

    def get_field_split_indices(
        self,
        model_part,
        block_names=None,
        use_equation_ids: bool = True,
    ) -> Dict[str, Any]:
        """Export per-subspace DOF / EquationId index sets for block & Schur preconditioners."""
        from .field_split import extract_field_split_indices

        return extract_field_split_indices(
            self, model_part, block_names=block_names, use_equation_ids=use_equation_ids
        )

    def export_cpp(
        self,
        output_dir,
        class_name: str,
        mode: str = "kernel",
        application_name: str = "CustomApplication",
        condition_class_name: Optional[str] = None,
        namespace: str = "Kratos",
        api_macro: str = "",
        generate_tests: bool = True,
        generate_cmake: bool = True,
        generate_registration: bool = True,
    ) -> Dict[str, Path]:
        """Bake this SandboxForm into standalone, zero-dependency Kratos C++ Element/Condition source files.

        Args:
            output_dir: Directory where `.h`, `.cpp`, `registration_snippet.inc`, `CMakeLists.txt`,
                and `test_*.cpp` files are written.
            class_name: C++ class name for the exported Element (e.g. `"MyPoissonElement"`).
            mode: `"kernel"` (inlines sanitized C99 tabulate_tensor kernels; works with both `ffcx`
                and `sympy` backends) or `"sympy_gauss"` (Kratos-classic symbolic Gauss-point loop
                with `ComputeGaussPointLHSContribution`/`ComputeGaussPointRHSContribution`; requires
                `SymPyFormSpec`).
        """
        from .cpp_exporter import (
            export_element_kernel_mode,
            export_element_sympy_gauss_mode,
        )

        mode_low = mode.lower()
        if mode_low == "kernel":
            if self.bundle is None or "export_meta" not in self.compile_stats:
                self.compile()
            return export_element_kernel_mode(
                export_meta=self.compile_stats["export_meta"],
                output_dir=Path(output_dir),
                class_name=class_name,
                application_name=application_name,
                condition_class_name=condition_class_name,
                namespace=namespace,
                api_macro=api_macro,
                generate_tests=generate_tests,
                generate_cmake=generate_cmake,
                generate_registration=generate_registration,
            )
        if mode_low == "sympy_gauss":
            from .dsl import Form as DslForm
            from .sympy_backend import SymPyFormSpec

            if isinstance(self.residual_form, DslForm):
                if self.scalar_type != "float64":
                    raise ValueError(
                        "mode='sympy_gauss' supports float64 forms only; use mode='kernel' for complex128."
                    )
                return export_element_sympy_gauss_mode(
                    dsl_form=self.residual_form,
                    unknown=self.unknown,
                    variables=self.variables,
                    constants=self.constants,
                    metadata=self.metadata,
                    output_dir=Path(output_dir),
                    class_name=class_name,
                    application_name=application_name,
                    namespace=namespace,
                    api_macro=api_macro,
                    generate_tests=generate_tests,
                    generate_cmake=generate_cmake,
                    generate_registration=generate_registration,
                )
            if isinstance(self.residual_form, SymPyFormSpec):
                return export_element_sympy_gauss_mode(
                    sympy_spec=self.residual_form,
                    output_dir=Path(output_dir),
                    class_name=class_name,
                    application_name=application_name,
                    namespace=namespace,
                    api_macro=api_macro,
                    generate_tests=generate_tests,
                    generate_cmake=generate_cmake,
                    generate_registration=generate_registration,
                )
            raise TypeError(
                "mode='sympy_gauss' requires a SandboxForm backed by dsl.Form (native BSD) "
                "or SymPyFormSpec (backend='sympy'). Use mode='kernel' for UFL/FFCx forms."
            )
        raise ValueError(f"Unknown export_cpp mode '{mode}'. Supported: 'kernel', 'sympy_gauss'.")

    @staticmethod
    def export_templated_cpp(
        forms,
        output_dir,
        class_name: str,
        mode: str = "kernel",
        application_name: str = "CustomApplication",
        namespace: str = "Kratos",
        api_macro: str = "",
        generate_tests: bool = True,
        generate_cmake: bool = True,
        generate_registration: bool = True,
    ) -> Dict[str, Path]:
        """Export a sequence of SandboxForms into a single templated `ClassName<TDim, TNumNodes>`."""
        from .cpp_exporter import export_templated_element_cpp

        return export_templated_element_cpp(
            forms=forms,
            output_dir=Path(output_dir),
            class_name=class_name,
            mode=mode,
            application_name=application_name,
            namespace=namespace,
            api_macro=api_macro,
            generate_tests=generate_tests,
            generate_cmake=generate_cmake,
            generate_registration=generate_registration,
        )

    def export_gpu_cpp(
        self,
        output_dir,
        class_name: str,
        backend: str = "kokkos",
        namespace: str = "Kratos::SandboxGPU",
        generate_cmake: bool = True,
    ) -> Dict[str, Path]:
        """Export device-callable GPU batched assembly kernels (`kokkos`, `sycl`, or `openmp_target`)."""
        from .cpp_exporter import export_gpu_kernel

        if self.bundle is None or "export_meta" not in self.compile_stats:
            self.compile()
        return export_gpu_kernel(
            export_meta=self.compile_stats["export_meta"],
            output_dir=Path(output_dir),
            class_name=class_name,
            backend=backend,
            namespace=namespace,
            generate_cmake=generate_cmake,
        )

    def compile_gpu_runtime(
        self,
        backend: str = "kokkos",
        cache_dir=None,
        class_name: Optional[str] = None,
        namespace: str = "Kratos::SandboxGPU",
    ):
        """Compile and load a live `SandboxGPURuntime` batched evaluator & CSR assembler."""
        from .gpu_runtime import SandboxGPURuntime

        return SandboxGPURuntime(
            self,
            backend=backend,
            cache_dir=cache_dir,
            class_name=class_name,
            namespace=namespace,
        )

