---
title: SSOLAG solid-shell
keywords: [solid-shell hexahedron element structural]
tags: [Solid_Shell_SSOLAG.md]
sidebar: structural_mechanics_application
summary: 
---
## Brief

`SolidShellElementSsolag3D8N` is a total Lagrangian solid-shell with 8 nodes and only displacement degrees of freedom, for thin and thick shells with large displacements and large strains. It has one integration point in the plane of the shell and an arbitrary number of points across the thickness. It follows

> F.G. Flores, *A simple reduced integration hexahedral solid-shell element for large strains*, Computer Methods in Applied Mechanics and Engineering 303 (2016) 260-287, [doi:10.1016/j.cma.2016.01.013](https://doi.org/10.1016/j.cma.2016.01.013).

The paper calls this element `SS`. **It is not the element that the paper calls `Solag`**, which is a solid element with four deviatoric integration points.

## Usage

The first four nodes are the lower face and the last four the upper one, so the thickness direction is the local direction $$\zeta$$. The numbering of the nodes defines the thickness direction: there are no checks for it.

| Variable (in the properties) | Default | Description |
|---|---|---|
| `YOUNG_MODULUS`, `POISSON_RATIO` | - | Required, also for non-elastic laws, as they define the stabilization |
| `INTEGRATION_ORDER` | 0 | Points across the thickness: 2, 3, 5, 7 and 11 for the orders 0 to 4 |
| `MEMBRANE_STABILIZATION_SSOLAG_ELEMENT` | 0.15 | Factor $$\beta_m$$ of the membrane hourglass stabilization |
| `SHEAR_STABILIZATION_SSOLAG_ELEMENT` | 0.15 | Factor $$\beta_s$$ of the transverse shear hourglass stabilization |
| `CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT` | `false` | The law receives the logarithmic strain instead of the Green-Lagrange one |
| `ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT` | `false` | Prototype, see below |
| `PURE_EXPLICIT_RHS_COMPUTATION` | `false` | The enhanced parameter is updated explicitly. Only for explicit strategies |

- **Large strains with small strain laws** (for instance, the plasticity ones): use the logarithmic strain. In a tension test of 30 % with perfect plasticity the Kirchhoff stress is exactly the yield stress, but with the Green-Lagrange strain it is 69 % higher.
- **Large compressions across the thickness**: with the Green-Lagrange strain and an elastic law the element stops with an error when the stiffness of the enhanced parameter is not positive (a stretch of 0.71 in a confined compression). This is a limit of the Saint Venant-Kirchhoff material, and it does not appear with the logarithmic strain.
- **Nearly incompressible materials**: the lowest residual that can be reached is proportional to the bulk modulus. With $$\nu = 0.4999$$ and thin shells a relative tolerance of $$10^{-6}$$ may not be reachable.
- **Local axes**: the laws work in the axes of the element, $$\mathbf{t}_1$$ along $$\mathbf{X}_\xi$$ in the tangent plane at the centre, and $$\mathbf{t}_3$$ normal to it. `LOCAL_AXIS_1` and `LOCAL_AXIS_2` are not supported.

### Results on the integration points

They are given on the 8 points of the 2x2x2 rule of the hexahedron, as the output processes expect it, interpolated from the points across the thickness. `CONSTITUTIVE_LAW` returns the law of each point across the thickness. PK2 stresses and strains are in the local axes, and Cauchy stresses in the global ones. The functions that *set* values on the integration points expect one value for each point across the thickness.

## Formulation

The right Cauchy-Green tensor $$\bar{\mathbf{C}}$$ is modified. With $$L_1 = (1 - \zeta) / 2$$, $$L_2 = (1 + \zeta) / 2$$ and the middle of the sides of each face $$A(-1, 0)$$, $$B(0, -1)$$, $$C(1, 0)$$, $$D(0, 1)$$:

- **Membrane**: $$\bar C_{\alpha\beta}$$ is on each face the average of the values at the middle of the four sides, and it is interpolated with $$L_1$$ and $$L_2$$.
- **Transverse shear**: $$C_{\eta 3}$$ at A and C, and $$C_{\xi 3}$$ at B and D, are averaged on each face, transformed to the local axes with $$\mathbf{J}_p^{-T}$$, and interpolated with $$L_1$$ and $$L_2$$.
- **Normal**: $$\bar C_{33} = C_{33}^{centre} e^{2 \alpha \zeta}$$, with one enhanced parameter $$\alpha$$ (`ALPHA_EAS`) that is condensed. It does not modify the transverse shear.

The law receives $$\bar{\mathbf{F}} = \mathbf{R} \mathbf{T} \bar{\mathbf{U}}$$, where $$\mathbf{R}$$ is the rotation of the compatible deformation gradient, the columns of $$\mathbf{T}$$ are the local axes, and $$\bar{\mathbf{U}} = \bar{\mathbf{C}}^{1/2}$$. The Voigt order is $$xx, yy, zz, xy, yz, xz$$.

$$\alpha$$ is solved in each evaluation of the element, so the result only depends on the displacements. The tangent stiffness is consistent, and it includes the geometric stiffness of the stabilization.

With the logarithmic strain $$\mathbf{e} = \frac{1}{2} \ln \bar{\mathbf{C}}$$ and its conjugate stress $$\mathbf{T}$$, in the principal axes of $$\bar{\mathbf{C}}$$

$$S_{ab} = \ln[\lambda_a, \lambda_b] \, T_{ab}, \qquad d\mathbf{E}_1 : \mathbb{D} : d\mathbf{E}_2 = d\mathbf{e}_1 : \mathbb{D}_{ln} : d\mathbf{e}_2 + 2 \, T_{ab} \ln[\lambda_a, \lambda_c, \lambda_b] \left( dE^1_{ac} dE^2_{cb} + dE^2_{ac} dE^1_{cb} \right)$$

where $$\ln[\dots]$$ are the divided differences of the logarithm, which are also defined for equal eigenvalues.

### Differences with the text of the paper

These are the changes needed to pass the consistency tests (forces from the energy, stiffness from the forces) and to obtain the results of the paper:

| Equation | Paper | Used here |
|---|---|---|
| (24) | $$\mathbf{J}^{-1}$$ | $$\mathbf{J}^{-T}$$, with $$J_{ij} = \mathbf{t}_i \cdot \mathbf{X}_{,j}$$. It agrees with (51) |
| (28) | $$\delta \mathbf{u}^K$$ | $$\delta \mathbf{u}^J$$ |
| (43), (70) | Only the material stiffness of the stabilization | Also the geometric one |
| (58) | Factor $$A$$ besides $$J$$ | Only $$J$$, which already includes the area |
| (67) | 4/9 | 4/9, but the exact integral is 1/3. It is the same as a $$\beta_s$$ of 0.1125 instead of 0.15 |
| (95) | $$+z/2$$ | $$\mathbf{u} = -z \nabla w$$, which gives the stresses of the paper |
| 4.3 | $$F = 40$$ | $$F = 4$$, which gives the results of the paper and the solution of the elastica (7.063) |

The membrane stabilization only considers the component 12, so in distorted elements it depends slightly on which side is the first one.

### Enhanced deformation gradient (prototype)

With `ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT` the enhancement is applied to $$\mathbf{F}$$, so $$\bar C_{13}$$ and $$\bar C_{23}$$ are also multiplied by $$e^{\alpha \zeta}$$. In the tests it gives the same patch tests and iterations similar to the ones of the paper formulation, differences of $$10^{-6}$$ in the cantilever, and forces that change up to 0.5 % in single elements with a compression of 50 %, shear and different stretches of the faces. It is not more robust, so the formulation of the paper is recommended.

## Results

Cantilever of 10 x 1 x 0.1 with a tip load, 16 elements (`tests/test_ssolag_solid_shell.py`):

| Mesh | $$\nu$$ | Tip displacement | Paper |
|---|---|---|---|
| Uniform | 0 | 7.041 | 7.05 |
| Uniform | 0.3 | 7.022 | 7.03 |
| Uniform | 0.4999 | 6.986 | 7.00 |
| Distorted | 0.4999 | 6.577 | 6.58 |

The coordinates of the distorted mesh are not given in the paper, they were measured in its figure 4.
