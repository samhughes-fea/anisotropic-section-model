# R17 · Section dynamics: prestress, spin softening and Coriolis terms

## 1. Problem

A wind turbine blade spins. In the frame that turns with the rotor, every material point
carries the centrifugal force and, when it moves, the Coriolis force. Linearised about the
steady spinning state, these give three terms beside the stiffness and the mass: the
geometric stiffness of the steady (centrifugal) stresses, the spin softening, and the
Coriolis (gyroscopic) matrix. Each is an integral over one section of the fields a beam
code carries, so ASM computes it; the axial force along the span, the rotor speed and axis,
and the modal or transient solve are 1d-fem's ([D10](../d/D10_package_boundary.md)).

A beam code with rigid sections lumps the section's mass at a few points and adds a
rotation-load stiffness for the second-order turning of those points. On a basis of section
fields (R5 section 3.6, R13) the same terms come exactly from the continuum, for the
warping and distortion fields too. This document derives them (parity plan B1, gap G15).
The dynamic spectrum and frequency limits (part 2) and the rotating spectrum with whirl
checks (part 3) follow in later revisions.

## 2. Definitions and assumptions

1. **Rotating frame.** The rotor spins at the constant rate $\boldsymbol\Omega = \Omega\mathbf a$
   ($\mathbf a$ a unit vector) about an axis through a point $\mathbf x_0$. In the turning
   frame a point at $\mathbf x$ with displacement $\mathbf u$ carries the inertia force per
   volume $-\rho(\boldsymbol\Omega\times(\boldsymbol\Omega\times(\mathbf x - \mathbf x_0 + \mathbf u))
   + 2\boldsymbol\Omega\times\dot{\mathbf u} + \ddot{\mathbf u})$. With
   $\mathbf W = [\boldsymbol\Omega\times]$, $\boldsymbol\Omega\times(\boldsymbol\Omega\times\mathbf v) = \mathbf W^2\mathbf v$
   and $\mathbf W^2 = \Omega^2(\mathbf a\mathbf a^\mathsf T - \mathbf I)$.
2. **Steady state.** Under the centrifugal load of the undeformed body the beam has the
   steady stresses $\boldsymbol\sigma_0$. At a station they are the stresses of the section
   forces $\mathbf F$ there (the Saint-Venant states, R3) plus the stresses the load itself
   puts on the section at zero section force (R15). Both are linear: in $\mathbf F$ and in
   $\Omega^2$.
3. **Section fields.** The displacement is $\mathbf U(x) = \boldsymbol\Phi\mathbf q(x)$ on the
   2D mesh (R5 section 3.6), $\mathbf q$ the amplitudes, and the beam energy per unit length
   is $\tfrac12[\mathbf q';\mathbf q]^\mathsf T\mathbf K_b[\mathbf q';\mathbf q]$.
4. **Assumption A1.** Small perturbations about the steady state; the steady deformation
   itself is small, so the operators are the undeformed section's.
5. **Assumption A2.** Constant rotor speed; no aerodynamic or gravitational terms.

## 3. Derivation

### 3.1 The linearised equations

Perturbing the steady state by $\mathbf u$, the virtual work of the inertia forces and the
second-order (Green) strain $\tfrac12 u_{c,i}u_{c,j}$ under $\boldsymbol\sigma_0$ give

\begin{equation*}
\mathbf M\ddot{\mathbf u} + \mathbf G\dot{\mathbf u} + \left(\mathbf K + \mathbf K_\sigma(\boldsymbol\sigma_0) + \mathbf K_\mathrm{soft}\right)\mathbf u = \mathbf 0,
\qquad
\mathbf K_\mathrm{soft} = \int\rho\,\mathbf N^\mathsf T\mathbf W^2\mathbf N\,dV,
\qquad
\mathbf G = \int 2\rho\,\mathbf N^\mathsf T\mathbf W\mathbf N\,dV .
\tag{R17.1}
\end{equation*}

$\mathbf K_\mathrm{soft}$ is negative semi-definite (the spin softening) and $\mathbf G$ is
skew. On the continuum these are all the terms: a beam with rigid sections needs a
rotation-load stiffness as well, the work of its point masses' centrifugal forces through
the second-order rotation of the section, and that work is part of
$\mathbf K_\sigma(\boldsymbol\sigma_0) + \mathbf K_\mathrm{soft}$ here.

### 3.2 The geometric stiffness of the section fields

The displacement gradient of a field is $u_{c,x} = \mathbf N_{x,c}\mathbf g' + \mathbf R_c\mathbf g$
along the beam and $u_{c,y} = N_{,y}g_c$, $u_{c,z} = N_{,z}g_c$ in the plane. $\mathbf N_{x,c}$
is the row of $\mathbf N_x$ that carries $u_c'$, and $\mathbf R_c$ the same row of the curved
beam's turning ($\mathbf k\times\mathbf u + k_1(z u_{,y} - y u_{,z})$, R12) and the tapered
section's drift (R9 section 3.5), both over $\sqrt g$. Stacking
$\mathbf L_c = [\mathbf L_c^{(q')}, \mathbf L_c^{(q)}]$ (3 × 2n) with rows $i = x, y, z$ on the
fields $\boldsymbol\Phi$, the second-order energy per unit length of the reference axis is

\begin{equation*}
\tfrac12[\mathbf q';\mathbf q]^\mathsf T\mathbf K_\sigma[\mathbf q';\mathbf q],
\qquad
\mathbf K_\sigma = \int\sum_{c}\mathbf L_c^\mathsf T\,\boldsymbol\sigma_0\,\mathbf L_c\,\sqrt g\,dA,
\tag{R17.2}
\end{equation*}

$\boldsymbol\sigma_0$ the 3 × 3 stress tensor. $\mathbf K_\sigma$ is symmetric and linear in
$\boldsymbol\sigma_0$, so ASM stores it per stress state:

- per unit section force, $\mathbf K_\sigma = \sum_i F_i\,\mathbf K_{\sigma,i}$ with
  $\mathbf K_{\sigma,i}$ of the Saint-Venant stresses of $\mathbf F = \mathbf e_i$;
- per named load, from the load's stresses at zero section force (R15), per unit amplitude.
  A centrifugal load built at $\Omega = 1$ gives the term per $\Omega^2$.

On the rigid in-plane motion and the axial stress, (R17.2) is R11's second-order terms:
$\int\sigma_{xx}$ on $v'^2$ and $w'^2$, the Wagner term $\int\sigma_{xx}r^2$ on
$\theta_x'^2$, $\int\sigma_{xx}y$ and $\int\sigma_{xx}z$ on the couplings, and the shear
resultants on $\theta_x$. The other entries are those of the warping and distortion fields.

### 3.3 Spin softening and Coriolis from the mass blocks

Both terms of (R17.1) are sums over the displacement directions $k, l$ of

\begin{equation*}
\mathbf J_{kl} = \int\rho\,\boldsymbol\Phi_k^\mathsf T\boldsymbol\Phi_l\,\sqrt g\,dA,
\qquad
\mathbf K_\mathrm{soft} = \Omega^2\Big(\sum_{kl}a_k a_l\mathbf J_{kl} - \sum_k\mathbf J_{kk}\Big),
\qquad
\mathbf G = 2\Omega\sum_{kl}A_{kl}\mathbf J_{kl},
\tag{R17.3}
\end{equation*}

$\boldsymbol\Phi_k$ the $k$ component of the fields and $\mathbf A = [\mathbf a\times]$.
$\sum_k\mathbf J_{kk}$ is the mass. The blocks hold no rotor data, so one basis serves every
element of a blade, whatever the direction of the rotor axis in its frame. The axis is a
rotation vector: from the engine frame to frame B it maps as the rotation amplitudes do,
while the blocks' indices map as the translations.

### 3.4 Two exact identities

1. **A shaft spinning about its own axis.** With $\mathbf a = \mathbf e_x$ and the load
   uniform along the beam, a rigid rotation $\boldsymbol\psi$ about the spin axis is a
   symmetry of the spinning body. By equilibrium of $\boldsymbol\sigma_0$ with the in-plane
   centrifugal load, $\mathbf K_\sigma\boldsymbol\psi = \mathbf W^2$ times the mass applied to
   $\boldsymbol\psi$, so $(\mathbf K_\sigma + \mathbf K_\mathrm{soft})\boldsymbol\psi = \mathbf 0$
   on the $\mathbf q$ rows, for any material.
2. **The propeller moment.** With $\mathbf a = \mathbf e_z$ (span $x$, rotor axis $z$), the
   twist $\theta_x$ has $\mathbf K_\sigma = \int(\sigma_{yy} + \sigma_{zz})\,dA$ and
   $\mathbf K_\mathrm{soft} = -\Omega^2\int\rho z^2\,dA$. Where the stresses do not vary along
   the beam, equilibrium gives $\int\sigma_{yy}\,dA = \Omega^2\int\rho y^2\,dA$ and
   $\int\sigma_{zz} = 0$, so the twist stiffness is
   $\Omega^2(\int\rho y^2 - \int\rho z^2)\,dA$: the propeller moment that turns a blade
   section into the plane of rotation.

### 3.5 Rigid sections

For the six rigid motions alone (any section, from its mass properties),
$\mathbf J_{kl}$ (3 × 3 × 6 × 6) follows from $m$, the mass centre and the second moments of
mass: `SectionAnalysis.mass_blocks()`. A beam code with rigid sections forms its spin
softening and Coriolis matrices from it with (R17.3).

## 4. Algorithm

1. At each quadrature point, the gradient operators $\mathbf L_c$ of section 3.2 from the
   analysis' own $\mathbf N_x$ and $\mathbf B$ (the turning and drift are $\mathbf B$ less its
   plain in-plane part), applied to the element's rows of $\boldsymbol\Phi$.
2. For each stress state, $\mathbf K_\sigma = \sum_p w_p\sum_c\mathbf L_c^\mathsf T\boldsymbol\sigma_{0,p}\mathbf L_c$,
   one dense product per state (`prestress_stiffness`).
3. The Saint-Venant stresses of the six unit forces give `ModeBasis.geometric`
   (6 × 2n × 2n); each named `SectionLoad` is solved (R15) and its stresses give
   `load_geometric[name]`.
4. The nodal mass $\mathbf M_s$ (per node, one component) gives
   $\mathbf J_{kl} = \boldsymbol\Phi_k^\mathsf T\mathbf M_s\boldsymbol\Phi_l$ (`mass_blocks`); on
   a tapered section its rate from the mass rate along the beam (`mass_blocks_rate`).

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R17.2) | `solid.section_dynamics.prestress_stiffness`; `ModeBasis.geometric`, `load_geometric`, `prestress_stiffness` |
| (R17.3) | `solid.section_dynamics.mass_blocks`, `spin_softening`, `gyroscopic`; `ModeBasis.mass_blocks`, `mass_blocks_rate`, `spin_softening`, `gyroscopic` |
| Section 3.5 | `SectionAnalysis.mass_blocks` |
| Inputs | `solid_mode_basis(geometric=, prestress_loads=)`, `SectionAnalysis.from_solid(mode_basis_geometric=, prestress_loads=)` |
| Contract | `mode_basis.geometric`, `load_geometric`, `mass_blocks`, `mass_blocks_rate` (contract 3.16, B) |

## 6. Limits

1. **Solid engine only.** The thin-walled versions come with phase 3 of the parity plan (T4).
2. **Tapered sections: station values.** `geometric` and `load_geometric` are the tapered
   station's own; their rates along the beam are not computed. The mass blocks carry their
   rate. Within a tapered element the prestress varies mostly through the section forces,
   which the beam code supplies at each point.
3. **The exact identities of section 3.4 hold on a straight section.** On a curved or
   twisted one the same operator is used, checked by its continuity at the straight limit
   and, in part 3, against a spinning ring.
4. **No steady deformation (A1).** Centrifugal untwisting and the change of the operators
   under the steady load are left out.
5. **Not yet here:** the dynamic spectrum and the mode basis' frequency limit (part 2), and
   the rotating spectrum with the Coriolis coupling (part 3). Layup derivatives of these
   terms come with B3.

## 7. Verification

`tests/test_section_dynamics.py` and worked example 53:

| Result | Check | Test |
|---|---|---|
| (R17.2) | the beam basis per unit force holds R11's `geometric_terms` to $10^{-9}$, isotropic and coupled boxes | `test_beam_basis_geometric_holds_the_rigid_second_order_terms` |
| (R17.2) | `geometric` is `prestress_stiffness` of the unit-force states, symmetric, linear in $\mathbf F$, on all three bases | `test_geometric_is_the_prestress_stiffness_of_the_unit_force_states` |
| Section 3.4, item 1 | a shaft's rotation about its spin axis is free of energy to $10^{-8}$, isotropic and coupled; a translation is softened by $m\Omega^2$ | `test_a_shaft_spinning_about_its_axis_leaves_its_rotation_free` |
| Section 3.4, item 2 | the propeller moment to $10^{-7}$ | `test_propeller_moment_of_a_section_spinning_about_a_normal_axis` |
| (R17.3), section 3.5 | the blocks sum to the mass, hold `SectionAnalysis.mass_blocks()` on the rigid fields; $\mathbf K_\mathrm{soft} \le 0$, $\mathbf G$ skew | `test_mass_blocks_sum_to_the_mass_and_hold_the_rigid_section` |
| Contract | frame B keeps every energy (the spin axis mapped as a rotation) | `test_section_contract_carries_the_dynamics_in_b` |
| Section 6 | curved, twisted and tapered sections continuous at the straight limit; every output on every geometry | `test_curved_twisted_and_tapered_sections_are_continuous_at_the_straight_limit`, `test_coverage_grid.py` |
| Example 53 | a 12 m strip built from the mode basis: flap Southwell coefficient 1.1936 against a rotating Euler-Bernoulli beam's 1.1933 {cite:p}`hodges1981`; lag the flap less 1 | `examples/53_rotating_section` |

## 8. References

{cite:t}`hodges1981` for the rotating cantilever and its Southwell coefficients. Full
entries are in the [bibliography](R0_notation.md#bibliography).
