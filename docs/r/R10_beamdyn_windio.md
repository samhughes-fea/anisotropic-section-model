# R10 · BeamDyn and windIO section tables

## 1. Problem

A blade's beam model for OpenFAST BeamDyn {cite:p}`wang2015` or for WISDEM's windIO file
{cite:p}`windio` is a reference axis with its initial twist, and at stations along it a
$6\times6$ stiffness and a $6\times6$ mass matrix per unit length in each station's local,
chord-aligned frame. This document derives how a section of this package, given in frame
B at a twisted station about a pitch axis, becomes those matrices, and how the windIO
fields map onto them and back.

## 2. Definitions and assumptions

1. **Frames.** Frame B ([R0](R0_notation.md)) is BeamDyn's blade frame: $X$ towards the
   suction side, $Y$ towards the trailing edge, $Z$ from root to tip. BeamDyn's local frame
   at a station is B turned about $Z$ by the initial twist, so that it is chord-aligned.
2. **Order.** Forces $[F_X, F_Y, N, M_X, M_Y, M_Z]$ against strains
   $[\gamma_X, \gamma_Y, \varepsilon, \kappa_X, \kappa_Y, \kappa_Z]$; the mass matrix acts on
   $[\ddot u_X, \ddot u_Y, \ddot u_Z, \ddot\theta_X, \ddot\theta_Y, \ddot\theta_Z]$.
3. **Twist.** $\vartheta$ in degrees, positive towards feather: BeamDyn's, windIO's and the
   package's sign. The geometry kernel's `SectionCut.twist` is $-\vartheta$.
4. **Pitch axis.** The point $(X_p, Y_p)$ about which a station's matrices are taken; the key
   points of the reference axis are the stations' pitch-axis points measured from the root's.
5. **Assumption A1.** Sections are cut normal to $Z$, as PreComp's and the windIO files'
   are. BeamDyn takes them normal to its curved reference axis; the two differ by the slope
   of the prebend and sweep, at second order in the slope.

## 3. Derivation

### 3.1 Removing the twist

The $6 \times 6$ rotation about $Z$ by an angle $\alpha$ applies the same $3\times3$ rotation
to the force and the moment halves,

\begin{equation*}
\mathbf{R}_6(\alpha) = \begin{bmatrix}\mathbf{R}_Z(\alpha) & \mathbf{0}\\ \mathbf{0} & \mathbf{R}_Z(\alpha)\end{bmatrix},
\qquad
\mathbf{R}_Z(\alpha) = \begin{bmatrix}\cos\alpha & -\sin\alpha & 0\\ \sin\alpha & \cos\alpha & 0\\ 0 & 0 & 1\end{bmatrix}.
\tag{R10.1}
\end{equation*}

In B a section twisted by $\vartheta$ is the untwisted one turned by $\mathbf{R}_6(-\vartheta)$.
Forces and strains turn alike, so $\mathbf{K}_B = \mathbf{R}_6(-\vartheta)\,\mathbf{K}_{\text{loc}}\,\mathbf{R}_6(-\vartheta)^\top$,
and since $\mathbf{R}_6(-\vartheta)^{-1} = \mathbf{R}_6(\vartheta)$,

\begin{equation*}
\mathbf{K}_{\text{loc}} = \mathbf{R}_6(\vartheta)\,\mathbf{K}_B\,\mathbf{R}_6(\vartheta)^\top,
\qquad
\mathbf{M}_{\text{loc}} = \mathbf{R}_6(\vartheta)\,\mathbf{M}_B\,\mathbf{R}_6(\vartheta)^\top .
\tag{R10.2}
\end{equation*}

No other change is needed, because B is BeamDyn's frame.

### 3.2 The matrices about the pitch axis

The stiffness is moved to the pitch axis by the translation (R0.7)–(R0.8). The mass
matrix about $(X_p, Y_p)$ follows from the section's mass $m$, mass centre $(X_m, Y_m)$ and
second moments of mass $i_{XX}$, $i_{YY}$, $i_{XY}$ about the origin (R2.15): with
$x_c = X_m - X_p$ and $y_c = Y_m - Y_p$, the moments move by the parallel-axis theorem,

\begin{equation*}
i_{XX}^{p} = i_{XX} - 2Y_p\,m\,Y_m + m\,Y_p^2,
\qquad
i_{YY}^{p} = i_{YY} - 2X_p\,m\,X_m + m\,X_p^2,
\qquad
i_{XY}^{p} = i_{XY} - X_p\,m\,Y_m - Y_p\,m\,X_m + m\,X_pY_p,
\tag{R10.3}
\end{equation*}

and the matrix is (R2.16) with $(x_c, y_c)$ and these moments.

### 3.3 windIO fields

windIO 2.0 stores the upper triangle of the stiffness, $K_{ij}$ for $i \le j$ in BeamDyn's
order and local frame, and the mass matrix as named fields. Reading them off (R2.16):

\begin{equation*}
\begin{aligned}
m &= M_{11}, & c_{m,x} &= M_{26}/m, & c_{m,y} &= -M_{16}/m, \\
i_{\text{edge}} &= M_{44}, & i_{\text{flap}} &= M_{55}, & i_{\text{plr}} &= M_{66}, & i_{\text{cp}} &= -M_{45},
\end{aligned}
\tag{R10.4}
\end{equation*}

with 1-based indices. $i_{\text{edge}}$ is the moment about $X$ (edgewise motion is along
$Y$) and $i_{\text{flap}}$ about $Y$. Reading a windIO file inverts (R10.4); when
$i_{\text{plr}}$ is missing it is taken as $i_{\text{edge}} + i_{\text{flap}}$, the polar
moment of a thin section. WISDEM passes these numbers into BeamDyn unchanged, so the
windIO and BeamDyn arrays are the same.

### 3.4 Stations and key points

The station coordinate is the arc-length fraction of the reference axis through the key
points, $\eta_i = s_i/s_{\text{tip}}$, so $\eta = 0$ at the root and 1 at the tip. Key
points need at least three entries, and the twist is given at the key points.

## 4. Algorithm

1. For each station: build the section in B, take the stiffness and mass about its pitch
   axis (§3.2), and remove the twist (R10.2).
2. Key points are the pitch-axis points relative to the root's, $(X_p, Y_p, Z)$; stations
   are at their arc-length fractions.
3. Write the BeamDyn primary and blade files (OpenFAST 5 by default, with its modal damping
   block, or OpenFAST 3 and 4) and the windIO fields (R10.4).
4. Reading reverses each step.

## 5. Implementation

`beamdyn.BeamDynBlade` (`from_sections`, `from_geometry`, `station_values` (R10.4),
`write_blade`, `write`, `read_blade`, `read`, `to_windio`, `write_windio`, `from_windio`);
`beamdyn.section_matrices`; `axes.rotation6` (R10.1), `axes.to_beamdyn_frame` (R10.2),
`axes.twist_from_kernel`; the mass matrix about a point in `ThinWalledSection.mass_matrix`
(R10.3).

## 6. Limits

- A1: cuts normal to $Z$, not to the curved reference axis.
- The windIO inertia fields hold only the entries of (R2.16); a mass matrix with other
  couplings loses them in windIO, though the BeamDyn blade file keeps all 36.

## 7. Verification

`tests/test_beamdyn_export.py`: the mass matrix of a thin box against hand values, and its
move with the reference point; the rotation (R10.1)–(R10.2) and a twisted cut giving the
untwisted local matrices; the kernel's twist sign; a sweep along a tapered blade; BeamDyn
files and windIO fields that round-trip; and, when `BEAMDYN_DRIVER` is set, the BeamDyn
driver against `TimoshenkoBeam` (`test_beamdyn_driver_matches_timoshenko_beam`).
[Example 07](../../examples/07_beamdyn_windio_export/) compares a made-up
blade's windIO file with a BeamDyn deck of it, both written without this package.

The measured errors are tabulated in [V5](../v/V5_beams_beamdyn.md).

## 8. References

{cite:t}`wang2015`; {cite:t}`windio`.
