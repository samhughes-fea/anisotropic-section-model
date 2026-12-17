# D7 · Feature log

**Audience: internal.** The curated record of features since the package boundary with
1d-fem (0.5.0), under the shared
[feature log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs).
Each entry names what was added, the theory and validation pages that cover it, and the
release.

| ID | Feature | Theory | Validation | PR | Release |
|---|---|---|---|---|---|
| FD-001 | Section-provider contract v1: `SectionAnalysis`, `SECTION_API_VERSION`, `from_matrices` | [D10](D10_package_boundary.md) | – | #30 | 0.5.0 |
| FD-002 | One public axis convention and right-handed twist (`axes`) | [R0](../r/R0_notation.md) | `test_axes.py` | #26 | 0.5.0 |
| FD-003 | Section strength checks: `SectionStrength`, ply stresses and exposures of every criterion | [R7](../r/R7_stress_recovery_failure.md) | [V6](../v/V6_strength_derivatives.md) | #30 | 0.5.0 |
| FD-004 | Resal coupling of 2D-meshed sections and ply-thickness derivatives of meshed sections | [R8](../r/R8_layup_derivatives.md), [R9](../r/R9_pretwist_taper.md) | [V4](../v/V4_shell_models.md), [V6](../v/V6_strength_derivatives.md) | – | 0.5.0 |
| FD-005 | Section contract v2: section constants, station derivatives, `section_analysis_derivative` | [R8](../r/R8_layup_derivatives.md), [D10](D10_package_boundary.md) | `test_section_contract_v2.py` | – | 0.6.0 |
| FD-006 | Contract 2.1: `section_mesh_2d.txt` node velocities | [D10](D10_package_boundary.md) | `test_section_mesh_2d_velocities.py` | – | 0.7.0 |
| FD-007 | Ply-thickness sensitivities of 2D blade cuts | [R8](../r/R8_layup_derivatives.md) | `test_solid_section_from_geometry_thickness.py` | #43, #44 | 0.8.0 |
| FD-008 | Contract 2.2 and the API clean-up towards 1.0 | [D10](D10_package_boundary.md) | – | #58 | 0.9.0 |
| FD-009 | Layup derivatives of the strength results: ply stresses and exposures, with `near_tie` | [R8](../r/R8_layup_derivatives.md) | [V6](../v/V6_strength_derivatives.md) | #64 | 0.10.0 |
| FD-010 | The public frame is the blade frame B | [R0](../r/R0_notation.md) | `test_axes.py`, every example | #61 | 0.11.0 |
| FD-011 | Wall stations of 2D meshes; the 2D GBT warping releases its hoop force (contract 2.4) | [R5](../r/R5_gbt.md) | `test_solid_gbt_hoop.py` | #68 | 0.11.0 |
| FD-012 | Documentation site: the U, R, V and D manuals and the measured V tables | – | – | #70 and after | next |
| FD-013 | Section contract 3.0: the contract in frame B | [D10](D10_package_boundary.md) | `test_section_contract_v3.py` | #75 | 0.12.0 |
| FD-014 | Contract 3.1: layup derivatives of a 2D section with a thin-walled taper split by laminate | [D10](D10_package_boundary.md) | `test_taper.py` | #93 | 0.13.0 |
| FD-015 | Contract 3.2: ply rates of a blade cut's thin-walled taper in its 2D mesh's ply numbering | [D10](D10_package_boundary.md) | `test_blade_cut_taper_ply_rates.py` | #95 | 0.14.0 |
| FD-016 | Contract 3.3: solid sections solved on a curved and twisted beam | [R12](../r/R12_initial_curvature.md) | `test_solid_initial_curvature.py` | #99 | 0.15.0 |
| FD-017 | Contract 3.4: solid sections solved on a tapered beam | [R9](../r/R9_pretwist_taper.md) | `test_solid_taper_solved.py` | #105 | 0.16.0 |
| FD-018 | Laminate theory, ply stiffness and ply strengths from laminate-constitutive-model; `PlyMaterial`, `Ply`, `PlyStrength` deprecated | [D10](D10_package_boundary.md) | `test_lcm_adapters.py` | #129, #131 | 0.17.0 |
| FD-019 | The exact decaying spectrum of a prismatic section: `solid.SectionSpectrum` | [R13](../r/R13_section_spectrum.md) | `test_section_spectrum.py`, example 48 | – | 0.21.0 |
| FD-020 | Beam bases against the exact spectrum: `gbt_decay_rates`, `benscoter_decay_rates`, `SectionSpectrum.compare` | [R13](../r/R13_section_spectrum.md) §6a | `test_beam_decay_rates.py`, example 49 | – | 0.21.0 |
| FD-021 | Thermal and moisture loads on thin-walled sections: free beam strains, thermal section forces, residual wall and ply stresses | [R14](../r/R14_hygrothermal_sections.md) | `test_thin_walled_hygrothermal.py`, example 47 | #216 | 0.21.0 |
| FD-022 | Lateral loads and body forces on the 2D section: `solid.SectionLoads`, `solid.SectionLoad` | [R15](../r/R15_section_loads.md) | `test_section_loads.py`, example 50 | – | 0.21.0 |
| FD-023 | Thermal and moisture loads on 2D-meshed sections: free beam strains, thermal section forces, residual 3D and free-edge interlaminar stresses | [R14](../r/R14_hygrothermal_sections.md) §3a | `test_solid_hygrothermal.py`, example 47 part 4 | #219 | 0.21.0 |
| FD-024 | Contract 3.5: mode bases of 2D sections (`SectionAnalysis.mode_basis`, beam and solid GBT bases) for a general mode-basis beam | [R5](../r/R5_gbt.md), [D10](D10_package_boundary.md) | `test_solid_mode_basis.py` | #202 | 0.21.0 |
| FD-025 | Spectral mode basis: `solid_mode_basis(..., "spectral", n)`, fields cut from the exact decaying spectrum (P2b) | [R5](../r/R5_gbt.md) §3.6 | `test_spectral_mode_basis.py`, `test_solid_mode_basis.py`, example 51 | #225 | 0.21.0 |
| FD-026 | Curved or twisted and tapered at once in the solid engine (P6a): `initial_curvature` with `taper_rates` | [R12](../r/R12_initial_curvature.md) §6a | `test_solid_curved_tapered.py` | #229 | 0.21.0 |
| FD-027 | Exact spectrum of curved and twisted solid sections (P6b): `SectionSpectrum` with `initial_curvature`, `central_generator` | [R13](../r/R13_section_spectrum.md) §6b | `test_section_spectrum_curved.py` | #231 | 0.21.0 |
| FD-028 | Lateral loads and body forces on curved and twisted solid sections (P6c): `SectionLoads` and `SectionLoad(initial_curvature=)` | [R15](../r/R15_section_loads.md) §6a | `test_section_loads_curved.py` | #233 | next |
| FD-029 | Contract 3.6: mode bases of curved and twisted solid sections (P6d): `solid_mode_basis` with `initial_curvature`, `ModeBasis.rates` | [R5](../r/R5_gbt.md) §3.7, [D10](D10_package_boundary.md) | `test_mode_basis_curved.py` | #244 | next |
| FD-030 | Spectrum of tapered sections (P6e): the frozen station and `SpectralMode.lam_rate` | [R13](../r/R13_section_spectrum.md) §6c | `test_section_spectrum_tapered.py` | #246 | next |
| FD-031 | General free strains (P5a): LCM expansion tensor, `ThroughThicknessProfile` and `PlyProfile` eigenstrains in both engines | [R14](../r/R14_hygrothermal_sections.md) §3b | `test_general_free_strains.py`, example 47 | #248 | next |
| FD-032 | Tapered spectrum at first order: `SpectralMode.lam_shift`, `transport`, `local_rate` | [R13](../r/R13_section_spectrum.md) §6d | `test_section_spectrum_tapered.py`, example 52 | #251 | next |
| FD-033 | Thermal end zones from the spectrum and mode-basis load vectors (P5b): `HygrothermalEndZone`, `ModeBasis.loads` | [R14](../r/R14_hygrothermal_sections.md) §3c | `test_hygrothermal_end_zone.py`, example 47 | #250 | next |
| FD-034 | Loads on tapered sections (P6f): `SectionLoads` with `taper_rates`, `SectionLoad(..., taper_rates=)` | [R15](../r/R15_section_loads.md) §6b | `test_section_loads_tapered.py` | #260 | next |
| FD-036 | Section damping matrix from ply loss factors (parity A4, contract 3.9): `SolidSectionAnalysis.damping_matrix` (complex-moduli solve), `ModeBasis.damping`, `SectionAnalysis.damping`, `SolidMaterial.damping`, BeamDyn's `mu` | [R16](../r/R16_section_damping.md), [D10](D10_package_boundary.md) v3.9 | `test_section_damping.py` | #279 | next |
| FD-035 | Thermal and moisture loads in the section contract (step 6.3, contract 3.7): `SectionAnalysis.hygrothermal`, `SectionHygrothermal` | [D10](D10_package_boundary.md) v3.7, [R14](../r/R14_hygrothermal_sections.md) | `test_contract_hygrothermal.py` | #258 | next |
| FD-037 | General anisotropic materials and a third orientation angle (A1, gap G10): `GeneralSolidMaterial`, `material_from_card`, `SectionMesh.tilt`, `with_helical_fibres`, `TiltParameter` | [R3](../r/R3_solid_section.md) §2, [R8](../r/R8_layup_derivatives.md) §3.5, [R12](../r/R12_initial_curvature.md) §6 | `test_solid_general_material.py` | #272 | next |
| FD-038 | Ply failure over superposed stresses (A3, gap G13, contract 3.10): `SectionStrength(loads=, mode_basis=)`, `load_influence`, `mode_influence`, `eigenstress`, `ModeBasis.fields` | [R7](../r/R7_stress_recovery_failure.md) §3.10, [D10](D10_package_boundary.md) v3.10 | `test_strength_superposed.py` | #273 | next |
| FD-039 | Thermal loads on curved and twisted sections (A2): free beam, end zone, mode-basis load vectors | [R14](../r/R14_hygrothermal_sections.md) §3d | `test_hygrothermal_curved.py` | #274 | next |
| FD-041 | Taper solved to second order (parity plan A5): `taper_order=2`, `taper_accelerations`, `SolidSection(node_accelerations=)` | [R9](../r/R9_pretwist_taper.md) §3.6 | `test_solid_taper_second_order.py`, `test_solid_taper_box_3d.py` | #288 | next |
| FD-042 | BECAS stresses and Tsai-Wu on the same mesh (parity check C1): `external.becas.write_failmat`, `read_becas_stresses`, `run_becas(loads=)`, `benchmarks/becas_same_mesh/stresses.py` | [R7](../r/R7_stress_recovery_failure.md) | [V2](../v/V2_becas_same_mesh.md), `test_benchmark_becas_stresses.py` | #287 | next |
| FD-040 | ANBA4 adapter and same-mesh benchmark (parity check C4): `external.anba4` | [R3](../r/R3_solid_section.md) | [V9](../v/V9_anba4_same_mesh.md) | – | next |
| FD-043 | Thermal loads on tapered sections (A2): the free beam to first order in the taper, free strains tilted with the fibres, `warping_rate` | [R14](../r/R14_hygrothermal_sections.md) §3f | `test_hygrothermal_tapered.py` | #293 | next |
| FD-044 | Thermal loads varying along the beam (P5): `solid.hygrothermal_rate.hygrothermal_gradient` | [R14](../r/R14_hygrothermal_sections.md) §3e | `test_hygrothermal_gradient.py` | #291 | next |
| FD-045 | Contract 3.11: `SectionAnalysis.with_curvature`, the Winkler correction as a station modifier | [R9](../r/R9_pretwist_taper.md) §3.7, [D10](D10_package_boundary.md) | `test_section_with_curvature.py` | #240 | next |
| FD-046 | Mode bases of tapered sections (A2, contract 3.13): `ModeBasis.stiffness_rate`, `mass_rate`, `load_rates`, `reach` | [R5](../r/R5_gbt.md) §3.8 | `test_mode_basis_tapered.py` | #315 | next |
| FD-047 | GBT matrices of tapered sections (A2, contract 3.15): `SolidCrossSectionModes.stiffness_rate`, `mass_rate`; `SectionAnalysis.gbt_stiffness_rate`, `gbt_mass_rate` | [R5](../r/R5_gbt.md) §3.9 | `test_gbt_tapered.py` | #317 | next |
| FD-048 | Stresses from Benscoter strains on tapered sections (A2): `point_stresses(benscoter=)`, `stress_at(benscoter=)` | [R4](../r/R4_restrained_torsion.md) §5 | `test_benscoter_stresses_tapered.py` | #319 | next |
| FD-049 | Coverage grid of the solid engine (G0, A2): `tests/test_coverage_grid.py`; `gbt_decay_rates(initial_curvature=)`; curved solid GBT refused by decision (R5 §3.10) | [R5](../r/R5_gbt.md) §3.10, [D9](D9_roadmap.md) | `test_coverage_grid.py`, `test_beam_decay_rates.py` | #321 | next |
| FD-050 | Thermal loads varying along curved, twisted and tapered beams (A2): `hygrothermal_gradient` on any section | [R14](../r/R14_hygrothermal_sections.md) §3g | `test_hygrothermal_gradient_general.py` | #326 | next |
| FD-060 | Layup derivatives of curved, twisted and tapered 2D sections from the operator (B3, first part): `solid.operator_derivative`, the damping matrix's, the thermal free beam's and superposed thermal exposures' | [R8](../r/R8_layup_derivatives.md) §3.9–3.11 | `test_coverage_grid.py` (derivative grid), `test_hygrothermal_derivative.py` | #331 | next |
| FD-061 | Layup derivatives of mode bases, the spectrum, lateral loads, tapered thermal loads and end zones (B3.3, first part): `solid.mode_basis_derivative`, `spectrum_derivative`, `section_loads_derivative`, `end_zone_derivative` | [R8](../r/R8_layup_derivatives.md) §3.12–3.15 | `test_coverage_grid.py` (derivative grid), `test_hygrothermal_derivative.py`, `test_strength_superposed.py` | #341 | next |
| FD-062 | Layup derivatives of the solid-GBT basis, a prestress load's geometric stiffness and a tapered spectrum's first-order terms (B3.3, second part): `mode_basis_derivative(kind="solid_gbt", prestress_loads=)`, `SpectrumDerivative.lam_rate`, `lam_shift`, `transport` | [R8](../r/R8_layup_derivatives.md) §3.12–3.13 | `test_coverage_grid.py` (derivative grid) | #346 | next |
| FD-063 | Section contract 3.17: `section_analysis_derivative` with the mode basis' and named thermal loads' derivatives, on curved, twisted and tapered 2D sections (B3.4): `solid_section_derivative(mode_basis=, hygrothermal=)`, `SectionDerivative.mode_basis`, `hygrothermal`, `SectionAnalysisDerivative.mode_basis`, `hygrothermal`, `ModeBasisDerivative.mapped` | [R8](../r/R8_layup_derivatives.md) §3.16, [D10](D10_package_boundary.md) | `test_coverage_grid.py` (derivative grid), `test_section_analysis_derivative_solid.py` | #349 | next |
| FD-064 | Layup derivatives of the thin-walled engine (B3.5): curved and twisted sections (`thin_walled.initial_curvature.curved_stiffness_derivative`), the free beam (`thin_walled.hygrothermal_derivative`, `section_derivative(hygrothermal=)`), a check's superposed thermal ply stresses (`wall_point_stress_derivative(state_field=)`), GBT modes with Mindlin walls | [R8](../r/R8_layup_derivatives.md) §3.17–3.19 | `test_thin_walled_derivatives.py` | #PRNUM | next |
| FD-051 | End zones of tapered sections (A2): `HygrothermalEndZone` on a section with `taper_rates`, with the tapered station's own modes | [R14](../r/R14_hygrothermal_sections.md) §3h | `test_hygrothermal_end_zone_tapered.py` | #328 | next |
| FD-052 | Section dynamics part 1 (B1): geometric stiffness of a mode basis per unit section force and per named load (`ModeBasis.geometric`, `load_geometric`, `prestress_stiffness`), mass blocks with spin softening and Coriolis (`mass_blocks`, `spin_softening`, `gyroscopic`), `SectionAnalysis.mass_blocks`; contract 3.16 | [R17](../r/R17_section_dynamics.md) | `test_section_dynamics.py`, example 53 | #335 | next |
| FD-056 | Singular fields at corners and free edges (B2a, P7/G12): `solid.corner` exponents, intensities and averaged stress with the ply criteria; `structured.graded` | [R18](../r/R18_corners_and_jumps.md) §3 | `test_corner.py`, example 56 | #333 | next |
| FD-057 | Jumps between two section meshes, part 1 (B2b, P7/G12): `solid.jump` `drop_mesh`, `SectionJump` (matched full decaying spectra), `JumpResponse` stresses, decay lengths, near-field ply criteria | [R18](../r/R18_corners_and_jumps.md) §3.5 | `test_jump.py`, example 57 | #339 | next |

Earlier features (the thin-walled and solid engines, GBT, restrained torsion, BeamDyn and
windIO export, the worked examples and benchmarks) are in the
[changelog](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/CHANGELOG.md)
under 0.2.0 to 0.4.0.
