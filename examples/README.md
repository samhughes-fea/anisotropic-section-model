# Examples

Worked examples of the section theory. Each one explains the physics, shows the results
in figures, and compares them with a reference: a closed form, a published result
(BECAS, VABS, BeamDyn) or a shell model built with
[shell-fem](https://github.com/samhughes-fea/shell-fem). Each example also **checks
itself**. It ends with a table of checks against its references and fails if any is out
of tolerance, so running it is a test, and CI runs all of them.

Every example has its own folder holding the script, the figures it produces, and a
README that walks through the model and how to read the results. Example numbers from 20
to 39 (20, 24, 26 and so on) refer to
[shell-fem's examples](https://github.com/samhughes-fea/shell-fem/tree/main/examples/);
this package's examples go on from 40.

## Reading path

The examples are grouped by what they ask of a section: what it is, how it couples, how it
warps, what it carries, how it reaches a beam model, and how far to trust it. Within a
chapter they build up from the simplest case. The numbers give the order the examples were
written in and do not change.

<!-- blade-numbers: public-inputs, the examples' own made-up sections; the IEA 15 MW row gives no result -->

| Chapter | # | Example | What it shows | Reference | Checks | Run time |
|---|---|---|---|---|---:|---:|
| **1 · Foundations** | 08 | [Isotropic sections](08_isotropic_sections/) | Both section engines where the answer is exact: thin-wall theory on a tube, slit tube, I-beam, channel and two-cell box (GJ, EΓ, shear centres); the solid section on rectangles and thick tubes; where thin-wall theory stops; the solid section's warping constant, shear centre and 4 × 4 | closed forms | 61 | 35 s |
|  | 12 | [Centres and axes of a section](12_section_centres/) | The geometric centroid, tension centre, shear centre and mass centre, and the elastic axis: a box whose top flange moves the tension centre with E t and the shear centre with G t, to opposite sides; a three-cell blade section from the geometry kernel as the rear web moves aft, with glass and carbon caps; J_t against I_p on six sections, and the mass and bending principal axes of a box with no symmetry | closed forms, solid section | 84 | 20 s |
|  | 16 | [Shear coefficients](16_shear_coefficients/) | What κ means and how it is computed: κ of rectangles, a solid circle and a thin tube against the energy (Love) and Cowper definitions for ν from 0 to 0.49; 5/6 only at ν = 0 or for deep sections; example 03's box thin-wall against solid | closed forms, Love's exact flexure | 31 | 1 min |
| **2 · Composite couplings** | 09 | [CAS and CUS box beams](09_composite_box_couplings/) | Extension-twist and bending-twist coupling from the ply angle; thin-wall against the solid section at every angle; what the couplings do to a shell cantilever | solid section, shell | 24 | 40 s |
|  | 10 | [Coupled torsion](10_coupled_torsion/) | GJ against GJ_free: one stiffness with the other strains held, the other with the other forces free; a shell cantilever with a free and a held tip; restrained warping at the clamp | shell, solid section | 12 | 15 s |
|  | 13 | [Where the couplings come from](13_coupling_sources/) | The off-diagonal terms of a 6 × 6 split into reference (removed at the tension or shear centre), geometric (removed in principal axes) and material couplings, and the symmetry rules; an asymmetric aluminium box, the same box with a bend-twist carbon layup, a blade section from the geometry kernel with balanced and off-axis skins | closed forms (K' = Tᵀ K T, EA d) | 26 | 10 s |
| **3 · Warping and GBT** | 01 | [Box spar torsion](01_box_spar_torsion/) | Saint-Venant, Vlasov, Benscoter and GBT on a clamped composite box: twist, bimoment, warping stress, distortion under a web force couple, ribs | closed forms, shell | 10 | 20 s |
|  | 02 | [Blade torsion hierarchy](02_blade_torsion_hierarchy/) | A three-cell blade section: Saint-Venant shear flows and GJ, the restrained-warping bimoment at the root, and GBT distortion under torque from skin loads | shell | 12 | 2 min |
|  | 03 | [Timoshenko and Vlasov section stiffness](03_timoshenko_vlasov_stiffness/) | The 6 × 6 (shear) and 7 × 7 (warping) stiffness from thin-wall theory and from the shell: a composite box spar, short cantilevers, and six IEA 15 MW stations ([example 24](https://github.com/samhughes-fea/shell-fem/tree/main/examples/24_iea15mw_section_properties/)) against the published 6 × 6 | shell, IEA 15 MW | 16 | 30 s |
|  | 04 | [Box spar bending and axial load](04_box_spar_bending_axial/) | Beyond Euler-Bernoulli on a composite box: shear deflection at L/h = 6, shear lag in the caps, distortion under a cap pressure, the diffusion and Poisson end effects of an axial load | shell | 9 | 45 s |
|  | 05 | [Blade bending and axial hierarchy](05_blade_bending_axial_hierarchy/) | The same hierarchy on a three-cell blade section: flapwise tip force, shear lag across the spar caps, skin suction and ribs, an axial load fed into the caps | shell | 12 | 2 min |
|  | 18 | [Out-of-plane warping modes](18_out_of_plane_warping/) | The section's warping beyond Saint-Venant: torsional warping and the shear-lag modes of a three-cell blade section built by the geometry kernel, and how far each reaches from a clamp or load (0.15 to 0.30 chords, against 0.22 for Benscoter torsion); a box's corner warping and a tube's shear-lag eigenvalue in closed form | Bredt and Benscoter, closed forms | 23 | 1 min |
|  | 19 | [In-plane distortion](19_section_distortion/) | The section's distortional modes and the wall bending (D₂₂) that resists them: a box's distortional stiffness against its closed form, and how far distortion reaches (1.5 to 2.6 m on a 0.4 × 0.2 m box, against 0.06 to 0.3 m for restrained warping; about a chord on the three-cell blade section) | closed forms | 19 | 90 s |
|  | 48 | [The exact decaying spectrum](48_section_spectrum/) | Every end effect of a prismatic section from one eigenproblem on its 2D mesh (`SectionSpectrum`): the 6 × 6 from the λ = 0 chains alone to 3e-11; a thin strip's Papkovich–Fadle roots to 5e-6; a tube's axisymmetric boundary layer within 0.14 % of shell theory; an I-section's slowest mode at Vlasov's k to 1e-4; a box's distortion converging to GBT's root (6e-4 extrapolated), carrying the torsional warping 13 times as far as Benscoter's rate | closed forms, Papkovich–Fadle, GBT | 33 | 15 s |
|  | 49 | [GBT and Benscoter against the spectrum](49_gbt_against_spectrum/) | How many GBT modes a section needs, measured: the decay rates of GBT and Benscoter from their section stiffness (`gbt_decay_rates`, `benscoter_decay_rates`) against the exact spectrum. Benscoter has an I-section's slowest mode to 4e-5 and no mode of a box (50 % off); the 2D GBT with 2 modes has the box's distortion to 0.3 %, the thin-walled GBT to 2.7 %; some exact modes no GBT basis reaches | SectionSpectrum | 12 | 10 s |
|  | 50 | [Lateral loads and body forces](50_section_loads/) | Giavotto's load-dependent solutions on the 2D mesh (`SectionLoads`, `SectionLoad.pressure`, `gravity`, `centrifugal`): Lamé's tube (axial strain to 1e-14, stresses 0.4 %), Timoshenko and Goodier's uniformly loaded beam (σ_x, σ_y to 3e-4 q, strain offsets to 1e-7), a spinning thick cylinder (axial strain to 3e-7); a carbon box under skin suction, self-weight and centrifugal load: F′ = −r and the beam strain offsets | Lamé, Timoshenko & Goodier, plane strain | 15 | 35 s |
|  | 51 | [Spectral mode basis](51_spectral_mode_basis/) | A mode basis cut from the exact decaying spectrum (`solid_mode_basis(analysis, "spectral", n)`, P2b) for 1d-fem's general mode-basis beam: every kept λ is a root of the beam's projected equation to round-off; with 6 modes kept the beam has the six slowest exact modes of an I-section and two boxes to 1e-5, where the solid GBT basis (4 modes) is 0.2 to 50 % off; the condensed classical stiffness to 5e-12 | SectionSpectrum | 12 | 25 s |
|  | 52 | [End zones along a tapered beam](52_tapered_end_zones/) | The tapered spectrum (`SectionSpectrum` of a tapered section) at leading and first order against the tapered body solved along the span: `local_rate = λ + lam_shift + transport` brings the local decay rate 40 to 400 times closer than the station's λ, and the amplitude after two decay lengths within 0.3 % where λ alone is 3 to 13 % off | SectionSpectrum | 7 | 2 min |
| **4 · Station modifiers** | 41 | [Pretwist and initial curvature](41_pretwist_and_curvature/) | The section on a twisted or curved beam, from the local rates alone: a pretwisted strip's extension–twist coupling and twist stiffening against Rosen at small k b and the helical-fibre model beyond (EA down 14 % at k b = 1; `with_pretwist` exact to first order); a curved bar against Golovin's elasticity solution to 1e-6 in both planes; a thin curved tube's ovalisation against von Kármán; mass per length of the axis | closed forms, Golovin, von Kármán | 78 | 10 s |
|  | 42 | [Taper](42_taper/) | A tapered section is not a prismatic one: the rigid section's (Resal) coupling of a thin box of varying depth against its closed form and the tapered-beam shear formula; the section solved on its tapered beam, in full and to first order (`with_taper`), against plane-stress elasticity (1e-7 and 3e-5 to 4e-4 on a homogeneous strip, where Resal is twice the true coupling); solved against both on boxes with different webs (Resal 0 to 19 % low, the first order the same to 1e-4) | closed forms, plane-stress FE | 61 | 100 s |
| **5 · Second-order and stability terms** | 43 | [Second-order section terms](43_second_order_terms/) | The terms a beam code needs to buckle a blade or stiffen it under a preload: the trapeze (Wagner) term N I_p / A on six sections, and the Wagner coefficient of a T-section; `axial_points` exact to the fourth moments; GBT geometric terms under uniform strain equal to E/ρ times the modal mass; Brazier's ovalisation ζ and 1.5 ζ stiffness drop of a long tube, also on mode bases of the tube meshed in 2D; the mode basis' general geometric tensor | closed forms, Brazier 1927 | 82 | 10 s |
|  | 53 | [A rotating section](53_rotating_section/) | Centrifugal prestress and spin softening of the mode basis (`ModeBasis.geometric`, `load_geometric`, `mass_blocks`, `spin_softening`): a strip spinning about its own axis keeps its rotation free of energy (2e-16); spun about a normal axis it has the propeller moment Ω²(∫ρy² − ∫ρz²) to 1e-14; a 12 m cantilever built from the mode basis has the flap Southwell coefficient of a rotating Euler-Bernoulli beam (1.1936 against 1.1933) and the lag one less 1 | closed forms, rotating Euler-Bernoulli beam | 8 | 5 s |
|  | 54 | [Section waves](54_section_waves/) | The section's spectrum at a frequency and the frequency limit of a mode basis (`SectionSpectrum(omega=)`, `cut_on_frequencies`, `ModeBasis.frequency_limit`): a thick tube's antiplane cut-ons against the Bessel roots (1.5e-5), a thin ring's ovalisation and breathing against ring theory (0.2 %); extension, torsion and bending waves of a rectangle against beam theory and Timoshenko's dispersion; one more wave past the first cut-on; a beam basis on a thin tube limited by its first ovalisation cut-on (53 Hz), GBT and spectral bases higher | Bessel roots, ring theory, Timoshenko | 15 | 20 s |
|  | 55 | [A spinning section](55_spinning_sections/) | The spectrum of a spinning, prestressed section (`SectionSpectrum(spin=, prestress=)`, `cut_on_frequencies`): a thin tube's Campbell diagram, backward and forward whirl of ovalisation n = 2, 3 against the inextensional ring in the rotating frame (2e-4) and Bryan's split (1.3e-3); the rigid whirl at ω = Ω; bending waves of a rectangle under tension against EI k⁴ + N k² = m ω²; reversing the spin reverses the waves | ring theory, Bryan 1890 | 7 | 12 s |
| **6 · Strength and layup derivatives** | 14 | [Strength check of blade sections](14_blade_section_strength/) | Ply stresses in every ply of a section under its six forces, maximum stress, Tsai-Wu, Hashin and Puck exposures and the critical ply, at every cut of a blade; thin-walled and solid sections; the clamp effect a Saint-Venant check misses; interlaminar stresses at ply interfaces against a layered beam's V Q / (D b) and the thin-walled section | shell, solid section, layered beam | 69 | 2 min |
|  | 15 | [Layup derivatives of the strength results](15_strength_layup_derivatives/) | The exact derivative of each criterion's critical exposure (maximum stress, Tsai-Wu, Hashin, Puck) for a ply angle or thickness, at fixed section forces, on a thin-walled and a 2D-meshed box; the `near_tie` flag | rebuilt sections (finite differences) | 34 | 20 s |
|  | 44 | [Layup derivatives of the stiffness and mass](44_stiffness_mass_layup_derivatives/) | The exact derivatives of the 6 × 6, classical, mass, Benscoter and second-order matrices for ply angles and thicknesses, on a thin-walled and a 2D-meshed composite box, against rebuilt sections (1e-6 thin-walled; 0.3 % for outer plies at the 2D mesh's butt joints, #155); mass rates in closed form; the two engines' rates | rebuilt sections (finite differences), closed forms | 67 | 20 s |
|  | 47 | [Thermal and moisture loads](47_thermal_and_moisture/) | The free beam strains, thermal section forces and residual stresses of a thin-walled section under a temperature and moisture change: uniform and linear fields stress free, one hot wall, Timoshenko's bimetal strip and a helical box's free twist in closed form, cure stresses against CLT; a 6 m shell box (CUS and cross-ply, cooled, hot and wet caps) within 0.03 % on the free strains; a CAS box's clamp end zone, metres long; the same loads on 2D meshes, with a cross-ply strip's free-edge cure stresses; per-ply cure profiles with a chemical shrinkage eigenstrain, and shear expansion; end zones from the spectrum (a CAS box's metres-long distortion against the shell) | closed forms, CLT, shell, thin-walled, spectrum | 66 | 170 s |
|  | 56 | [Free edges and corners](56_free_edges/) | Singular stresses as intensities, not mesh-dependent peaks (`solid.corner`): the `[θ/−θ]s` free edge's exponents at five angles within 3e-4 of Wang and Choi, an isotropic re-entrant corner at Williams' roots to 1e-7; a `[45/−45]s` coupon in tension and cooled by 100 K, where `K` and the shear averaged over 0.1 ply converge to 0.3 % while the edge peak keeps growing | Wang and Choi, Williams | 14 | 20 s |
|  | 57 | [Ply drops](57_ply_drop/) | The 3D field where a ply stops, from the two sections' spectra (`solid.jump`): a `[0/45/−45/0]` strip whose top ply stops, in tension and bending, within 2e-3 of a 3D body of the two prisms next to the drop where the Saint-Venant state is off by up to 82 %; the decay lengths, the near-field ply exposures, and an internal drop with a resin pocket | 3D body | 14 | 130 s |
|  | 58 | [Ply ends and web ends](58_ply_ends_and_web_ends/) | What a jump's field gives (`solid.jump`): the steady energy release rate of a delaminating dropped ply from two flexibilities, which a 3D body with a growing delamination reaches within 2.5e-5 at 32 mm (0.91 of it at 0.5 mm); the ply-end corner's exponent (0.518) and intensity, converged to 0.9 % on graded meshes while the peak stress doubles; a box whose web stops, in torsion, with stresses next to the web end 100 times the closed box's and an end effect three times as long on the open side | 3D body | 11 | 80 s |
|  | 59 | [Layup derivatives of a blade cut](59_blade_cut_derivatives/) | The station's whole derivative as a beam code reads it (`section_analysis_derivative`, contract 3.17): a tapered blade cut from the geometry kernel, solved pretwisted, and prebent and pretwisted, its 6 × 6, mass, thermal free beam and beam mode basis (stiffness, rates, load vectors) for a cap ply's angle and thickness against rebuilt stations: the mode basis to 1e-5, the 6 × 6 to 2e-5 and thermal fields within 1e-4 of their round-off | rebuilt stations (finite differences) | 40 | 4 min |
|  | 62 | [Steered and graded layups](62_steered_and_graded_layups/) | Sections whose material changes along the beam (`SolidSectionAnalysis(angle_rates=, stiffness_rates=)`): a carbon block whose plies turn at 10 and −5 deg/m, within 1.6e-3 of the 3D body solved along the span where the prismatic station is 1.2e-2 off, the error left growing as the rate squared; a sandwich face that stiffens along the span against plane stress (7.9e-7, prismatic 2.7e-4); uniform heating stress free and one loss factor giving η K | 3D body, plane-stress FE | 8 | 75 s |
|  | 63 | [Turning points](63_turning_points/) | Decay rates that meet along a tapered beam (`SectionSpectrum.coupled`, `CoupledModes`): a carbon block whose two real roots merge into a complex pair near 199 mm depth; the group's branches follow them through the turning point within 0.03 /m where single modes are 10 times further off, the frozen modes lie in the carried span, and the amplitudes at the station are within 5e-3 of the 3D body solved along the span, 5 times closer than the branches alone | 3D body, frozen stations | 6 | 100 s |
|  | 64 | [Corner boxes](64_corner_boxes/) | A box with sharp corners and one with curved corners under pressure, on shear-deformable walls (`WallMesh.from_thin_walled(corners="straining")`): corners that change their angle as the walls strain give the solid section's twist within 6.5 % (sharp) and 1.5 % (curved) in five layups; rigid corners give 2 to 7 % of it on the sharp angle-ply boxes | 2D solid section | 13 | 70 s |
| **7 · From geometry to a beam model** | 45 | [The section contract](45_section_contract/) | What a beam code may rely on: one channel built by `from_isotropic`, `from_thin_walled`, `from_solid` and `from_matrices` (EA, EI, G J_t, centres and mass agree; κGA is not a thin-walled shear stiffness); the centres a 6 × 6 implies; the reference axis and the twist (`to_beamdyn_frame`); frame B and the modifiers' refusals | closed forms, round trips | 48 | 5 s |
|  | 06 | [Blade from its implicit geometry](06_blade_from_implicit_geometry/) | Any of the 40 section layouts lofted along a blade, cut anywhere and meshed; the thin-walled section and the shell model from the same cut, against shell-fem's [example 20](https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties/) model; a tapered, twisted segment | shell-fem example 20 | 16 | 1 min |
|  | 07 | [BeamDyn and windIO export](07_beamdyn_windio_export/) | A blade swept station by station into an OpenFAST BeamDyn deck and windIO 2.0 elastic properties: a made-up blade's windIO file reproduces the BeamDyn deck written for it without this package, and BeamDyn matches `TimoshenkoBeam` on a twisted, coupled section | independent files, BeamDyn | 15 | 10 s |
| **8 · Verification and range of use** | 11 | [Solid sections against BECAS and VABS](11_solid_sections_vs_becas_vabs/) | `SolidSectionAnalysis` on every published BECAS and VABS validation section, term by term: identical to BECAS on its own mesh; within 0.2 % of VABS on a coupled composite pipe | BECAS, VABS, closed forms | 114 | 1 min |
|  | 17 | [Solution verification: GCI](17_solution_verification_gci/) | The grid convergence index of every 6 × 6 term, with the suite's gci package: Q8 at h⁴ and Q4 at h² on an isotropic square, and h^(4/3) on the CAS and CUS boxes, where the inner corners are singular; every term within 0.06 % on the finest mesh. The thin-walled engine is exact on straight walls and converges at h² on curved ones | closed forms, Richardson extrapolation | 133 | 80 s |
|  | 40 | [Where the thin-walled engine is good enough](40_thin_walled_range_of_use/) | The thin-walled engine against the solid one on the same walls: thick monolithic walls (t/D 1/80 to 1/5), foam and balsa sandwich walls, an unsymmetric wall laminate, a tube drawn as 8 to 128 walls, and pretwist and curvature. Within 1 % on the 6 × 6 up to t/D = 1/30 and from 5 walls per radian; Kirchhoff walls make a cored box's distortion mode 12 % (5 mm balsa) to over 4 times (40 mm foam) too stiff; Mindlin walls bring a sandwich ring within 4 %, but not a box whose corners join two cored walls. Its range of use, in U7 | solid section, closed forms | 46 | 4 min |
|  | 46 | [PreComp against the thin-walled and solid sections](46_thin_walled_vs_precomp/) | PreComp (through WISDEM) on the same sections: tubes from t/D = 1/200 to 1/10 against the closed forms (its outer-perimeter factor R_outer / R_mid); a two-web blade section where EA, EI and the centres agree within 1 % but PreComp's GJ is half, from the webs it leaves out of torsion and its per-ply hoop condensation, each predicted; its "shear centre" is its tension centre | closed forms, solid section | 58 | 15 s |

The main API each one uses:

| # | Main API |
|---|---|
| 01 | `ThinWalledSection`, `RestrainedTorsionBeam`, `GeneralizedBeam` |
| 02 | `ThinWalledSection.from_blade_mesh`, `GeneralizedBeam` |
| 03 | `beam_section_properties(warping=True)`, `ThinWalledSection.timoshenko_stiffness`, `transform_beam_stiffness` |
| 04 | `TimoshenkoBeam`, `GeneralizedBeam(extensible=True)`, `ThinWalledSection.timoshenko_stiffness` |
| 05 | `TimoshenkoBeam`, `GeneralizedBeam`, `beam_section_properties` |
| 06 | `BladeGeometry.section_at`, `ThinWalledSection.from_geometry`, `BladeBuilder.from_geometry` |
| 07 | `BeamDynBlade.from_geometry`, `write`, `write_windio`, `from_windio` |
| 08 | `ThinWalledSection.from_segments`, `SolidSectionAnalysis` (`warping_constant`, `warping_function`), `classical_stiffness`, `solid.structured` |
| 09 | `ThinWalledSection.timoshenko_stiffness`, `SolidSectionAnalysis`, `TimoshenkoBeam` |
| 10 | `ThinWalledSection.GJ_free`, `RestrainedTorsionBeam.from_section(other_strains=...)`, `GeneralizedBeam` |
| 11 | `SolidSectionAnalysis`, `solid.structured` (`arc_patch`, `rectangle_patch`) |
| 12 | `ThinWalledSection.centroid`, `shear_centre`, `mass_matrix`, `SolidSection.tension_centre`, `BladeGeometry.section_at`, `SectionAnalysis.mass`, `principal_axes_from_mass`, `principal_axes_from_moments`, `from_isotropic` |
| 13 | `ThinWalledSection.timoshenko_stiffness(reference)`, `centroid`, `shear_centre`, `axes.rotation6` |
| 14 | `SectionStrength.from_thin_walled`, `from_solid`, `evaluate`, `critical`, `SolidSectionAnalysis.interface_stresses` |
| 15 | `SectionStrength.derivative`, `derivatives`, `SectionStrengthDerivative.critical`, `LayupParameter` |
| 16 | `SolidSection.timoshenko_stiffness`, `SectionMesh.rectangle`, `solid.structured`, `ThinWalledSection.from_segments` |
| 17 | `SolidSection`, `solid.structured`, `ThinWalledSection`, `gci.grid_convergence_index` |
| 18 | `CrossSectionModes` (`warping_eigenvalues`, `warping_mode`), `ThinWalledSection.from_geometry`, `decay_length` |
| 19 | `CrossSectionModes` (`eigenvalues`, `mode`, `frame_matrices`), `gbt_wall_stiffness`, `decay_length` |
| 40 | `ThinWalledSectionAnalysis`, `SectionMesh.from_thin_walled`, `SolidSectionAnalysis(initial_curvature=)`, `SectionAnalysis.gbt_matrices`, `with_pretwist`, `from_thin_walled(gbt_wall_theory="mindlin")` |
| 41 | `SolidSectionAnalysis(initial_curvature=)`, `SectionAnalysis.with_pretwist`, `SectionAnalysis.from_solid` (`initial_curvature`) |
| 42 | `thin_walled.taper.section_taper`, `SectionAnalysis.with_taper`, `SolidSectionAnalysis.between`, `SolidSectionAnalysis(taper_rates=)`, `solid.taper.solid_section_taper` |
| 43 | `SectionAnalysis.geometric_terms`, `axial_points`, `gbt_geometric_terms`, `gbt_brazier_terms`, `gbt_matrices`, `solid_mode_basis(geometric_tensor=, brazier=)`, `ModeBasis.brazier_energy` |
| 44 | `section_derivative`, `solid_section_derivative`, `section_analysis_derivative`, `LayupParameter` |
| 45 | `SectionAnalysis.from_isotropic`, `from_thin_walled`, `from_solid`, `from_matrices`, `axes.to_beamdyn_frame`, `axes.to_engine`, `SECTION_API_VERSION` |
| 47 | `ThinWalledSection.hygrothermal`, `ThinWalledSectionAnalysis.hygrothermal`, `thin_walled.hygrothermal.LinearSectionField`, `SaintVenantRecovery.at(hygrothermal=)`, `SolidSection.hygrothermal`, `SolidSectionAnalysis.hygrothermal`, `point_stresses(hygrothermal=)`, `interface_stresses(hygrothermal=)`, LCM `ThroughThicknessProfile` and `PlyProfile` loads, `solid.hygrothermal.PlyCoordinates`, `solid.hygrothermal.HygrothermalEndZone` |
| 46 | `external.precomp` (`run_precomp`, `PrecompSection`, `aerofoil_nodes`), `ThinWalledSectionAnalysis`, `SectionMesh.from_thin_walled`, `wall_law` |
| 48 | `solid.SectionSpectrum` (`modes`, `central_flexibility`), `SectionMesh.from_thin_walled`, `CrossSectionModes.frame_matrices` |
| 49 | `solid.gbt_decay_rates`, `solid.benscoter_decay_rates`, `SectionSpectrum.compare`, `SolidCrossSectionModes.stiffness`, `CrossSectionModes.stiffness` |
| 50 | `solid.SectionLoads` (`response`), `solid.SectionLoad` (`pressure`, `body_force`, `gravity`, `centrifugal`, `resultant`), `LoadResponse` |
| 51 | `solid.mode_basis.solid_mode_basis` (`"spectral"`), `ModeBasis.projected_coefficients`, `ModeLabel` (`lam`, `decay_length`, `wavelength`, `partner`) |
| 52 | `solid.SectionSpectrum` of a tapered section, `SpectralMode.lam_rate`, `lam_shift`, `transport`, `local_rate` |
| 53 | `solid_mode_basis(geometric=, prestress_loads=)`, `ModeBasis.geometric`, `load_geometric`, `mass_blocks`, `spin_softening`, `prestress_stiffness`, `solid.SectionLoad.centrifugal` |
| 54 | `solid.SectionSpectrum(omega=)`, `SectionSpectrum.cut_on_frequencies`, `SpectralMode.propagating`, `ModeBasis.cut_on`, `frequency_limit`, `basis_cut_on` |
| 55 | `solid.SectionSpectrum(spin=, prestress=)`, `SectionSpectrum.cut_on_frequencies` with spin, `solid.section_dynamics.prestress_operators`, `spin_operators` |
| 56 | `solid.corner` (`corner_spectrum`, `CornerSector`, `corner_field`, `CornerField.averaged_stress`, `AveragedStress.exposures`), `solid.structured.graded` |
| 57 | `solid.jump` (`drop_mesh`, `SectionJump`, `JumpResponse.point_stresses`, `decay_length`, `exposures`) |
| 58 | `solid.jump` (`delamination_release`, `interface_length`, `ply_end_field`, `PlyEndField`) |
| 59 | `solid_section_derivative(mode_basis=, hygrothermal=)`, `section_analysis_derivative`, `SectionAnalysisDerivative.mode_basis`, `hygrothermal`, `ModeBasisDerivative`, `SectionMesh.from_kernel`, `kernel_layer_split` |
| 62 | `solid.SolidSectionAnalysis(angle_rates=, stiffness_rates=, loss_stiffness_rates=)`, `has_material_rates`, `damping_matrix`, `hygrothermal` |
| 63 | `solid.SectionSpectrum.coupled`, `CoupledModes` (`branches`, `amplitudes`, `basis_rate`, `generator`), `SpectralMode.coupled` |
| 64 | `solid.WallMesh.from_thin_walled` (`corners`), `solid.SectionLoads`, `solid.SectionLoad.pressure` |

Every example is a linear elastic section analysis. Example 43 adds the second-order terms a
beam code builds on them, and minimises the Brazier energy of a tube at each curvature.

## Running

From the repository root:

```bash
pip install -e ".[examples]"         # the package plus SciPy and matplotlib (".[dev]" adds PyYAML for 07)
python examples/run_all.py           # every example: figures into each folder, then its checks
python examples/run_all.py 08 09     # only these
python examples/run_all.py --reuse   # redraw and re-check from the committed data/results.json (seconds)
python examples/08_isotropic_sections/isotropic_sections.py   # or one at a time
```

The scripts also run straight from a clone without installing, because they add
`src/` to the import path (laminate-constitutive-model, shell-fem and the geometry kernel must be
installed; the geometry kernel needs the GEOS library, `libgeos-dev`, or `GEOS_LIBRARY_PATH`).
Every example except 01 and 02 keeps its results in `data/results.json`, and `--reuse`
redraws its figures and re-runs its checks from them.

Two parts need resources CI does not have, and are skipped when they are missing:
- 03's IEA 15 MW stations need the private blade data;
- 07's BeamDyn runs need OpenFAST's `beamdyn_driver` (`BEAMDYN_DRIVER`). Without it, 07
  keeps the BeamDyn results of the last run that had one.

## Testing

Each example ends with `Checks` (`_shared/checks.py`): every comparison with its reference,
tolerance and source, printed as a table, and an `AssertionError` if any fails.

- `tests/test_examples.py` re-runs the checks of every example with committed results
  (`--reuse`, about 15 s), as part of `pytest`.
- CI's `examples` job solves every example from scratch, one job per example.

## Layout

```
examples/
├── README.md                   this index
├── run_all.py                  runs every example in order (or those named), fails if any check fails
├── _shared/
│   ├── checks.py               Checks: comparisons against references, with tolerances, as a test
│   ├── plotting.py             plot style, colours, save()
│   ├── composite_box.py        the CAS / CUS box beams as thin-wall, solid and shell models (09, 10)
│   ├── made_up_blade.py       a made-up blade as a windIO file and a BeamDyn deck, written without the package
│   ├── iea15mw.py              IEA 15 MW blade stations as BladeBuilder regions and laminates
│   ├── private_data.py     finds the private blade data checkout (IEA 15 MW sections)
│   └── torsion.py              box spar shell, ribs, shear-flow torques, shell twist, bimoment
│                                and wall stress resultants
└── NN_<name>/
    ├── README.md               walkthrough: the physics, the figures, the results and the checks
    ├── <name>.py               the script
    ├── figures/*.png           output (committed, so the READMEs render on GitHub)
    └── data/results.json       the results, for --reuse
```

## Plot conventions

- Analytical and external references are drawn in black: dashed or dotted lines
  for closed-form solutions.
- Each figure's title states the finding; the grey note under the figure lists
  the model data.
