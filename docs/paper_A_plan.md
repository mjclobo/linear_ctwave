# Paper A working plan: linear, quiescent coastal-wave radiation on the beta-plane
Status as of 2026-12-23. This is a working document (notes, ledger, plan). It contains no manuscript prose.

## 1. Question and scope
When does a poleward coastal wave (Kelvin-like or shelf wave) launched at one eastern-boundary latitude lose energy to radiated
Rossby waves, as a function of period, latitude and shelf height, and what do the radiated waves look like?
Model: two-layer linear shallow water, free surface, variable f(y)=2*Omega*sin(lat), C-grid, frequency domain, sparse LU,
one-way line source launching a local coastal mode, sponges W/S/N, no mean flow, tanh slope (see docs/solver_method.tex).
Jet (paper B/C) is out of scope for the solver for now.

## 2. Claims ledger (evidence and status)
Status: V = verified in this setup, P = provisional (one resolution / few cases), U = untested.

| ID | Statement | Evidence | Status |
|----|-----------|----------|--------|
| C1 | Flat bottom: radiation requires the source to lie equatorward of the critical latitude tan(phi_c)=c1/(2 R omega); onset period for a source at 10.1N is ~81 d. West fraction ~1e-10 at T<=60 d, 0.001 at 90 d, 0.03 at 120 d, 0.33 at 180 d, 0.61 at 365 d | 20 km sweep (all_runs.csv) | V |
| C2 | At 365 d the coastal flux stops decreasing at phi_c=38.8N (0.2948, 0.2945, 0.2943 at 38.8, 39.5, 40.3N) | flux_profile.jl, dy=40 km, source 8.3/10.1/11.9N | V (flat, 365 d); P for other periods |
| C3 | Transmission F(phi2)/F(phi1) between two latitudes is independent of source latitude: F(45N)/F(22.2N) = 0.710, 0.700, 0.714 for sources at 8.3, 10.1, 11.9N | flux_profile.jl | P (one case, 40 km) |
| C4 | f-plane control: nothing radiates (west fraction <=0.005, P/F=1.000 flat; 0.9965 shelf wave 45 d). All radiation in the beta-plane runs is a variable-f effect | fplane_control.jl, 3 cases, dy=40 km | P (3 cases) |
| C5 | Slope mode 1 is within 0.03 of the flat bottom at T>=270 d; at T<=90 d it radiates 0.10-0.14 where the flat bottom radiates ~0 | 20 km sweep (dxmax=30 km) | P: the T>=270 d difference is the same size as the cross-shore-grid uncertainty (C9); mechanism U |
| C6 | Shelf wave (mode 2) radiates 0.55-0.91 of absorbed power at every period (0.55 at 30 d, 0.91 at 1460 d); at 45 d the west fraction is 0.74/0.75/0.73 for source at 8.3/10.1/11.9N | 20 km sweep; closure_check.jl | V (numbers), P (robustness) |
| C7 | Flat 180 d radiates a beam of waves from ~12-22N toward the west-south-west (equatorward group velocity component); 120 d flat sends 0.14 of absorbed power into the south sponge, 0.03 west | eta snapshot (40 km); 20 km sweep | qualitative; U quantitatively |
| C8 | P/F != 1 is caused by variable f, not by an energy-accounting error: the launched amplitude just north of the source is |1+a|, where a (the incident-mode component of the scattered field at the source row) is -0.03 (flat, 180 d) to -0.09 (shelf wave, 45 d), independent of dy and of source distance to the south sponge; P/F tracks |1+a|^2 to within 0.01; a=0 on an f-plane | closure_check.jl, fplane_control.jl | V |

| C9 | Cross-shore grid is NOT converged: flat 365 d west fraction 0.618 (dxmax=30 km), 0.615 (20), 0.641 (12), 0.648 (8), 0.637 (5); slope mode 2 at 120 d: 0.609 -> 0.661 (dxmax 30 -> 8); P/F also moves by up to 0.02. Uncertainty of the 20 km sweep partition ~0.03-0.05 until it is re-run with dxmax <= 8-10 km | cross_shore_resolution.jl, dy=40 km | V |
| C10 | Rank-ordered local modes, slope mode 1 at 45 d (40 km, flux/P): rank-1 flux 0.95 (22N) -> 0.37 (36N) -> 0.14 (48N), rank-2 0.01 -> 0.55 -> 0.77; Kelvin-structure overlap of rank 1: 0.97 -> 0.49 -> 0.27, of rank 2: 0.00 -> 0.44 -> 0.76; total trapped flux 0.998 (11N) -> 0.908 (48N). The Kelvin-like character passes from rank 1 to rank 2 gradually over ~25-45N (avoided crossing near 36N) and the energy largely stays with the Kelvin-like structure | rank_budget.jl | P (one case, 40 km) |
| C11 | Direct zonal-flux box budget (x > -300 km and -600 km): resid/P max over boxes = 0.002 (slope mode 1, 45 d), 0.08-0.12 (120 d), 0.6-1.5 (365 d); at dxmax=8 km flat 365 d still 1.06/0.94. NOT a usable quality gate for T>=120 d; the discrete box flux is not exact for the geostrophic Rossby field. Trapped-flux loss (emission latitude) and offshore westward flux (crossing latitude) differ at a given latitude because radiated waves travel equatorward-westward; only cumulative totals must agree | run_case output (result.toml [budget]), cross_shore_resolution.jl | V (as a negative result) |
| C12 | WKB rays from the interior dispersion relation omega = -beta k/(k^2+l^2+kd^2), started at the coast with l = omega/c1 (Kelvin) and the long root k<0, lie within the radiated beam of the 2D solution: at 180 d the ray from 20N bends equatorward to ~10N at 1000 km offshore (beam also spans 10-20N); at 365 d rays are nearly zonal. Predicted radiated wave at 25N, 365 d: lambda_x = 651 km, phase speed 2.1 cm/s, cgx = -1.7 cm/s | rays.jl, eye comparison only | P (qualitative; amplitude/phase comparison not done) |

Not to be claimed (yet): the 20 km sweep partition numbers to better than ~0.03-0.05 (C9); any mechanism for C5; barotropic shares; novelty (literature search was not exhaustive).
Note: sponge fractions (W+S) are a legitimate integrated radiation measure but they omit radiated waves that end in the north sponge; the source-independent, latitude-resolved measure is the cumulative radiated fraction R(phi) = 1 - F_trapped(phi)/P (net emission) cross-checked by the offshore zonal flux.

## 3. Normalisation (changed 2026-12-23)
Flux maps are now divided by the power actually injected (P = F_inc * power_over_incident) instead of the nominal incident flux, so every
case starts at ~1 just north of the source. Partition fractions were already normalised by absorbed power. modal_flux.csv is unchanged
(still /F_inc); the division is done in plotting.jl.

## 4. Figure plan
| Fig | Content | Data | Status |
|-----|---------|------|--------|
| 1 | Setup schematic: domain, slope profile, source line, sponges | params | to draw |
| 2 | Cumulative radiated fraction R(phi; T) = 1 - F_trapped/P, period x latitude, flat / slope mode 1 / slope mode 2, critical-latitude line; companion panels with flux per rank-ordered mode and its Kelvin overlap (replaces the hard Kelvin-like/other label) | modal_flux.csv (needs per-rank columns) | to implement |
| 3 | Flux vs latitude at selected periods, normalised at a reference latitude, with the source-latitude collapse (C2, C3) | flux_profile.jl at 3 source latitudes x selected periods | prototype for flat 365 d; extend |
| 4 | f-plane control vs beta-plane partition vs period | fplane_control.jl sweep | to run (cheap at 40 km) |
| 5 | Radiated-field maps (eta amplitude and phase) for 3-4 representative cases | q.bin from run_case --save-q | prototype at 40 km; needs q.bin reader |
| 6 | Wave character of the radiated field: zonal wavelength, phase speed, group-velocity direction vs period/latitude (altimetry link) | field analysis | not built |
| S | Convergence and sensitivity: dy, dx, Lx, sponge width/strength, source latitude | closure_check.jl etc. | partly done |

## 5. Gaps before this could be a paper
1. Convergence: cross-shore grid NOT converged (C9): re-run the sweep with dxmax <= 8-10 km (est. 2.4x unknowns; memory and time to be measured at 20 km); also test west-sponge reflection (Lw, rmax, drag); dy: 40->20 km moved the west fraction by 0.011, 10 km unmeasured; Lx, sponge widths/strength with the line source untested.
2. Eta snapshots show near-coast fine structure and blocky patterns offshore (30 km cells): check radiated wavelengths against dx (probable under-resolution near the coast at 365 d).
3. Mechanism for slope-induced radiation at short periods (C5): offshore vertical-mode content (code exists in LinSW.modal_flux_section, not run).
4. Independent check of R(phi): zonal-flux box budget does not close for T>=120 d (C11). Alternatives: exact discrete box energy bookkeeping including the Coriolis pairing at the box edge, or leaky-mode theory (item 9).
5. Wave-character diagnostic (Fig 6).
6. Parameter breadth: only one shelf height (1200 m), one slope width, one H1/g'; use c1-scaling to reduce dimensions.
7. Jet inclusion (on hold), nonlinear check (one run), benchmark vs a published case (Wise et al. 2020 requires a western-boundary rigid-lid limit; not built).
8. Literature/novelty search to close.
9. Theory link: leaky coastal modes (cross-shore eigenproblem with outgoing/sponge condition -> complex l; Im l = leakage) give a predicted R(phi) per mode to compare with the 2D solver, plus WKB rays (C12) for beam geometry and radiated wavelength/phase speed; transfer matrix T_mn(phi1->phi2) between asymptotic modes for conversion vs radiation.
10. Cost: modal projection (dense eigenproblem, ~Nx^3 per section) dominates at fine cross-shore grids: dy=40 km, dxmax=8 km: solve 58 s, total 596 s (2 cores). Use --lat_stride_km=240 to halve it.

## 6. Reproduce
Sweep: bash slurm/submit.sh --dy_km=20 ; collect: scripts/collect.jl ; plots: scripts/plot_heatmaps.jl --dy_km=20.
Diagnostics (40 km, ~10-60 s each): scripts/diagnostics/{closure_check,fplane_control,flux_profile}.jl.

## Update: zonal budget (supersedes C11 and gap 4)

**Decision.** The product of paper A is the latitude-resolved radiated energy flux off the EBC. It is quantified by the exact sponge-arrival budget, not by interior-cut fluxes.

**Budget.** P = D_W + D_S + D_N exactly (dissipation is a positive quadratic form; checked to 4 digits against the solver's partition). `zonal_flux.csv` gives the power absorbed per grid row in each sponge / P and the cumulative W+S curve. A second, independent estimate is R(lat) = 1 - F_trapped(lat)/P from the coastal modal flux. `scripts/diagnostics/budget_curves.jl` overlays them (see fig_budget_curves.png).

**What closes (dy 40, dxmax 30, one run each).**

| case | max gap R vs cum(W+S) | radiated at last section minus (W+S) |
|---|---|---|
| flat 365 d | 0.039 | +0.038 |
| flat 180 d | 0.139 | +0.002 |
| slope mode 2, 120 d | 0.051 | +0.004 |
| slope mode 1, 45 d | 0.006 | -0.0002 |

Flat 365 d: the +0.038 is radiated energy that reached the north sponge. D_N = 0.378 splits into 0.341 trapped (coastal flux at the last section) and 0.038 radiated (`north_sponge_*_part_over_P` in result.toml). Flat 180 d: the sponge curve leads the coastal curve in latitude because beams drift equatorward before arriving (arrival latitude != emission latitude); the endpoints agree. TODO: arrival-to-emission mapping from the interior dispersion relation (group velocity / ray tracing).

**Negative results (keep for the record).**
- Pressure-work flux through partial-width cuts (box x > -300 km) is not interpretable for flat 365 d: near-box south face -0.2...-0.36 P against +0.9 P trapped Kelvin flux, sign-changing zonal flux; unchanged at dxmax 30/12/8. The exact pair-flux version closes to 1e-9 by construction, and matches the old flux only for the resolved 45 d shelf-wave case.
- Short Rossby branch (lambda ~ 40-110 km): share of offshore eta^2 at 25N is 11.2% (rmax 3e-5, Lw 400), 2.6% (rmax 1e-5), 1.7% (Lw 800); so it is partly a sponge reflection. It is not the main cause of the erratic cut fluxes.
- Geostrophic edge term H|p|^2/(4f) explains part of the near-box flux (-0.114 of -0.192 at 11.6N) but the remainder stays erratic: inconclusive.
- Long-root wavelength check: eta spectrum at 25.1N has 80-88% of variance at lambda 400-1000 km (theory 644 km).

**Still open.** Grid convergence (+-0.03-0.05 on partitions); emission-latitude mapping; north-sponge treatment (extend north boundary beyond phi_c or widen); wave-based flux of the long root (plane-wave fit) as a third check; leaky-mode theory; per-incoming-mode transfer matrix.

## Update 2026-12-28: sponge sensitivity and wave-based flux check (dy 40, dxmax 30; single runs)

**Sponge sensitivity (west fraction; base = rmax 3e-5, Lw 400 km).** The baseline sponge is not converged.

| case | base | rmax 1e-5 | rmax 1e-5, Lw 800 | rmax 1e-4 |
|---|---|---|---|---|
| flat 365 d | 0.618 | 0.623 | 0.625 | 0.583 |
| flat 180 d | 0.316 | 0.333 | 0.333 | 0.289 |
| slope mode 2, 120 d | 0.609 | 0.656 | 0.645 | 0.555 |
| slope mode 1, 45 d | 0.091 | 0.104 | 0.106 | 0.072 |

The two weaker/wider variants agree to <=0.011; the baseline is 0.02-0.05 low; strong sponges are worse. Radiating-wave sponges need rmax comparable to or below a few times omega-scale friction relative to the wave group speed, but N/S sponges must absorb fast coastal waves (optical depth tau = rmax*L/(3c) >~ 2 for c ~ 2 m/s). With rmax ~ omega (2e-7 at 365 d) the north sponge is transparent to the coastal wave (tau ~ 0.01) and the partition is meaningless (west 0.886). Single sponge cannot serve both; TODO: x-dependent N/S sponge (strong in a coastal strip, weak offshore) and a separate weak, wide west sponge. The coastal-deficit radiated fraction R_last is much less sensitive (flat 365: 0.645-0.659; flat 180: 0.364-0.380; slope 120: 0.669-0.719; slope 45: 0.092-0.116).

**Wave-based flux (scripts/diagnostics/wave_flux_check.jl).** Long-root c_gx*E per row through cuts at x=-400/-600/-800 km, vs exact sponge absorption west of the cut:
- flat 365 d: ratio 0.99/1.02/1.08 (k from dispersion with measured l); 1.01/1.03/1.08 (k from phase gradient).
- slope mode 1, 365 d, baroclinic part: 0.90/0.94/0.99 of sponge; barotropic part meaningless (estimator not valid: near field, |k|<l).
- flat 180 d: 1.26/1.31/1.43 (fails: near-critical, l comparable to k, local plane-wave assumption poor).
- slope 45 d and 120 d: invalid (radiation is barotropic, nearly meridional beam).
So the independent check passes only for quasi-zonal baroclinic radiation at long period.

**Visualisation** (scripts/diagnostics/visualize_response.jl): maps of h2 and surface elevation, x-z sections, Hovmoeller, animation of flat 365 d.

## Update 2026-12-28 (later): redesigned damping layers

Rule found: the damping must not be a wall for slow waves and must still be opaque. (i) Reflection: the rate must stay <~ a few omega until the wave is absorbed (3e-5 s^-1 is ~150 omega at 365 d: wall). (ii) Absorption: optical depth tau = int r dx / c_gx >~ 3 (west Rossby sponge: r*Lw/(3*c_g)). (iii) Coastal waves (c ~ 1-2 m/s) need r*L/(3c) >~ 2 in N/S sponges, so N/S rate is strong near the coast (x > -300 km) and weak offshore.

Designs (scripts/diagnostics/sponge_design.jl): base = 3e-5 everywhere, Lw 400; D1 = W 1e-6, N/S 3e-5 coastal / 1e-6 offshore; D1b = W 3e-7; D2 = D1 with Lw 800; REF = Lw 1200, Lx 2600, W 3e-7.

| fraction dissipated offshore of 300 km (/P) | base | D1 | D1b | D2 | REF |
|---|---|---|---|---|---|
| flat 365 d | 0.651 | 0.645 | 0.641 | 0.647 | 0.646 |
| flat 180 d | 0.351 | 0.383 | 0.382 | 0.382 | 0.382 |
| slope mode 2, 120 d | 0.669 | 0.704 | 0.697 | 0.699 | 0.694 |
| slope mode 1, 45 d | 0.094 | 0.113 | 0.099 | 0.112 | 0.094 |

Relative L2 difference of the interface field from REF (offshore window -600..-300 km, after complex rescaling): base 0.27/0.23/0.48/0.07; D1 0.034/0.034/0.015/0.080; D2 0.022/0.011/0.019/0.069 (365/180/120/45 d). 45 d (barotropic, fast, near-meridional beams) is not converged by any design (REF itself is probably too weak for fast waves).

Uniform interior drag (1e-8 to 3e-8 s^-1) is NOT a neutral regulariser: it removes 11-37% of the coastal-wave flux (it damps slow shelf waves), moves the offshore fraction by 10-30% and the field by 10-60%. Treat as a physical-parameter study, not a radiation condition. Estimate (not computed): physical lower-layer drag (rb 2e-4 m/s, H2 2500 m) damps the baroclinic long Rossby root over ~5000 km, so it cannot serve as the radiation condition in a 1400 km domain.

Source-latitude dependence (D1; source at 8.5/10.3/12.1 N): offshore fraction flat 365 d 0.697/0.645/0.590; flat 180 d 0.477/0.383/0.295; slope 120 d 0.706/0.704/0.689. Expected: less path to radiate over. The source-independent property is the transmission ratio F(phi2)/F(phi1) (2% earlier).

Literature note (Wise et al. 2020, from the paper text): barotropic, rigid lid, straight coast, alongshore-uniform topography, western boundary; alongshore dependence is exact for general f(y) (not WKB); leaky slope waves DO radiate short Rossby waves into the interior; friction damps them so leaked energy dissipates offshore; no explicit radiation condition imposed. Cannot represent baroclinic/Kelvin physics, critical-latitude cutoff, mode conversion (cross-shore structure is latitude-independent in that system), eastern-boundary long-root radiation.

## Production sweep (current design)
- Domain depth 4000 m; shelf depth 4000 (flat), 3250, 2250, 1500, 750 m; ranks 1,2 for sloped cases; 10 periods 30-730 d; damping v2 (west 1e-6 s^-1, N/S 3e-5 coastal strip x>-300 km, 1e-6 offshore).
- Main grid dy 20, dxmax 12 km; convergence on an 8-case subset (dxmax 8; dy 10); damping study at dy 40; source-latitude and long-period jobs. See docs/RUNNING.md.
- Every case saves q.bin, modal_flux.csv, zonal_flux.csv, wave_character.csv, result.toml so figures F2-F5, F8 are made after the fact (scripts/make_figures.jl, numerics_figures.jl).
- Open: barotropic (<=60 d) absorber verification; local beta-plane leaky-mode solver (after jobs launch); F6 field pictures from q.bin; rough ~10 km topography will need finer grids later.

## Local beta-plane theory: first check (flat bottom, 365 d, dy 40 run)
- Flat bottom, long-wave x-balance: eta = A(y) exp(lambda x), lambda^2 + (i beta/omega) lambda - f^2/c^2 = 0; coast condition A_y = i omega lambda A / f.
- Equatorward of phi_c (tan phi_c = c/(2 R omega); 39.5 N for c=2.09 m/s, T=365 d) no trapped root exists; outgoing root k = -beta/(2 omega) + sqrt(beta^2/(4 omega^2) - f^2/c^2).
- Full model (interface h2, band x in [-500,-150] km, phase gradient): k_fit vs k_pred agree to a few percent from 12 to 33 N (e.g. 15.7 N: -3.42e-6 vs -3.33e-6 1/m; 24.4 N: -8.68e-6 vs -8.64e-6; 30.2 N: -1.43e-5 vs -1.45e-5).
- Offshore amplitude at x=-300 km saturates by ~13 N and is then ~constant in y; coastal |h2| falls ~500-fold from 10 to 33 N. => most of the 365 d radiation is emitted within a few degrees of the source, which is equatorward of phi_c. Source-injection mismatch (f-plane mode, no exp(-i beta x/2 omega) factor) cannot be separated from physical leakage without a test: force with a beta-plane mode, or compare source latitudes (source_lat job).
- Code: ctw-localbeta (stand-alone package, src/LocalBeta.jl, tests pass); scripts/diagnostics/local_root_check.jl.

### Local theory vs full model, flat bottom 365 d (dy 40 coarse run; cut x=-500 km; scripts: ctw-localbeta/scripts/theory_vs_model.jl)
- Group velocity cgx from local theory (l=0, outgoing root) vs measured: 15.0 N -0.0623 vs -0.0619 m/s; 20.1 N -0.0319 vs -0.0317; agreement ~1% for 12-30 N.
- Zonal wavenumber k is conserved along a ray, so the emission latitude follows from the arrival wavenumber; for 365 d emission and arrival latitude agree within ~0.2 deg (cgy/cgx ~ 0.03-0.05).
- Offshore baroclinic wave energy E_bc is ~constant (0.25-0.28 of P per unit x per m/s) from 13 to 30 N, so the radiated flux per latitude is |cgx_theory(phi)|*E0 with one constant E0. Cumulative flux predicted vs observed: 0.071/0.074 (12.8 N), 0.235/0.240 (16.5 N), 0.371/0.380 (21.9 N), 0.479/0.494 (32.7 N), 0.495/0.509 (38 N): within ~3%.
- Open: why E0 takes the value it does (injection at the source latitude vs physical leakage); slope + second layer; barotropic short periods.

## Source-independent loss rate and flat-bottom collapse (from the production sweep and local dy 40 runs)
- Source-latitude job (8.5/10.3/12.1 N): fraction of trapped flux surviving between 20 N and 36 N is source-independent to 0.1-0.6% for rank-1 (flat 365 d: 0.679/0.678/0.678; flat 180 d: 0.9763/0.9763/0.9766; H1500 365 d: 0.669/0.671/0.673); loss between 20 and 36 N is 32.1% of the flux at 20 N for all three sources (flat 365 d). Rank 2 (H1500, 120 d): 0.696/0.693/0.671. So F(phi)/P = g(phi)/g(phi_s) with one survival function g; the local loss rate kappa = -d ln F_trapped/d phi is the source-independent quantity. Absolute radiated fraction is not (flat 365 d: 0.703/0.642/0.585).
- Flat bottom, local dy 40 runs, T = 60..1095 d: radiation stops at xi = omega R tan(phi)/c1 = 0.5 (the critical latitude); K = -d ln F/d xi collapses for xi > ~0.15 across T = 180..1095 d, large at small xi (K ~ 0.8/xi for xi < 0.2), decaying roughly exponentially toward xi = 0.5 (e.g. 365 d: K = 4.2, 1.9, 0.85, 0.43 at xi = 0.20, 0.31, 0.41, 0.48).
- One-curve prediction: ln F(xi)/F(xi_s) read off the 365 d curve predicts the other periods' trapped-flux ratio to ~0.05 in ln: T=120 d obs -0.098, pred -0.064; 180 d obs -0.356, pred -0.301; 270 d obs -0.687, pred -0.629.
- Not done: theory for kappa without fitted input (frozen-latitude long-wave problem gives a sharp cutoff at phi_c, not gradual leakage); slope and two-layer local theory; rank-2 P/F anomalies (P/F 0.77-0.89 for H3250 rank 2, 1.08-1.27 at 30 d) not yet diagnosed.
- F2/F3 spikes (single-row modal-projection failures) are now removed by despiking in make_figures.jl; F3 right panel is now kappa.


## Rank-2 diagnosis (local dy40/dxmax30 runs, H = 3250/2250/1500/750 m)

Question: why are rank-2 closures (P/F_inc) outside 0.95-1.05 and some rank-2 results not robust?

Three separate things were mixed together; they have different causes and different consequences.

1. **P/F_inc != 1 is not itself an error.** P (total sponge dissipation) is the power the source actually injects, and the figures
   normalise by P. P/F_inc compares P with the modal flux of the *unit-amplitude f-plane mode*. For the rank-2 modes it falls with
   mode speed (rank 2 at T >= 120 d: H1500/750 c ~ 0.6-0.7 m/s -> 0.94-0.99; H2250 c ~ 0.45 -> 0.89-0.97; H3250 c ~ 0.13-0.20 ->
   0.77-0.89; rank 1: 0.97-1.00). These modes are *leaky* (they radiate barotropic Rossby waves at every latitude; the f-plane mode
   solver `modes_at_omega` has no beta and cannot see it), so the f-plane mode shape is not an eigenfunction of the beta-plane problem
   and the launched amplitude is ~sqrt(P/F_inc). Check (`scripts/diagnostics/launch_purity.jl`): extrapolating F_trapped/P back to the
   source latitude gives 1.00-1.03 for H1500 and H2250 (all injected power enters the forced mode), but 1.2 for H3250 rank 2.
2. **How mode-like is the forced wave?** Leakage per wavelength Lambda = alpha/l with alpha = kappa/(2*111 km), l = omega/c, kappa from the
   first three sections: H3250 90 d 0.49, H2250 90 d 0.36, H1500 90 d 0.30, H2250 60 d 0.25, T <= 45 d at most 0.17 (30 d <= 0.07).
   For Lambda >~ 0.3 the trapped flux decays by about a factor 2 per degree (H3250: 0.765, 0.437, 0.237, 0.145) with decay length shorter than
   one wavelength, so "rank-2 mode" is a label for the forcing shape and not for a propagating mode. Radiated fractions there are
   still well defined as the response to that forcing, but they should not be described as the evolution of a rank-2 CTW.
   H3250 rank 2 at T = 90, 120, ... belongs to this class; its 45 and 30 d cases do not exist (MODE_NOT_FOUND).
3. **The default west sponge is biased for rank-2 at short periods (and for rank-1 on the shallowest shelf).** The radiated offshore
   field is barotropic (F5) with horizontal scale comparable to or larger than the domain (plane-wave fits give k ~ 1e-7 to 1e-6 1/m,
   scattered in sign; not usable). A barotropic Rossby wave with the coastal wave's l has westward group velocity ~0.8-0.9 m/s at 45-90 d,
   so the default west sponge (rw = 1e-6 /s, Lw = 400 km) has optical depth r Lw/|cg| ~ 0.4-0.5, far below the ~3 needed. The
   earlier damping study never reached this (its widest sponge had rw = 3e-7). With rw = 3e-6, Lw = 1200 km, Lx = 2600 km the depth is ~4.
   Convergence of the strong sponge itself (Lw 1200 vs 1600 km, Lx 2600 vs 3000): H2250 r2 90 d north 0.100/0.100, P/F 0.854/0.853;
   45 d north 0.076/0.075, P/F 0.809/0.805; 30 d north 0.099/0.099, P/F 1.028/1.018; H1500 r2 30 d north 0.301/0.307.

Radiated fraction at the last section (default sponge -> strong sponge), dy40, yint 700:

| H (m) | rank | T (d) | default | strong | comment |
|---|---|---|---|---|---|
| 3250 | 2 | 90 | 0.976 | 0.976 | robust (west/south split changes: 0.917/0.058 -> 0.858/0.116) |
| 2250 | 2 | 90 | 0.900 | 0.901 | robust |
| 2250 | 2 | 60 | 0.900 | 0.921 | |
| 2250 | 2 | 45 | 0.868 | 0.923 | default biased |
| 2250 | 2 | 30 | 0.603 | 0.907 | default badly biased (P/F 1.23) |
| 1500 | 2 | 90 | 0.725 | 0.722 | robust |
| 1500 | 2 | 45 | 0.633 | 0.724 | default biased |
| 1500 | 2 | 30 | 0.471 | 0.697 | default badly biased (P/F 1.14) |
| 750 | 2 | 45 | 0.315 | 0.394 | default biased |
| 750 | 2 | 30 | 0.198 | 0.335 | default biased |
| 1500 | 1 | 45 | 0.080 | 0.077 | robust |
| 750 | 1 | 60 | 0.160 | 0.175 | small bias |
| 750 | 1 | 30 | 0.150 | 0.229 | default biased |

Consequences (main sweep, dy20/dxmax12, default sponge):
- Rank 2 at T >= 90 d: radiated fractions are robust to the sponge. Interpretation depends on Lambda (items 1-2).
- Rank 2 at T <= 60 d: radiated fractions in the main sweep are underestimated (up to ~0.3 at 30 d) and P/F > 1 is the symptom (reflection
  returning to the source). Use the `short_strong` job (15 cases) instead. The strong sponge gives a nearly period-independent rank-2
  radiated fraction at T = 30-90 d (H2250 ~0.91-0.92, H1500 ~0.70-0.72, H750 ~0.34-0.39).
- Rank 1 on H750 at T <= 45 d: radiated fraction in F3 is underestimated (0.15 vs 0.23 at 30 d). H1500 and deeper rank 1 are fine.
- Cases 365 d and longer, and all flat-bottom/rank-1 H >= 1500 cases, are not affected.

Not established: whether the strong-sponge value is the true radiated fraction for H750/H1500 at 30 d (converged between Lw 1200 and 1600 for
H1500/H2250 rank 2; not yet for the rank-1 H750 case, included in the job). The leaky-barotropic interpretation is supported by the energy
partition (offshore energy barotropic, west-sponge absorption ~0.7-0.9 for rank 2) but is not verified with a beta-plane leaky-mode calculation.

### Production-resolution confirmation (short_strong job, dy20/dxmax12, Lw 1200 km, Lx 2600 km, rw 3e-6; 14 of 15 cases)

Radiated fraction (west+south for the default main sweep, last-section radiated fraction for the strong runs; the two agree to ~0.01 in the
local runs). Task 15 (rank 1, 750 m, 30 d, Lw 1600 km / Lx 3000 km: convergence of the strong absorber itself) ran out of memory at 24 GB and
was resubmitted with 40 GB.

| H (m) | rank | T (d) | default | strong | change | P/F strong |
|---|---|---|---|---|---|---|
| 3250 | 2 | 60 | 0.990 | 0.994 | +0.004 | 0.69 |
| 2250 | 2 | 60 | 0.905 | 0.920 | +0.015 | 0.84 |
| 2250 | 2 | 45 | 0.884 | 0.922 | +0.038 | 0.81 |
| 2250 | 2 | 30 | 0.627 | 0.903 | +0.276 | 1.02 |
| 1500 | 2 | 60 | 0.694 | 0.728 | +0.033 | 0.89 |
| 1500 | 2 | 45 | 0.650 | 0.718 | +0.068 | 0.88 |
| 1500 | 2 | 30 | 0.482 | 0.692 | +0.210 | 0.91 |
| 750 | 2 | 60 | 0.389 | 0.422 | +0.033 | 0.95 |
| 750 | 2 | 45 | 0.334 | 0.392 | +0.057 | 0.93 |
| 750 | 2 | 30 | 0.207 | 0.330 | +0.123 | 0.95 |
| 1500 | 1 | 30 | 0.080 | 0.079 | -0.001 | 1.00 |
| 750 | 1 | 60 | 0.164 | 0.174 | +0.011 | 1.00 |
| 750 | 1 | 45 | 0.162 | 0.190 | +0.028 | 1.00 |
| 750 | 1 | 30 | 0.155 | 0.228 | +0.072 | 0.99 |

The dy40 and dy20 strong-sponge radiated fractions agree to within 0.006 in every case compared (e.g. H2250 r2 30 d 0.907 / 0.903,
H1500 r2 30 d 0.697 / 0.692, H750 r1 30 d 0.229 / 0.228), so the correction is not a resolution effect.
`make_figures.jl` now substitutes the strong run for the default run with the same (Hshelf, rank, period) when both exist
(`--no_strong=1` disables this) and prints how many runs it replaced.
