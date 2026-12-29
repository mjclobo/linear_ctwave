# Sparse-solver synthesis: findings vs literature (working ledger, not paper text)

Figures S1-S4 come from `scripts/synthesis_figures.jl`.
Status key: KNOWN / KNOWN-QUANT (known qualitatively, we quantify) / NEW? (needs a literature check) / METHOD.

| # | Finding (figure) | Status | Closest prior work |
|---|---|---|---|
| 1 | Critical latitude tan(phi_c)=c/(2 R omega); trapped flux stops decaying at xi=0.5 (S1a, S2a) | KNOWN | Clarke & Shi 1991; McCalpin 1995 eq 16 |
| 2 | Flat-bottom loss rate kappa = cot(phi) sqrt(1-4 xi^2) per rad matches model kappa(lat) to ~0.001/deg and integrated radiated fraction to <=0.02, no fitted constants (S2a,c) | KNOWN-QUANT (follows from McCalpin's flux argument; verified against our full 2-D solution) | McCalpin 1995 sec 6 |
| 3 | xi-collapse K(xi) only approximate; the spread is the cos^2(phi) factor (S2b) | NEW? (trivial consequence of 2) | - |
| 4 | Radiated fraction saturates near 0.75 for T > ~1 yr (source ~10N, to 50N) (S1b, S2c) | KNOWN-QUANT | McCalpin 1995 long-wave limit |
| 5 | Kelvin-like to shelf-like conversion at short T, >=90% still trapped for H>=1500 m (S3a, S4a) | KNOWN | Allen & Romea 1980 |
| 6 | Conversion latitude (Kelvin overlap 0.5) follows mode-speed crossing; conversion spread ~1.2 c/omega (S4a) | NEW? (A&R's estimate is for much shorter waves; scattering omitted) | Allen & Romea 1980 |
| 7 | Slope adds radiation beyond the flat-bottom closed form for T<~400 d: +0.16 (750 m), +0.08 (1500 m), +0.035 (2250 m), ~0 (3250 m) (S3a,b) | NEW? provisional: 750 m, T=30 d awaits the Lw1600 convergence run. Per-mode loss closure (diagnostics/loss_closure.jl, kappa_2 measured in rank-2 runs) does NOT predict it: radiated 0.17/0.19/0.22 observed vs 0.12/0.10/0.07 predicted (750 m, T=60/45/30), and overpredicts 0.43 vs 0.08 for 1500 m T=30. kappa_2 falls with local c2 but is not a function of c2 or H alone | - (A&R forbid offshore flux by construction) |
| 8 | Rank-2 (shelf-like) modes leak strongly: ~0.9 (2250 m), 0.7 (1500 m), 0.4 (750 m), ~1 (3250 m, overdamped), nearly period-independent for T=30-90 d (S3c) | NEW? CAVEAT: barotropic-leakage mechanism not verified by a beta-plane leaky-mode calculation | Wise et al. 2020 |
| 9 | Default west sponge biased low for rank-2 at T<=60 d; strong absorber converged to <0.01 (S4c) | METHOD | Yeh et al. 2026 |
| 10 | Two regimes separated by xi: adiabatic conversion (xi>>1) vs critical-latitude radiation (xi<0.5); transition ~90-120 d (S1) | KNOWN-QUANT (puts 1 and 5 on one map) | Clarke & Shi; A&R; McCalpin |

## Local-model step 1: barotropic-Rossby leakage (scripts/diagnostics/bt_leakage.jl; dy40 modes, observed partition F_n(phi))
Hypothesis: a coastal mode with offshore barotropic elevation eta radiates a long barotropic Rossby wave; xi_bt = omega f/(beta c_bt) ~ 0, so it is always supercritical.
kappa_bt = (beta c_bt^2/f^2)(g|eta|^2/4) / (F_n/2); no fitted constants. Flat bottom: kappa_bt ~ 1e-4 /deg (nothing to leak), baroclinic-only closure predicts 0 radiation for T<=60 d.
Radiated by 47N, observed / predicted (baroclinic + barotropic):
 750 m rank-1 T=60: 0.170/0.413; T=30: 0.224/0.343 | 750 m rank-2 T=60: 0.391/0.334; T=30: 0.307/0.198
 1500 m rank-1 T=30: 0.077/0.250 | 1500 m rank-2 T=30: 0.671/0.508 | 2250 m rank-2 T=30: 0.897/0.171
Verdict: right sign and order of magnitude, latitude trends plausible, but not quantitatively predictive (Kelvin-like leakage overpredicted 1.5-3x, 2250 m underpredicted ~5x).
Likely culprit: eta taken at x=-400 km from the f-plane mode instead of solving the offshore barotropic beta-plane matching problem.

### Local-model step 2: field check of the barotropic flux formula (bt_flux_from_field.jl, box_budget.jl; q.bin of the short_strong runs)
(Correction: an earlier version of bt_flux_from_field.jl normalised by P/2; fixed.)
Offshore (>=300 km) the simulated elevation energy is >99.9% barotropic (|eta_bc|^2/|eta_bt|^2 <= 5e-3, falling to <1e-6 by 700 km).
Wave-formula flux integral over 9-47N, F = beta c_bt^2/f^2 g|eta_bt|^2/4, using the SIMULATED eta_bt, as a fraction of injected P, vs radiated fraction (coastal-flux deficit):
 750 m r1 T30: 0.227/0.237/0.222 (cuts 300/500/700 km) vs 0.228 | 750 m r1 T60: 0.072 vs 0.174 | 750 m r2 T60: 0.41/0.39/0.37 vs 0.42
 1500 m r1 T30: 0.082/0.087/0.081 vs 0.079 | 1500 m r2 T30: 0.84/0.80/0.74 vs 0.69
=> the flux formula is right to ~10-20% in 4 of 5 cases (750 m T=60 d rank-1 is the exception, 0.4x); the earlier mode-based overprediction therefore lies in
the mode -> offshore-amplitude matching, not in the flux formula.
Box budget: net westward flux through a cut DEcreases with distance while the north-face flux increases by the same amount (e.g. 750 m r1 T30: W 0.31->0.18, N 0.50->0.64 for cuts -300 -> -1000 km):
the radiated barotropic beam drifts poleward (cgy ~ 2 omega/l), so flux through a cut is not the radiated power. flux_maps closure residual in the box is <=0.08 P (constant with cut), so exact-flux diagnostics are good to ~0.08 P.

### Local-model step 3: matching (bt_leakage.jl corrected: km.F is already time-mean, earlier kappas were 2x too large; bt_match.jl)
Mode-based prediction of radiated fraction by 47N, barotropic elevation read from the f-plane mode at x_off:
 case               observed   x_off=-400 km   x_off=-120 km
 750 m r1 T60        0.170       0.207           0.368
 750 m r2 T60        0.391       0.167           0.350
 750 m r1 T30        0.224       0.171           0.365
 750 m r2 T30        0.307       0.099           0.345
 1500 m r1 T30       0.077       0.125           0.304
 1500 m r2 T30       0.671       0.254           1.078 (saturated)
No single x_off fits rank-1 and rank-2 together: the prediction is sensitive to where the mode tail is read, i.e. the offshore matching is unresolved.
Local amplitude check (bt_match.jl, incoherent sum over ranks 1,2): sim/pred of |eta_bt|^2 at -400 km varies 0.5-3 (750 m T30) and 0.15-7 (1500 m T30) with latitude;
latitude-summed it is 0.93 (750 m) but 0.30 (1500 m). Offshore eta at a latitude is NOT set by the local coastal mode alone: (i) the radiated beam drifts poleward,
(ii) the f-plane launch residual at the source row adds barotropic radiation at the southern end (sim/pred 3-7 at 15N), (iii) rank-1/rank-2 tails may interfere (coherent sum not tested).

### Local-model step 4: interference included, and what actually arrives offshore (bt_match_coherent.jl, radiated_character.jl)
Coherent projection (complex mode amplitudes, ranks 1-3) of the simulated near-coast field; sim/pred of |eta_bt|^2 at x=-400 km:
 750 m T30 (rank-1 source): coherent 0.28/0.52/0.91/1.36/1.33/0.90/0.77 at 15/20/25/30/35/40/45N (incoherent 0.33/0.84/1.6/2.1/1.7/0.9/0.7 inverted: pred/sim)
 1500 m T30: pred/sim coherent 0.22/0.45/0.80/1.19/1.23/0.91/0.79; incoherent 0.15/0.29/0.58/1.18/2.45/4.75/4.0 (large overprediction at 35-45N removed: rank-1 and rank-2 tails interfere destructively)
 Flux-weighted lat-sum 15-45N, pred/sim: coherent 0.71 (750 m), 0.62 (1500 m). Remaining shortfall is at 15-20N (pred/sim 0.2-0.5): offshore field there exceeds the local coastal prediction (launch residual of the f-plane mode on the beta-plane and/or upstream emission).
Reading the tail at -120 km (near the slope foot) overpredicts 1.5-3x with the coherent sum, so -400 km is the better reference.
West-sponge arrival, exact barotropic/baroclinic split (flat-bottom vertical modes, validated: total = energy_partition to 1.000): in ALL 14 strong-absorber runs (T=30-60 d, 750-3250 m, rank 1 and 2) >=99.998% of the power absorbed in the west sponge is barotropic.

Not done / not claimed: predicted offshore energy E0; predicted wavenumber of the radiated Rossby wave; slope + beta analytic theory; mean flow; nonlinearity.
