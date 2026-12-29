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

Not done / not claimed: predicted offshore energy E0; predicted wavenumber of the radiated Rossby wave; slope + beta analytic theory; mean flow; nonlinearity.
