# Velocity-form-DeePC-for-anti-slug-control
Code to reproduce the results in the paper "Velocity-Form Data-Enabled Predictive Control for Systems with Unknown Output Equilibrium", submitted to Journal of Process Control. The proposed controller stabilizes the riser slug model of Di Meglio et al. (2010) at the unstable equilibrium of a given choke opening `u_ref`, using only open-loop data and without knowing the corresponding output (pressure) equilibrium. The code also contains the data-driven artificial reference controller (Berberich et al., 2020) used for comparison.

## Requirements
- MATLAB (tested with R2024b)
- Optimization Toolbox (`quadprog`)
- Parallel Computing Toolbox (optional): the Monte Carlo scripts use `parfor` and run serially without it

## Included files

| File | Content |
|---|---|
| `diMeglio_base.m` | Proposed controller, one closed-loop simulation from the limit cycle. Readable, self-contained version. |
| `Slug_ArtRef_DiMeglio.m` | Artificial reference controller (15), same simulation. Self-contained |
| `plot_fig2_timeseries.m` | Fig. 2: closed loop of all controllers from the same point on the limit cycle. |
| `plot_fig3_montecarlo.m` | Fig. 3: Monte Carlo study, 120 runs per controller and noise level. Uses the included results `mc_proposed_out.mat` and `mc_artref_out.mat`; run `mc_proposed` and `mc_artref` to regenerate them|
| `compute_K_slug.m` | Values of K for the 30 data records (Sec. 5.2, Proposition 1). |
| `mc_affine.m` | Artificial reference controller with the affine constraint 1'g = 1 (end of Sec. 5.2). |
| `slug_fn.m` | Proposed controller (6) on the slug model (16), used for all figures. Same results as `diMeglio_base.m`. |
| `slug_artref_fn.m` | Artificial reference controller (15), used for all figures. Same results as `Slug_ArtRef_DiMeglio.m`. |

Run all scripts with this folder as the current folder.

## References
- F. Di Meglio, G.-O. Kaasa, N. Petit, V. Alstad, Reproducing slugging oscillations of a real oil
  well, 49th IEEE Conference on Decision and Control (CDC), 2010, pp. 4473-4479.
- J. Berberich, J. Köhler, M. A. Müller, F. Allgöwer, Data-driven tracking MPC for changing
  setpoints, IFAC-PapersOnLine 53 (2) (2020) 6923-6930.
- J. Berberich, J. Köhler, M. A. Müller, F. Allgöwer, Linear tracking MPC for nonlinear systems
  Part II: The data-driven case, IEEE Transactions on Automatic Control 67 (9) (2022) 4406-4421.

## Citation
If you use this code, please cite the paper above.

Parts of the code (artificial reference controller, Monte Carlo setup and plotting) and cleanup for publication were developed with the help of generative AI (Claude, Anthropic) and reviewed by the authors.
