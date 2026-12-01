# Linear versus global stability in a Coulomb-penalized Matsubara spin chain

The paper asks when the normal configuration is the global minimum of a finite-window spin model. In the mirror sector, one quadratic test exactly characterizes global stability and uniqueness; in the full class, nonnegativity of two forms suffices for uniqueness. Interval arithmetic certifies sufficient ranges for 36 cutoff choices, without claiming optimal endpoints or interpolation. At $\lambda=8$, $N_c=5$, and $\mu^*=20$, a finite-support competitor has lower energy at $T=1/40$ despite a positive Hessian for all $T\ge1/40$; this is a spin-model result, not a measured transition or materials prediction.

[Read the report (PDF, 16 pages)](paper/main.pdf) · [SHA-256 and clean-archive build](BUILD.md)

![Schematic of the mirror-sector theorem and certified unrestricted example](figures/readable-schematic.png)

| Result | Conditions and scope | Status |
| :-- | :-- | :-- |
| Mirror-sector stability test | $\eta=\xi$: positive semidefiniteness of $Q_u$ is equivalent to global minimality and uniqueness. | proved |
| Full-class uniqueness | Positive semidefiniteness of both $Q_u$ and $G$ is sufficient; no converse is claimed. | proved |
| Cutoff ranges | For $\lambda\in\{1,2,4,8\}$, fixed $N_c\in\{1,2,5,10,20\}$ or fixed $\omega_c/\Omega\in\{3,5,10,20\}$, with $N_c(T)$ counting frequencies strictly below $\omega_c$ in the second family. Each cell certifies a finite direction with $Q_{u_1}(T_b)<0$ and $G(T)$ PSD for all $T\ge T_b$, giving equality of the last linear and global instability thresholds, and uniqueness above them, for $0\le\mu^*\le u_1$. Search caps: 1 and 2, respectively. | certified |
| Unrestricted example | $\lambda=8$, fixed $N_c=5$, $\mu^*=20$: finite-support negative energy at $T_1=1/40$, a uniform positive gap in $2Q_u$ on $[T_1,4/13]$, and both forms PSD for $T\ge4/13$. The last boundary, with separated coexistence, satisfies $1/37<T_*\le4/13$. | certified |

![Certified negative energy witnesses at three temperatures](figures/readable-evidence.png)

Research record: [Linear versus global stability in a Coulomb-penalized Matsubara spin chain](https://supermatics.io/research/coulomb-spin-chain).

Davis Rens, SuperMatics Inc. Software supplement for
[SuperMatics-Inc/mustar-finite-window](https://github.com/SuperMatics-Inc/mustar-finite-window), version 1.0.0.
DOI: [10.5281/zenodo.24326113](https://doi.org/10.5281/zenodo.24326113).

## Results and hypotheses

In the mirror sector of the finite-window Matsubara spin chain, a nonnegative pairing form is equivalent to global stability and uniqueness of the normal state. The two criteria can separate outside the mirror sector. The model uses the normal-state-subtracted Einstein-kernel energy for unit spins and a symmetric transverse Coulomb penalty restricted to the window in both indices. Its weighted finite-defect domain allows nonplanar spins, violations of the mirror relation `eta = xi`, and longitudinal reversals.

The written proof separates the energy into even, odd and longitudinal-defect terms. It includes the semidefinite case in the mirror sector. In the unrestricted class, positive semidefiniteness (PSD) of both the pairing form $Q_u$ and the longitudinal form $G$ suffices for unique global normal-state minimization. The last-boundary theorem is for a fixed Matsubara-index cutoff, so finite-support energies are continuous in temperature; it assumes a strictly positive coercivity bound on $[T_1,T_2]$, a negative witness at $T_1$, and PSD of both $Q_u$ and $G$ for every $T\ge T_2$. With compactness, these hypotheses give a last boundary with separated coexistence. The quantitative separation holds on $[T_1,T_2]$.

**Erratum (Last-boundary discontinuity).** The theorem fixes $N_c$ and assumes a single constant $\kappa>0$ such that $2Q_u(T)\ge\kappa I$ throughout $[T_1,T_2]$. The fixed-index assumption is used for continuity in temperature, and the strict gap is used for the uniform separation estimate. The certified example meets both hypotheses; its bounds are unchanged.

Interval calculations certify sufficient ranges `0 <= mu* <= u1` for equality of the last linear and global negative-energy suprema at twenty fixed-index and sixteen fixed-frequency parameter cells. The search caps were 1 and 2, respectively. The resulting endpoints are sufficient bounds, not optima or interpolants between couplings. The cap of 1 in the fixed-index table was used in the exploratory search that selected `GRID` in `scripts/certify_threshold.py`. That search and the generators of the exploratory `data/numeric_*.json` files are not included.

At `lambda = 8`, fixed index window `Nc = 5`, and `mu* = 20`, the certificates show that the normal Hessian is strictly positive for every `T >= 1/40`, even though finite-support competitors have negative energy. In that temperature range every negative-energy state violates `eta = xi`. The last boundary satisfies `1/37 < T* <= 4/13`. At `T = 1/40`, a certified competitor with 64 sites per folded half (128 sites on the full chain) has lower energy than the initial witness with 40 sites per half (80 sites on the full chain).

The counterexample uses longitudinal reversals and an extreme pseudopotential. It establishes a property of the spin model; it does not predict a physical first-order transition, latent heat or a material property. The weighted no-flip diagnostics and 240-cell multistart searches are exploratory. They give neither a causal no-flip counterexample nor a no-flip nonexistence theorem. There are no experimental data.

## Reproduce the certificates

With Python 3.13 and uv, from the repository root:

```sh
uv run --no-project --with numpy --with scipy --with mpmath --with python-flint --with sympy python scripts/replay.py
```

Alternatively install `requirements.txt` in an isolated environment and run `python scripts/replay.py`. All ten child processes must exit 0. The independent verifier runs 87 checks, including 21 perturbations of inputs or claims as negative controls, and must report `TOTAL: 0 failed checks`. The controls leave the code unchanged. The driver limits BLAS to one thread and writes logs to `logs/`. Inputs and regenerated outputs are in `scripts/`; `certificates/` holds the reference outputs and their checksums.

The primary calculations use Arb ball arithmetic. Floating-point Cholesky factors supply candidates, and interval residual bounds and explicit infinite-tail estimates establish positivity. The independent verifier uses interval kernel bounds and shifted Cholesky residual bounds, with an explicit allowance for binary64 roundoff. Its conclusions depend on that library error model. The binary64 values in the JSON files display interval centres rather than exact outward enclosures.

To regenerate the interval map:

```sh
uv run --no-project --with numpy --with matplotlib python scripts/plot_certified_intervals.py
```

The script loads `figures/pub.mplstyle` and writes a vector PDF and PNG from the 36 committed certified cell limits. No interpolation or new parameter search is performed.

To regenerate the reader-facing paper figures, run:

```sh
uv run --no-project --with numpy --with matplotlib python figures/generate_readable_figures.py
```

This creates the schematic of the mirror theorem and unrestricted example and the plot of energy bounds for witnesses with 64 sites per folded half. The plot uses `certificates/certify_deeper.json`. It leaves the certified interval map unchanged, with no parameter search or interpolation.

## Lean scope

The modules in `lean/` use Lean 4.35.0 and Mathlib v4.35.0. They formalize the finite-block arguments and the conditional implications listed below.

| Module | Formalized scope | Not covered |
| :-- | :-- | :-- |
| `Defs`, `Sums`, `I2` | Abstract positive antitone kernel, finite-support/block energy, odd-square positivity and exact unit-spin algebra | Infinite-sum identification and extension to the weighted domain |
| `Unique`, `Mirror` | All-finite-block two-form implication, mirror comparison and constructive small-tilt instability | Infinite-chain closure and compactness |
| `Tail` | Abstract all-finite-section Schur-tail implication with explicit hypotheses | Concrete Einstein-kernel interval arithmetic |
| `Threshold` | Conditional set inclusions and supremum equality with explicit boundedness and ordering hypotheses | Temperature analysis, attainment, separation and coexistence |
| `AxiomCheck` | Thirteen theorem axiom reports | Full-paper formalization |

With elan installed, run `lake exe cache get` in `lean/` to fetch the precompiled Mathlib files. Then run `lake build MuStar.AxiomCheck` and `lake env lean MuStar/AxiomCheck.lean`. The expected axiom lists contain only `propext`, `Classical.choice` and `Quot.sound`, with no custom axiom or `sorry`. The supplied `lake-manifest.json` records the dependency revisions used by GitHub Actions.

## Contents and citation

The accompanying paper is SuperMatics Technical Report SM-TR-2026-03, [10.5281/zenodo.24326111](https://doi.org/10.5281/zenodo.24326111). The manuscript revision and its source are in [`paper/`](paper/); the DOI identifies the published report. `figures/` contains the interval map, reader-facing schematic and witness plot for 64 sites per folded half (128 sites on the full chain), their generator, and the shared style file. The authored code, Lean sources, inputs, certificates, figures and documentation are licensed under Apache-2.0. The report is licensed CC BY 4.0. Dependencies retain their own licenses. Cite this supplement as [10.5281/zenodo.24326113](https://doi.org/10.5281/zenodo.24326113), using `CITATION.cff`.

The companion bounds paper is [arXiv:2611.20496](https://arxiv.org/abs/2611.20496), with software at [10.5281/zenodo.24270482](https://doi.org/10.5281/zenodo.24270482). The companion preprint *Global uniqueness of the superconducting state in multiband and anisotropic Eliashberg models without Coulomb repulsion* is available at [10.5281/zenodo.24326099](https://doi.org/10.5281/zenodo.24326099).

## AI use

AI agents generated proofs, certificates, code, Lean sources and manuscript drafts and edits under Davis Rens's direction and review. No AI agent is an author.
