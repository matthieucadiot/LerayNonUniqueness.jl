# Computer-assisted proof of non-uniqueness for the axi-symmetric swirl-free Navier–Stokes equations

- [Introduction](#introduction)
- [Code and interval data](#code-and-interval-data)
- [Utilisation](#utilisation)
- [License and citation](#license-and-citation)

## Introduction

This Julia code accompanies *On the non-uniqueness of solutions of the axi-symmetric swirl-free Navier-Stokes equations, II*, by Matthieu Cadiot, Alexandru Ionescu, Hao Jia and Stan Palasek. [arXiv:2611.27984v1](https://arxiv.org/abs/2611.27984v1)

The code computes the rigorous bounds used to construct a forward self-similar solution and verify its linear instability. Starting from B-spline approximations of the stationary profile and its unstable eigenmode, it bounds the residuals on the spline cells and in the exterior region. It also verifies the coercivity inequalities and bounds the auxiliary responses used to control the inverses. The final contraction inequalities certify the existence of the corrected profile and eigenpair.

## Code and interval data

`Main.jl` runs the computations in the following files.

| Files | Computation |
| --- | --- |
| [`Residual/`](Residual/) | Local B-spline polynomials, residuals, exterior expansions and profile bounds for Tables 1 and 3. |
| [`Coercivity/Responses/`](Coercivity/Responses/) | Bounds for the 26 odd and 32 even functionals and their responses in Table 2. |
| [`Coercivity/Matrices/`](Coercivity/Matrices/) | Pointwise coefficient bounds for Proposition 4.21, complementary spectral gaps and the Gershgorin inequalities for the 15 cases in Table 4. |
| [`Eigenfunctions/`](Eigenfunctions/) | Interval verification of the 207 nonconstant modes and nine constant modes in Appendix A and Table 5. |
| [`Verification.jl`](Verification.jl) | Final checks of the certificates and the seven closing inequalities, evaluated using exact rational arithmetic. |

The `data/` directory contains the fixed JLD2 inputs for the proof.

- `data/Profile/Interval_data.jld2` contains the knots and interval coefficients of the four profile and eigenmode fields.
- `data/responses_odd.jld2`, `data/responses_even.jld2` and the two `functionals_*.jld2` files contain the auxiliary response splines and the selected functionals.
- `data/Proposition_4_21_inputs.jld2` and `data/Coercivity/` contain the inputs for the cell and matrix computations, the outward-rounded Float64 coefficients and the fixed weighted responses.
- `data/Eigenfunctions/` and `data/Eigenfunctions_normalized.jld2` contain the approximate eigenpairs and the normalized coefficients used by the functionals.
- `data/Proof_parameters.jld2` contains the exact selective weights and the list of columns refined at junctions.

## Utilisation

When running from a GitHub checkout, download `LerayNonUniqueness-data.zip` and extract it in the directory containing `Main.jl`. The archive supplies the complete `data/` directory. [Download the JLD2 inputs](https://github.com/matthieucadiot/LerayNonUniqueness.jl/releases/download/julia-proof-data/LerayNonUniqueness-data.zip)

Use Julia 1.12.3 and run the following commands from the directory containing `Main.jl`.

```sh
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=. --startup-file=no --threads=auto Main.jl
```

The project pins IntervalArithmetic for interval calculations, RadiiPolynomial for sequence and polynomial operations, Arblib for the Bessel functions in Appendix A, and JLD2 for the input and output files. [Project.toml](Project.toml) and [Manifest.toml](Manifest.toml)

The code saves checkpoints in `results/` by default. To resume, repeat the command with the same results directory. To start a fresh run, pass a new results directory as the first argument to `Main.jl`.

A successful run writes `results/Verification.jld2`. The `report` entry records the certification status and the seven closing comparisons. The component certificates are in the `residual/`, `coercivity/` and `eigenfunctions/` subdirectories of the results directory. In a Julia session started with `julia --project=.`, read the final status with

```julia
using JLD2
report = load("results/Verification.jld2", "report")
report["all_checks_passed"]
```

### Running on a cluster

The response computation covers 57,725,138 parent cells. The original run used up to 12 simultaneous workers, each with 32 cores and 48 GiB of memory.

Use the same Julia environment and the same absolute path to the shared results directory in every job. For example, the first stage of a 12-lane run starts with the following command for lane 1.

```sh
julia --project=. --startup-file=no --threads=32 Main.jl /path/to/results base 1 12 6600
```

Run the stages in this order. Each worker stage takes a lane number, the total number of lanes and an optional time budget in seconds. Run one job per lane and wait for all lanes to finish before starting the next stage.

| Arguments after the results directory | Jobs | Computation |
| --- | --- | --- |
| `base LANE LANES [SECONDS]` | One per lane | Eigenmodes, step-potential boxes and residual columns. |
| `assemble_base` | One job | Assemble the eigenmode, box and residual certificates. |
| `main LANE LANES [SECONDS]` | One per lane | Coefficient bounds, matrices and response columns. |
| `final` | One job | Assemble the remaining bounds and run the final checks. |

If a worker exits with status `75`, restart it with the same results directory, stage, lane number and lane count.

## License and citation

The code is available under the MIT license. The license text is included in `Main.jl`. If you use the code or data, please cite the paper.

```bibtex
@misc{cadiot2026nonuniqueness,
  author        = {Cadiot, Matthieu and Ionescu, Alexandru and Jia, Hao and Palasek, Stan},
  title         = {On the non-uniqueness of solutions of the axi-symmetric swirl-free {Navier-Stokes} equations, {II}},
  year          = {2026},
  eprint        = {2611.27984},
  archivePrefix = {arXiv},
  primaryClass = {math.AP},
  url           = {https://arxiv.org/abs/2611.27984}
}
```
