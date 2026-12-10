# Computer-assisted proof from Cadiot, Ionescu, Jia and Palasek
# On the non-uniqueness of solutions of the axi-symmetric swirl-free Navier-Stokes
# equations, II. https://arxiv.org/abs/2611.27984
#
# With Julia 1.12.3, run these commands from this directory. Install the
# dependencies once, then run the proof:
#
# julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
# julia --project=. --startup-file=no --threads=auto Main.jl [results_dir]
#
# The default results directory is next to this file. It contains
# Verification.jld2 after all checks pass. Rerun with the same results directory
# to continue the proof. Use a separate directory for a fresh run.
# On a cluster, use the same Julia environment and shared results directory
# for all lanes, with one worker per lane. Run these stages in order, waiting
# for all lanes to finish each stage before starting the next:
#
# julia --project=. --startup-file=no --threads=32 Main.jl results base LANE LANES [SECONDS]
# julia --project=. --startup-file=no --threads=32 Main.jl results assemble_base
# julia --project=. --startup-file=no --threads=32 Main.jl results main LANE LANES [SECONDS]
# julia --project=. --startup-file=no --threads=32 Main.jl results final
#
# A worker ending with code 75 has saved its progress. Resume the same lane
# with the same lane count. The published calculation used up to 12 workers,
# each with 32 cores and 48 GiB of memory.
#
# Numerical sources from LerayNonUniqueness.jl, commit
# 4ac1c51fadc8d27f2e77f4951a118865659cda95 (release paper-v1-2611).

#=
MIT License

Copyright (c) 2026 matthieucadiot

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
=#

using IntervalArithmetic, RadiiPolynomial, JLD2, Arblib, LinearAlgebra, SHA, Dates

IntervalArithmetic.configure(rounding=:correct, matmul=:slow)
BLAS.set_num_threads(1)
setprecision(BigFloat, 128)
setrounding(BigFloat, RoundNearest)

const PROOF_DATA = joinpath(@__DIR__, "data")
const PROOF_RESULTS = let folder = isempty(ARGS) ? joinpath(@__DIR__, "results") : abspath(ARGS[1])
    startswith(folder*"/", PROOF_DATA*"/") && error("Choose a results directory outside the proof inputs")
    folder = realpath(mkpath(folder))
    startswith(folder*"/", realpath(PROOF_DATA)*"/") && error("Choose a results directory outside the proof inputs")
    folder
end
ENV["PROOF_DATA"] = PROOF_DATA
ENV["COERCIVITY_DATA"] = joinpath(PROOF_DATA, "Coercivity")
ENV["PROOF_RESULTS"] = PROOF_RESULTS
const PROOF_VERSIONS = (Julia=VERSION, IntervalArithmetic=pkgversion(IntervalArithmetic),
    RadiiPolynomial=pkgversion(RadiiPolynomial), JLD2=pkgversion(JLD2),
    Arblib=pkgversion(Arblib), CRlibm=pkgversion(IntervalArithmetic.CRlibm))
ENV["CLEAN_RUN_ID"] = bytes2hex(sha256(join(("LerayNonUniqueness.jl", PROOF_RESULTS,
    values(PROOF_VERSIONS)...), "\n")))[1:32]

include("Eigenfunctions/Proof.jl")
include("Residual/Proof.jl")
include("Coercivity/Matrices/Proof.jl")
include("Coercivity/Responses/Proof.jl")
include("Verification.jl")

# Split each job over lanes. A lane with no columns completes immediately.
column_range(n, lane, lanes) = (1 + div((lane-1)*n, lanes), div(lane*n, lanes))

#### Appendix A and Table 5, residuals for Tables 1 and 3, and the step potential

function run_base(lane, lanes, deadline)
    first, last = column_range(207, lane, lanes)
    if first <= last
        EigenfunctionProof.run_modes(first, last; seconds=max(0, deadline-time())) == 0 || return 75
    end
    first, last = column_range(2482, lane, lanes)
    if first <= last
        CoercivityProof.run_boxes(first, last, deadline) == 0 || return 75
    end
    first, last = column_range(804, lane, lanes)
    if first <= last
        ResidualProof.run_residual_columns(first, last; seconds=max(0, deadline-time())) || return 75
    end
    return 0
end

function assemble_base()
    EigenfunctionProof.assemble_modes()
    ResidualProof.assemble_residual()
    CoercivityProof.assemble_box_proof()
end

#### Coercivity and the bounds for Tables 2 and 4

function run_coercivity(lane, lanes, deadline)
    first, last = column_range(804, lane, lanes)
    if first <= last
        CoercivityProof.run_farfield_columns(first, last, deadline) == 0 || return 75
    end
    first, last = column_range(2521, lane, lanes)
    if first <= last
        CoercivityProof.run_bounds_columns(first, last, deadline) == 0 || return 75
    end
    CoercivityProof.run_matrices(lane, lanes, deadline) == 0 || return 75
    seconds = deadline-time()
    return seconds > 0 ? ResponseProof.run_responses(lane, lanes, seconds) : 75
end

#### Assemble the bounds and verify the contraction inequalities

function assemble_proof()
    CoercivityProof.assemble_bounds_proof()
    ResponseProof.assemble_responses_table()
    CoercivityProof.assemble_matrices()
    verify_proof()
end

function main(args)
    stage = length(args) < 2 ? "all" : args[2]
    if stage in ("base", "main")
        length(args) in (4,5) || error("Specify a lane and lane count, then an optional time budget in seconds")
        lane, lanes = parse.(Int, args[3:4])
        seconds = length(args) == 5 ? parse(Float64, args[5]) : Inf
        1 <= lane <= lanes && seconds > 0 || error("Invalid lane or time budget")
        CoercivityProof.prepare_checkpoints()
        deadline = time() + seconds
        return stage == "base" ? run_base(lane, lanes, deadline) : run_coercivity(lane, lanes, deadline)
    end

    length(args) <= 2 && stage in ("all", "assemble_base", "final") || error("Unknown proof stage or extra arguments")
    CoercivityProof.prepare_checkpoints()
    if stage == "all"
        run_base(1, 1, Inf) == 0 || return 75
        assemble_base()
        run_coercivity(1, 1, Inf) == 0 || return 75
        assemble_proof()
    elseif stage == "assemble_base"
        assemble_base()
    else
        assemble_proof()
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
