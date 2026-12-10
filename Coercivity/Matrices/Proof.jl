module CoercivityProof

using IntervalArithmetic, RadiiPolynomial, LinearAlgebra, JLD2, SHA

const PROOF_DATA=normpath(joinpath(@__DIR__,"..","..","data"))
const OUTPUT=joinpath(ENV["PROOF_RESULTS"],"coercivity","proposition")

include("../Data.jl")
include("../Compact_data.jl")
include("../Polynomial_models.jl")
include("Bsplines.jl")
include("../Residuals.jl")
include("Functionals.jl")
include("../Response_fields.jl")
include("Asymptotics.jl")
include("Coefficients.jl")
include("Spectral.jl")
include("Gram.jl")
include("Columns.jl")
include("Matrices.jl")
#### Load the fixed profile and spectral data

# Exact knots and the chosen mode parameters stay in the serialized precision.
# Matrix entries and bounds use outward Float64 enclosures throughout.
function load_proof_inputs(file=joinpath(PROOF_DATA,"Proposition_4_21_inputs.jld2"))
    setrounding(BigFloat,RoundNearest)
    r = load_coercivity_proposition(file)
    r["prec"]==128 || error("the source proof inputs require 128-bit interval data")
    rows = [merge(row,(W=proof_float64(row.W),Λstar=proof_float64(row.Λstar),
                     d=proof_float64(row.d),η=proof_float64(row.η))) for row in r["rows"]]
    bases = r["bases"]
    odd = (functionals=vcat([row.fs for row in rows if row.block==:odd]...),eigenfunctions=bases,odd=true,published_mode_bounds=true)
    even = (functionals=vcat([row.fs for row in rows if row.block!=:odd]...),eigenfunctions=bases,odd=false,published_mode_bounds=true)
    return (profile=r["profile"],coercivity=(odd=odd,even=even,bases=bases,rows=rows),far=proof_float64(r["far"]))
end
end
