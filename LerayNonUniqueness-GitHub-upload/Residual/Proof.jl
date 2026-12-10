# Residual and profile bounds in Tables 1 and 3 of arXiv:2611.27984.
module ResidualProof

using IntervalArithmetic, RadiiPolynomial, LinearAlgebra, JLD2, SHA

IntervalArithmetic.configure(rounding = :correct, matmul = :slow)
BLAS.set_num_threads(1)

include("Polynomial_models.jl")
include("Bsplines.jl")
include("Residuals.jl")
include("Asymptotics.jl")
include("Norms.jl")
include("Data.jl")
include("Profile_integrals.jl")
include("Table1_fields.jl")

const DATA = get(ENV, "PROOF_DATA", joinpath(@__DIR__, "..", "data"))
const OUTPUT = joinpath(ENV["PROOF_RESULTS"], "residual")

residual_parameters() = (prec = 128, N_in = 100, N_band = 10, N_ρ = 32,
                         N_functional = 24, dmom = 200, R0 = 900)
profile_file() = joinpath(DATA, "Profile", "Interval_data.jld2")
column_file(i) = joinpath(OUTPUT, "columns", "column_$i.jld2")
partial_file(i) = joinpath(OUTPUT, "columns", "partial_$i.jld2")

file_hash(file) = open(file) do io
    bytes2hex(sha256(io))
end

function residual_signature()
    files = filter(name -> endswith(name, ".jl"), readdir(@__DIR__))
    signature = Dict(name => file_hash(joinpath(@__DIR__, name)) for name in files)
    signature["Profile/Interval_data.jld2"] = file_hash(profile_file())
    return signature
end

#### Column sums

function valid_quantities(S, prec)
    size(S) == (19,) || return false
    return all(x -> x isa Interval{BigFloat} && isguaranteed(x) &&
                    isfinite(inf(x)) && isfinite(sup(x)) && inf(x) ≥ 0 &&
                    precision(inf(x)) == precision(sup(x)) == prec, S)
end

function save_residual(file; values...)
    mkpath(dirname(file))
    temporary, io = mktemp(dirname(file))
    close(io)
    try
        jldsave(temporary; run_id = ENV["CLEAN_RUN_ID"], values...)
        Base.Filesystem.rename(temporary, file)
    finally
        isfile(temporary) && rm(temporary)
    end
end

function save_column(file, S, i, nv, done, par, signature)
    i ≥ 1 && nv ≥ 1 && 0 ≤ done ≤ nv || error("invalid column coverage")
    valid_quantities(S, par.prec) || error("invalid column quantities")
    save_residual(file; schema = 1, S = S, column = i, nv = nv, rows_done = done,
                  rows = collect(1:done), par = par, signature = signature)
end

function read_column(file, i, nv, par, signature; complete = true)
    r = load(file)
    r["run_id"] == ENV["CLEAN_RUN_ID"] || error("Residual column belongs to a different run: $file")
    get(r, "schema", 0) == 1 && r["column"] == i && r["nv"] == nv &&
        r["par"] == par && r["signature"] == signature || error("$file does not match this run")
    done = r["rows_done"]
    done isa Integer && 0 ≤ done ≤ nv && r["rows"] == collect(1:done) || error("$file has invalid row coverage")
    (complete ? done == nv : done < nv) || error("$file has incomplete or unexpected coverage")
    valid_quantities(r["S"], par.prec) || error("$file has invalid interval quantities")
    return (S = r["S"], rows_done = Int(done))
end

function accumulate!(S, b)
    length(S) == length(b) == 19 || error("a profile cell has nineteen quantities")
    S[1:10] = S[1:10] + b[1:10]
    S[11:14] = max.(S[11:14], b[11:14])
    S[15:18] = S[15:18] + b[15:18]
    S[19] = max(S[19], b[19])
    return S
end

#### Residual and profile bounds on the spline grid

function run_residual_columns(first, last; seconds = Inf)
    seconds ≥ 0 || error("invalid time budget")
    started = time_ns()
    expired() = (time_ns() - started)/1_000_000_000 ≥ seconds
    par = residual_parameters()

    setprecision(par.prec)
    data = load_data(joinpath(DATA, "Profile"))
    nu = length(data.U) - 1
    nv = length(data.V) - 1
    1 ≤ first ≤ last ≤ nu || error("invalid column range")
    signature = residual_signature()
    pending = Int[]
    prefix = Dict{Int,NamedTuple}()

    for i in first:last
        if isfile(column_file(i))
            read_column(column_file(i), i, nv, par, signature)
            isfile(partial_file(i)) && rm(partial_file(i))
        else
            prefix[i] = isfile(partial_file(i)) ?
                read_column(partial_file(i), i, nv, par, signature; complete = false) :
                (S = zeros(Interval{BigFloat}, 19), rows_done = 0)
            push!(pending, i)
        end
    end

    if !isempty(pending) && !expired()
        far = far_field_data(par.prec, data.λ̃)
        row = [row_data(j, data, par) for j in 1:nv]
        writing = ReentrantLock()
        println("Residual and Table 1, columns $first:$last and $nv rows")
        flush(stdout)

        Threads.@threads :dynamic for i in pending
            setprecision(par.prec) do
                if !expired()
                    C = column_data(i, data, par)
                    S = prefix[i].S
                    done = prefix[i].rows_done
                    for j in done+1:nv
                        expired() && break
                        accumulate!(S, profile_cell(C, row[j], data, far, par))
                        done = j
                        if done % 16 == 0 && done < nv
                            lock(writing) do
                                save_column(partial_file(i), S, i, nv, done, par, signature)
                            end
                        end
                    end
                    lock(writing) do
                        if done == nv
                            save_column(column_file(i), S, i, nv, done, par, signature)
                            isfile(partial_file(i)) && rm(partial_file(i))
                            println("Column $i complete")
                        else
                            save_column(partial_file(i), S, i, nv, done, par, signature)
                            println("Column $i saved through row $done/$nv")
                        end
                        flush(stdout)
                    end
                end
            end
        end
    end

    residual_signature() == signature || error("the residual input or code changed during the run")
    return all(isfile(column_file(i)) for i in first:last)
end

#### Exterior contributions and the inequalities of Tables 1 and 3

function assemble_residual()
    par = residual_parameters()

    setprecision(par.prec)
    data = load_data(joinpath(DATA, "Profile"))
    nu = length(data.U) - 1
    nv = length(data.V) - 1
    signature = residual_signature()
    S = zeros(Interval{BigFloat}, 19, nu)
    for i in 1:nu
        S[:, i] = read_column(column_file(i), i, nv, par, signature).S
    end

    far = far_field_data(par.prec, data.λ̃)
    residual = assemble(S[1:14, :], far, data, par)
    verify_bounds(residual)

    L = sqrt(U0(interval(BigFloat, data.L)))
    ext = profile_extra_exterior(far, L)
    extras = sum(S[15:17, :]; dims = 2)
    gextras = (nRΨ2 = extras[1], gΨ̃2_cells = extras[2], gΨ̃2_ext = ext.gΨ̃2_ext,
               RΩ̃2_cells = extras[3], RΩ̃2_ext = ext.RΩ̃2_ext)
    c = profile_response_bounds(residual, gextras; complete = true)
    exterior = table1_exterior(far, L)
    table1 = assemble_table1(S[18:19, :], c, exterior; complete = true)
    verify_table1(table1)

    residual_signature() == signature || error("the residual input or code changed during assembly")
    file = joinpath(OUTPUT, "Residual_Table1.jld2")
    save_residual(file; certified = true, residual = residual, table1 = table1, profile_constants = c,
                  profile_extra_integrals = gextras, exterior = exterior, S = S,
                  columns = collect(1:nu), rows = collect(1:nv), par = par, signature = signature,
                  profile_hash = signature["Profile/Interval_data.jld2"])
    display((drift = table1.drift, test_fields = table1.test, profile_constants = c))
    println("Tables 1 and 3 verified")
    return file
end

end
