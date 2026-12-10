module ResponseProof

using IntervalArithmetic, RadiiPolynomial, LinearAlgebra, JLD2, SHA

const PROOF_DATA=normpath(joinpath(@__DIR__,"..","..","data"))
const COERCIVITY_RESULTS=joinpath(ENV["PROOF_RESULTS"],"coercivity")

include("../Data.jl")
include("../Compact_data.jl")
include("../Polynomial_models.jl")
include("Bsplines.jl")
include("../Residuals.jl")
include("Functionals.jl")
include("Data.jl")
include("../Response_fields.jl")
include("Bounds.jl")
include("Columns.jl")
include("../Certificates.jl")
# Evaluate the original directed conversions once, before the response columns
# are threaded. Keep the Float64 interval and the unit-interval product separate
# so each call site retains its original interval decoration and guarantee.
const RESPONSE_PI64, RESPONSE_UNIT_PI64 = setprecision(BigFloat, 128) do
    interval(Float64, π), I"1" * π
end
const RESPONSE_BESSEL_PI, RESPONSE_BESSEL_EULER = setprecision(BigFloat, 1024) do
    interval(BigFloat, π), interval(BigFloat, Base.MathConstants.eulergamma)
end
# IntervalArithmetic adds 32 bits when reducing 1024-bit axial sin/cos arguments.
# Initialize the two directed MPFR values before those reductions run concurrently.
const RESPONSE_TRIG_PI_BOUNDS = (BigFloat(π, RoundDown; precision=1056),
                                 BigFloat(π, RoundUp; precision=1056))
function response_parameters()
    return (prec=53,input_prec=128,N_in=100,N_band=10,N_response=16,N_ρ=32,N_functional=24,dmom=200,R0=900)
end
function table2_signature()
    folder=@__DIR__
    common=dirname(folder)
    files=[joinpath(folder,name) for name in readdir(folder) if endswith(name,".jl")]
    append!(files,[joinpath(common,name) for name in readdir(common) if endswith(name,".jl")])
    result=Dict(relpath(f,common)=>file_hash(f) for f in files)
    for name in (CLEAN_BASE_FILES...,"Profile/Interval_data.jld2","Coercivity/Profile_float64.jld2")
        result[name]=file_hash(joinpath(PROOF_DATA,name))
    end
    result["arithmetic"]=join(string.((VERSION,pkgversion(IntervalArithmetic),pkgversion(RadiiPolynomial),pkgversion(JLD2))),",")
    return result
end
#### Compute responses by column

function work_on_column(t,par,odd,index,col,plan,signature,caches,expired)
    data=response_profile(t,odd);nv=length(data.V)-1; out=clean_column_path(odd,index,col)
    partial=clean_partial_path(out)
    state=isfile(partial) ? clean_read(partial,odd,index,col,nv,plan,signature;complete=false) :
                            (S=zeros(Interval{Float64},8),rows=0,children=0)
    rd=odd ? t.odd : t.even; qs=odd ? t.qo : t.qe
    refined=col in plan.columns
    ctx=refined ? refinement_prepare_case(t,par,(odd=odd,index=index,column=col),plan) : nothing
    C=refined ? nothing : column_data(col,data,par)
    CR=refined ? nothing : response_basis_column(col,rd,data.U)
    S=state.S;rows=state.rows;children=state.children
    for j in rows+1:nv
        expired() && break
        if refined
            cell=refinement_evaluate_row(ctx,j)
            cell.coverage_checked && cell.children==clean_children(plan,col,j) || error("Missing child")
            S=S+cell.S;children+=cell.children
        else
            R=caches.R[j];P=profile_fields_on_cell(data,caches.far,C,R,par)
            Q=functional_on_cell(qs.functionals[index],qs.eigenfunctions,C,R,par)
            value=vcat(response_cell_quantities(index,rd,CR,caches.RR[j],C,R,P,caches.ext,Q.q,par),
                       functional_cell_integrals(Q,odd,C,R))
            S=S+refinement_validate_quantities(value;odd);children+=1
        end
        rows=j
        if rows%32==0 && rows<nv
            clean_write(partial,S,odd,index,col,nv,plan,signature,rows,children)
        end
    end
    clean_write(rows==nv ? out : partial,S,odd,index,col,nv,plan,signature,rows,children)
    if rows==nv
        isfile(partial) && rm(partial)
        println(odd ? "odd " : "even ",index," column ",col," complete");flush(stdout)
    end
end

function run_responses(lane,lanes,seconds=Inf)
    started=time_ns()
    1<=lane<=lanes && seconds>0 || error("Invalid lane or soft limit")
    par=response_parameters();setprecision(BigFloat,par.input_prec)
    expired()=(time_ns()-started)/1.0e9 >= seconds
    inventory=clean_work_plan();signature=clean_signature()
    t=load_table2_data(PROOF_DATA;clean=clean_load_design(PROOF_DATA))
    for odd in (true,false)
        data=response_profile(t,odd);rd=odd ? t.odd : t.even
        nu=length(data.U)-1;nv=length(data.V)-1
        (nu,nv)==(odd ? (1157,809) : (1175,888)) || error("Response domain changed")
        local caches_base
        built=false
        for index in 1:rd.n
            # Paths only schedule work. The final assembly re-opens every column
            # and checks its fingerprint, row/child coverage and interval contents.
            todo=[i for i in lane:lanes:nu if !isfile(clean_column_path(odd,index,i))]
            isempty(todo) && continue
            expired() && return 75
            plan=clean_geometry(t,odd,index,inventory)
            if !built
                far=far_field_data(par.prec,data.λ̃)
                caches_base=(R=[row_data(j,data,par) for j in 1:nv],
                             RR=[response_basis_row(j,rd,data.V) for j in 1:nv],far=far)
                built=true
            end
            caches=merge(caches_base,(ext=response_farfield(index,rd,caches_base.far),))
            Threads.@threads :dynamic for col in todo
                if !expired()
                    setprecision(BigFloat,par.input_prec) do
                        work_on_column(t,par,odd,index,col,plan,signature,caches,expired)
                    end
                end
            end
            all(i->isfile(clean_column_path(odd,index,i)),todo) || return 75
        end
    end
    return 0
end
#### Assemble Table 2

function assemble_responses_table()
    par=response_parameters();setprecision(BigFloat,par.input_prec)
    signature=clean_signature();inventory=clean_work_plan()
    t=load_table2_data(PROOF_DATA;clean=clean_load_design(PROOF_DATA))
    check_shared_sources() || error("Different raw spectral data")
    eigen=load_spectral_certificate()
    c,certificate=load_residual_profile_constants(par)
    groups=Dict{Bool,Any}();physical=Dict{String,Any}()
    tails=Dict{Int,Interval{Float64}}();column_sums=Dict{Tuple{Bool,Int},Vector{Interval{Float64}}}()
    counts=Dict("columns"=>0,"selected_columns"=>0,"parent_cells"=>0,"evaluated_cells"=>0)
    radius=sqrt(U0(interval(Float64,t.original_profile.L)))
    for odd in (true,false)
        side=odd ? "odd" : "even"
        rd=odd ? t.odd : t.even; qs=odd ? t.qo : t.qe
        data=response_profile(t,odd);nu=length(data.U)-1;nv=length(data.V)-1
        (nu,nv,rd.n)==(odd ? (1157,809,26) : (1175,888,32)) || error("Invalid coverage")
        far=far_field_data(par.prec,data.λ̃)
        raw=NamedTuple[];functionals=NamedTuple[];squared=Interval{Float64}[]
        for index in 1:rd.n
            plan=clean_geometry(t,odd,index,inventory)
            S=zeros(Interval{Float64},8)
            for i in 1:nu
                record=clean_read(clean_column_path(odd,index,i),odd,index,i,nv,plan,signature;complete=true)
                S=S+record.S
                counts["columns"]+=1
                counts["selected_columns"]+=i in plan.columns
                counts["parent_cells"]+=nv
                counts["evaluated_cells"]+=record.children
            end
            refinement_validate_quantities(S;odd)
            column_sums[(odd,index)]=S
            f=qs.functionals[index];scalar=f.kind=="scalar"
            scalar==(!odd && 24<=index<=32) || error("Unexpected scalar source")
            tail=zero(S[8])
            if scalar
                rows=refinement_tail_rows(t,par,index,plan)
                tail=functional_tail_integral(f,qs.eigenfunctions,rows.refined,par,interval(Float64,sup(f.r_spec[4])))
                response_nonnegative(tail) || error("Invalid scalar tail $index")
                tails[index]=tail
            end
            exterior=odd ? nothing : exterior_response_quantities(response_farfield(index,rd,far),radius)
            push!(raw,raw_response_bounds(S,odd,exterior;complete=true))
            norm2=S[8]+tail;push!(squared,norm2)
            push!(functionals,(norm=min(sqrt(S[7]),sqrt(norm2)),error=zero(S[8]),certified=qs.published_mode_bounds))
            println("Validated ",side," response ",index," (",nu," columns).");flush(stdout)
        end
        roots=sum(sqrt.(squared));squares=sum(squared)
        rlimit,slimit=odd ? (96//5,993//50) : (34//1,61//1)
        all(response_nonnegative,squared) && sup(roots)<=inf(interval(Float64,rlimit)) &&
            sup(squares)<=inf(interval(Float64,slimit)) || error("Proposition 4.21(vii) failed for $side")
        physical[side]=Dict("sum_B_upper"=>sup(roots),"sum_B_squared_upper"=>sup(squares),
                            "individual_B_squared_upper"=>sup.(squared))
        groups[odd]=(raw=raw,functionals=functionals)
    end
    counts["columns"]==67682 && counts["selected_columns"]==4289 && counts["parent_cells"]==57725138 ||
        error("Missing columns or cells")
    Set(keys(tails))==Set(24:32) || error("Missing scalar tails")
    table=assemble_responses(groups[true].raw,groups[false].raw,groups[true].functionals,groups[false].functionals,c)
    verify_table2(table)
    result=Dict{String,Any}("all_checks_passed"=>true,"physical_passed"=>true,"schema"=>"clean-table2-v1",
        "identity"=>signature,"run_id"=>clean_run_id(),
        "fixed_coefficients_sha256"=>clean_hash(joinpath(PROOF_DATA,"Coercivity",CLEAN_INPUT_NAME)),
        "scope_sha256"=>CLEAN_SCOPE_SHA,"weights_sha256"=>CLEAN_WEIGHTS_SHA,"coverage"=>counts,"physical"=>physical,"scalar_tail_upper"=>Dict(string(j)=>sup(v) for (j,v) in tails),
        "eigenfunctions_sha256"=>eigen.sha256,"residual_sha256"=>certificate.sha256)
    for side in (:odd,:even)
        result[string(side)]=Dict(string(k)=>Dict("upper"=>sup(x),"target_lower"=>inf(table2_targets()[side][k]),
            "passed"=>true) for (k,x) in pairs(table[side]))
    end
    clean_save(joinpath(COERCIVITY_RESULTS,"Table2_bounds.jld2")) do path
        jldsave(path;table,physical,scalar_tails=tails,column_sums,signature,counts,run_id=clean_run_id(),
                profile_certificate=certificate,eigenfunctions_sha256=eigen.sha256)
    end
    result["table2_data_sha256"] = clean_hash(joinpath(COERCIVITY_RESULTS,"Table2_bounds.jld2"))
    clean_save(joinpath(COERCIVITY_RESULTS,"Table2_checks.jld2")) do path
        jldsave(path;report=result)
    end
    println("All eight Table 2 targets and both physical norm sums per parity passed.")
end
end
