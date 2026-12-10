module EigenfunctionProof

using RadiiPolynomial, IntervalArithmetic, Arblib, LinearAlgebra, JLD2, SHA

IntervalArithmetic.configure(rounding=:correct, matmul=:slow)

include("Functions.jl")

const DATA = normpath(joinpath(@__DIR__, "..", "data"))
output_folder() = joinpath(ENV["PROOF_RESULTS"], "eigenfunctions")
const N=200
const MATCHING_CONTRACTION_BOUND = big(41)//big(10)^13
const ν, X, rstar = setprecision(128) do
    ν = interval(BigFloat, 6)/interval(BigFloat, 5)
    return ν, ℓ¹(GeometricWeight(ν)), parse(Interval{BigFloat}, "1e-20")
end
const WEIGHTS=[("T0",["0.5","1","15","17"],true,19), ("T1",["15","17","29","31"],true,21),
               ("T2",["29","31","42","45"],true,6), ("S0",["0.1","0.2","15","17"],true,18),
               ("S2",["29","31","152","160"],true,9), ("U0",["-7","-5","5","7"],false,18),
               ("U1",["5","7","20","23"],false,8), ("V0",["-40","-35","35","40"],false,84),
               ("V1",["-200","-180","180","200"],false,24)]
const MODES=[(name,m) for (name,nodes,radial,M) in WEIGHTS for m in 1:M]
mode_file(name,m)=name*"_m"*lpad(m,2,'0')*".jld2"

# Appendix A.5. Compare the upper endpoint to the exact decimal 4.1e-12.
matching_contraction_passes(Z) = isguaranteed(Z) && isfinite(sup(Z)) &&
    Rational{BigInt}(sup(Z)) <= MATCHING_CONTRACTION_BOUND

function outward128(x::Interval{BigFloat})
    isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x)) || error("invalid interval enclosure")
    return interval(BigFloat,BigFloat(inf(x),RoundDown;precision=128),BigFloat(sup(x),RoundUp;precision=128))
end

function load_normalized()
    r=load(joinpath(DATA,"Eigenfunctions_normalized.jld2"))
    r["prec"]==128 || error("the normalized data need 128-bit endpoints")
    for (name,hash) in r["functional_hashes"]
        bytes2hex(sha256(read(joinpath(DATA,name))))==hash || error("a functional input changed: $name")
    end
    return r
end

function proof_signature()
    signature=Dict(name=>bytes2hex(sha256(read(joinpath(@__DIR__,name)))) for name in
                   ("Functions.jl", "Proof.jl"))
    signature["Eigenfunctions_normalized.jld2"]=bytes2hex(sha256(read(joinpath(DATA,"Eigenfunctions_normalized.jld2"))))
    for (name,m) in MODES
        file=joinpath("Eigenfunctions",mode_file(name,m))
        signature[file]=bytes2hex(sha256(read(joinpath(DATA,file))))
    end
    return signature
end

function atomic_save(file;values...)
    mkpath(dirname(file));temporary,io=mktemp(dirname(file));close(io)
    try
        jldsave(temporary;run_id=ENV["CLEAN_RUN_ID"],values...)
        Base.Filesystem.rename(temporary,file)
    finally
        isfile(temporary)&&rm(temporary)
    end
end

function check_mode(c,name,m;fixed=nothing)
    c.name==name && c.m==m && c.N==200 && c.prec==128 && c.zeros==m || error("incorrect eigenpair coverage")
    all(x->isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x))&&precision(inf(x))==precision(sup(x))==128,[c.norm2,c.r,c.Z,c.epsilon,c.theta...,c.errors...]) || error("a certificate contains invalid intervals")
    inf(c.norm2)>0 && inf(c.theta[2])>0 || error("normalization or positive phase failed")
    sup(c.Z)<1 && sup(c.r)<=inf(rstar) || error("matching contraction failed")
    matching_contraction_passes(c.Z) || error("the Appendix A.5 matching bound failed: $name $m")
    sup(c.r)<=inf(parse(Interval{BigFloat},"3.3e-31")) || error("the eigenvalue target failed")
    all(x->isguaranteed(x)&&isfinite(sup(x))&&inf(x)>=0&&sup(x)<=inf(parse(Interval{BigFloat},"1.1e-24")),c.errors) || error("a piecewise derivative target failed")
    isguaranteed(c.lambda) || error("unguaranteed eigenvalue")
    if fixed!==nothing
        for key in (:lambda_bar,:A,:B)
            isequal_interval(getproperty(c,key),getproperty(fixed,key)) || error("the certified target changed")
        end
        for key in (:phi_a,:psi_a,:psi_b,:phi_b)
            all(isequal_interval.(getproperty(c,key),getproperty(fixed,key))) || error("the certified polynomial changed")
        end
    end
    return true
end

############ Validation and normalization of an eigenfunction ############

function weight_context(name,roots)
    _,strings,radial,M=only(filter(w->w[1]==name,WEIGHTS))
    a,x2,x3,b=parse.(Interval{BigFloat},strings)
    x1=(a+x2)/interval(2);x4=(x3+b)/interval(2)
    nodes=(a,x1,x2,x3,x4,b)
    pieces=series_pieces(nodes...,radial,roots,ν,N)
    h=[x1-a,(x2-x1)/interval(2),(x4-x3)/interval(2),b-x4]
    c=[interval(BigFloat,1),inv(exp(interval(BigFloat,1))*log(ν)),
       (interval(2)/(exp(interval(BigFloat,1))*log(ν)))^2]
    return (name=name,radial=radial,nodes=nodes,pieces=pieces,h=h,c=c,M=M)
end

function validate_approximation(r,name,m)
    r["N"]==N && r["prec"]==128 && r["m"]==m || error("incorrect eigenpair input: $name $m")
    length(r["theta"])==9 || error("the matching vector must have nine entries")
    for a in (r["theta"],coefficients(r["phi_a"]),coefficients(r["psi_a"]),coefficients(r["psi_b"]),coefficients(r["phi_b"]))
        all(x->x isa Interval{BigFloat}&&isguaranteed(x)&&isthin(x)&&isfinite(inf(x))&&isfinite(sup(x))&&precision(inf(x))==precision(sup(x))==128,a) || error("input coefficients must be finite thin 128-bit intervals")
    end
    all(length(coefficients(r[k]))==N+1 for k in ("phi_a","psi_a","psi_b","phi_b")) || error("incorrect series lengths")
    return true
end

function prove_mode(context,m,fixed)
    name=context.name;radial=context.radial
    a,x1,x2,x3,x4,b=context.nodes
    φa,ψa,ψb,φb=context.pieces;c=context.c;h=context.h
    input=load(joinpath(DATA,"Eigenfunctions",mode_file(name,m)))
    validate_approximation(input,name,m)
    θ̄=input["theta"];λ̄=θ̄[1]
    isequal_interval(λ̄,fixed.lambda_bar) || error("the delivered approximation uses another eigenvalue")
    φ̃=(input["phi_a"],input["psi_a"],input["psi_b"],input["phi_b"])
    ψ̃=Tuple(Sequence(Taylor(N),getproperty(fixed,key)) for key in (:phi_a,:psi_a,:psi_b,:phi_b))
    all(x->isguaranteed(x)&&isthin(x)&&isfinite(inf(x)),vcat([coefficients(p) for p in ψ̃]...,[fixed.A,fixed.B])) || error("invalid normalized target")
    e9=[fill(interval(BigFloat,0),8);interval(BigFloat,1)]

    ops=solution_operators(φa,ψa,ψb,φb,λ̄,ν,N)
    L,dL=computation_L(φa,ψa,ψb,φb,ops,radial,x2,x3,λ̄,ν)
    M=interval.(inv(mid.([dL*θ̄[2:9] L])))
    ε=maximum(abs.(M*(L*θ̄[2:9]-e9)))
    Λ=λ̄+interval(-sup(rstar),sup(rstar));θ̃=θ̄[2:9].+interval(-sup(rstar),sup(rstar))
    ops=solution_operators(φa,ψa,ψb,φb,Λ,ν,N)
    L,dL=computation_L(φa,ψa,ψb,φb,ops,radial,x2,x3,Λ,ν)
    Z=maximum(sum(abs.(UniformScaling(interval(BigFloat,1))-M*[dL*θ̃ L]),dims=2))
    isguaranteed(ε)&&isguaranteed(Z)&&sup(Z)<1 || error("the matching contraction failed: $name $m")
    r=ε/(interval(1)-Z)
    sup(r)<=inf(rstar) || error("the matching radius failed: $name $m")
    Λr=λ̄+interval(-sup(r),sup(r));Θ=θ̄.+interval(-sup(r),sup(r))

    Sa,Ca10,Ca01,Cb10,Cb01,Sb=solution_operators(φa,ψa,ψb,φb,Λr,ν,N)
    e=[norm(Θ[2]*Sa[1]-φ̃[1],X)+abs(Θ[2])*Sa[2],
       norm(Θ[3]*Ca10[1]+Θ[4]*Ca01[1]-φ̃[2],X)+abs(Θ[3])*Ca10[2]+abs(Θ[4])*Ca01[2],
       norm(Θ[7]*Cb10[1]+Θ[8]*Cb01[1]-φ̃[3],X)+abs(Θ[7])*Cb10[2]+abs(Θ[8])*Cb01[2],
       norm(Θ[9]*Sb[1]-φ̃[4],X)+abs(Θ[9])*Sb[2]]
    S_i,D_i=plateau_bounds(radial,x2,x3,Λr)
    Δ=[max(maximum([c[i+1]*e[j]/pown(h[j],i) for j=1:4]),
           r*(interval(2)*S_i[i+1]+(abs(θ̄[5])+abs(θ̄[6]))*D_i[i+1])) for i=0:2]
    all(isguaranteed,Δ) || error("unguaranteed derivative errors")
    nz,zeros_in,supφ̃=count_zeros(context.nodes,radial,context.pieces,φ̃,λ̄,θ̄[5],θ̄[6],sup(max(Δ[1],Δ[2])))
    nz==m || error("the zero count is $nz instead of $m for $name")
    𝒩=computation_𝒩(context.pieces,φ̃,e,supφ̃,radial,x2,x3,Λr,Θ[5],Θ[6])
    isguaranteed(𝒩)&&inf(𝒩)>0 || error("positive normalization failed")
    n𝒩=inv(sqrt(𝒩))
    normalized=Tuple(n𝒩*p for p in φ̃)
    A=n𝒩*θ̄[5];B=n𝒩*θ̄[6]
    if isequal_interval(a,-b)&&isequal_interval(x2,-x3)
        normalized,A,B=symmetrise(normalized,A,B,(-1)^m)
    end
    d=[norm(normalized[j]-ψ̃[j],X) for j=1:4]
    Δn=[abs(n𝒩)*Δ[i+1]+max(maximum([c[i+1]*d[j]/pown(h[j],i) for j=1:4]),
           (abs(A-fixed.A)+abs(B-fixed.B))*S_i[i+1]) for i=0:2]
    if isequal_interval(a,-b)&&isequal_interval(x2,-x3)
        # The delivered polynomial and plateau target must already have parity (-1)^m.
        projected,A,B=symmetrise(ψ̃,fixed.A,fixed.B,(-1)^m)
        all(all(isequal_interval.(coefficients(p),coefficients(q))) for (p,q) in zip(projected,ψ̃)) &&
            isequal_interval(A,fixed.A)&&isequal_interval(B,fixed.B) || error("the fixed target has incorrect parity")
    end
    result=(name=name,m=m,N=N,prec=128,radial=radial,nodes=collect(context.nodes),
            lambda=outward128(Λr),lambda_bar=λ̄,epsilon=outward128(ε),Z=outward128(Z),r=outward128(r),theta=outward128.(Θ),
            phi_a=fixed.phi_a,psi_a=fixed.psi_a,psi_b=fixed.psi_b,phi_b=fixed.phi_b,
            A=fixed.A,B=fixed.B,errors=outward128.(Δn),zeros=nz,
            zero_intervals=[interval(BigFloat,lo,hi) for (lo,hi) in zeros_in],norm2=outward128(𝒩))
    check_mode(result,name,m)
    return result
end

# Exact weighted mass of the plateau bump, including both polynomial ramps.
function constant_mode(name)
    _,strings,radial,M=only(filter(w->w[1]==name,WEIGHTS))
    setprecision(512) do
        a,x2,x3,b=parse.(Interval{BigFloat},strings)
        if radial
            ramp(c,h)=h*sum(interval(BigFloat,binomial(3,k))*pown(c,3-k)*pown(h,k)*
                         (interval(BigFloat,126)/interval(BigFloat,k+6)-interval(BigFloat,420)/interval(BigFloat,k+7)+
                          interval(BigFloat,540)/interval(BigFloat,k+8)-interval(BigFloat,315)/interval(BigFloat,k+9)+interval(BigFloat,70)/interval(BigFloat,k+10)) for k=0:3)
            mass=(x3^4-x2^4)/interval(BigFloat,4)+ramp(a,x2-a)-ramp(b,x3-b)
        else
            mass=(x3-x2)+(x2-a+b-x3)/interval(BigFloat,2)
        end
        inf(mass)>0 || error("the constant mode has nonpositive mass")
        # Keep a guaranteed interval; conversion rounds outward to 128 bits.
        value=inv(sqrt(mass))
        return setprecision(128) do
            outward128(value)
        end
    end
end

############ Appendix A modes ############

function run_modes(first, last; seconds=Inf)
    1 <= first <= last <= length(MODES) || error("The mode range must lie in 1:207.")
    seconds >= 0 || error("The time budget must be nonnegative.")
    started = time_ns()
    BLAS.set_num_threads(1)

    return setprecision(128) do
        signature = proof_signature()
        data = load_normalized()
        roots = roots_Shat()
        contexts = Dict{String,Any}()
        complete = true
        for i in first:last
            name, m = MODES[i]
            file = joinpath(output_folder(), "modes", mode_file(name, m))
            fixed = data["bases"][name].modes[m]
            if isfile(file)
                saved = load(file)
                saved["run_id"] == ENV["CLEAN_RUN_ID"] || error("Mode belongs to a different run")
                saved["signature"] == signature || error("The saved mode has a different input or source fingerprint")
                check_mode(saved["certificate"], name, m; fixed)
                continue
            end
            if (time_ns() - started)/1e9 >= seconds
                complete = false
                break
            end
            context = get!(contexts, name) do
                weight_context(name, roots)
            end
            result = prove_mode(context, m, fixed)
            atomic_save(file; certificate=result, signature)
            println(name, " ", m, ": r = ", result.r, ", errors = ", result.errors, ", zeros = ", result.zeros)
            flush(stdout)
        end
        proof_signature() == signature || error("The source or inputs changed during the proof")
        return complete ? 0 : 75
    end
end

function assemble_modes()
    return setprecision(128) do
        signature = proof_signature()
        data = load_normalized()
        certificates = Any[]
        for (name, m) in MODES
            file = joinpath(output_folder(), "modes", mode_file(name, m))
            saved = load(file)
            saved["run_id"] == ENV["CLEAN_RUN_ID"] || error("Mode belongs to a different run")
            saved["signature"] == signature || error("A mode has a different source/input fingerprint")
            certificate = saved["certificate"]
            check_mode(certificate, name, m; fixed=data["bases"][name].modes[m])
            push!(certificates, certificate)
        end
        constants = Dict(name => constant_mode(name) for (name, nodes, radial, M) in WEIGHTS)
        proof_signature() == signature || error("The source or inputs changed during assembly")
        file = joinpath(output_folder(), "Eigenfunctions.jld2")
        atomic_save(file; certificates, bases=data["bases"], constants,
                    functional_hashes=data["functional_hashes"], signature, certified=true,
                    eigenvalue_error=parse(Interval{BigFloat}, "3.3e-31"),
                    derivative_error=parse(Interval{BigFloat}, "1.1e-24"))
        println("Appendix A verified for all 207 nonconstant eigenpairs and the nine constant modes.")
        return nothing
    end
end

end
