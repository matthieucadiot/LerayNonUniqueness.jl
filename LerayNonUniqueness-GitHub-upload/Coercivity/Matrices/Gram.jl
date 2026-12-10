#### Gram moments

# The integrals G,G₂ in (4.48). The coefficient models are two-dimensional;
# paired moments of the separated eigenfunctions avoid their full products.

function gram_integral(F::Model)
    all(isguaranteed,coefficients(F.Π)) && isguaranteed(F.ϱ) && inf(F.ϱ)≥0 || error("invalid integral model")
    S=I"0"
    for (i,j) in indices(space(F.Π))
        iseven(i) && iseven(j) || continue
        S=S+I"4"*F.Π[(i,j)]/interval(Float64,(i+1)*(j+1))
    end
    return S+I"[-4,4]"*F.ϱ
end

function gram_moment(F::Model,axis,α)
    S=I"0"
    for (i,j) in indices(space(F.Π))
        c=F.Π[(i,j)]
        isthinzero(c) && continue
        (axis==1 ? j==0 : i==0) || error("a separated moment depends on both coordinates")
        k=axis==1 ? i : j
        iseven(k+α) && (S=S+I"2"*c/interval(Float64,k+α+1))
    end
    return S+I"[-2,2]"*F.ϱ
end

# Raising the truncation order preserves the existing model and its error.
gram_order(F::Model,N)=Model(F.Π,F.ϱ,N)
gram_model_key(F::Model)=(order(space(F.Π)),Tuple((inf(c),sup(c)) for c in coefficients(F.Π)),inf(F.ϱ),sup(F.ϱ),F.N)

function gram_moments(weight,modes,axis,N)
    table=Dict{Tuple{Int,Int},Vector{Interval{Float64}}}()
    for m in sort(collect(keys(modes))),n in sort(collect(keys(modes)))
        m≤n || continue
        P=weight*modes[m]*modes[n]
        table[(m,n)]=[gram_moment(P,axis,α) for α in 0:N]
    end
    squares=Dict(m=>intersect_interval(table[(m,m)][1],I"[0,inf]") for m in keys(modes))
    all(x->!isempty_interval(x)&&isguaranteed(x),values(squares)) || error("a squared mode integral is negative")
    norms=Dict((m,n)=>sqrt(squares[m]*squares[n]) for (m,n) in keys(table))
    return (table=table,norms=norms)
end

function gram_pairing(F::Model,R,Z,rpair,zpair)
    a=R.table[rpair];b=Z.table[zpair];S=I"0"
    for (i,j) in indices(space(F.Π))
        S=S+F.Π[(i,j)]*a[i+1]*b[j+1]
    end
    return S+I"[-1,1]"*F.ϱ*R.norms[rpair]*Z.norms[zpair]
end

function gram_modes(row)
    return vcat([(m,k,1) for (m,k) in eachrow(row.sigma1)],
                [(m,k,2) for (m,k) in eachrow(row.sigma2)])
end

function gram_eigenvalue(b,m)
    return m==0 ? I"0" : proof_float64(b.modes[m].lambda)
end

# F.measure includes the normalized-cell Jacobian and the physical r³ measure.
# R,Z contain the corresponding one-dimensional factors, without F.jac.
function gram_cell(F,row,bases,ζ=I"0";N=24,radial=Dict(),vertical=Dict())
    modes=gram_modes(row);K=length(modes)
    K>0 || error("a retained cell space is empty")
    br=bases[row.r_basis];bz=bases[row.z_basis]
    r=gram_order(F.r,N);z=gram_order(F.z,N)
    Ir=F.Ir;Iz=functional_range(z)
    mr=sort(unique(m for (m,k,a) in modes));mz=sort(unique(k for (m,k,a) in modes))
    M=matrix_field(F,row,ζ)
    if row.s==1
        entries=(M[1],);squares=(M[1]*M[1],)
    else
        a,b,c=M
        entries=(a,b,c);squares=(a*a+b*b,b*(a+c),b*b+c*c)
    end
    order2=maximum(maximum(order(space(v.Π))) for v in (entries...,squares...))
    Rt=get!(radial,(row.r_basis,Tuple(mr),N,order2,gram_model_key(F.A))) do
        Tr=functional_bump(r,Ir,br.nodes[[1,3,4,6]]).f
        R=Dict(m=>functional_mode(br,m,r,Ir;N=N).exact.f for m in mr)
        ρr=Tr*gram_order(F.r2,N)*gram_order(F.A,N)^3/I"6"
        gram_moments(ρr,R,1,order2)
    end
    Zt=get!(vertical,(row.z_basis,Tuple(mz),N,order2,gram_model_key(F.B))) do
        Uz=functional_bump(z,Iz,bz.nodes[[1,3,4,6]]).f
        Z=Dict(k=>functional_mode(bz,k,z,Iz;N=N).exact.f for k in mz)
        gram_moments(Uz*gram_order(F.dz,N),Z,2,order2)
    end
    G=fill(I"0",K,K);G₂=copy(G)
    factor=(row.z_basis=="U1" ? I"1" : I"2")*F.jac
    for p in 1:K,q in p:K
        m,k,a=modes[p];n,l,b=modes[q]
        entry=row.s==1 ? 1 : a==b ? (a==1 ? 1 : 3) : 2
        rp=(min(m,n),max(m,n));zp=(min(k,l),max(k,l))
        G[p,q]=factor*gram_pairing(entries[entry],Rt,Zt,rp,zp)
        G₂[p,q]=factor*gram_pairing(squares[entry],Rt,Zt,rp,zp)
        G[q,p]=G[p,q];G₂[q,p]=G₂[p,q]
    end
    Λ=[gram_eigenvalue(br,m)+gram_eigenvalue(bz,k) for (m,k,a) in modes]
    all(A->all(x->isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x)),A),(G,G₂,Λ)) || error("an invalid Gram enclosure was produced")
    return (G=G,G2=G₂,Λ=Λ,modes=modes)
end

# The middle term of (4.62) is bounded by orthonormality and 0≤ρ≤1.
# Parity projection cancels κ² on a reflected pair.
function vector_B2(row)
    row.s==2 || error("a vector row is required")
    return [interval(Float64,f.nu)*sum((interval(Float64,c)^2 for c in (f.xi1...,f.xi2...));init=I"0") for f in row.fs]
end

# Interior of (4.63), reusing the exact radial primitive from Functionals.jl.
# Its normalization already includes ν, κ and the parity projection; 4π²
# restores the positive-half-domain physical integral.
function scalar_B2_cell(F,row,bases;N=24)
    row.s==1 || error("a scalar row is required")
    r=gram_order(F.r,N);z=gram_order(F.z,N)
    cache=Dict();B=Interval{Float64}[]
    for f in row.fs
        Q=functional_models(f,bases,r,z,F.Ir,functional_range(z);cache=cache,N=N)
        value=I"4"*interval(Float64,π)^2*gram_integral(F.measure*Q.Vr*Q.Vr)
        value=intersect_interval(value,I"[0,inf]")
        isempty_interval(value) && error("a squared scalar functional integral is negative")
        push!(B,value)
    end
    return B
end

# H(rb,z) contains only the constant radial mode: the other modes have zero
# weighted mean. Since U²≤U, vertical orthonormality bounds the infinite tail.
function scalar_B2_tail(f,bases)
    f.kind=="scalar" || error("a scalar functional is required")
    br=bases[f.r_basis];rb=proof_float64(br.nodes[end])
    X=Model(Sequence(Taylor(0)⊗Taylor(0),[I"1"]),24)
    mass=functional_bump_integral(X,f.r_spec,4).Π[(0,0)]
    S=I"0"
    for n in eachindex(f.xi1)
        f.sigma1[n,1]==0 || continue
        c=interval(Float64,f.xi1[n]);S=S+c*c
    end
    return interval(Float64,f.nu)*mass*S/(I"2"*rb*rb)
end

#### Column integration

# Integrate one radial column before contracting the radial paired moments.
# For each matrix entry, S=Σ_j jac_j P_j H_jᵀ. The radial table multiplies
# S only once, after all vertical cells; the same applies to Cauchy errors.

# Keep the output order while evaluating independent column states in parallel.
function threaded_map(f,items)
    value=f(first(items))
    results=Vector{typeof(value)}(undef,length(items));results[1]=value
    Threads.@threads for k in 2:length(items)
        results[k]=f(items[k])
    end
    return results
end

function column_coefficients(F::Model,N)
    P=fill(I"0",N+1,N+1)
    for (i,j) in indices(space(F.Π))
        i≤N && j≤N || error("a coefficient model exceeds the column order")
        P[i+1,j+1]=F.Π[(i,j)]
    end
    return P
end

column_pairs(T)=sort(collect(keys(T.table)))
column_table(T,pairs,N)=[T.table[p][j+1] for p in pairs,j in 0:N]

function add_column_models!(S,E,models,H,pairs,jac,N;Ht=transpose(column_table(H,pairs,N)),h=[H.norms[p] for p in pairs])
    isguaranteed(jac) && inf(jac)>0 || error("the integration Jacobian must be positive and guaranteed")
    for f in eachindex(models)
        M=models[f]
        isguaranteed(M.ϱ) && inf(M.ϱ)≥0 && isfinite(sup(M.ϱ)) || error("invalid coefficient remainder")
        # Exact spline terms can have degree above the product truncation order.
        # Charge every discarded coefficient to the uniform remainder first.
        M=functional_order(M,N)
        S[f].+=jac.*(column_coefficients(M,N)*Ht)
        E[f].+=(jac*M.ϱ).*h
    end
    return nothing
end

function finish_column_models(R,pairs,S,E,N)
    Rt=column_table(R,pairs,N);r=[R.norms[p] for p in pairs]
    return [Rt*S[f]+[I"[-1,1]"*r[p]*E[f][q] for p in eachindex(r),q in eachindex(E[f])] for f in eachindex(S)]
end

function column_matrices(row,rpairs,zpairs,integrals)
    modes=gram_modes(row);K=length(modes)
    ir=Dict(p=>i for (i,p) in enumerate(rpairs))
    iz=Dict(p=>i for (i,p) in enumerate(zpairs))
    G=fill(I"0",K,K);G2=copy(G)
    factor=row.z_basis=="U1" ? I"1" : I"2"
    offset=row.s==1 ? 1 : 3
    for p in 1:K,q in p:K
        m,k,a=modes[p];n,l,b=modes[q]
        f=row.s==1 ? 1 : a==b ? (a==1 ? 1 : 3) : 2
        r=ir[(min(m,n),max(m,n))];z=iz[(min(k,l),max(k,l))]
        G[p,q]=factor*integrals[f][r,z]
        G2[p,q]=factor*integrals[f+offset][r,z]
        G[q,p]=G[p,q];G2[q,p]=G2[p,q]
    end
    return G,G2
end

# P_m=H_m/r³ in (4.63). The nonconstant modes use their exact differential
# equation; the constant mode uses the polynomial primitive of t³T(t).
function scalar_radial_matrix(F,br,R,mr,N)
    r=gram_order(F.r,N);Ir=F.Ir;spec=br.nodes[[1,3,4,6]]
    T=functional_bump(r,Ir,spec).f
    P=Dict(m=>(m==0 ? proof_float64(br.constant)*(functional_radial_primitive(r,Ir,spec)*r^I"-3") :
               -(I"1"/proof_float64(br.modes[m].lambda))*(T*R[m].d)) for m in mr)
    weight=gram_order(F.r2,N)*gram_order(F.A,N)^3/I"6"
    J=gram_moments(weight,P,1,0)
    return [J.table[(min(m,n),max(m,n))][1] for m in mr,n in mr]
end

function scalar_column_bounds(row,mr,mz,J,K)
    ir=Dict(m=>i for (i,m) in enumerate(mr));iz=Dict(k=>i for (i,k) in enumerate(mz))
    B=Interval{Float64}[]
    for f in row.fs
        C=fill(I"0",length(mr),length(mz))
        for n in eachindex(f.xi1)
            m,k=f.sigma1[n,:]
            C[ir[m],iz[k]]+=interval(Float64,f.xi1[n])
        end
        value=interval(Float64,f.nu)*sum(C.*(J*C*K))
        value=intersect_interval(value,I"[0,inf]")
        isempty_interval(value) && error("a scalar column integral is negative")
        push!(B,value)
    end
    return B
end

# G,G2 and scalar B² are contributions of the indicated radial columns.
# Keep one set of vertical moments in memory and reuse it across the batch.
# The assembler uses vector_B2 once, and adds scalar_B2_tail once.
function gram_columns(data,row,bases,B,far,U,V,columns;N=24,progress=false,on_column=nothing)
    columns=collect(columns)
    !isempty(columns) && length(unique(columns))==length(columns) &&
        all(i->1≤i<length(U),columns) && length(V)≥2 && N≥12 || error("invalid columns or Taylor order")
    N2=12;modes=gram_modes(row)
    br=bases[row.r_basis];bz=bases[row.z_basis]
    mr=sort(unique(m for (m,k,a) in modes));mz=sort(unique(k for (m,k,a) in modes))
    zpairs=[(k,l) for k in mz for l in mz if k≤l]
    nf=row.s==1 ? 2 : 6
    scalar=row.s==1 && row.n>0
    states=threaded_map(columns) do i
        F=coefficient_models(data,(U[i],U[i+1],V[1],V[2]),N2,far)
        r=gram_order(F.r,N);Ir=F.Ir
        R=Dict(m=>functional_mode(br,m,r,Ir;N=N).exact for m in mr)
        T=functional_bump(r,Ir,br.nodes[[1,3,4,6]]).f
        weight=T*gram_order(F.r2,N)*gram_order(F.A,N)^3/I"6"
        Rt=gram_moments(weight,Dict(m=>R[m].f for m in mr),1,N2)
        S=[fill(I"0",N2+1,length(zpairs)) for f in 1:nf]
        E=[fill(I"0",length(zpairs)) for f in 1:nf]
        J=scalar ? scalar_radial_matrix(F,br,R,mr,N) : nothing
        K=fill(I"0",length(mz),length(mz))
        return (i=i,F=F,radial_key=gram_model_key(F.A),Rt=Rt,S=S,E=E,J=J,K=K)
    end
    for j in 1:length(V)-1
        first_state=first(states);i=first_state.i
        first_F=j==1 ? first_state.F : coefficient_models(data,(U[i],U[i+1],V[j],V[j+1]),N2,far)
        vertical_key=gram_model_key(first_F.B)
        z=gram_order(first_F.z,N);Iz=functional_range(z)
        Z=Dict(k=>functional_mode(bz,k,z,Iz;N=N).exact.f for k in mz)
        Uz=functional_bump(z,Iz,bz.nodes[[1,3,4,6]]).f
        dz=gram_order(first_F.dz,N)
        H=gram_moments(Uz*dz,Z,2,N2)
        H2=scalar ? gram_moments(Uz*Uz*dz,Z,2,0) : nothing
        Ht=transpose(column_table(H,zpairs,N2));h=[H.norms[p] for p in zpairs]
        Threads.@threads for index in eachindex(states)
            let state=states[index], i=states[index].i
            box=(U[i],U[i+1],V[j],V[j+1])
            F=i==first_state.i ? first_F : j==1 ? state.F : coefficient_models(data,box,N2,far)
            gram_model_key(F.A)==state.radial_key || error("the radial model changes inside its column")
            gram_model_key(F.B)==vertical_key || error("the vertical model changes inside its row")
            ζ=row.block==:odd ? zeta_bound(B,box) : I"0"
            M=matrix_field(F,row,ζ)
            models=if row.s==1
                (M[1],M[1]*M[1])
            else
                a,b,c=M
                (a,b,c,a*a+b*b,b*(a+c),b*b+c*c)
            end
            add_column_models!(state.S,state.E,models,H,zpairs,F.jac,N2;Ht=Ht,h=h)
            if scalar
                # K includes the full cell Jacobian, including its radial factor.
                # Consequently J has no additional radial Jacobian.
                for (p,k) in enumerate(mz),(q,l) in enumerate(mz)
                    state.K[p,q]+=I"2"*F.jac*H2.table[(min(k,l),max(k,l))][1]
                end
            end
            end
        end
        if progress && (j%25==0 || j==length(V)-1)
            println(row.id,": vertical cell ",j,"/",length(V)-1,"; columns ",first(columns),"..",last(columns))
            flush(stdout)
        end
    end
    Λ=[gram_eigenvalue(br,m)+gram_eigenvalue(bz,k) for (m,k,a) in modes]
    callback_lock=ReentrantLock()
    return threaded_map(states) do state
        rpairs=column_pairs(state.Rt)
        integrals=finish_column_models(state.Rt,rpairs,state.S,state.E,N2)
        G,G2=column_matrices(row,rpairs,zpairs,integrals)
        B2=scalar ? scalar_column_bounds(row,mr,mz,state.J,state.K) : fill(I"0",row.n)
        all(A->all(x->isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x)),A),(G,G2,Λ,B2)) || error("an invalid column integral was produced")
        result=(column=state.i,G=G,G2=G2,Λ=Λ,B2=B2,cells=length(V)-1)
        if on_column!==nothing
            lock(callback_lock) do
                on_column(result)
            end
        end
        return result
    end
end

function gram_column(data,row,bases,B,far,U,V,i;N=24,progress=false)
    return first(gram_columns(data,row,bases,B,far,U,V,(i,);N=N,progress=progress))
end

#### Grids for the Gram matrices

# Refine the compactified support at basis-piece junctions and enclose the monotone axial coordinate.
function strip_checked_points(original, points)
    all(x -> x isa Interval{BigFloat} && isguaranteed(x) && isthin(x) &&
             isfinite(inf(x)), points) || error("invalid integration cut")
    isequal_interval(first(original), first(points)) &&
        isequal_interval(last(original), last(points)) ||
        error("strip partition changed its outer endpoints")
    all(i -> sup(points[i]) < inf(points[i+1]), 1:length(points)-1) ||
        error("strip partition is not strictly increasing")
    return points
end

# Identical transformed coordinate and 16-binary64-ULP junction collars to
# the reviewed Table 2 repair. Every original parent is also bisected away from the exact axis when
# it has an interior representable midpoint. Keep every original grid point.
function strip_axis_plan(grid, physical_nodes)
    precision(BigFloat) == 128 || error("128-bit geometry required")
    strip_checked_points(grid, grid)
    junctions = [((interval(BigFloat,1) + interval(BigFloat,12) *
                   abs(interval(BigFloat,x))^2)^interval(BigFloat,1//4) -
                  interval(BigFloat,1)) for x in physical_nodes]
    partitions = Vector{Vector{eltype(grid)}}()
    near_junction = Bool[]
    for j in 1:length(grid)-1
        parent = grid[j:j+1]
        a,b = inf.(parent)
        midpoint = a + (b-a)/2
        cuts = BigFloat[a,b]
        !iszero(a) && a < midpoint < b && push!(cuts, midpoint)
        touched = false
        for z in junctions
            isguaranteed(z) && isfinite(inf(z)) && isfinite(sup(z)) ||
                error("invalid transformed junction")
            sup(z) <= 0 && continue  # Keep the axis chart at its exact endpoint.
            lower = BigFloat(prevfloat(Float64(inf(z)),16))
            upper = BigFloat(nextfloat(Float64(sup(z)),16))
            max(a,lower) <= min(b,upper) || continue
            touched = true
            for point in (lower, inf(z), sup(z), upper)
                a < point < b && push!(cuts,point)
            end
        end
        parts = interval.(BigFloat,sort!(unique!(cuts)))
        push!(partitions,strip_checked_points(parent,parts))
        push!(near_junction,touched)
    end
    refined = [grid[1]]
    for parts in partitions
        isequal_interval(last(refined), first(parts)) || error("gap between parents")
        append!(refined,parts[2:end])
    end
    strip_checked_points(grid,refined)
    return (; partitions,refined,near_junction)
end

function strip_validate_matrix(A, K)
    size(A) == (K,K) || error("unexpected strip Gram dimensions")
    all(x -> x isa Interval{Float64} && isguaranteed(x) && !isempty_interval(x) &&
             isfinite(inf(x)) && isfinite(sup(x)), A) ||
        error("invalid strip Gram entries")
    all(isequal_interval.(A,transpose(A))) || error("asymmetric strip Gram entries")
    return A
end

function strip_z_range(model,c,d)
    inf(c) >= 0 && sup(c) < inf(d) || error("invalid vertical slab")
    nonnegative = interval(BigFloat,0,Inf)
    lower = sqrt(intersect_interval(U0(c),nonnegative))
    upper = sqrt(intersect_interval(U0(d),nonnegative))
    physical = proof_float64(interval(BigFloat,inf(lower),sup(upper)))
    valid = intersect_interval(functional_range(model),physical)
    isguaranteed(valid) && !isempty_interval(valid) || error("inconsistent axial coordinates")
    return valid
end

function row_axial_plan(V, nodes)
    all_cuts = strip_axis_plan(V,nodes)
    partitions = [all_cuts.near_junction[j] ? all_cuts.partitions[j] : V[j:j+1]
                  for j in eachindex(all_cuts.partitions)]
    refined = [first(V)]
    for (j,parts) in pairs(partitions)
        strip_checked_points(V[j:j+1],parts)
        isequal_interval(last(refined),first(parts)) || error("gap before axial parent $j")
        append!(refined,parts[2:end])
    end
    strip_checked_points(V,refined)
    return (;partitions,refined,junctions=findall(all_cuts.near_junction))
end
#### Vector and scalar Gram matrices

# Interior odd vector fields. Truncate only with the validated uniform Taylor
# remainder. The high-precision B-spline basis tables are enclosed in binary64
# before the two rigorous interval matrix multiplications.
const FIELD_ORDER=6
reduce_order(x)=functional_order(x,FIELD_ORDER)
function radial_constants(data,row,a,b,V)
    F=coefficient_models(data.profile,(a,b,V[1],V[2]),12,data.far)
    A,r2,r=F.A,F.r2,F.r
    @assert (sup(b)<data.profile.L-data.profile.d)
    ku=knot_interval(data.profile.tu,a)
    Bu=proof_float64(local_basis(data.profile.tu,data.profile.p,ku,a,b))
    return (;F,ku,Bu,hu=proof_float64((b-a)/I"2"),
            Rzr=reduce_order(I"6"*r2*A^I"-3"),
            Rrr1=reduce_order(I"36"*r2*A^I"-6"),
            Rrr2=reduce_order(I"3"*(I"3"-A^4)*A^I"-7"),
            Rr1=reduce_order(I"6"*r*A^I"-3"),r=reduce_order(r),
            basea=reduce_order(I"0.25"-I"0.100001"+I"3"*(I"1"-I"0.100001")*(r2^I"-1")-row.η))
end
function axial_constants(data,c,d,F)
    @assert sup(d)<data.profile.L-data.profile.d
    B,z2,z=F.B,F.z2,F.z
    kv=knot_interval(data.profile.tv,c)
    Bv=proof_float64(local_basis(data.profile.tv,data.profile.p,kv,c,d))
    return (;kv,Bv,hv=proof_float64((d-c)/I"2"),saxis=isthinzero(c),
             Zz1=reduce_order(I"6"*z2*B^I"-3"),Zzz1=reduce_order(I"36"*z2*B^I"-6"),
             Zzz2=reduce_order(I"9"*(B^4+I"1")*B^I"-7"),z=reduce_order(z))
end
function quick_field(data,R,Z,row,zeta)
    p=data.profile.p
    Cp=data.profile.Ψ[R.ku-p:R.ku,Z.kv-p:Z.kv]
    M=R.Bu'*Cp*Z.Bv
    P=zeros(Interval{Float64},Taylor(p)⊗Taylor(p))
    for i=0:p,j=0:p
        P[(i,j)]=M[i+1,j+1]
    end
    function deriv(i,j)
       Q=Model((one(first(coefficients(P)))/(R.hu^interval(i)*Z.hv^interval(j)))*differentiate(P,(i,j)),FIELD_ORDER)
       q=reduce_order(Q)
       return Z.saxis ? reduce_order(substitute_axis(q)) : q
    end
    p00,p10,p01,p11,p20,p02=deriv(0,0),deriv(1,0),deriv(0,1),deriv(1,1),deriv(2,0),deriv(0,2)
    psiz=p00+Z.Zz1*p01
    rpsirz=R.Rzr*(p10+Z.Zz1*p11)
    psirr=Z.z*(R.Rrr1*p20+R.Rrr2*p10)
    psizz=Z.z*(Z.Zzz1*p02+Z.Zzz2*p01)
    psir=R.Rr1*Z.z*p10
    return R.basea-rpsirz-I"2"*psiz,(R.r*(psirr-psizz)+I"3"*psir)/I"2",
        I"0.25"-I"0.100001"+rpsirz+psiz-row.η-zeta
end

function axial_moments(data,ctx,vertical,c,d)
    row=ctx.row
    modes=gram_modes(row); bases=data.coercivity.bases; bz=bases[row.z_basis]
    mz=sort!(unique(k for (_,k,_) in modes))
    zpairs=[(k,l) for k in mz for l in mz if k<=l]
    return get!(vertical,(inf(c),inf(d))) do
        a,b=ctx.U[1:2]
        F=coefficient_models(data.profile,(a,b,c,d),12,data.far)
        z=gram_order(F.z,24); Iz=strip_z_range(z,c,d)
        Z=Dict(k=>functional_mode(bz,k,z,Iz;N=24).exact.f for k in mz)
        Uz=functional_bump(z,Iz,bz.nodes[[1,3,4,6]]).f
        H=gram_moments(Uz*gram_order(F.dz,24),Z,2,FIELD_ORDER)
        return (;ax=axial_constants(data,c,d,F),H,Ht=transpose(column_table(H,zpairs,FIELD_ORDER)),h=[H.norms[p] for p in zpairs])
    end
end
function grams_child(data,row,a,b,V,vertical,zetas)
    modes=gram_modes(row);br=data.coercivity.bases[row.r_basis]
    mr=sort!(unique(m for (m,_,_) in modes)); mz=sort!(unique(k for (_,k,_) in modes))
    zpairs=[(k,l) for k in mz for l in mz if k<=l]
    ru=radial_constants(data,row,a,b,V); F1=ru.F
    r=gram_order(F1.r,24); T=functional_bump(r,F1.Ir,br.nodes[[1,3,4,6]]).f
    radial_basis=Dict(m=>functional_mode(br,m,r,F1.Ir;N=24).exact.f for m in mr)
    R=gram_moments(T*gram_order(F1.r2,24)*gram_order(F1.A,24)^3/I"6",radial_basis,1,FIELD_ORDER)
    S=[fill(I"0",FIELD_ORDER+1,length(zpairs)) for field in 1:6]; E=[fill(I"0",length(zpairs)) for field in 1:6]
    for j in eachindex(vertical)
        q=vertical[j]
        m,n,p=quick_field(data,ru,q.ax,row,zetas[j])
        jac=q.ax.saxis ? proof_float64((b-a)*sqrt(V[j+1])/I"4") : proof_float64((b-a)*(V[j+1]-V[j])/I"4")
        models=(m,n,p,m*m+n*n,n*(m+p),n*n+p*p)
        add_column_models!(S,E,models,q.H,zpairs,jac,FIELD_ORDER;Ht=q.Ht,h=q.h)
    end
    rp=column_pairs(R)
    return column_matrices(row,rp,zpairs,finish_column_models(R,rp,S,E,FIELD_ORDER))
end

# Production-order twelve Taylor contraction for the tightest enclosures.
function axial_moments12(data,ctx,vertical,c,d)
    row=ctx.row
    modes=gram_modes(row); bases=data.coercivity.bases; bz=bases[row.z_basis]
    mz=sort!(unique(k for (_,k,_) in modes))
    zpairs=[(k,l) for k in mz for l in mz if k<=l]
    return get!(vertical,(inf(c),inf(d))) do
        a,b=ctx.U[1:2]
        F=coefficient_models(data.profile,(a,b,c,d),12,data.far)
        z=gram_order(F.z,24); Iz=strip_z_range(z,c,d)
        Z=Dict(k=>functional_mode(bz,k,z,Iz;N=24).exact.f for k in mz)
        Uz=functional_bump(z,Iz,bz.nodes[[1,3,4,6]]).f
        H=gram_moments(Uz*gram_order(F.dz,24),Z,2,12)
        return (;z=gram_model_key(F.z),dz=gram_model_key(F.dz),H,Ht=transpose(column_table(H,zpairs,12)),h=[H.norms[p] for p in zpairs])
    end
end
function grams_child12(data,row,a,b,V,vertical,zetas)
    modes=gram_modes(row);br=data.coercivity.bases[row.r_basis]
    mr=sort!(unique(m for (m,_,_) in modes)); mz=sort!(unique(k for (_,k,_) in modes))
    zpairs=[(k,l) for k in mz for l in mz if k<=l]
    F1=coefficient_models(data.profile,(a,b,V[1],V[2]),12,data.far)
    radial_key=gram_model_key(F1.A)
    r=gram_order(F1.r,24); T=functional_bump(r,F1.Ir,br.nodes[[1,3,4,6]]).f
    radial_basis=Dict(m=>functional_mode(br,m,r,F1.Ir;N=24).exact.f for m in mr)
    R=gram_moments(T*gram_order(F1.r2,24)*gram_order(F1.A,24)^3/I"6",radial_basis,1,12)
    S=[fill(I"0",13,length(zpairs)) for field in 1:6]; E=[fill(I"0",length(zpairs)) for field in 1:6]
    for j in eachindex(vertical)
        F=j==1 ? F1 : coefficient_models(data.profile,(a,b,V[j],V[j+1]),12,data.far)
        q=vertical[j]
        gram_model_key(F.A)==radial_key && gram_model_key(F.z)==q.z && gram_model_key(F.dz)==q.dz || error("cached axial moments mismatch")
        m,n,p=matrix_field(F,row,zetas[j])
        models=(m,n,p,m*m+n*n,n*(m+p),n*n+p*p)
        add_column_models!(S,E,models,q.H,zpairs,F.jac,12;Ht=q.Ht,h=q.h)
    end
    rp=column_pairs(R)
    return column_matrices(row,rp,zpairs,finish_column_models(R,rp,S,E,12))
end

# The signed scalar field and its square are independently enclosed by Taylor models.
const field_order = 8
short(x) = functional_order(x,field_order)

function spline_piece(profile,t,lo,hi)
    k=knot_interval(t,lo)
    # Exact BigFloat endpoint enclosures for the local B-splines, then an
    # outward cast. The interval contractions enclose every input coefficient.
    basis=proof_float64(local_basis(t,profile.p,k,lo,hi))
    return (;k,basis,half=proof_float64((hi-lo)/I"2"))
end

function xi_moments(basis,coordinate,physical_range,indices,weight,axis)
    modes=Dict(i=>functional_mode(basis,i,coordinate,physical_range;N=24).exact.f for i in indices)
    bump=functional_bump(coordinate,physical_range,basis.nodes[[1,3,4,6]]).f
    return gram_moments(bump*weight,modes,axis,field_order)
end

function axial_data(inputs,row,a,b,c,d,k_modes)
    f=profile_jets(inputs.profile,(a,b,c,d),12,inputs.far)
    B=f.B
    z2=(B^4-I"1")/I"12"
    c2=I"3"*(B^4-I"1")*B^I"-6"
    c1=I"9"*(B^4+I"1")*B^I"-7"
    vert=spline_piece(inputs.profile,inputs.profile.tv,c,d)
    z=gram_order(f.z,24)
    H=xi_moments(inputs.coercivity.bases[row.z_basis],z,strip_z_range(z,c,d),k_modes,gram_order(f.dz,24),2)
    pairs=column_pairs(H)
    return (;vert,H,pairs,Ht=transpose(column_table(H,pairs,field_order)),hn=[H.norms[p] for p in pairs],
            axis=isthinzero(c),c2=short(c2),c1=short(c1),zfac=short(I"6"*z2*B^I"-3"),
            derivative2=short(-I"6"*B^I"-3"+I"18"*B^I"-7"+c1),
            derivative1=short(-I"27"*B^I"-4"-I"63"*B^I"-8"))
end

function radial_data(inputs,row,a,b,c,d,m_modes)
    f=profile_jets(inputs.profile,(a,b,c,d),12,inputs.far)
    r2=f.r2; A=f.A
    rrange=functional_range(r2)
    inf(rrange)>0 && sup(rrange)<4*inf(rrange) || error("need radial subdivision")
    R=xi_moments(inputs.coercivity.bases[row.r_basis],gram_order(f.r,24),f.Ir,
          m_modes,gram_order(r2,24)*gram_order(A,24)^3/I"6",1)
    return (;rad=spline_piece(inputs.profile,inputs.profile.tu,a,b),R,
            c2=short(I"3"*(A^4-I"1")*A^I"-6"),c1=short(I"3"*(I"5"*A^4+I"3")*A^I"-7"),
            add=short(I"0.035"*r2^I"-1"-row.η))
end

# The six derivative coefficients are those of coefficients_from_jets in
# proposition/Profile.jl. Differentiate the full local spline before reducing
# the Taylor order, and use the production v=s² substitution on the axis.
function scalar_field(profile,r,z)
    p=profile.p
    coeffs=profile.Ψ[r.rad.k-p:r.rad.k,z.vert.k-p:z.vert.k]
    M=r.rad.basis'*coeffs*z.vert.basis
    P=zeros(Interval{Float64},Taylor(p)⊗Taylor(p))
    for i in 0:p, j in 0:p
        P[(i,j)]=M[i+1,j+1]
    end
    function derivative(i,j)
        raw=Model((one(first(coefficients(P)))/(r.rad.half^interval(i)*z.vert.half^interval(j)))*differentiate(P,(i,j)),field_order)
        q=short(raw)
        return z.axis ? short(substitute_axis(q)) : q
    end
    p02=derivative(0,2); p01=derivative(0,1)
    lap=r.c2*derivative(2,0)+r.c1*derivative(1,0)+z.c2*p02+z.c1*p01
    lapv=r.c2*derivative(2,1)+r.c1*derivative(1,1)+z.c2*derivative(0,3)+z.derivative2*p02+z.derivative1*p01
    return lap+z.zfac*lapv+r.add
end

function scalar_column(inputs,row,a,b,V,vertical,m_modes,reference)
    r=radial_data(inputs,row,a,b,V[1],V[2],m_modes)
    pairs=vertical[1].pairs
    S=[fill(I"0",field_order+1,length(pairs)) for _ in 1:2]
    E=[fill(I"0",length(pairs)) for _ in 1:2]
    for (j,z) in enumerate(vertical)
        c,d=V[j:j+1]
        M=scalar_field(inputs.profile,r,z)
        if reference && (j==1 || j==max(1,length(vertical)÷2) || j==length(vertical))
            baseline=only(matrix_field(coefficient_models(inputs.profile,(a,b,c,d),12,inputs.far),row))
            clean_finite(intersect_interval(functional_range(baseline),functional_range(M))) ||
                error("original scalar field disagrees on the audit rectangle")
        end
        jac=z.axis ? proof_float64((b-a)*sqrt(d)/I"4") : proof_float64((b-a)*(d-c)/I"4")
        add_column_models!(S,E,(M,M*M),z.H,pairs,jac,field_order;Ht=z.Ht,h=z.hn)
    end
    rp=column_pairs(r.R)
    return column_matrices(row,rp,pairs,finish_column_models(r.R,rp,S,E,field_order))
end
