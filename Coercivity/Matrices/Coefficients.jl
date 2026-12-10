#### Floating-point enclosures

# Input files keep their original exact knots and certified spectral data.
# Every coefficient used by a local Model or a matrix is rounded outward to Float64.
proof_float64(x::Interval) = interval(Float64,x)
proof_float64(x::Sequence) = Sequence(space(x),proof_float64.(coefficients(x)))
proof_float64(x::NamedTuple) = NamedTuple{keys(x)}(map(proof_float64,values(x)))
proof_float64(x::AbstractArray) = map(proof_float64,x)
proof_float64(x::Tuple) = map(proof_float64,x)
proof_float64(x::AbstractDict) = Dict(k=>proof_float64(v) for (k,v) in x)
proof_float64(x) = x
#### Local profile models

# Coefficients (4.11): Ψ₅=zP. In particular e₀=∂zΔΨ₅; Ω₅ is not substituted for ΔΨ₅.
# Differentiate polynomial pieces and explicit analytic formulas BEFORE adding model errors.

coordinate(r) = (I"1"+I"12"*r*r)^I"0.25"-I"1"

function affine_model(a,b,axis,N)
    P=zeros(Interval{Float64},axis==1 ? Taylor(1)⊗Taylor(0) : Taylor(0)⊗Taylor(1))
    P[(0,0)]=proof_float64((a+b)/I"2")
    P[axis==1 ? (1,0) : (0,1)]=proof_float64((b-a)/I"2")
    return Model(P,N)
end

# All derivatives ∂u^i∂v^j P, i+j≤3, from the SAME local polynomial.
function polynomial_jets(P,hu,hv,N)
    return Dict((i,j)=>Model((one(first(coefficients(P)))/(hu^interval(i)*hv^interval(j)))*differentiate(P,(i,j)),N)
                for i in 0:3 for j in 0:3-i)
end

function product_jets(P,Q)
    return Dict((i,j)=>sum(interval(Float64,binomial(i,a)*binomial(j,b))*P[(a,b)]*Q[(i-a,j-b)]
                         for a in 0:i for b in 0:j) for i in 0:3 for j in 0:3-i)
end

function series_model(F,X,T,L,N,XTL=nothing)
    # The residual code already supplies the monomial arithmetic and its errors.
    # Reuse each monomial across all derivative series on the same cell.
    if XTL===nothing
        K,H,J=order(space(F))
        XTL=monomials(X,T,L,K,H,J)
    end
    return far_evaluate(F,XTL)
end

# Conversion from D_r=(1/r)∂r and D_z=(1/z)∂z to u,v derivatives, through order three.
function derivative_conversion(A)
    Z=I"0"*A; O=functional_constant(I"1",A)
    return ((O,), (Z,A^3/I"6"), (Z,A^2/I"2",A^6/I"36"),
            (Z,A,A^5/I"4",A^9/I"216"))
end

function exterior_jets(A,B,far,N)
    r2=(A^4-I"1")/I"12"; z2=(B^4-I"1")/I"12"; R2=r2+z2
    X=r2*R2^I"-1"; T=R2^I"-0.5"; L=log(R2)/I"2"
    _,t,_=variables()
    F=Dict((0,0)=>far.P)
    for i in 0:3, j in 0:3-i
        i+j==0 && continue
        F[(i,j)]= i>0 ? t*t*𝒜r(F[(i-1,j)]) : t*t*𝒜z(F[(0,j-1)])
    end
    K=maximum(order(space(v))[1] for v in values(F))
    H=maximum(order(space(v))[2] for v in values(F))
    J=maximum(order(space(v))[3] for v in values(F))
    XTL=Array{Model}(undef,K+1,H+1,J+1)
    cache=Dict((0,0,0)=>functional_constant(I"1",X))
    function monomial(k,h,j)
        return get!(cache,(k,h,j)) do
            j>0 ? monomial(k,h,j-1)*L : k>0 ? monomial(k-1,h,0)*X : monomial(0,h-1,0)*T
        end
    end
    # Build only monomials used by a nonzero coefficient in one of the ten jets.
    for G in values(F), (k,h,j) in indices(space(G))
        isthinzero(G[(k,h,j)]) || monomial(k,h,j)
    end
    for ((k,h,j),value) in cache
        XTL[k+1,h+1,j+1]=value
    end
    E=Dict(k=>series_model(v,X,T,L,N,XTL) for (k,v) in F)
    U=derivative_conversion(A); V=derivative_conversion(B)
    return Dict((i,j)=>sum(U[i+1][a+1]*V[j+1][b+1]*E[(a,b)]
                         for a in 0:i for b in 0:j
                         if !isthinzero(sup_bound(U[i+1][a+1])) && !isthinzero(sup_bound(V[j+1][b+1])))
                for i in 0:3 for j in 0:3-i)
end

function profile_jets(data,box,N,far)
    a,b,c,d=box; hu=proof_float64((b-a)/I"2"); hv=proof_float64((d-c)/I"2")
    ku=knot_interval(data.tu,a); kv=knot_interval(data.tv,c)
    Bu=local_basis(data.tu,data.p,ku,a,b); Bv=local_basis(data.tv,data.p,kv,c,d)
    P=polynomial_jets(piece(data.Ψ,Bu,ku,Bv,kv,data.p),hu,hv,N)
    A=I"1"+affine_model(a,b,1,N); B=I"1"+affine_model(c,d,2,N)
    if sup(b)>data.L-data.d || sup(d)>data.L-data.d
        χ=cutoff_u(a,b,data.L,data.d,100)*cutoff_v(c,d,data.L,data.d,100)
        isthinzero(χ.ϱ) || error("cutoff polynomial was truncated")
        C=polynomial_jets(χ.Π,hu,hv,N)
        E=exterior_jets(A,B,far,N)
        D=Dict(k=>P[k]-E[k] for k in keys(P))
        D=product_jets(C,D)
        P=Dict(k=>E[k]+D[k] for k in keys(P))
    end
    # v=s² at z=0 removes the square root singularity. Derivatives remain u,v derivatives.
    if isthinzero(c)
        P=Dict(k=>substitute_axis(v) for (k,v) in P)
        A=substitute_axis(A); B=substitute_axis(B)
        s=affine_model(I"0",sqrt(d),2,N)
        H=(I"4"+I"6"*s^2+I"4"*s^4+s^6)/I"12"
        z=s*H^I"0.5"
        dz=B^3*H^I"-0.5"/I"3"
        jac=proof_float64((b-a)*sqrt(d)/I"4")
    else
        z=((B^4-I"1")/I"12")^I"0.5"
        dz=B^3*z^I"-1"/I"6"
        jac=proof_float64((b-a)*(d-c)/I"4")
    end
    r2=(A^4-I"1")/I"12"
    Ir=proof_float64(sqrt(intersect_interval(U0(interval(inf(a),sup(b))),I"[0,inf]")))
    R=functional_range(r2)
    r=inf(R)>0 && sup(R)<4*inf(R) ? r2^I"0.5" : functional_range_model(Ir,A)
    return (P=P,A=A,B=B,r=r,z=z,r2=r2,z2=(B^4-I"1")/I"12",dz=dz,jac=jac,Ir=Ir)
end

function coefficients_from_jets(P,A,B,r,z)
    r2=(A^4-I"1")/I"12"; z2=(B^4-I"1")/I"12"
    Ar=A^I"-3"; Bz=B^I"-3"
    Ψz=P[(0,0)]+I"6"*z2*Bz*P[(0,1)]
    rΨrz=I"6"*r2*Ar*(P[(1,0)]+I"6"*z2*Bz*P[(1,1)])
    Ψrr=z*(I"36"*r2*A^I"-6"*P[(2,0)]+I"3"*(I"3"-A^4)*A^I"-7"*P[(1,0)])
    Ψzz=z*(I"36"*z2*B^I"-6"*P[(0,2)]+I"9"*(B^4+I"1")*B^I"-7"*P[(0,1)])
    Ψr=I"6"*r*z*Ar*P[(1,0)]
    cr2=I"3"*(A^4-I"1")*A^I"-6"
    cr1=I"3"*(I"5"*A^4+I"3")*A^I"-7"
    cz2=I"3"*(B^4-I"1")*B^I"-6"
    cz1=I"9"*(B^4+I"1")*B^I"-7"
    ΔP=cr2*P[(2,0)]+cr1*P[(1,0)]+cz2*P[(0,2)]+cz1*P[(0,1)]
    ΔPv=cr2*P[(2,1)]+cr1*P[(1,1)]+cz2*P[(0,3)]+
         (-I"6"*B^I"-3"+I"18"*B^I"-7"+cz1)*P[(0,2)]+
         (-I"27"*B^I"-4"-I"63"*B^I"-8")*P[(0,1)]
    return (err=-rΨrz-I"2"*Ψz,ezz=rΨrz+Ψz,a12=(r*(Ψrr-Ψzz)+I"3"*Ψr)/I"2",
            e0=ΔP+I"6"*z2*Bz*ΔPv)
end

function coefficient_models(data,box,N,far)
    C=profile_jets(data,box,N,far)
    E=coefficients_from_jets(C.P,C.A,C.B,C.r,C.z)
    return merge(C,E,(R2=C.r2+C.z2,u=C.A-I"1",v=C.B-I"1",measure=C.jac*C.r2*C.A^3*C.dz/I"6"))
end

# M_i−η_i I. Near r=0 the singular positive diagonal is replaced by a LOWER bound.
# This substitute is used only for positivity; Gram integration requires the full model.
function matrix_field(F,row,ζ=I"0"; positivity=false)
    R=functional_range(F.r2)
    invr2=if inf(R)>0 && sup(R)<4*inf(R)
        F.r2^I"-1"
    else
        positivity || error("subdivide the radial cell for the Gram integral")
        functional_constant(one(F.Ir)/interval(Float64,sup(F.Ir))^2,F.A)
    end
    if row.s==1
        return (F.e0+I"0.035"*invr2-row.η,)
    end
    c=I"0.25"-I"0.100001"
    row.block==:even && (c=c+I"0.235059685902438"-I"0.224")
    a=c+I"3"*(I"1"-I"0.100001")*invr2+F.err-row.η
    b=F.a12
    d=c+F.ezz-row.η-(row.block==:odd ? ζ : I"0")
    return (a,b,d)
end
#### Step potential

# Proposition 4.21(ii). Box boundaries are defined by thin u,v endpoints;
# their physical values are r=sqrt(U₀(u)), z=sqrt(U₀(v)).

function box_partition(grid,K=0)
    b=interval(BigFloat,sup(coordinate(I"200")))
    x=sort(unique(vcat(inf.(filter(t->sup(t)<inf(b),grid)),[inf(b)])))
    while K>0 && length(x)<K+1
        j=argmax(diff(x)); insert!(x,j+1,(x[j]+x[j+1])/2)
    end
    K==0 || length(x)==K+1 || error("more than $K original knot intervals below r=200")
    return interval.(BigFloat,x)
end

# A midpoint is only a proposed new boundary, never a bound on a function.
function bisect_box(box)
    a,b,c,d=box
    if sup(b-a)≥sup(d-c)
        m=interval(BigFloat,mid((a+b)/I"2"))
        return ((a,m,c,d),(m,b,c,d))
    end
    m=interval(BigFloat,mid((c+d)/I"2"))
    return ((a,b,c,m),(a,b,m,d))
end

function e0_lower_bound(data,box,far,N=12,depth=0)
    F=coefficient_models(data,box,N,far)
    q=functional_range(F.e0)
    isguaranteed(q) && isfinite(inf(q)) || error("invalid enclosure of e₀")
    # In the positive exterior, subdivision prevents a spurious negative box reaching 200.
    if inf(q)<0 && sup(q)>0 && inf(U0(box[3]))>1 && depth<4
        B,C=bisect_box(box)
        return min(e0_lower_bound(data,B,far,N,depth+1),e0_lower_bound(data,C,far,N,depth+1))
    end
    return interval(Float64,inf(q))
end

# Two heights: h₂ bounds the outer part, h₁+h₂ the inner part.
# Minimize h₁L₁²+h₂L₂² over the available vertical grid levels.
function two_boxes(lower,V)
    n=[max(I"0",-x) for x in lower]
    last=findlast(x->sup(x)>0,n)
    last===nothing && return (j1=0,j2=0,h1=I"0",h2=I"0",L1=I"0",L2=I"0")
    last<length(n) || error("the enclosure of the negative part reaches z=200; refine the cells")
    L2=interval(Float64,sqrt(U0(V[last+1]))); sup(L2)<200 || error("L₂ must be below 200")
    best=Float64(Inf); result=nothing
    for j in 0:last
        h2=j==last ? I"0" : interval(Float64,nextfloat(maximum(sup.(n[j+1:last]))))
        h1=j==0 ? I"0" : interval(Float64,nextfloat(max(Float64(0),sup(maximum(n[1:j])-h2))))
        L1=j==0 ? I"0" : interval(Float64,sqrt(U0(V[j+1])))
        cost=sup(h1*L1^2+h2*L2^2)
        if cost<best
            best=cost; result=(j1=j,j2=last,h1=h1,h2=h2,L1=L1,L2=L2)
        end
    end
    verify_box_column(lower,result)
    return result
end

function verify_box_column(lower,b)
    0≤b.j1≤b.j2≤length(lower) || error("invalid box levels")
    all(x->isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x)),lower) || error("invalid e₀ lower bounds")
    all(x->isguaranteed(x)&&isfinite(sup(x))&&inf(x)≥0,(b.h1,b.h2,b.L1,b.L2)) || error("invalid box constants")
    sup(b.L1)≤sup(b.L2)<200 || error("invalid physical box levels")
    for j in eachindex(lower)
        h=j≤b.j1 ? b.h1+b.h2 : j≤b.j2 ? b.h2 : I"0"
        inf(lower[j]+h)≥0 || error("box inequality failed in vertical cell $j")
    end
    return true
end

function compute_box_column(data,U,V,i,far)
    lower=[e0_lower_bound(data,(U[i],U[i+1],V[j],V[j+1]),far) for j in 1:length(V)-1]
    return (lower=lower,box=two_boxes(lower,V))
end

function assemble_boxes(folder,U,V)
    columns=map(1:length(U)-1) do i
        c=read_proof(joinpath(folder,"boxes_$(i).jld2"))
        c["i"]==i && isequal_interval.(c["U"],U)==fill(true,length(U)) &&
            isequal_interval.(c["V"],V)==fill(true,length(V)) || error("box column $i has a different grid")
        q=c["box"]
        length(c["lower"])==length(V)-1 || error("box column $i has incomplete vertical coverage")
        verify_box_column(c["lower"],q)
        for (j,L) in ((q.j1,q.L1),(q.j2,q.L2))
            expected=j==0 ? I"0" : interval(Float64,sqrt(U0(V[j+1])))
            isequal_interval(L,expected) || error("a saved box level has changed")
        end
        return q
    end
    r=vcat(sqrt.(U0.(U[1:end-1])),[I"200"])
    B=(r=r,U=U,V=V,columns=columns)
    length(B.columns)==2482 || error("Proposition 4.21 specifies 2482 boxes")
    return B
end

# An interval upper bound also works for cells crossing a jump. Gram cells are
# refined at all jumps, where this routine returns the defining constant.
function zeta_bound(B,box)
    a,b,c,d=box; value=I"0"
    for i in eachindex(B.columns)
        inf(b)>inf(B.U[i]) && sup(a)<sup(B.U[i+1]) || continue
        q=B.columns[i]; h=I"0"
        q.j1>0 && inf(c)<sup(B.V[q.j1+1]) && (h=h+proof_float64(q.h1)*proof_float64(q.L1)^2)
        q.j2>0 && inf(c)<sup(B.V[q.j2+1]) && (h=h+proof_float64(q.h2)*proof_float64(q.L2)^2)
        value=max(value,h)
    end
    return I"4"*value/interval(Float64,π)^2
end
#### Positivity and confinement

# Proposition 4.21(iii),(iv): interval diagonal/determinant tests.

function positive_matrix(M,w=I"0")
    if length(M)==1
        q=functional_range(M[1]+w)
        isguaranteed(q) || error("unguaranteed scalar range")
        return inf(q)≥0
    end
    a,b,c=M; a=a+w; c=c+w
    ranges=(functional_range(a),functional_range(c),functional_range(a*c-b*b))
    all(isguaranteed,ranges) || error("unguaranteed matrix range")
    return all(q->inf(q)≥0,ranges)
end

function verify_positive_box(data,box,far,row,B,w=I"0",depth=0)
    F=coefficient_models(data,box,12,far)
    ζ=row.block==:odd ? zeta_bound(B,box) : I"0"
    M=matrix_field(F,row,ζ;positivity=true)
    positive_matrix(M,w) && return true
    depth<16 || error("positivity not established for $(row.id) on $box")
    C,D=bisect_box(box)
    verify_positive_box(data,C,far,row,B,w,depth+1)
    verify_positive_box(data,D,far,row,B,w,depth+1)
    return true
end

# Refine at spline knots, box jumps, and outward endpoints of physical boundaries.
function proof_grid(grid,lo,hi,extra=())
    a=coordinate(interval(BigFloat,lo)); b=coordinate(interval(BigFloat,hi))
    x=BigFloat[inf(a),sup(a),inf(b),sup(b)]
    append!(x,inf.(filter(t->inf(a)<inf(t)<sup(b),grid)))
    for v in extra
        q=coordinate(interval(BigFloat,v))
        for e in (inf(q),sup(q))
            inf(a)<e<sup(b) && push!(x,e)
        end
    end
    return interval.(BigFloat,sort(unique(x)))
end
#### Far-field inequalities

# Proposition 4.21 (i): the coefficients of the raw potential Ψ₅, on the
# finite computational square and on its infinite exterior. The square still
# contains spline and gluing cells with R≥200; the exterior bound alone does
# not cover those cells.

# If Ψ=zP(x,t,ℓ), then ΔΨ=z𝓛(P,1). The fourth coefficient therefore comes
# from ΔΨ, rather than from the independently stored approximation Ω₅.
function coercivity_series(P)
    x,t,ℓ=variables();y=I"1"-x
    Ar=𝒜r(P);Az=𝒜z(P)
    rz=x*(Ar+y*(𝒜r(Az)-I"2"*Az))
    z=P+y*Az
    O=𝓛(P,1)
    return (err=-rz-I"2"*z,ezz=rz+z,
            A12=(I"4"*Ar+x*(𝒜r(Ar)-I"2"*Ar)-I"3"*Az-y*(𝒜z(Az)-I"2"*Az))/I"2",
            e0=O+y*𝒜z(O))
end

# sup_{R≥R₀} R^shift |F|, with x∈[0,1]. Each radial monomial is
# decreasing on [R₀,∞); the logarithmic factors are retained explicitly.
function farfield_series_bound(F,R₀,shift)
    inf(R₀)>1 || error("the exterior radius must exceed 1")
    all(isguaranteed,coefficients(F)) || error("a far-field coefficient lost its interval guarantee")
    B=I"0"
    for (k,h,j) in indices(space(F))
        c=F[(k,h,j)]
        inf(c)==0 && sup(c)==0 && continue
        h>shift || error("the scaled far-field tail does not decay")
        sup(interval(Float64,j))≤inf(interval(Float64,h-shift)*log(R₀)) || error("a logarithmic tail is not decreasing at the exterior radius")
        B=B+abs(c)*R₀^interval(Float64,shift-h)*log(R₀)^interval(Float64,j)
    end
    return B
end

# This transcription check uses Ψ₋₁=130z/R² and the four exact formulas
# (4.65). A₁₂ is the coefficient after removing sqrt(x(1-x)).
function check_farfield_series()
    x,t,ℓ=variables();y=I"1"-x;σ=I"130"
    F=coercivity_series(σ*t^2*(I"1"+I"0"*x))
    lead=(err=I"2"*σ*t^2*y*(I"4"*y-I"3"),
          ezz=σ*t^2*(-x*x+I"6"*x*y-y*y),
          A12=σ*t^2*(I"8"*x-I"5"),
          e0=-I"6"*σ*t^4*(x-I"3"*y))
    for name in keys(lead)
        all(c->in_interval(0,c),coefficients(getproperty(F,name)-getproperty(lead,name))) || error("the leading far-field formulas disagree")
    end
    return true
end

# The exact finite expansion is used only outside the computational square.
# Its coefficients and differential operators are reused from Asymptotics.jl.
# The factor sqrt(x(1-x)) of a₁₂ is bounded by 1/2.
function exterior_farfield(R₀)
    R₀=interval(Float64,R₀);σ=I"130"
    check_farfield_series()
    x,t,ℓ=variables()
    P=far_field(precision(Float64)).P
    F=coercivity_series(P-σ*t^2)
    B=(err=farfield_series_bound(F.err,R₀,2)/σ,
       ezz=farfield_series_bound(F.ezz,R₀,2)/σ,
       a12=farfield_series_bound(F.A12,R₀,2)/(I"2"*σ),
       e0=farfield_series_bound(F.e0,R₀,4)/σ)
    ok=sup(B.err)≤inf(I"0.05") && sup(B.ezz)≤inf(I"0.05") &&
       sup(B.a12)≤inf(I"0.05") && sup(B.e0)≤1
    return (ok=ok,bounds=B,radius=R₀)
end

# On a spline or gluing cell, compare the full coefficients with their
# leading terms before taking absolute values. Bounds are normalized by σ.
function farfield_box_bounds(F)
    σ=I"130";R²=functional_range(F.R2)
    invR⁶=F.R2^I"-3"
    lead=(err=I"2"*σ*F.z2*(F.z2-I"3"*F.r2)*invR⁶,
          ezz=σ*(-F.r2*F.r2+I"6"*F.r2*F.z2-F.z2*F.z2)*invR⁶,
          a12=-σ*F.r*F.z*(I"5"*F.z2-I"3"*F.r2)*invR⁶,
          e0=-I"6"*σ*(F.r2-I"3"*F.z2)*invR⁶)
    return (err=abs(functional_range(F.err-lead.err))*R²/σ,
            ezz=abs(functional_range(F.ezz-lead.ezz))*R²/σ,
            a12=abs(functional_range(F.a12-lead.a12))*R²/σ,
            e0=abs(functional_range(F.e0-lead.e0))*R²*R²/σ)
end

function check_farfield_box(F)
    sup(functional_range(F.R2))<40000 && return true
    B=farfield_box_bounds(F)
    return sup(B.err)≤inf(I"0.05") && sup(B.ezz)≤inf(I"0.05") &&
           sup(B.a12)≤inf(I"0.05") && sup(B.e0)≤1
end
#### Bounded-domain inequalities

# Pointwise coefficient checks shared by the column drivers.

function verify_farfield_cell(data,box,far,depth=0)
    F=coefficient_models(data,box,12,far)
    sup(functional_range(F.R2))<40000 && return true
    check_farfield_box(F) && return true
    depth<16 || error("far-field inequalities not established on $box")
    C,E=bisect_box(box)
    verify_farfield_cell(data,C,far,depth+1)
    verify_farfield_cell(data,E,far,depth+1)
    return true
end


# Cover the physical rectangle by OUTWARD transformed endpoints. In particular,
# keep the thin slabs between the two rounded endpoints of an irrational cut.
# The topology remains BigFloat; a rounded Float64 physical-range overlap is
# not a valid reason to impose a support inequality on an entire adjacent cell.
function bounded_domain_box(rectangle)
    r0,r1,z0,z1=interval.(BigFloat,rectangle)
    all(isguaranteed,(r0,r1,z0,z1)) || error("unguaranteed bounded-check domain")
    inf(r0)≥0 && inf(z0)≥0 && sup(r0)<inf(r1) && sup(z0)<inf(z1) ||
        error("invalid bounded-check domain")
    a,b,c,d=coordinate.((r0,r1,z0,z1))
    return interval.(BigFloat,(inf(a),sup(b),inf(c),sup(d)))
end

function bounded_domain_intersection(box,domain)
    all(x->isguaranteed(x)&&isthin(x),box) || error("bounded cell endpoints must be thin")
    all(x->isguaranteed(x)&&isthin(x),domain) || error("bounded domain endpoints must be thin")
    a=max(inf(box[1]),inf(domain[1]));b=min(sup(box[2]),sup(domain[2]))
    c=max(inf(box[3]),inf(domain[3]));d=min(sup(box[4]),sup(domain[4]))
    # Checks are made on CLOSED positive-area rectangles. A zero-area contact
    # is already covered by the closed neighboring intersection on the required
    # side of the boundary in the complete bounds grid. Do not construct a
    # zero-width Taylor cell, which would divide by hu=0 or hv=0.
    a<b && c<d || return nothing
    return interval.(BigFloat,(a,b,c,d))
end

function bounded_cell_tasks(inputs,box)
    D=inputs.coercivity
    tasks=Tuple{NamedTuple,Interval,NTuple{4,Interval{BigFloat}}}[]
    function add_task(row,w,rectangle)
        required=bounded_domain_intersection(box,bounded_domain_box(rectangle))
        required===nothing || push!(tasks,(row,w,required))
    end
    # These are the same exterior rectangles as verify_confinement. Their
    # inequalities intentionally apply outside the support rectangles below.
    odd=merge(first(D.rows),(η=I"0",))
    scalar=merge(first(filter(row->row.s==1,D.rows)),(η=I"0",))
    for rectangle in ((0,1,0,200),(42,200,0,200),(1,42,20,200))
        add_task(odd,I"0",rectangle)
    end
    for rectangle in ((0,I"0.2",0,200),(152,200,0,200),(I"0.2",152,35,200))
        add_task(scalar,I"0",rectangle)
    end
    for row in D.rows
        r=D.bases[row.r_basis].nodes;z=D.bases[row.z_basis].nodes
        add_task(row,row.W,(r[1],r[end],max(big(I"0"),z[1]),z[end]))
    end
    return tasks
end

function verify_bounded_cell(inputs,B,box)
    p=inputs.profile;far=inputs.far
    tasks=bounded_cell_tasks(inputs,box)
    isempty(tasks) && return true
    first_box=first(tasks)[3]
    fields=Dict(first_box=>coefficient_models(p,first_box,12,far))
    zetas=Dict{typeof(first_box),Interval{Float64}}()
    for (row,w,required) in tasks
        F=get!(fields,required) do
            coefficient_models(p,required,12,far)
        end
        ζ=row.block==:odd ? get!(() -> zeta_bound(B,required),zetas,required) : I"0"
        M=matrix_field(F,row,ζ;positivity=true)
        positive_matrix(M,w) && continue
        verify_positive_box(p,required,far,row,B,w)
    end
    return true
end
#### Verification grids

# Thin transformed endpoints, refined at every spline knot and physical cut.
function matrix_grid(grid,lo,hi,nodes,boxgrid)
    U=proof_grid(grid,lo,hi,nodes)
    append!(U,filter(t->inf(first(U))<inf(t)<sup(last(U)),boxgrid))
    return interval.(BigFloat,sort(unique(inf.(U))))
end

function bounds_grid(inputs,B)
    r=interval.(BigFloat,[0,1,42,152,200]);push!(r,big(I"0.2"))
    z=interval.(BigFloat,[0,20,35,200])
    for b in values(inputs.coercivity.bases)
        append!(b.radial ? r : z,abs.(b.nodes))
    end
    U=matrix_grid(inputs.profile.U,big(I"0"),big(I"200"),r,B.U)
    V=matrix_grid(inputs.profile.V,big(I"0"),big(I"200"),z,B.V)
    return U,V
end

function check_column_coverage(columns,n)
    counts=zeros(Int,n)
    for group in columns, i in group
        i isa Integer && 1≤i≤n || error("invalid column index")
        counts[i]+=1
    end
    all(==(1),counts) || error("missing or duplicate columns")
    return true
end
