#### Moments of the integration weights

# Response_moments.jl : the same scalar moment integrals as Taylor.jl, contracted before forming a polynomial square.
# If A_ij and B_kl are polynomial coefficients, ∫P_A P_B ρ μ=Σ A_ij (M_ρ B M_μᵀ)_ij,
# (M_ρ)_ik=m_(i+k), (M_μ)_jl=n_(j+l). Coefficient signs and all interval roundoff are retained.

function response_moment_matrix(ρ,n,m)
    length(ρ.m)>n+m || error("not enough moments for the polynomial contraction")
    return [ρ.m[i+k+1] for i in 0:n,k in 0:m]
end

function response_coefficient_matrix(Π)
    n,m=order(space(Π))
    return [Π[(i,j)] for i in 0:n,j in 0:m]
end

function response_contraction(A,B,ρ,μ)
    n1,m1=size(A);n2,m2=size(B)
    Mρ=response_moment_matrix(ρ,n1-1,n2-1)
    Mμ=response_moment_matrix(μ,m1-1,m2-1)
    return sum(A.*(Mρ*B*transpose(Mμ)))
end

function response_unit_moments(d,c)
    return (m=[iseven(k) ? I"2"*one(c)/interval(BigFloat,k+1) : zero(c) for k in 0:d],)
end

function response_integral(F::Model,ρ,μ)
    A=response_coefficient_matrix(F.Π)
    n,m=size(A)
    value=response_contraction(A,A,ρ,μ)
    unitρ=response_unit_moments(2*(n-1),F.Π[(0,0)])
    unitμ=response_unit_moments(2*(m-1),F.Π[(0,0)])
    unit=intersect_interval(response_contraction(A,A,unitρ,unitμ),I"[0,inf]")
    ε=I"2"*F.ϱ*norm(F.Π,1)+F.ϱ*F.ϱ
    δ=ρ.ϱ*μ.Π1+μ.ϱ*ρ.Π1+ρ.ϱ*μ.ϱ
    err=δ*unit+ε*(ρ.m[1]*μ.m[1]+I"4"*δ)
    return intersect_interval(value+I"[-1,1]"*err,I"[0,inf]")
end

function response_pairing(F::Model,G::Model,ρ,μ)
    A=response_coefficient_matrix(F.Π);B=response_coefficient_matrix(G.Π)
    value=response_contraction(A,B,ρ,μ)
    ε=F.ϱ*norm(G.Π,1)+G.ϱ*norm(F.Π,1)+F.ϱ*G.ϱ
    δ=ρ.ϱ*μ.Π1+μ.ϱ*ρ.Π1+ρ.ϱ*μ.ϱ
    # ||Π_F Π_G||₁≤||Π_F||₁||Π_G||₁ avoids constructing the convolution only for its error bound.
    err=I"4"*δ*norm(F.Π,1)*norm(G.Π,1)+ε*(ρ.m[1]*μ.m[1]+I"4"*δ)
    return value+I"[-1,1]"*err
end

#### Profile integrals on a cell and in the exterior

# The shared profile fields and additional Table 1 integrals.
# These routines are reused from the existing Table 2 code.

function profile_fields_on_cell(data,far,C,R,par)
    interior=C.interior&&R.interior;N=interior ? par.N_in : par.N_band
    Ψ=field(piece(data.Ψ,C.B,C.k,R.B,R.k,data.p),C.h,R.h,N)
    Ω=field(piece(data.Ω,C.B,C.k,R.B,R.k,data.p),C.h,R.h,N)
    Ψ̃=field(piece(data.Ψ̃,C.B,C.k,R.B,R.k,data.p),C.h,R.h,N)
    Ω̃=field(piece(data.Ω̃,C.B,C.k,R.B,R.k,data.p),C.h,R.h,N)
    χ=cutoff(C.χ,R.χ,C.h,R.h);XTL=nothing
    if !interior
        X,T,L=cell_variables(C.poly.A,R.poly.B,par.N_band)
        XTL=monomials(X,T,L,far.K,far.H,far.J)
        Ψ=glued_field(Ψ,far_field_on_cell(far.P,XTL,C.poly.A,R.poly.B),χ)
        Ω=glued_field(Ω,far_field_on_cell(far.O,XTL,C.poly.A,R.poly.B),χ)
        Ψ̃=glued_field(Ψ̃,far_field_on_cell(far.P̃,XTL,C.poly.A,R.poly.B),χ)
        Ω̃=glued_field(Ω̃,far_field_on_cell(far.Õ,XTL,C.poly.A,R.poly.B),χ)
    end
    return (Ψ=Ψ,Ω=Ω,Ψ̃=Ψ̃,Ω̃=Ω̃,χ=χ,interior=interior,XTL=XTL,λ̃=data.λ̃)
end

response_chart(M,R)=R.axis ? substitute_axis(M) : M
response_order(M,N)=Model(M.Π,M.ϱ,N)

function response_gradient(G,A,B,odd::Bool)
    r1=I"6"*(A^I"-3")*G.u
    z1=I"6"*(B^I"-3")*G.v
    if odd
        z1=G.f+((B^4-I"1")/I"12")*z1
    end
    return (r1=r1,z1=z1)
end

function profile_extra_cell(C,R,P,par)
    A=response_order(C.poly.A,par.N_ρ);B=response_order(R.poly.B,par.N_ρ)
    N=response_chart(numerator_Ψ(P.Ψ,P.Ω,C.poly,R.poly),R)
    grad=response_gradient(P.Ψ̃,A,B,false)
    gr=response_chart(grad.r1,R);gz=response_chart(grad.z1,R);Ω=response_chart(P.Ω̃.f,R)
    jac=C.hf*R.jac
    nRΨ=jac*response_integral(N,C.ρres,R.μres_odd)
    gΨ̃=jac*(response_integral(gr,C.ρJr,R.μJeven)+response_integral(gz,C.ρJ,R.μJodd))
    RΩ̃=jac*(response_integral(Ω,C.ρJr,R.μJeven)+response_integral(Ω,C.ρJ,R.μJodd))
    return [nRΨ,gΨ̃,RΩ̃]
end

function profile_extra_exterior(far,L)
    g=far.P̃
    return (gΨ̃2_ext=exterior_integral(g.r1,2,0,L)+exterior_integral(g.z1,0,2,L),
            RΩ̃2_ext=exterior_integral(far.Õ.f,2,0,L)+exterior_integral(far.Õ.f,0,2,L))
end

# All quantities on a cell share the same four profile fields.
function profile_cell(C,R,data,far,par)
    P=profile_fields_on_cell(data,far,C,R,par)
    return vcat(cell_bounds(C,R,P,data,par),profile_extra_cell(C,R,P,par),table1_cell(C,R,P,par))
end

#### Profile constants for the response bounds

# Profile_response_bounds.jl : the profile constants used in Lemma 6.2 and the even response projection.
# These are derived from computed integrals, not copied from the certification targets of Table 1.

profile_response_nonnegative(x) = x isa Interval && isguaranteed(x) && isfinite(inf(x)) && isfinite(sup(x)) && inf(x)≥0

# b is the result of the residual assemble(). In addition to its 14 cell quantities, the shared profile
# sweep supplies ||R_Psi||_2², ||grad Psi_tilde5||_2² and ||R Omega_tilde||_2².
# The last two have separate cell and spherical-exterior contributions. The exterior contributions are
# upper majorants only; their lower endpoints must not enter a lower bound on the actual norm.
function profile_response_bounds(b,gextras;complete=false)
    values=(b.wRΨin,b.wRΨband,b.rRΨ̃,b.nΩ̃,b.sΩ,b.sΩfar,b.IoΩ,b.ℛ̃,
            gextras.nRΨ2,gextras.gΨ̃2_cells,gextras.gΨ̃2_ext,gextras.RΩ̃2_cells,gextras.RΩ̃2_ext)
    all(profile_response_nonnegative,values) || error("profile response constants require nonnegative guaranteed finite integrals and bounds")
    RΨZ=sqrt(gextras.nRΨ2+b.wRΨin*b.wRΨin+b.wRΨband*b.wRΨband)
    gΨ̃5=sqrt(gextras.gΨ̃2_cells+I"[0,1]"*gextras.gΨ̃2_ext)
    lower=sqrt(gextras.gΨ̃2_cells)-b.rRΨ̃
    inf(lower)>0 || error("the computed corrected even potential has no positive gradient-norm lower bound")
    gΨ̃_min=interval(BigFloat,inf(lower))                               # an exactly represented downward-rounded lower bound
    gΨ̃=gΨ̃5+b.rRΨ̃                                                    # upper majorant for ||grad Delta^-1 Omega_tilde||_2
    nΩ̃Z=sqrt(b.nΩ̃*b.nΩ̃+gΨ̃*gΨ̃)
    RΩ̃=sqrt(gextras.RΩ̃2_cells+I"[0,1]"*gextras.RΩ̃2_ext)
    sSΩ̃=RΩ̃+I"5"*gΨ̃
    all(profile_response_nonnegative,(RΨZ,gΨ̃_min,gΨ̃,nΩ̃Z,RΩ̃,sSΩ̃)) || error("invalid assembled profile constants")
    return (Cb=big(I"8")/I"100",RΨZ=RΨZ,sΩ=b.sΩ,IoΩ=b.IoΩ,sΩfar=b.sΩfar,rRΨ̃=b.rRΨ̃,
            gΨ̃_min=gΨ̃_min,nΩ̃Z=nΩ̃Z,sSΩ̃=sSΩ̃,ℛ̃=b.ℛ̃,δ=big(I"1")/I"1e6",
            gΨ̃5=gΨ̃5,gΨ̃=gΨ̃,RΩ̃=RΩ̃,certified=complete===true)
end

function assemble_profile_response(S14,gextras,far,data,par;complete=false)
    b=assemble(S14,far,data,par)
    return profile_response_bounds(b,gextras;complete=complete)
end
