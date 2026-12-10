# Asymptotics.jl : the asymptotic solutions and the exterior (Subsections "Arithmetic at infinity" and
# "Computation on an exterior domain").
#
# A far-field expression is a polynomial F(x,t,ℓ) = Σ F_{khj} x^k t^h ℓ^j of (cap:asymptotic-polynomial), stored as
# a Sequence in Taylor(K) ⊗ Taylor(H) ⊗ Taylor(J), with x = r^2/R^2, t = 1/R, ℓ = log R, so that
# r^2 = x R^2, z^2 = (1-x) R^2, and the homogeneous angular factor R^2/R^2 is represented by 1.

# Formal variables use Float64 in the bulk and BigFloat for the fixed coefficient construction.
function variables(endpoint=Float64)
    X = zeros(Interval{endpoint}, Taylor(1) ⊗ Taylor(0) ⊗ Taylor(0)); X[(1,0,0)] = I"1"
    T = zeros(Interval{endpoint}, Taylor(0) ⊗ Taylor(1) ⊗ Taylor(0)); T[(0,1,0)] = I"1"
    ℓ = zeros(Interval{endpoint}, Taylor(0) ⊗ Taylor(0) ⊗ Taylor(1)); ℓ[(0,0,1)] = I"1"
    return X, T, ℓ
end

# 𝒜_r = 2(1-x)∂_x - t∂_t + ∂_ℓ and 𝒜_z = -2x∂_x - t∂_t + ∂_ℓ, (cap:asymptotic-derivatives): (∂_r F)/r = t^2 𝒜_r F, (∂_z F)/z = t^2 𝒜_z F
function 𝒜r(F)
    X, T, ℓ = variables(typeof(inf(coefficients(F)[1])))
    return I"2"*(I"1" - X)*differentiate(F, (1,0,0)) - T*differentiate(F, (0,1,0)) + differentiate(F, (0,0,1))
end
function 𝒜z(F)
    X, T, ℓ = variables(typeof(inf(coefficients(F)[1])))
    return -I"2"*X*differentiate(F, (1,0,0)) - T*differentiate(F, (0,1,0)) + differentiate(F, (0,0,1))
end

# 𝓛_ε F = t^2 ((4-2x) 𝒜_r F + (2x-1+2ε) 𝒜_z F + x 𝒜_r^2 F + (1-x) 𝒜_z^2 F), (cap:asymptotic-laplacian):
# L_0 F = 𝓛_0 F for an even field, L_0(zF)/z = 𝓛_1 F for an odd field zF
function 𝓛(F, ε)
    ε in (0, 1) || error("far-field Laplacian: ε must be 0 or 1")
    X, T, ℓ = variables(typeof(inf(coefficients(F)[1])))
    ArF = 𝒜r(F)
    AzF = 𝒜z(F)
    return T*T*((I"4" - I"2"*X)*ArF + (I"2"*X - I"1" + I"2"*interval(ε))*AzF + X*𝒜r(ArF) + (I"1" - X)*𝒜z(AzF))
end

is_thin(F) = all(inf(c) == sup(c) for c in coefficients(F))
is_zero(F) = all(inf(c) == 0 && sup(c) == 0 for c in coefficients(F))
contains_zero(F) = all(inf(c) ≤ 0 && sup(c) ≥ 0 for c in coefficients(F))

# the far-field polynomial with its bounds rounded outward to the working precision: the numbers built in 1024-bit
# arithmetic keep their precision through every product (IntervalArithmetic rounds at the precision of the operands),
# which would make the arithmetic on the band cells needlessly slow
function working_precision(F)
    all(isguaranteed, coefficients(F)) || error("far field: coefficients are not guaranteed intervals")
    return Sequence(space(F),interval.(Float64,coefficients(F)))
end

# The asymptotic solutions (e:trnl), (e:trnl2) at the constants (constants), (constants2), divided by z for the odd
# fields: P = Ψ_{≥-9}/z, O = Ω_{≥-11}/z, P̃ = Ψ̃_{≥-7}, Õ = Ω̃_{≥-9}, with the formulas (gf2)-(gf29), and the exterior
# residual E_Ω/z of (sec3eq7.6), i.e. the second equation of (gf1) at Ψ = zP, Ω = zO with r∂_r = x 𝒜_r, z∂_z = (1-x) 𝒜_z:
#   E_Ω/z = 𝓛_1 O + (x 𝒜_r O + (1-x) 𝒜_z O + 4 O)/2 + (x 𝒜_r P + 2P)(O + (1-x) 𝒜_z O) - x (P + (1-x) 𝒜_z P) 𝒜_r O.
# The odd fields are built times K = 213050462625, a common multiple of the denominators of their rational
# coefficients as written below (σ_2 = 1440081/5 included), in 1024-bit arithmetic, where every operation below is an exact integer
# operation: the identity 𝓛_1 P = O and the vanishing of the orders t^h, h ≤ 12, of E_Ω/z are then obtained exactly.
# Fixed expressions are constructed at 1024 bits and rounded outward to Float64.
function far_field(prec)
    return setprecision(1024) do
    X, T, ℓ = variables(BigFloat)
    r2 = X; z2 = I"1" - X; R2 = one(X)                     # r^2/R^2, z^2/R^2, R^2/R^2
    σ = big(I"130"); σ₂ = big(I"1440081"); σ₃ = big(I"90012367"); σ₄ = big(I"32103000000")   # σ_2 = σ₂/5
    σ² = σ*σ; σ³ = σ²*σ; σ⁴ = σ³*σ; σ⁵ = σ⁴*σ
    h4 = r2^2 - I"12"*r2*z2 + I"8"*z2^2                             # h_4/R^4, (gf25)
    q4 = I"5"*r2^2 - I"20"*r2*z2 + I"8"*z2^2                 # (5r^4-20r^2z^2+8z^4)/R^4

    # K Ψ_{≥-9}/z: each line is K n/d times a polynomial with integer coefficients, (gf2), (gf6), (gf7), (gf10), (gf13), (gf17), (gf20), (gf23)
    KP = I"213050462625"*σ*T^2 +
         I"71016820875"*T^4*(σ²*(I"3"*r2 - I"7"*z2) - I"18"*σ*R2) +
         I"42610092525"*σ₂*T^5 +
         I"71016820875"*T^6*(σ³*(-I"8"*r2^2 - I"47"*r2*z2 + I"29"*z2^2) - I"108"*σ²*R2*(r2 - z2) + I"36"*σ*R2^2) +
         I"405810405"*T^7*(I"28"*σ*σ₂*ℓ*(I"3"*r2 - I"4"*z2) + I"525"*σ₃*(I"3"*r2 - I"4"*z2) + I"36"*σ*σ₂*R2) +
         I"14203364175"*T^8*(σ⁴*(-I"451"*r2^3 - I"149"*r2^2*z2 + I"2685"*r2*z2^2 - I"537"*z2^3)
                            + I"6"*σ³*R2*(-I"471"*r2^2 + I"1462"*r2*z2 - I"387"*z2^2)
                            + I"36"*σ²*R2^2*(I"27"*r2 - I"41"*z2) + I"360"*σ*R2^3) +
         T^9*(R2^2*(I"3298014720"*σ²*σ₂*ℓ - I"36011097980"*σ²*σ₂ + I"37566448920"*σ*σ₂ + I"61837776000"*σ*σ₃)
              + R2*(I"3"*r2 - I"4"*z2)*(I"2529727200"*σ²*σ₂*ℓ + I"32716436220"*σ²*σ₂ - I"4553508960"*σ*σ₂ + I"47432385000"*σ*σ₃)
              + q4*(I"1748106360"*σ²*σ₂*ℓ^2 + I"29282964480"*σ²*σ₂*ℓ + I"65553988500"*σ*σ₃*ℓ + I"213050462625"*σ₄)) +
         I"27054027"*T^10*(σ⁵*(-I"1413624"*r2^4 + I"5108254"*r2^3*z2 + I"9506631"*r2^2*z2^2 - I"11069496"*r2*z2^3 + I"785751"*z2^4)
                               + I"36"*σ⁴*R2*(-I"202799"*r2^3 + I"1280103"*r2^2*z2 - I"1106397"*r2*z2^2 + I"109201"*z2^3)
                               + I"36"*σ³*R2^2*(I"43578"*r2^2 - I"224719"*r2*z2 + I"117203"*z2^2)
                               + I"151200"*σ²*R2^3*(I"9"*r2 - I"16"*z2) + I"1134000"*σ*R2^4)

    # K Ω_{≥-11}/z, (gf2), (gf4), (gf9), (gf12), (gf15), (gf19), (gf22)
    KO = -I"6"*I"213050462625"*σ*T^4 +
         I"213050462625"*T^6*(I"12"*σ²*(-I"2"*r2 + I"3"*z2) + I"24"*σ*R2) +
         I"213050462625"*T^8*(I"2"*σ³*(-I"39"*r2^2 + I"190"*r2*z2 - I"111"*z2^2) + I"72"*σ²*R2*(I"3"*r2 - I"5"*z2) + I"72"*σ*R2^2) +
         I"102264222060"*σ*σ₂*T^9*(-r2 + I"6"*z2) +
         I"213050462625"*T^10*(I"8"*σ⁴*(-I"30"*r2^3 + I"282"*r2^2*z2 - I"531"*r2*z2^2 + I"179"*z2^3)
                          + I"16"*σ³*R2*(I"78"*r2^2 - I"403"*r2*z2 + I"215"*z2^2)
                          + I"96"*σ²*R2^2*(I"6"*r2 - I"11"*z2) + I"576"*σ*R2^3) +
         T^11*(I"19478899440"*σ²*σ₂*ℓ*(I"3"*r2^2 + I"56"*r2*z2 - I"24"*z2^2)
               + I"365229364500"*σ*σ₃*(I"3"*r2^2 + I"56"*r2*z2 - I"24"*z2^2)
               - I"4174049880"*σ²*σ₂*(I"279"*r2^2 - I"1001"*r2*z2 + I"1702"*z2^2)
               + I"350620189920"*σ*σ₂*R2*(I"3"*r2 + I"5"*z2)) +
         I"42610092525"*T^12*(I"2"*σ⁵*(-I"1938"*r2^4 + I"24458"*r2^3*z2 - I"99933"*r2^2*z2^2 + I"104448"*r2*z2^3 - I"23623"*z2^4)
                            + I"8"*σ⁴*R2*(I"3403"*r2^3 - I"39831"*r2^2*z2 + I"62949"*r2*z2^2 - I"17177"*z2^3)
                            + I"24"*σ³*R2^2*(I"293"*r2^2 - I"2764"*r2*z2 + I"2083"*z2^2)
                            + I"28800"*σ²*R2^3*(r2 - I"2"*z2) + I"36000"*σ*R2^4)

    is_thin(KP) && is_thin(KO) || error("far field: the arithmetic is not exact")
    is_zero(𝓛(KP, 1) - KO) || error("far field: 𝓛_1 P ≠ O")

    # 2K² E_Ω/z, exact; the orders t^h, h ≤ 12, vanish identically
    ArP = 𝒜r(KP); AzP = 𝒜z(KP); ArO = 𝒜r(KO); AzO = 𝒜z(KO)
    E = I"213050462625"*(I"2"*𝓛(KO, 1) + X*ArO + z2*AzO + I"4"*KO) + I"2"*(X*ArP + I"2"*KP)*(KO + z2*AzO) - I"2"*X*(KP + z2*AzP)*ArO
    is_thin(E) || error("far field: the arithmetic of the exterior residual is not exact")
    for (k,h,j) in indices(space(E))
        if h ≤ 12 && !(inf(E[(k,h,j)]) == 0 && sup(E[(k,h,j)]) == 0)
            error("far field: the exterior residual has a term of order t^$h")
        end
    end

    # Complete the even fields at the fixed constants before the outward Float64 conversion.
    X, T, ℓ = variables(BigFloat)
    r2 = X; z2 = I"1" - X
    σ = big(I"130"); h4 = r2^2 - I"12"*r2*z2 + I"8"*z2^2
    τ₂ = big(I"22794186")/big(I"100000"); τ₃ = -big(I"15237197")/big(I"100"); λ̃ₐ = big(I"235059686")/big(I"1000000000")
    P̃ = τ₂*T^5*(I"4"*z2 - r2) - σ*τ₂/(λ̃ₐ + I"3")*T^7*(big(I"4")/big(I"49")*(I"17"*r2^2 - I"15"*r2*z2 - I"32"*z2^2) + big(I"90")/big(I"77")*ℓ*h4) + τ₃*T^7*h4
    Õ = -I"18"*σ*τ₂/(λ̃ₐ + I"3")*T^9*(r2^2 + I"8"*r2*z2 - I"8"*z2^2)
    contains_zero(𝓛(P̃, 0) - Õ) || error("far field: 𝓛_0 P̃ ≠ Õ")
    return (P = working_precision(KP/big(I"213050462625")), O = working_precision(KO/big(I"213050462625")), P̃ = working_precision(P̃), Õ = working_precision(Õ),
            EΩ = working_precision(E/(big(I"2")*I"213050462625"*I"213050462625")))
    end
end

# E_Ω̃ of (sec3eq7.6) in the exterior: the second equation of (gf24) at the eigenvalue λ̃, with Ψ = zP, Ω = zO, Ψ̃ = P̃, Ω̃ = Õ,
#   E_Ω̃ = 𝓛_0 Õ + (x 𝒜_r Õ + (1-x) 𝒜_z Õ + (3-2λ̃) Õ)/2 - x (P + (1-x) 𝒜_z P) 𝒜_r Õ + (1-x)(x 𝒜_r P + 2P) 𝒜_z Õ
#         - x(1-x) 𝒜_z P̃ 𝒜_r O + (x 𝒜_r P̃ + 2P̃)(O + (1-x) 𝒜_z O)
function exterior_residual_even(far, λ̃)
    X, T, ℓ = variables()
    z2 = I"1" - X
    P = far.P; O = far.O; P̃ = far.P̃; Õ = far.Õ
    return 𝓛(Õ, 0) + I"0.5"*(X*𝒜r(Õ) + z2*𝒜z(Õ) + (I"3" - I"2"*λ̃)*Õ) - X*(P + z2*𝒜z(P))*𝒜r(Õ) + z2*(X*𝒜r(P) + I"2"*P)*𝒜z(Õ) - X*z2*𝒜z(P̃)*𝒜r(O) + (X*𝒜r(P̃) + I"2"*P̃)*(O + z2*𝒜z(O))
end

# the far-field polynomials of F, (∂_r F)/r = t^2 𝒜_r F, (∂_r/r)^2 F = t^4 (𝒜_r^2 F - 2 𝒜_r F), and the same in z
# (Proposition p:ops), used by far_field_on_cell in the gluing region
function far_field_derivatives(F)
    F=working_precision(F)
    X, T, ℓ = variables()
    Ar = 𝒜r(F)
    Az = 𝒜z(F)
    return (f = F, r1 = T*T*Ar, r2 = T^4*(𝒜r(Ar) - I"2"*Ar), z1 = T*T*Az, z2 = T^4*(𝒜z(Az) - I"2"*Az))
end

# ---------------------------------------------------------------------------------------------------------------
# The exterior integrals and suprema in Float64 interval arithmetic

# rigorous conversion of a far-field polynomial to Float64 intervals
float64(F::Sequence) = Sequence(space(F), interval.(Float64, coefficients(F)))

# 𝒜_{m,n} = ∫_0^{π/2} sin^m θ cos^n θ dθ by the recursions following (X:quadform)
function 𝒜(m::Integer, n::Integer)
    m ≥ 0 && n ≥ 0 || error("angular moment: m and n must be nonnegative")
    if m ≥ 2
        return interval(Float64, m-1)/interval(Float64, m+n)*𝒜(m-2, n)
    elseif n ≥ 2
        return interval(Float64, n-1)/interval(Float64, m+n)*𝒜(m, n-2)
    elseif m == 1 && n == 1
        return I"0.5"
    elseif m == 0 && n == 0
        return interval(Float64, π)/I"2"
    else
        return I"1"
    end
end

# ℬ_{q,j}(L) = ∫_L^∞ R^q (log R)^j dR for q < -1, (cap:exterior-moments)
function ℬ(q::Integer, j::Integer, L)
    L = interval(Float64, L)
    q < -1 && j ≥ 0 && inf(L) > 0 || error("radial moment: q < -1, j ≥ 0 and L > 0 are required")
    S = I"0"
    for i = 0:j
        factor = factorial(big(j))÷factorial(big(j-i))                   # exact integer, avoiding machine-integer overflow
        S = S + interval(Float64, factor)*log(L)^interval(Float64, j-i)/interval(Float64, -q-1)^interval(Float64, i)
    end
    return L^interval(Float64, q+1)/interval(Float64, -q-1)*S
end

# 4π² ∫∫_{r,z>0, R≥L} r^{3+a} z^b F^2 dr dz for a far-field polynomial F, Proposition p:gram; the coefficients of F^2
# keep their signs, and every retained term is checked to be integrable
function exterior_integral(F, a::Integer, b::Integer, L)
    F=working_precision(F); L=interval(Float64,L)
    a ≥ 0 && b ≥ 0 && inf(L) > 0 || error("exterior integral: a, b ≥ 0 and L > 0 are required")
    F2 = F^2
    I = I"0"
    for (k,h,j) in indices(space(F2))
        c = F2[(k,h,j)]
        if !(inf(c) == 0 && sup(c) == 0)
            h > 5 + a + b || error("exterior integral: the term of order t^$h is not integrable")
            I = I + c*𝒜(2*k+3+a, b)*ℬ(4+a+b-h, j, L)
        end
    end
    return I"4"*interval(Float64, π)*interval(Float64, π)*I
end

# sup_{R≥L} |r z^b F| ≤ Σ |F_{khj}| max_θ(sin^{2k+1}θ cos^b θ) L^{1+b-h} (log L)^j, (cap:exterior-supremum), L > 1
function exterior_sup(F, b::Integer, L)
    F=working_precision(F)
    L = interval(Float64, L)
    b ≥ 0 || error("exterior supremum: b must be nonnegative")
    inf(L) > 1 || error("exterior supremum: L must be larger than 1")
    S = I"0"
    for (k,h,j) in indices(space(F))
        c = F[(k,h,j)]
        if !(inf(c) == 0 && sup(c) == 0)
            (1+b-h ≤ 0 && sup(interval(Float64, 1+b-h)*log(L) + interval(Float64, j)) ≤ 0) || error("exterior supremum: the term of order t^$h (log R)^$j is not decreasing")
            m = 2*k+1
            θ = (b == 0) ? I"1" : (interval(Float64, m)/interval(Float64, m+b))^(interval(Float64, m)/I"2")*(interval(Float64, b)/interval(Float64, m+b))^(interval(Float64, b)/I"2")
            S = S + abs(c)*θ*L^interval(Float64, 1+b-h)*log(L)^interval(Float64, j)
        end
    end
    return S
end

# the far field for the computation: the four fields with their derivative forms, the exterior residuals E_Ω/z and
# E_Ω̃ at the eigenvalue λ̃, and the maximal orders (K,H,J) in (x,t,ℓ) of all the expressions
function far_field_data(prec, λ̃)
    far = far_field(prec)
    EΩ̃ = exterior_residual_even(far, λ̃)
    P = far_field_derivatives(far.P); O = far_field_derivatives(far.O); P̃ = far_field_derivatives(far.P̃); Õ = far_field_derivatives(far.Õ)
    K = 0; H = 0; J = 0
    for F in (P, O, P̃, Õ), G in F
        K = max(K, order(space(G))[1]); H = max(H, order(space(G))[2]); J = max(J, order(space(G))[3])
    end
    return (P = P, O = O, P̃ = P̃, Õ = Õ, K = K, H = H, J = J, EΩ = far.EΩ, EΩ̃ = EΩ̃)
end
#### Local profile estimates

# Norms.jl : the cell integrals, the coefficient bounds and the assembly of Table certi1 and of (res:main-bound),
# (res:even-total) (Section "Evaluation of the residual norms").
#
# On a cell C = [u_i,u_{i+1}] × [v_j,v_{j+1}] the measure (X:measure) and the factors z^2 (odd fields), r^2 give
#   z^2 J du dv = (π²/9) U_0(u) A^3 B^3 U_0(v)^{1/2} du dv,      J du dv = (π²/9) U_0(u) A^3 B^3 U_0(v)^{-1/2} du dv,
# and a residual E = A^{-7} B^{-7} N brings the factor A^{-14} B^{-14}. All the densities are products ρ(x) μ(y) of
# one-dimensional models (prepared by density()), and the cell integral of N^2 ρ μ is computed by cell_integral.


# everything that depends only on the u-cell [U_i,U_{i+1}]: the local basis, the cell polynomials, the cut-off, the
# u-densities (π²/9) U_0 A^3, (π²/9) U_0^2 A^3, (π²/9) U_0 A^{-11}, (π²/9) U_0^2 A^{-11}, and the bounds on r = U_0(u)^{1/2}
function column_data(i, data, par)
    a = data.U[i]; b = data.U[i+1]                                     # thin 128-bit intervals
    af = a; bf = b                                                   # retain the 128-bit endpoints
    A = zeros(Interval{Float64}, Taylor(1) ⊗ Taylor(0))
    A[(0,0)] = I"1" + (af + bf)/I"2"
    A[(1,0)] = (bf - af)/I"2"
    A = Model(A, par.N_ρ)
    U0u = (A^4 - I"1")/I"12"
    ρJ = RESPONSE_UNIT_PI64*RESPONSE_UNIT_PI64/I"9"*U0u*A^3
    ρres = RESPONSE_UNIT_PI64*RESPONSE_UNIT_PI64/I"9"*U0u*A^I"-11"
    return (a = a, b = b, h = interval(Float64,(b - a)/I"2"), hf = interval(Float64,(bf - af)/I"2"),
            k = knot_interval(data.tu, a), B = local_basis(data.tu, data.p, knot_interval(data.tu, a), a, b),
            poly = cell_polynomials_u(a, b, par.N_in), χ = cutoff_u(a, b, data.L, data.d, par.N_in), interior = sup(b) ≤ data.L - data.d,
            ρJ = density(ρJ, par.dmom), ρJr = density(U0u*ρJ, par.dmom), ρres = density(ρres, par.dmom), ρresr = density(U0u*ρres, par.dmom),
            U0a = interval(Float64,U0(af)), U0b = interval(Float64,U0(bf)), r = interval(Float64,sqrt(U0(bf))))
end

# everything that depends only on the v-cell [V_j,V_{j+1}]: as above, with the v-densities B^3 U_0(v)^{±1/2} and
# B^{-11} U_0(v)^{±1/2}, the model of z = U_0(v)^{1/2} for the suprema, and the Jacobian of the variable of integration.
# On the cell touching the axis, V_j = 0, the chart (cap:axis-chart) v = s^2, s = (√e/2)(1+σ), is used: the densities
# (cap:axis-density) are 2 s^2 B^3 H^{1/2}, 2 B^3 H^{-1/2}, 2 s^2 B^{-11} H^{1/2}, 2 B^{-11} H^{-1/2} with B = 1+s^2,
# H = (4+6s^2+4s^4+s^6)/12, the model of z is s H^{1/2}, and the Jacobian is √e/2.
function row_data(j, data, par)
    c = data.V[j]; e = data.V[j+1]                                     # thin 128-bit intervals
    cf = c; ef = e                                                   # retain the 128-bit endpoints
    axis = (sup(c) == 0)
    if axis
        s = zeros(Interval{Float64}, Taylor(0) ⊗ Taylor(1))
        s[(0,0)] = sqrt(ef)/I"2"
        s[(0,1)] = sqrt(ef)/I"2"
        s = Model(s, par.N_ρ)
        s2 = s*s
        B = I"1" + s2
        H = (I"4" + I"6"*s2 + I"4"*s2*s2 + s2*s2*s2)/I"12"
        μJodd = I"2"*s2*B^3*H^I"0.5"
        μJeven = I"2"*B^3*H^I"-0.5"
        μres_odd = I"2"*s2*B^I"-11"*H^I"0.5"
        μres_even = I"2"*B^I"-11"*H^I"-0.5"
        z = s*H^I"0.5"
        jac = interval(Float64,sqrt(ef)/I"2")
        dmom = 2*par.dmom
    else
        B = zeros(Interval{Float64}, Taylor(0) ⊗ Taylor(1))
        B[(0,0)] = I"1" + (cf + ef)/I"2"
        B[(0,1)] = (ef - cf)/I"2"
        B = Model(B, par.N_ρ)
        U0v = (B^4 - I"1")/I"12"
        μJodd = B^3*U0v^I"0.5"
        μJeven = B^3*U0v^I"-0.5"
        μres_odd = B^I"-11"*U0v^I"0.5"
        μres_even = B^I"-11"*U0v^I"-0.5"
        z = U0v^I"0.5"
        jac = interval(Float64,(ef - cf)/I"2")
        dmom = par.dmom
    end
    return (c = c, e = e, h = interval(Float64,(e - c)/I"2"), jac = jac, axis = axis,
            k = knot_interval(data.tv, c), B = local_basis(data.tv, data.p, knot_interval(data.tv, c), c, e),
            poly = cell_polynomials_v(c, e, par.N_in), χ = cutoff_v(c, e, data.L, data.d, par.N_in), interior = sup(e) ≤ data.L - data.d,
            μJodd = density(μJodd, dmom), μJeven = density(μJeven, dmom), μres_odd = density(μres_odd, dmom), μres_even = density(μres_even, dmom),
            z = Model(z.Π, z.ϱ, par.N_in), U0c = interval(Float64,U0(cf)), U0e = interval(Float64,U0(ef)), zsup = interval(Float64,sqrt(U0(ef))))
end

# Φ(R)^2 of (res:Phi), R < R_1
function Φ2(R, R1)
    R = interval(Float64, R); R1 = interval(Float64, R1)
    0 ≤ inf(R) && sup(R) < inf(R1) || error("Φ requires 0 ≤ R < R1")
    S = I"0"
    for j = 0:4
        S = S + interval(Float64, binomial(4,j))*R^interval(4-j)/(interval(Float64, 7-j)*(R1 - R)^interval(7-j))
    end
    return I"3"/(I"8"*RESPONSE_UNIT_PI64*RESPONSE_UNIT_PI64)*S
end

# The quantities of the cell (i,j) (Subsections "Computation on a bounded domain" and "The coefficient bounds"):
#   [1] w̄_C ∫_C E_Ω^2 z^2 J        [2] w̄_C ∫_C E_Ψ^2 z^2 J (cell in S_{84})      [3] ∫_C E_Ψ^2 z^2 J (cell in S_band)
#   [4] w̄_C ∫_C E_Ψ^2 z^2 J (cell in S_band)        [5] ∫_C r^2 E_Ω̃^2 J        [6] ∫_C r^2 E_Ψ̃^2 J
#   [7] ∫_C Ω̃^2 J        [8] ∫_C r^2 Ω̃^2 J        [9], [10] the cell terms of I_o(Ω*,R_0)^2 and I_o(Ω̃*,R_0)^2, (cap:coefficient-integrals)
#   [11] ‖rΩ*‖_{L^∞(C)}        [12] ‖rΩ̃*‖_{L^∞(C)}, (cap:cell-supremum)        [13], [14] the same when C meets {R ≥ R_0},
# where w̄_C = w(r_+,z_+) is the value of the Hardy weight (res:w) at the upper corner of the cell.
function cell_bounds(i, j, data, far, col, row, par)
    precision(BigFloat) == par.input_prec || error("cell ($i,$j): the working precision is not $(par.prec) bits")
    C = col[i]; R = row[j]
    interior = C.interior && R.interior
    N = interior ? par.N_in : par.N_band
    Ψ = field(piece(data.Ψ, C.B, C.k, R.B, R.k, data.p), C.h, R.h, N)
    Ω = field(piece(data.Ω, C.B, C.k, R.B, R.k, data.p), C.h, R.h, N)
    Ψ̃ = field(piece(data.Ψ̃, C.B, C.k, R.B, R.k, data.p), C.h, R.h, N)
    Ω̃ = field(piece(data.Ω̃, C.B, C.k, R.B, R.k, data.p), C.h, R.h, N)
    if !interior                                                   # the glued fields (X:glue)
        X, T, L = cell_variables(C.poly.A, R.poly.B, par.N_band)
        XTL = monomials(X, T, L, far.K, far.H, far.J)
        χ = cutoff(C.χ, R.χ, C.h, R.h)
        Ψ = glued_field(Ψ, far_field_on_cell(far.P, XTL, C.poly.A, R.poly.B), χ)
        Ω = glued_field(Ω, far_field_on_cell(far.O, XTL, C.poly.A, R.poly.B), χ)
        Ψ̃ = glued_field(Ψ̃, far_field_on_cell(far.P̃, XTL, C.poly.A, R.poly.B), χ)
        Ω̃ = glued_field(Ω̃, far_field_on_cell(far.Õ, XTL, C.poly.A, R.poly.B), χ)
    end
    a = C.poly; b = R.poly
    NΨ = numerator_Ψ(Ψ, Ω, a, b)
    NΩ = numerator_Ω(Ψ, Ω, a, b)
    NΨ̃ = numerator_Ψ̃(Ψ̃, Ω̃, a, b)
    NΩ̃ = numerator_Ω̃(Ψ, Ω, Ψ̃, Ω̃, data.λ̃, a, b)
    Ωf = Ω.f
    Ω̃f = Ω̃.f
    if R.axis                                                      # the chart (cap:axis-chart), in the working precision
        NΨ = substitute_axis(NΨ); NΩ = substitute_axis(NΩ); NΨ̃ = substitute_axis(NΨ̃); NΩ̃ = substitute_axis(NΩ̃)
        Ωf = substitute_axis(Ωf); Ω̃f = substitute_axis(Ω̃f)
    end
    # Squares, densities and moments use native Float64 intervals.
    jac = C.hf*R.jac
    # the Hardy weight (res:w) at the upper corner, with k(z)^2 = z(1+z)^2(2+z)/6 of (res:k)
    r2 = C.U0b
    z = R.zsup
    k2 = z*(I"1" + z)*(I"1" + z)*(I"2" + z)/I"6"
    w̄ = r2*k2/(r2 + k2)
    # the cell integrals
    IΩ = jac*cell_integral(NΩ, C.ρres, R.μres_odd)
    IΨ = jac*cell_integral(NΨ, C.ρres, R.μres_odd)
    IΩ̃ = jac*cell_integral(NΩ̃, C.ρresr, R.μres_even)
    IΨ̃ = jac*cell_integral(NΨ̃, C.ρresr, R.μres_even)
    nΩ̃ = jac*cell_integral(Ω̃f, C.ρJ, R.μJeven)
    rΩ̃ = jac*cell_integral(Ω̃f, C.ρJr, R.μJeven)
    nΩ = jac*cell_integral(Ωf, C.ρJ, R.μJodd)
    # the coefficient integrals (cap:coefficient-integrals) on the cells meeting B_{R_0}, R_1 = r_* = U_0(L-d)^{1/2}
    Rm = sqrt(C.U0a + R.U0c)
    Rp = sqrt(C.U0b + R.U0e)
    IoΩ = I"0"; IoΩ̃ = I"0"
    if inf(Rm) < par.R0
        par.R0 < inf(data.r★) || error("R_0 must be smaller than r_* = U_0(L-d)^{1/2}, (res:Phi)")
        Φ² = Φ2(min(interval(par.R0), Rp), data.r★)
        IoΩ = Φ²*(C.r + I"2"*z)*(C.r + I"2"*z)*nΩ
        IoΩ̃ = Φ²*(C.r + I"2"*z)*(C.r + I"2"*z)*nΩ̃
    end
    # the suprema (cap:cell-supremum)
    sΩ = C.r*sup_bound(R.z*Ωf)
    sΩ̃ = C.r*sup_bound(Ω̃f)
    distant = sup(Rp) ≥ par.R0
    o = I"0"
    return [w̄*IΩ, interior ? w̄*IΨ : o, interior ? o : IΨ, interior ? o : w̄*IΨ, IΩ̃, IΨ̃, nΩ̃, rΩ̃, IoΩ, IoΩ̃, sΩ, sΩ̃, distant ? sΩ : o, distant ? sΩ̃ : o]
end

# The bounds of Table certi1 and of Lemma res:bounds-lemma from the cell quantities S (14 × number of columns) and
# the exterior contributions of Subsection "Computation on an exterior domain", (cap:exterior-norms), with L_e = U_0(L)^{1/2}
function assemble(S, far, data, par)
    size(S) == (14, length(data.U)-1) || error("the cell array has the wrong dimensions")
    all(x -> isguaranteed(x) && isfinite(inf(x)) && isfinite(sup(x)) && inf(x) ≥ 0, S) || error("the cell quantities are not nonnegative guaranteed finite intervals")
    L = sqrt(U0(interval(Float64, data.L)))
    Σ = [sum(S[k,:]) for k = 1:10]
    EΩ = far.EΩ; EΩ̃ = far.EΩ̃; O = far.O.f; Õ = far.Õ.f
    wRΩ = sqrt(Σ[1] + exterior_integral(EΩ, 2, 2, L))             # ‖√w ℛ_Ω‖, w ≤ r^2 and E_Ω = z (E_Ω/z) in S_ext
    wRΨin = sqrt(Σ[2])                                             # ‖√w ℛ_Ψ^in‖
    RΨband = sqrt(Σ[3])                                            # ‖ℛ_Ψ^band‖
    wRΨband = sqrt(Σ[4])                                           # ‖√w ℛ_Ψ^band‖
    rRΩ̃ = sqrt(Σ[5] + exterior_integral(EΩ̃, 2, 0, L))             # ‖r ℛ_Ω̃‖
    rRΨ̃ = sqrt(Σ[6])                                               # ‖r ℛ_Ψ̃‖
    eN = exterior_integral(Õ, 0, 0, L); eR = exterior_integral(Õ, 2, 0, L)   # on {R ≥ L_e} ⊇ S_ext: upper bounds only
    nΩ̃ = interval(inf(sqrt(Σ[7])), sup(sqrt(Σ[7] + eN)))           # ‖Ω̃*‖, the lower endpoint from the cells alone
    rΩ̃ = interval(inf(sqrt(Σ[8])), sup(sqrt(Σ[8] + eR)))           # ‖r Ω̃*‖
    IoΩ = sqrt(Σ[9]); IoΩ̃ = sqrt(Σ[10])                            # I_o(Ω*,R_0), I_o(Ω̃*,R_0)
    sΩ = max(maximum(S[11,:]), exterior_sup(O, 1, L))              # ‖rΩ*‖_∞
    sΩ̃ = max(maximum(S[12,:]), exterior_sup(Õ, 0, L))              # ‖rΩ̃*‖_∞
    sΩfar = max(maximum(S[13,:]), exterior_sup(O, 1, L))           # ‖rΩ*‖_{L^∞(ᶜB_{R_0})}
    sΩ̃far = max(maximum(S[14,:]), exterior_sup(Õ, 0, L))           # ‖rΩ̃*‖_{L^∞(ᶜB_{R_0})}
    # (res:main-bound) and (res:even-total)
    ℛ = wRΩ + sΩ*wRΨin + sqrt(IoΩ*IoΩ*RΨband*RΨband + sΩfar*sΩfar*wRΨband*wRΨband)
    ℛ̃ = rRΩ̃ + sΩ*rRΨ̃ + sΩ̃*wRΨin + sqrt(IoΩ̃*IoΩ̃*RΨband*RΨband + sΩ̃far*sΩ̃far*wRΨband*wRΨband)
    display("‖√w ℛ_Ω‖, ‖√w ℛ_Ψ^in‖, ‖ℛ_Ψ^band‖, ‖√w ℛ_Ψ^band‖")
    display([wRΩ, wRΨin, RΨband, wRΨband])
    display("‖r ℛ_Ω̃‖, ‖r ℛ_Ψ̃‖")
    display([rRΩ̃, rRΨ̃])
    display("‖Ω̃*‖_{L^2}, ‖r Ω̃*‖_{L^2}")
    display([nΩ̃, rΩ̃])
    display("‖rΩ*‖_∞, ‖rΩ*‖_{L^∞(ᶜB_{R_0})}, I_o(Ω*,R_0)")
    display([sΩ, sΩfar, IoΩ])
    display("‖rΩ̃*‖_∞, ‖rΩ̃*‖_{L^∞(ᶜB_{R_0})}, I_o(Ω̃*,R_0)")
    display([sΩ̃, sΩ̃far, IoΩ̃])
    display("‖ℛ‖_{Z'} ≤ ")
    display(sup(ℛ))
    display("‖ℛ̃‖_{Z'} ≤ ")
    display(sup(ℛ̃))
    all(x -> isguaranteed(x) && isfinite(inf(x)) && isfinite(sup(x)), [wRΩ, wRΨin, RΨband, wRΨband, rRΩ̃, rRΨ̃, ℛ, ℛ̃, eN, eR, nΩ̃, rΩ̃, sΩ, sΩ̃, sΩfar, sΩ̃far, IoΩ, IoΩ̃]) || error("the bounds are not guaranteed finite intervals")
    return (wRΩ = wRΩ, wRΨin = wRΨin, RΨband = RΨband, wRΨband = wRΨband, rRΩ̃ = rRΩ̃, rRΨ̃ = rRΨ̃, nΩ̃ = nΩ̃, rΩ̃ = rΩ̃,
            sΩ = sΩ, sΩ̃ = sΩ̃, sΩfar = sΩfar, sΩ̃far = sΩ̃far, IoΩ = IoΩ, IoΩ̃ = IoΩ̃, ℛ = ℛ, ℛ̃ = ℛ̃)
end

# Check each target of Table certi1 as well as (res:final). An interval around an upper majorant is used
# only through its upper endpoint. The lower endpoint is meaningful only for the normalization.
function verify_bounds(b)
    targets = (wRΩ = I"4.3e-12", wRΨin = I"6.8e-14", RΨband = I"5.6e-13", wRΨband = I"1.25e-9",
               rRΩ̃ = I"1.25e-12", rRΨ̃ = I"1.6e-14", sΩ = I"13", sΩ̃ = I"0.025",
               sΩfar = I"5e-4", sΩ̃far = I"1e-18", IoΩ = I"0.38", IoΩ̃ = I"3.2e-5",
               ℛ = I"5.85e-12", ℛ̃ = I"1.46e-12")
    for name in keys(targets)
        x = getproperty(b, name)
        isguaranteed(x) && isfinite(sup(x)) && sup(x) ≤ inf(getproperty(targets, name)) || error("the target $name is not certified: $x")
    end
    isguaranteed(b.nΩ̃) && inf(b.nΩ̃) ≥ inf(I"1") && sup(b.nΩ̃) ≤ inf(I"1.01") || error("the normalization is not certified in [1,1.01]")
    display("All residual and coefficient targets of Table certi1 and (res:final) are certified.")
    return true
end
#### Profile constants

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
    gΨ̃_min=interval(Float64,inf(lower))                               # an exactly represented downward-rounded lower bound
    gΨ̃=gΨ̃5+b.rRΨ̃                                                    # upper majorant for ||grad Delta^-1 Omega_tilde||_2
    nΩ̃Z=sqrt(b.nΩ̃*b.nΩ̃+gΨ̃*gΨ̃)
    RΩ̃=sqrt(gextras.RΩ̃2_cells+I"[0,1]"*gextras.RΩ̃2_ext)
    sSΩ̃=RΩ̃+I"5"*gΨ̃
    all(profile_response_nonnegative,(RΨZ,gΨ̃_min,gΨ̃,nΩ̃Z,RΩ̃,sSΩ̃)) || error("invalid assembled profile constants")
    return (Cb=I"8"/I"100",RΨZ=RΨZ,sΩ=b.sΩ,IoΩ=b.IoΩ,sΩfar=b.sΩfar,rRΨ̃=b.rRΨ̃,
            gΨ̃_min=gΨ̃_min,nΩ̃Z=nΩ̃Z,sSΩ̃=sSΩ̃,ℛ̃=b.ℛ̃,δ=I"1"/I"1e6",
            gΨ̃5=gΨ̃5,gΨ̃=gΨ̃,RΩ̃=RΩ̃,certified=complete===true)
end

function assemble_profile_response(S14,gextras,far,data,par;complete=false)
    b=assemble(S14,far,data,par)
    return profile_response_bounds(b,gextras;complete=complete)
end
#### Response bounds and integrals

# Response_norms.jl : scalar cell quantities for (6.19), (6.21), (6.22), using the residual integration code.

# Cache the four profile fields once for all responses on a cell. Derivatives are always in u,v.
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

# Signed pairing: no truncation of the polynomial product and no positivity intersection.
# |f g−Π_f Π_g|≤ε_Q; |ρ μ−Π_ρ Π_μ|≤δ; ∫|Π_f Π_g|≤4|Π_f Π_g|_1.
function cell_pairing(F::Model,G::Model,ρ,μ)
    Π=F.Π*G.Π
    n1,n2=order(space(Π))
    length(ρ.m)>n1 && length(μ.m)>n2 || error("not enough moments for the signed pairing")
    value=I"0"
    for (i,j) in indices(space(Π))
        value=value+Π[(i,j)]*ρ.m[i+1]*μ.m[j+1]
    end
    ε=F.ϱ*norm(G.Π,1)+G.ϱ*norm(F.Π,1)+F.ϱ*G.ϱ
    δ=ρ.ϱ*μ.Π1+μ.ϱ*ρ.Π1+ρ.ϱ*μ.ϱ
    err=I"4"*δ*norm(Π,1)+ε*(ρ.m[1]*μ.m[1]+I"4"*δ)
    return value+I"[-1,1]"*err
end

response_chart(M,R)=R.axis ? substitute_axis(M) : M
response_order(M,N)=Model(M.Π,M.ϱ,N)

# The cutoff is applied after the rational weight. Even potentials are glued to the harmonic multipoles.
function response_cell_fields(j,rdata,CR,RR,C,R,P,farresponse,par)
    N=P.interior ? par.N_response : par.N_band
    A=response_order(C.poly.A,N);B=response_order(R.poly.B,N)
    P_G,P_F=response_spline_jets(j,rdata,CR,RR,par.N_in)
    G=weighted_response_jets(P_G,A,B,rdata.alpha_G)
    F=weighted_response_jets(P_F,A,B,rdata.alpha_F)
    if !P.interior
        F=response_product(F,P.χ)
        if rdata.odd
            G=response_product(G,P.χ)
        else
            farresponse===nothing && error("an even band potential needs its exterior multipoles")
            ext=far_field_on_cell(farresponse.jet,P.XTL,C.poly.A,R.poly.B)
            G=glued_field(G,ext,P.χ)
        end
    end
    return (G=G,F=F,P_G=P_G,P_F=P_F,A=A,B=B,N=N)
end

# Odd output: [||sqrt(w) E||², ||sqrt(w) Eψ_in||², ||Eψ_band||²,
#              ||sqrt(w) Eψ_band||², ||Φ||², ||∇Ψ||²] on this cell.
# Even output: [||r E||², ||r Eψ||², ||Φ||², ||R Φ||², ||∇Ψ||², <Φ,Ψ̃_5>].
# q is the PHYSICAL source model, already in the axis chart when R.axis is true.
function response_cell_quantities(j,rdata,CR,RR,C,R,P,farresponse,q,par)
    precision(BigFloat)==par.input_prec || error("response cell precision differs from the working precision")
    W=response_cell_fields(j,rdata,CR,RR,C,R,P,farresponse,par)
    F=W.F;G=W.G;a=C.poly;b=R.poly
    zero=I"0"*P.Ω.f
    if P.interior
        if rdata.odd
            main=cleared_response_numerator_odd(P.Ψ,P.Ω,W.P_G,W.P_F,zero,a,b)
        else
            main=cleared_response_numerator_even(P.Ψ,P.Ω,P.Ω̃,W.P_G,W.P_F,zero,P.λ̃,rdata.μ[j],a,b)
        end
        defect=cleared_response_defect(W.P_G,W.P_F,a,b,rdata.odd)
        E=main.N*(response_order(main.H,W.N)^(-interval(Float64,main.power)))
        Eψ=defect.N*(response_order(defect.H,W.N)^(-interval(Float64,defect.power)))
    elseif rdata.odd
        E=response_numerator_odd(P.Ψ,P.Ω,G,F,zero,a,b)
        Eψ=numerator_Ψ(G,F,a,b)
    else
        E=response_numerator_even(P.Ψ,P.Ω,P.Ω̃,G,F,zero,P.λ̃,rdata.μ[j],a,b)
        Eψ=numerator_Ψ̃(G,F,a,b)
    end
    gradient=response_gradient(G,W.A,W.B,rdata.odd)
    E=response_chart(E,R);Eψ=response_chart(Eψ,R)
    D=response_chart(a.D*b.D,R)
    if rdata.odd
        E=R.z*E                                                     # the odd equation's physical z factor is inserted before subtracting q
    end
    E=E-D*q
    Φ=response_chart(F.f,R)
    gr=response_chart(gradient.r1,R);gz=response_chart(gradient.z1,R)
    jac=C.hf*R.jac
    if rdata.odd
        z=R.zsup;r2=C.U0b
        k2=z*(I"1"+z)*(I"1"+z)*(I"2"+z)/I"6"
        w=r2*k2/(r2+k2)
        e=jac*w*response_integral(E,C.ρres,R.μres_even)
        d=jac*response_integral(Eψ,C.ρres,R.μres_odd)
        n=jac*response_integral(Φ,C.ρJ,R.μJodd)
        g=jac*(response_integral(gr,C.ρJr,R.μJodd)+response_integral(gz,C.ρJ,R.μJeven))
        o=I"0"
        values=[e,P.interior ? w*d : o,P.interior ? o : d,P.interior ? o : w*d,n,g]
    else
        e=jac*response_integral(E,C.ρresr,R.μres_even)
        d=jac*response_integral(Eψ,C.ρresr,R.μres_even)
        n=jac*response_integral(Φ,C.ρJ,R.μJeven)
        r=jac*(response_integral(Φ,C.ρJr,R.μJeven)+response_integral(Φ,C.ρJ,R.μJodd))
        g=jac*(response_integral(gr,C.ρJr,R.μJeven)+response_integral(gz,C.ρJ,R.μJodd))
        pair=jac*response_pairing(Φ,response_chart(P.Ψ̃.f,R),C.ρJ,R.μJeven)
        values=[e,d,n,r,g,pair]
    end
    all(x->isguaranteed(x)&&isfinite(inf(x))&&isfinite(sup(x)),values) || error("a response cell quantity is not guaranteed finite")
    all(x->precision(inf(x))==precision(sup(x))==par.prec,values) || error("a response cell quantity has the wrong precision")
    return values
end

function exterior_response_quantities(farresponse,L)
    ext=farresponse.ext
    return (rE2=exterior_integral(ext.E,2,0,L),
            gPsi2=exterior_integral(ext.r1,2,0,L)+exterior_integral(ext.z1,0,2,L))
end

# The additional scalar integrals; all use the same density/moment machinery as the profile residuals.

function response_farfield(j,data,far)
    data.odd && return nothing
    g=response_multipoles(data.a[j,:])
    return (g=g,jet=far_field_derivatives(g),ext=response_exterior(g,far.O.f,far.Õ.f,data.μ[j]))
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

# At u=0 the square root is not analytic in the affine u coordinate. A range model is sufficient there;
# functional_models handles the support boundary without dividing by the radial coordinate at zero.
function functional_coordinates(C,R,par)
    N=par.N_functional
    A=response_order(C.poly.A,N)
    U=(A^4-I"1")/I"12"
    Ir=interval(inf(sqrt(max(I"0",U0(C.a)))),sup(sqrt(U0(C.b))))
    Iz=interval(inf(sqrt(max(I"0",U0(R.c)))),sup(sqrt(U0(R.e))))
    r=inf(C.U0a)>0 ? U^I"0.5" : functional_range_model(Ir,A)
    z=functional_order(R.z,N)
    return r,z,Ir,Iz
end

function functional_cell_integrals(Q,odd,C,R)
    jac=C.hf*R.jac
    q2=jac*response_integral(Q.q,C.ρJ,R.μJeven)
    if odd
        z=R.zsup;r2=C.U0b
        k2=z*(I"1"+z)*(I"1"+z)*(I"2"+z)/I"6"
        hardy=r2*k2/(r2+k2)*q2
    else
        hardy=jac*response_integral(Q.q,C.ρJr,R.μJeven)
    end
    vector=jac*(response_integral(Q.Vr,C.ρJ,R.μJeven)+response_integral(Q.Vz,C.ρJ,R.μJeven))
    return [hardy,vector]
end

# Integrate the scalar primitive only on cells that are not wholly beyond its radial support.
# The remaining entire half-cylinder r≥upper(b) is added analytically by functional_tail_integral.
function functional_on_cell(f,bases,C,R,par)
    Ir=interval(inf(sqrt(max(I"0",U0(C.a)))),sup(sqrt(U0(C.b))))
    Iz=interval(inf(sqrt(max(I"0",U0(R.c)))),sup(sqrt(U0(R.e))))
    outside= sup(Ir)≤inf(f.r_spec[1]) || inf(Ir)≥sup(f.r_spec[4]) ||
             sup(Iz)≤inf(f.z_spec[1]) || inf(Iz)≥sup(f.z_spec[4])
    if outside
        z=functional_constant(I"0",response_order(C.poly.A,par.N_functional))
        return (q=z,qnum=z,δq=z,Vr=z,Vz=z,tail=z)
    end
    r,z,Ir,Iz=functional_coordinates(C,R,par)
    return functional_models(f,bases,r,z,Ir,Iz;N=par.N_functional)
end

# The only noncompact functional primitive is scalar radial mode m=0: Vr=C(z)/r³.
# L is chosen as the upper endpoint of the radial support, not the physical square's radius.
# Its entire remaining radial half-cylinder is integrated exactly, with radial integral 1/(2L²).
function functional_tail_integral(f,bases,row,par,L)
    L=interval(Float64,L)
    f.kind=="scalar" || return I"0"
    inf(L)≥sup(f.r_spec[4]) || error("the scalar primitive tail radius must be beyond its support")
    !isempty(row) && sup(row[1].c)==0 && inf(row[end].zsup)≥sup(f.z_spec[4]) || error("the scalar tail rows do not cover the positive vertical support")
    all(isequal_interval(row[j].e,row[j+1].c) for j in 1:length(row)-1) || error("the scalar tail row partition has a gap")
    mass=I"0"
    for R in row
        N=par.N_functional
        r=functional_constant(I"2"*L,response_order(R.poly.B,N));z=functional_order(R.z,N)
        Ir=I"2"*L;Iz=interval(inf(sqrt(max(I"0",R.U0c))),sup(R.zsup))
        Q=functional_models(f,bases,r,z,Ir,Iz;N=N)
        # x integration contributes2; dz=(1/6) B³/sqrt(U0(v)) dv.
        unit=Model(Sequence(Taylor(0) ⊗ Taylor(0),[I"1"]),N)
        ρ=density(unit,par.dmom)
        mass=mass+R.jac*response_integral(Q.tail,ρ,R.μJeven)/I"12"
    end
    return I"2"*(I"1"*π)^2/(L*L)*mass
end

function raw_response_bounds(S,odd,ext;complete=false)
    if odd
        return (wE=sqrt(S[1]),wD_in=sqrt(S[2]),D_band=sqrt(S[3]),wD_band=sqrt(S[4]),nΦ=sqrt(S[5]),gΨ=sqrt(S[6]),complete=complete)
    end
    return (rE=sqrt(S[1]+I"[0,1]"*ext.rE2),rD=sqrt(S[2]),nΦ=sqrt(S[3]),RΦ=sqrt(S[4]),
            gΨ=sqrt(S[5]+I"[0,1]"*ext.gPsi2),orth=S[6],complete=complete)
end
#### Table 2 inequalities

# Response_assemble.jl : Lemma 6.2, Remark 6.3, the even projection, and the four rows of Table 2.
# All numerical entries are enclosures of upper majorants: only their upper endpoints assert norm bounds.
# A positive lower endpoint for such a majorant is not a lower bound for the actual norm.

response_nonnegative(x) = x isa Interval && isguaranteed(x) && isfinite(inf(x)) && isfinite(sup(x)) && inf(x)≥0

function check_response_inputs(xs)
    all(response_nonnegative,xs) || error("response assembly requires nonnegative guaranteed finite intervals")
end

# b = (nΦ,gΨ,wE,wD_in,D_band,wD_band,complete): norms of the raw odd response, its potential,
# the local residual, and the interior/band potential defects. qerror bounds ||r(q-qnum)||_2.
# c contains explicit profile bounds; its certified flag records whether these hypotheses were independently proved.
function response_bound_odd(b,qnum,qerror,c; functional_certified=false)
    check_response_inputs((b.nΦ,b.gΨ,b.wE,b.wD_in,b.D_band,b.wD_band,qnum,qerror,c.Cb,c.RΨZ,c.sΩ,c.IoΩ,c.sΩfar))
    d=sqrt(b.wD_in*b.wD_in+b.wD_band*b.wD_band)
    g=b.gΨ+d
    Φ=sqrt(b.nΦ*b.nΦ+g*g)
    coupling=c.sΩ*b.wD_in+sqrt(c.IoΩ*c.IoΩ*b.D_band*b.D_band+c.sΩfar*c.sΩfar*b.wD_band*b.wD_band)
    e=b.wE+coupling+c.Cb*c.RΨZ*b.nΦ+qerror
    q=qnum+qerror
    check_response_inputs((g,Φ,e,q))
    certified=get(b,:complete,false)===true && get(c,:certified,false)===true && functional_certified===true
    return (q=q,e=e,Φ=Φ,ΦZ=Φ,g=g,m0=zero(g),certified=certified)
end

# b = (nΦ,RΦ,gΨ,rE,rD,orth,complete). RΦ means ||sqrt(r²+z²) Phi||_2, not ||r Phi||_2.
# orth encloses the signed integral <Phi,Psi_tilde5>; it is measured, rather than assumed to vanish exactly.
# The output Phi is the norm of P0 Phi in Z0, including its projection correction.
function response_bound_even(b,qnum,qerror,c; functional_certified=false)
    orth=abs(b.orth)
    check_response_inputs((b.nΦ,b.RΦ,b.gΨ,b.rE,b.rD,orth,qnum,qerror,c.Cb,c.RΨZ,c.sΩ,c.rRΨ̃,c.gΨ̃_min,c.nΩ̃Z,c.sSΩ̃,c.ℛ̃,c.δ))
    inf(c.gΨ̃_min)>0 || error("the corrected even profile potential needs a positive gradient-norm lower bound")
    g=b.gΨ+b.rD
    ΦZ=sqrt(b.nΦ*b.nΦ+g*g)
    SΦ=b.RΦ+I"5"*g
    m0=(orth+g*c.rRΨ̃)/(c.gΨ̃_min*c.gΨ̃_min)
    Φ=ΦZ+c.δ*SΦ+m0*(c.nΩ̃Z+c.δ*c.sSΩ̃)
    e=b.rE+c.sΩ*b.rD+c.Cb*c.RΨZ*b.nΦ+qerror+m0*c.ℛ̃
    q=qnum+qerror
    check_response_inputs((g,ΦZ,Φ,m0,e,q))
    certified=get(b,:complete,false)===true && get(c,:certified,false)===true && functional_certified===true
    return (q=q,e=e,Φ=Φ,ΦZ=ΦZ,g=g,m0=m0,certified=certified)
end

function response_sums(B)
    isempty(B) && error("there are no responses to assemble")
    return (q=sum(b.q for b in B),q2=sum(b.q*b.q for b in B),
            qe=sum(b.q*b.e for b in B),Φq=sum(b.Φ*b.q for b in B))
end

# Q entries are (norm,error,certified). The error is mandatory: it may be zero only when exact equality
# or an equivalent direct enclosure of the exact functional has been established.
function assemble_responses(Bodd,Beven,Qodd,Qeven,c)
    length(Bodd)==length(Qodd) && length(Beven)==length(Qeven) || error("functional and response counts differ")
    odd=[response_bound_odd(Bodd[j],Qodd[j].norm,Qodd[j].error,c;functional_certified=Qodd[j].certified) for j in eachindex(Bodd)]
    even=[response_bound_even(Beven[j],Qeven[j].norm,Qeven[j].error,c;functional_certified=Qeven[j].certified) for j in eachindex(Beven)]
    return (odd=response_sums(odd),even=response_sums(even),odd_responses=odd,even_responses=even,
            n_odd=length(odd),n_even=length(even),δ=c.δ,certified=all(b.certified for b in odd)&&all(b.certified for b in even))
end

function table2_targets()
    return (odd=(q=I"192"/I"10",q2=I"1986"/I"100",qe=I"1"/I"2000",Φq=I"61"/I"4"),
            even=(q=I"34",q2=I"61",qe=I"1"/I"1000",Φq=I"146"))
end

# This is a threshold diagnostic even while external certificates or full-grid coverage are pending.
function table2_checks(t)
    targets=table2_targets()
    passed(x,y)=response_nonnegative(x) && sup(x)≤inf(y)
    odd=(q=passed(t.odd.q,targets.odd.q),q2=passed(t.odd.q2,targets.odd.q2),
         qe=passed(t.odd.qe,targets.odd.qe),Φq=passed(t.odd.Φq,targets.odd.Φq))
    even=(q=passed(t.even.q,targets.even.q),q2=passed(t.even.q2,targets.even.q2),
          qe=passed(t.even.qe,targets.even.qe),Φq=passed(t.even.Φq,targets.even.Φq))
    return (odd=odd,even=even,counts=t.n_odd==26&&t.n_even==32)
end

function verify_table2(t)
    t.certified || error("Table 2 is conditional: full coverage or a profile/functional certificate is missing")
    in_interval(big(1)//big(10)^6,t.δ) || error("Table 2 uses the exact value delta=1e-6 in the even Z0 norm")
    checks=table2_checks(t)
    checks.counts || error("Table 2 requires exactly 26 odd and 32 even responses")
    all(values(checks.odd))&&all(values(checks.even)) || error("a Table 2 target has not been verified: $checks")
    return true
end
