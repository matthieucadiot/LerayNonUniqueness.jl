# Spectral.jl : admissibility, the complementary gaps in Proposition 4.21 (v),
# and a numerical completion of the prescribed negative directions.

mode_eigenvalue(b,m) = m==0 ? I"0" : proof_float64(b.modes[m].lambda)

function admissible_mode(row,bases,a,k)
    z = bases[row.z_basis]
    symmetric = isequal_interval(z.nodes[1],-z.nodes[end]) && isequal_interval(z.nodes[3],-z.nodes[4])
    return !symmetric || (-1)^k==(a==1 ? row.parity : -row.parity)
end

# No functions are changed in a row with n=0. Choose all modes strictly below Lambda_*.
function retained_modes(row,bases,a)
    r = bases[row.r_basis]; z = bases[row.z_basis]
    sigma = Tuple{Int,Int}[]
    for m in 0:length(r.modes), k in 0:length(z.modes)
        admissible_mode(row,bases,a,k) || continue
        λ = mode_eigenvalue(r,m)+mode_eigenvalue(z,k)
        if sup(λ)<inf(row.Λstar)
            push!(sigma,(m,k))
        elseif inf(λ)<sup(row.Λstar)
            error("a mode straddles Lambda_* in $(row.id): ($m,$k)")
        end
    end
    return isempty(sigma) ? zeros(Int,0,2) : [sigma[i][j] for i in eachindex(sigma), j in 1:2]
end

function verify_complement_gap(row,bases)
    r = bases[row.r_basis]; z = bases[row.z_basis]
    # Monotonicity of indexed eigenvalues controls every mode beyond this finite rectangle.
    inf(proof_float64(r.modes[end].lambda))≥sup(row.Λstar) && inf(proof_float64(z.modes[end].lambda))≥sup(row.Λstar) || error("not enough eigenpairs for $(row.id)")
    gap = min(proof_float64(r.modes[end].lambda),proof_float64(z.modes[end].lambda))
    for a in 1:row.s
        sigma = a==1 ? row.sigma1 : row.sigma2
        size(sigma,2)==2 && all(x->0≤x,sigma) || error("invalid retained mode set in $(row.id)")
        selected = Set((sigma[i,1],sigma[i,2]) for i in axes(sigma,1))
        length(selected)==size(sigma,1) || error("a retained mode is repeated in $(row.id)")
        for (m,k) in selected
            m≤length(r.modes) && k≤length(z.modes) && admissible_mode(row,bases,a,k) || error("an inadmissible retained mode occurs in $(row.id)")
        end
        for m in 0:length(r.modes), k in 0:length(z.modes)
            admissible_mode(row,bases,a,k) && !((m,k) in selected) || continue
            λ = mode_eigenvalue(r,m)+mode_eigenvalue(z,k)
            inf(λ)≥sup(row.Λstar) || error("the complementary mode ($m,$k), component $a, violates Lambda_* in $(row.id)")
            gap = min(gap,λ)
        end
    end
    inf(row.d*row.Λstar-row.W)>0 || error("d Lambda_* - W is not positive in $(row.id)")
    return gap
end

function verify_spectral_gaps(data)
    return [verify_complement_gap(row,data.bases) for row in data.rows]
end

# Preserve every supplied xi exactly. Only the remaining columns are chosen numerically.
# The caller certifies I-XX' and X'NX by interval arithmetic before accepting this X.
function complete_coercivity_design(row,N)
    K = size(row.sigma1,1)+size(row.sigma2,1); n = row.n
    size(N)==(K,K) || error("wrong matrix dimension in $(row.id)")
    A = zeros(Interval{Float64},K,n)
    for j in 1:n
        A[:,j] = interval.(Float64,vcat(row.fs[j].xi1,row.fs[j].xi2))
    end
    Q = Matrix(qr(hcat(Float64.(mid.(A)),Matrix{Float64}(I,K,K))).Q)
    Z = Q[:,n+1:K]
    M = Float64.(mid.(N))
    H = Z'*((M+M')/2)*Z
    Z = Z*eigen(Symmetric(H)).vectors
    # Reorthogonalize only the numerical complement; every prescribed xi stays exact.
    Z = Matrix(qr(Z).Q)
    X = hcat(A,interval.(Float64,Z))
    ν = interval.(Float64,[f.nu for f in row.fs])
    return (X=X,L=collect(1:n),nu=ν)
end
#### Gershgorin inequalities



#################### Finite matrices: (4.48) and (4.50) ####################

function check_matrix(A)
    size(A,1)==size(A,2) && size(A,1)>0 || error("A finite matrix must be square and nonempty")
    all(x -> isguaranteed(x) && isfinite(inf(x)) && isfinite(sup(x)), A) ||
        error("A matrix entry is not a finite guaranteed interval")
    all(isequal_interval(A[p,q],A[q,p]) for p in axes(A,1), q in axes(A,2)) ||
        error("The interval matrix must be symmetric")
    return nothing
end

# Lambda contains the retained eigenvalue sums, as a diagonal matrix or a vector.
function assemble_N(d,Λ,G,G2,Λstar,W)
    d,Λstar,W = interval(Float64,d),interval(Float64,Λstar),interval(Float64,W)
    all(isguaranteed,(d,Λstar,W)) || error("A matrix parameter lost its interval guarantee")
    inf(d)>0 && inf(Λstar)>0 && inf(W)>=0 || error("Invalid diffusion, gap, or potential bound")
    G,G2 = interval.(Float64,G),interval.(Float64,G2)
    Λ = Λ isa AbstractVector ? Matrix(Diagonal(interval.(Float64,Λ))) : interval.(Float64,Λ)
    check_matrix(Λ)
    check_matrix(G)
    check_matrix(G2)
    size(Λ)==size(G)==size(G2) || error("The finite matrices have different sizes")
    all(isthinzero(Λ[p,q]) for p in axes(Λ,1), q in axes(Λ,2) if p!=q) ||
        error("Lambda must be diagonal")
    denominator = d*Λstar-W
    inf(denominator)>0 || error("d*Lambda_star-W must be positive")
    N = d.*Λ+G-(G2-G*G)./denominator
    check_matrix(N)
    return N
end

# For a symmetric real matrix, its maximum absolute row sum bounds its spectral norm.
function matrix_row_bound(A)
    return maximum(sum(abs.(A);dims=2))
end

const GERSHGORIN_MARGIN_TARGET = 2264//10^9

function gershgorin_numbers(D)
    K = size(D,1)
    return [D[l,l]-sum((abs(D[l,k]) for k in 1:K if k!=l);init=zero(D[l,l])) for l in 1:K]
end

# Pair the two occurrences of each off-diagonal entry of the symmetric N.
function paired_congruence_entry(N,X,l,k)
    value = zero(eltype(N))
    @inbounds for q in axes(N,2)
        value += N[q,q]*(X[q,l]*X[q,k])
        for p in 1:q-1
            value += N[p,q]*(X[p,l]*X[q,k]+X[q,l]*X[p,k])
        end
    end
    return value
end

function sharpen_gershgorin!(D,N,X,penalties)
    refined = falses(size(D,1))
    g = gershgorin_numbers(D)
    while true
        _, l = findmin(inf.(g.+penalties))
        # Intersection can only increase lower margins. Once a refined row
        # attains the minimum, further refinements cannot change that minimum.
        refined[l] && return g
        for k in axes(D,2)
            refined[k] && continue
            paired = paired_congruence_entry(N,X,l,k)
            value = intersect_interval(intersect_interval(D[l,k],D[k,l]),paired)
            isguaranteed(value) && !isempty_interval(value) ||
                error("Inconsistent enclosures of the symmetric congruence")
            D[l,k] = D[k,l] = value
        end
        refined[l] = true
        g = gershgorin_numbers(D)
    end
end

# X is the stored real candidate defining the functionals; it is never recomputed.
# nu[p] belongs to the column L[p], with no ordering requirement on L.
function certify_matrix(N,X,L,ν,η)
    N,X,ν,η = interval.(Float64,N),interval.(Float64,X),interval.(Float64,ν),interval(Float64,η)
    check_matrix(N)
    K = size(N,1)
    size(X)==(K,K) || error("X and N have different sizes")
    all(x -> isguaranteed(x) && isthin(x) && isfinite(inf(x)), X) ||
        error("X must enclose an exact finite real matrix in thin intervals")
    X = convert.(eltype(N),X)
    all(isthin,X) || error("The working precision cannot represent the stored X exactly")
    length(L)==length(ν) && length(unique(L))==length(L) || error("Invalid functional indices")
    all(l -> l isa Integer && 1<=l<=K, L) || error("A functional index is outside 1:K")
    all(x -> isguaranteed(x) && inf(x)>0 && isfinite(sup(x)), ν) || error("nu must be positive and finite")
    isguaranteed(η) && inf(η)>=0 && isfinite(sup(η)) || error("eta must be nonnegative and finite")

    Id = fill(zero(first(X)),K,K)
    for p in 1:K
        Id[p,p] = one(first(X))
    end
    defect = Id-X*transpose(X)
    # The Frobenius norm encloses an upper bound for the spectral defect tau.
    tau = sqrt(sum(abs.(defect).^2))
    tolerance = interval(Float64,1)/interval(Float64,10)^12
    sup(tau)<=inf(tolerance) || error("The orthogonality defect exceeds 1e-12")

    penalties = fill(zero(first(X)),K)
    for (p,l) in enumerate(L)
        penalties[l] = ν[p]
    end
    D = transpose(X)*N*X
    g = sharpen_gershgorin!(D,N,X,penalties)
    # ||N|| <= ||X^T N X||/(1-tau), since the smallest singular value
    # of X is at least sqrt(1-tau). D is nearly diagonal for the stored X.
    normN = min(matrix_row_bound(N),matrix_row_bound(D)/(one(tau)-tau))
    sup(normN)<=30 || error("The spectral norm bound exceeds 30")
    for l in 1:K
        p = findfirst(==(l),L)
        if p===nothing
            inf(g[l])>=0 || error("A Gershgorin number outside L is not nonnegative")
        else
            inf(g[l]+ν[p])>=0 || error("A Gershgorin number is smaller than -nu")
        end
    end
    epsilon = interval(3)*tau*normN
    all(isguaranteed,(tau,normN,epsilon)) && all(isguaranteed,g) ||
        error("A matrix certificate lost its interval guarantee")
    sup(epsilon)<=inf(η) || error("The loss 3*tau*normN exceeds eta")
    return (tau=tau,normN=normN,D=D,g=g,epsilon=epsilon)
end
