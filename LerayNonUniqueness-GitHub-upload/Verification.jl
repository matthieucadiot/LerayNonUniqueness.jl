# Rational closing inequalities of the selective-weight proof.
require(ok,description) = ok === true || error(description)
function closure()
    Q(a,b=1)=big(a)//big(b)
    γ=Q(1,10); δ=Q(1,10^6); κ=Q(1,2000); ρ=Q(1,10^9)
    require(κ<=γ/100,"residual fraction")
    require(δ<Q(1,100)/(6+2*26+2*Q(1986,100)) && δ<Q(1,100)/(6+2*26+2*61)/(1+(Q(135,100)+27)/Q(88,100)),"inverse delta restrictions")
    z=(1+Q(1525,100))/(γ-κ); z0=(1+57δ)*z+2δ
    h=Q(3,10^7); μ=Q(6,10^6)
    ze=(1+146)/(Q(98,100)*γ)
    require(ze==1500 && Q(175,100)+Q(186,10)*ze<28000,"even inverse constants")
    f=Q(191,10^12)
    require(Q(15,10^13)+Q(1888,10000)*ρ<f,"effective even forcing")
    forcing=f+(Q(16,100)*ρ+μ)*h
    λ=Q(235059685902438,10^15)
    require(Q(23,100)<λ-μ<λ+μ<Q(24,100) && h<1,"eigenvalue and nontriviality")
    results=(odd_inverse_Z=(z,Q(164)),odd_inverse_Z0=(z0,Q(164)),
      odd_image=(164*(Q(6,10^12)+Q(8,100)*ρ^2),ρ),odd_Lipschitz=(2*164*Q(8,100)*ρ,Q(1)),
      even_h_image=(ze*forcing,h),even_mu_image=(28000*forcing,μ),
      even_product_Lipschitz=(h*(Q(16,100)*ρ+2μ)*max(ze/h,28000/μ),Q(1)))
    require(all(x[1]<x[2] for x in results),"final closure inequality failed")
    return Dict(string(k)=>Dict("exact_value"=>string(v[1]),"exact_target"=>string(v[2])) for (k,v) in pairs(results))
end

#### Verify the interval bounds from this run

digest(path) = bytes2hex(open(sha256,path))

function check_prerequisites()
    profilefile = joinpath(PROOF_RESULTS,"residual","Residual_Table1.jld2")
    ResponseProof.check_shared_sources()
    eig = ResponseProof.load_spectral_certificate()
    cert = JLD2.load(profilefile)
    cert["run_id"]==ENV["CLEAN_RUN_ID"] && cert["signature"]==ResidualProof.residual_signature() ||
        error("Residual certificate run or input mismatch")
    cert["columns"]==1:804 && cert["rows"]==1:575 || error("Incomplete residual grid")
    ResidualProof.verify_bounds(cert["residual"])
    ResidualProof.verify_table1(cert["table1"])
    residual = cert["residual"]
    sup(residual.ℛ) <= big(6)//big(10)^12 && sup(residual.ℛ̃) <= big(15)//big(10)^13 ||
        error("The fixed-point residual inputs exceed the proof targets")
    Dict("eigenfunctions_sha256"=>eig.sha256,"residual_sha256"=>digest(profilefile),
         "nonconstant_modes"=>207,"constant_modes"=>9,"profile_columns"=>804,"profile_rows"=>575,
         "spectral_Z_upper_exact"=>string(eig.Z_upper),"spectral_Z_target_exact"=>string(eig.Z_target),
         "odd_residual_upper_exact"=>string(Rational{BigInt}(sup(residual.ℛ))),
         "even_residual_upper_exact"=>string(Rational{BigInt}(sup(residual.ℛ̃))))
end

function check_coefficient_evidence()
    P = CoercivityProof
    inputs=P.load_proof_inputs()
    U=P.box_partition(inputs.profile.U,2482)
    V=P.box_partition(inputs.profile.V)
    file=joinpath(P.OUTPUT,"Boxes.jld2")
    boxes=P.read_proof(file)["boxes"]
    columns=joinpath(P.OUTPUT,"box_columns")
    # assemble_boxes checks each of the 2482 stored partitions, heights and inequalities.
    checked=P.assemble_boxes(columns,U,V)
    length(boxes.columns)==length(checked.columns) && all(i->begin
        a,b=checked.columns[i],boxes.columns[i]
        a.j1==b.j1 && a.j2==b.j2 &&
            all(k->isequal_interval(getproperty(a,k),getproperty(b,k)),(:L1,:L2,:h1,:h2))
    end, eachindex(checked.columns)) || error("Aggregate boxes differ from recomputed heights")
    length(boxes.r)==length(checked.r) && all(isequal_interval.(checked.r,boxes.r)) || error("Box radii differ")
    length(boxes.columns)==2482 && length(boxes.U)==length(U) && length(boxes.V)==length(V) &&
        all(isequal_interval.(boxes.U,U)) && all(isequal_interval.(boxes.V,V)) || error("Box grid mismatch")
    C=P.read_proof(joinpath(P.OUTPUT,"Bounds.jld2"))
    all(k->C[k]===true,("finite_farfield","confinement","support_bounds")) && C["farfield"].ok === true ||
        error("Missing coefficient acceptance")
    p=inputs.profile
    exterior=P.exterior_farfield(sqrt(P.U0(interval(BigFloat,p.L))))
    saved=C["farfield"]
    exterior.ok === true && isequal_interval(exterior.radius,saved.radius) &&
        keys(exterior.bounds)==keys(saved.bounds) &&
        all(k->isequal_interval(exterior.bounds[k],saved.bounds[k]),keys(exterior.bounds)) ||
        error("Analytic exterior failed or differs from its saved certificate")
    x,y=P.bounds_grid(inputs,boxes)
    for (kind,nu,nv) in (("farfield",length(p.U)-1,length(p.V)-1),("bounds",length(x)-1,length(y)-1))
        for i=1:nu
            col=P.read_proof(joinpath(P.OUTPUT,kind*"_columns","column_$i.jld2"))
            col["verified"]===true && col["column"]==i && col["rows"]==1:nv ||
                error("Incomplete $kind coverage at $i")
        end
    end
    gaps=P.verify_spectral_gaps(inputs.coercivity)
    length(gaps)==15 || error("Missing complementary gaps")
    Dict("box_columns"=>length(boxes.columns),"support_columns"=>length(x)-1,"support_rows"=>length(y)-1,
         "farfield_columns"=>length(p.U)-1,"farfield_rows"=>length(p.V)-1,
         "spectral_gaps_lower"=>Float64.(inf.(gaps)),
         "boxes_sha256"=>digest(file),"bounds_sha256"=>digest(joinpath(P.OUTPUT,"Bounds.jld2")))
end

# The response sums in (6.65) use β. The functional sums after (6.48) use
# the physical bounds B, including the exterior contribution of scalar modes.
function check_paper_response_bounds(report)
    targets = (odd=(qe=479//1_000_000, Φq=3811//250, B=18_877//1000, B2=19_586//1000),
               even=(qe=7131//100_000_000, Φq=70_893//500, B=33_792//1000, B2=60_208//1000))
    for (side, bound) in pairs(targets)
        responses = report[string(side)]
        physical = report["physical"][string(side)]
        for (quantity, upper, target) in (("qe", responses["qe"]["upper"], bound.qe),
                                          ("Φq", responses["Φq"]["upper"], bound.Φq),
                                          ("sum_B", physical["sum_B_upper"], bound.B),
                                          ("sum_B_squared", physical["sum_B_squared_upper"], bound.B2))
            0 <= upper < target || error("Printed bound failed for $side $quantity: $upper ≥ $target")
        end
    end
    return targets
end

# The uniform bounds stated with (6.37).
function check_paper_matrix_bounds(rows)
    margin_target = CoercivityProof.GERSHGORIN_MARGIN_TARGET
    norm_target = 1_572_930//100_000
    orthogonality_target = 973//10^16
    for (id, row) in rows
        x = row["minimum_margin_lower"]
        isfinite(x) && x >= margin_target || error("Printed Gershgorin margin failed for $id")
        0 <= row["norm_upper"] <= norm_target || error("Printed matrix norm bound failed for $id")
        0 <= row["orthogonality_upper"] <= orthogonality_target ||
            error("Printed orthogonality bound failed for $id")
    end
    return (margin_lower=minimum(r["minimum_margin_lower"] for r in values(rows)),
            margin_target=margin_target,norm_target=norm_target,
            orthogonality_target=orthogonality_target)
end

function verify_proof()
    run=PROOF_RESULTS
    result=joinpath(run,"coercivity")
    upstream=check_prerequisites()
    coeff=check_coefficient_evidence()
    tf=joinpath(result,"Table2_checks.jld2"); mf=joinpath(result,"proposition","Table4_checks.jld2")
    t=load(tf,"report"); m=load(mf,"report")
    t["run_id"]==m["run_id"]==ENV["CLEAN_RUN_ID"] || error("Component reports belong to different runs")
    t["all_checks_passed"]===true && t["physical_passed"]===true && t["coverage"]["columns"]==67682 &&
        t["coverage"]["parent_cells"]==57725138 && t["coverage"]["selected_columns"]==4289 || error("Incomplete response coverage")
    all(k->t[k]==upstream[k],("eigenfunctions_sha256","residual_sha256")) || error("Response prerequisites differ")
    t["table2_data_sha256"]==digest(joinpath(result,"Table2_bounds.jld2")) &&
        t["fixed_coefficients_sha256"]==digest(joinpath(PROOF_DATA,"Coercivity","Fixed_weighted_responses.jld2")) ||
        error("Response results or fixed coefficient file differs from the assembled certificate")
    targets=(odd=(q=96//5,q2=993//50,qe=1//2000,Φq=61//4),even=(q=34//1,q2=61//1,qe=1//1000,Φq=146//1))
    for side in keys(targets)
        for (key,target) in pairs(targets[side])
            rec=t[string(side)][string(key)]
            rec["passed"]===true && 0 <= rec["upper"] <= target || error("Failed Table 2 $side $key")
        end
        norms=t["physical"][string(side)]
        length(norms["individual_B_squared_upper"])==(side==:odd ? 26 : 32) &&
            0<=norms["sum_B_upper"]<=targets[side].q &&
            0<=norms["sum_B_squared_upper"]<=targets[side].q2 || error("Functional sums failed")
    end
    response_targets = check_paper_response_bounds(t)
    rows=m["rows"]
    expected=Set(r.id for r in CoercivityProof.load_proof_inputs().coercivity.rows)
    m["all_checks_passed"]===true && m["matrix_count"]==15 && Set(keys(rows))==expected || error("Incomplete Table 4")
    for (id,row) in rows
        matrixfile=joinpath(result,"proposition","matrices",id*".jld2")
        row["result_sha256"]==digest(matrixfile) && row["verified"]===true || error("Matrix record differs for $id")
        0<=row["norm_upper"]<=30 && 0<=row["loss_upper"]<=big(9)//10^11 &&
            row["minimum_margin_lower"]>=0 || error("Matrix inequalities failed for $id")
    end
    matrix_bounds = check_paper_matrix_bounds(rows)
    closing=closure()
    length(closing)==7 || error("Missing closing checks")
    report=Dict("schema"=>"leray-certification-v1","all_checks_passed"=>true,"run_id"=>ENV["CLEAN_RUN_ID"],
                "completed_utc"=>string(now(UTC)),"julia"=>string(VERSION),
                "versions"=>map(string,PROOF_VERSIONS),
                "source_sha256"=>Dict(relpath(joinpath(dir,name),@__DIR__)=>digest(joinpath(dir,name))
                    for (dir,_,names) in walkdir(@__DIR__) for name in names if endswith(name,".jl")),
                "upstream"=>upstream,"proposition"=>coeff,"table2"=>t,"table4"=>m,
                "paper_bounds"=>(responses=response_targets,matrices=matrix_bounds),
                "table2_data_sha256"=>t["table2_data_sha256"],
                "fixed_weights_sha256"=>t["fixed_coefficients_sha256"],
                "table2_sha256"=>digest(tf),"table4_sha256"=>digest(mf),"closure"=>closing)
    file=joinpath(run,"Verification.jld2")
    tmp,io=mktemp(run)
    try
        close(io)
        jldsave(tmp;report)
        Base.Filesystem.rename(tmp,file)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
    println("All proof checks passed.")
    println("Certificate: ", file)
end
