#### Column checkpoints

function proof_signature()
    folder=@__DIR__
    common=dirname(folder)
    files=[joinpath(folder,name) for name in readdir(folder) if endswith(name,".jl")]
    append!(files,[joinpath(common,name) for name in readdir(common) if endswith(name,".jl")])
    signature=Dict(relpath(f,common)=>file_hash(f) for f in files)
    for name in ("Proposition_4_21_inputs.jld2","Coercivity/Proposition_float64.jld2")
        signature[name]=file_hash(joinpath(PROOF_DATA,name))
    end
    signature["arithmetic"]=join(string.((VERSION,pkgversion(IntervalArithmetic),pkgversion(RadiiPolynomial),pkgversion(JLD2))),",")
    return signature
end

const SIGNATURE=Ref{Union{Nothing,Dict{String,String}}}(nothing)
function prepare_checkpoints()
    SIGNATURE[]=proof_signature()
    return nothing
end
checkpoint_signature()=isnothing(SIGNATURE[]) ? error("Initialize the coercivity proof before using its checkpoints") : SIGNATURE[]

const PROOF_SAVE_LOCK=ReentrantLock()

function save_proof(file;kwargs...)
    lock(PROOF_SAVE_LOCK) do
        save_proof_unlocked(file;kwargs...)
    end
end

function save_proof_unlocked(file;kwargs...)
    mkpath(dirname(file))
    temporary,io=mktemp(dirname(file));close(io)
    try
        jldsave(temporary,true;arithmetic="Float64",input_prec=128,signature=checkpoint_signature(),
                run_id=ENV["CLEAN_RUN_ID"],kwargs...)
        Base.Filesystem.rename(temporary,file)
    finally
        isfile(temporary) && rm(temporary)
    end
end

function read_proof(file)
    bytes=read(file)
    d=jldopen(bytes,"r") do f
        Dict{String,Any}(name=>f[name] for name in keys(f))
    end
    get(d,"arithmetic",nothing)=="Float64" && get(d,"input_prec",nothing)==128 || error("checkpoint arithmetic differs")
    get(d,"run_id",nothing)==ENV["CLEAN_RUN_ID"] || error("Proposition checkpoint belongs to a different run: $file")
    get(d,"signature",nothing)==checkpoint_signature() || error("Proposition source or inputs differ: $file")
    return d
end
#### Verify the columns

function run_boxes(first_column,last_column,deadline=Inf)

    inputs=load_proof_inputs()
    data=inputs.profile;far=inputs.far
    U=box_partition(data.U,2482); V=box_partition(data.V)
    1≤first_column≤last_column≤length(U)-1 || error("invalid column range")
    folder=joinpath(OUTPUT,"box_columns");mkpath(folder)
    Threads.@threads for i in first_column:last_column
        file=joinpath(folder,"boxes_$(i).jld2")
        if isfile(file)
            d=read_proof(file)
            d["i"]==i && all(isequal_interval.(d["U"],U)) && all(isequal_interval.(d["V"],V)) || error("wrong saved box column")
            verify_box_column(d["lower"],d["box"])
        else
            time()<deadline || continue
            C=compute_box_column(data,U,V,i,far)
            save_proof(file;i=i,U=U,V=V,lower=C.lower,box=C.box)
        end
        println("box column ",i," / ",length(U)-1)
        flush(stdout)
    end
    all(i->isfile(joinpath(folder,"boxes_$(i).jld2")),first_column:last_column) ? 0 : 75
end

function run_farfield_columns(first_column,last_column,deadline=Inf)


    inputs=load_proof_inputs();p=inputs.profile
    1≤first_column≤last_column<length(p.U) || error("invalid far-field column range")
    Threads.@threads for i in first_column:last_column
        file=joinpath(OUTPUT,"farfield_columns","column_$(i).jld2")
        if isfile(file)
            r=read_proof(file)
            r["column"]==i && r["rows"]==collect(1:length(p.V)-1) && r["verified"] || error("incomplete far-field column")
        else
            time()<deadline || continue
            for j in 1:length(p.V)-1
                sup(U0(p.U[i+1])+U0(p.V[j+1]))≥40000 || continue
                verify_farfield_cell(p,(p.U[i],p.U[i+1],p.V[j],p.V[j+1]),inputs.far)
            end
            save_proof(file;column=i,rows=collect(1:length(p.V)-1),verified=true)
        end
        println("(i) far-field column ",i," / ",length(p.U)-1);flush(stdout)
    end

    all(i->isfile(joinpath(OUTPUT,"farfield_columns","column_$(i).jld2")),first_column:last_column) ? 0 : 75
end

function run_bounds_columns(first_column,last_column,deadline=Inf)
    # Shared coefficient evaluation for (iii) and all fifteen bounds (iv).


    inputs=load_proof_inputs();B=read_proof(joinpath(OUTPUT,"Boxes.jld2"))["boxes"]
    U,V=bounds_grid(inputs,B)
    1≤first_column≤last_column<length(U) || error("invalid bounded-column range")
    Threads.@threads for i in first_column:last_column
        file=joinpath(OUTPUT,"bounds_columns","column_$(i).jld2")
        if isfile(file)
            r=read_proof(file)
            r["column"]==i && r["rows"]==collect(1:length(V)-1) && r["verified"] || error("incomplete bounded column")
        else
            time()<deadline || continue
            for j in 1:length(V)-1
                verify_bounded_cell(inputs,B,(U[i],U[i+1],V[j],V[j+1]))
            end
            save_proof(file;column=i,rows=collect(1:length(V)-1),verified=true)
        end
        println("(iii),(iv) bounded column ",i," / ",length(U)-1);flush(stdout)
    end

    all(i->isfile(joinpath(OUTPUT,"bounds_columns","column_$(i).jld2")),first_column:last_column) ? 0 : 75
end
#### Assemble the pointwise bounds

function assemble_box_proof()
    p=load_proof_inputs().profile
    U=box_partition(p.U,2482);V=box_partition(p.V)
    folder=joinpath(OUTPUT,"box_columns")
    boxes=assemble_boxes(folder,U,V)
    file=joinpath(OUTPUT,"Boxes.jld2")
    if isfile(file)
        read_proof(file)
    else
        save_proof(file;boxes=boxes)
    end
    println("(ii) All 2482 box columns verified")
end

function assemble_bounds_proof()
    inputs=load_proof_inputs();p=inputs.profile
    B=read_proof(joinpath(OUTPUT,"Boxes.jld2"))["boxes"]
    U,V=bounds_grid(inputs,B)
    for (kind,n,nv) in (("farfield",length(p.U)-1,length(p.V)-1),("bounds",length(U)-1,length(V)-1))
        columns=Vector{Int}[]
        for i in 1:n
            r=read_proof(joinpath(OUTPUT,kind*"_columns","column_$(i).jld2"))
            r["column"]==i && r["rows"]==collect(1:nv) && r["verified"] || error("incomplete $kind column $i")
            push!(columns,[r["column"]])
        end
        check_column_coverage(columns,n)
    end
    exterior=exterior_farfield(sqrt(U0(interval(BigFloat,p.L))))
    exterior.ok || error("the analytic exterior estimate failed")
    save_proof(joinpath(OUTPUT,"Bounds.jld2");farfield=exterior,finite_farfield=true,confinement=true,support_bounds=true)
    println("(i),(iii),(iv) all columns verified")
end
