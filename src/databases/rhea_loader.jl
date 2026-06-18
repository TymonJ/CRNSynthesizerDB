"""
    load_rhea_smiles(rxn_dir; cache_path=nothing, show_progress=false) -> UsptoSmiles

Walk a directory of Rhea MDL `.rxn` files (typically
`/.../rhea/rxn/<rhea_id>.rxn`), parse each with RDKit's
`ReactionFromRxnBlock`, and emit a `"reactants>>products"` SMILES string per
reaction. The result is wrapped in a `UsptoSmiles` (the name is a misnomer
— it's just a `Vector{String}` of reaction SMILES that the downstream
`estimate_canon_counts` / `build_vocabulary` pipeline knows how to consume).

`.rxn` files that fail to parse, that contain zero reactants or products, or
that lose all participants after RDKit canonicalisation are skipped silently
(skip count is logged when `show_progress=true`).

If `cache_path` is given and the file exists, deserialise from it; otherwise
ingest from `rxn_dir` and serialise to disk.
"""
function load_rhea_smiles(
        rxn_dir::AbstractString;
        cache_path::Union{Nothing, AbstractString} = nothing,
        show_progress::Bool = false
)::UsptoSmiles
    if cache_path !== nothing && isfile(cache_path)
        try
            cached = deserialize(cache_path)
            cached isa UsptoSmiles && return cached
        catch e
            @warn "Rhea cache unreadable, recomputing" path=cache_path err=e
        end
    end

    isdir(rxn_dir) || error("Rhea .rxn dir not found at $(rxn_dir)")
    chem = _RDKit_Chem_PCFG[]
    rdrxn = _RDKit_RxnReactions[]
    rxn_files = readdir(rxn_dir; join = true, sort = true)
    filter!(p -> endswith(p, ".rxn"), rxn_files)
    nfiles = length(rxn_files)
    show_progress && @info "Rhea ingest start" rxn_dir nfiles

    rxn_smiles = String[]
    sizehint!(rxn_smiles, nfiles)
    n_parse_fail = 0
    n_empty = 0
    first_fail_logged = false

    for (i, path) in enumerate(rxn_files)
        local block, rxn
        try
            block = read(path, String)
            rxn = rdrxn.ReactionFromRxnBlock(block)
        catch e
            if !first_fail_logged
                @warn "Rhea .rxn parse failed (first failure shown)" path err=e
                first_fail_logged = true
            end
            n_parse_fail += 1
            continue
        end
        if rxn === nothing
            n_parse_fail += 1
            continue
        end

        reactant_smis = String[]
        product_smis = String[]
        try
            for j in 0:(pyconvert_int(rxn.GetNumReactantTemplates()) - 1)
                m = rxn.GetReactantTemplate(j)
                m === nothing && continue
                push!(reactant_smis, String(chem.MolToSmiles(m)))
            end
            for j in 0:(pyconvert_int(rxn.GetNumProductTemplates()) - 1)
                m = rxn.GetProductTemplate(j)
                m === nothing && continue
                push!(product_smis, String(chem.MolToSmiles(m)))
            end
        catch
            n_parse_fail += 1
            continue
        end

        if isempty(reactant_smis) || isempty(product_smis)
            n_empty += 1
            continue
        end

        push!(rxn_smiles,
              join(reactant_smis, ".") * ">>" * join(product_smis, "."))

        if show_progress && i % 5000 == 0
            @info "Rhea ingest" done=i of=nfiles kept=length(rxn_smiles) parse_fail=n_parse_fail empty=n_empty
        end
    end

    show_progress && @info "Rhea ingest done" kept=length(rxn_smiles) parse_fail=n_parse_fail empty=n_empty of=nfiles

    out = UsptoSmiles(rxn_smiles)
    if cache_path !== nothing
        mkpath(dirname(cache_path))
        serialize(cache_path, out)
    end
    return out
end
