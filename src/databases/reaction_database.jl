using CSV
using DataFrames
using Parquet2
using Serialization

"""
    DBState

In-memory reaction-database state for nearest-neighbour similarity lookup.

Fields:
* `canonical` — RDKit-canonicalised reaction SMILES (one per database entry).
* `fps` — fingerprints aligned with `canonical` (one per entry).
* `backend` — which fingerprint backend was used (`:drfp`, `:ecfp4_sum`,
  `:ecfp4_diff`). Necessary so query fingerprints can be computed in the
  matching representation.
"""
struct DBState
    canonical::Vector{String}
    fps::Vector{BitVector}
    backend::Symbol
end

const _RXN_SMILES_COLUMN_CANDIDATES = (:rxn_smiles, :reaction_smiles, :reactionSmiles, :smiles)

function _find_smiles_column(df::DataFrame)::Symbol
    cols = propertynames(df)
    for c in _RXN_SMILES_COLUMN_CANDIDATES
        c in cols && return c
    end
    last_col = cols[end]
    sample = String(string(df[1, last_col]))
    occursin(">>", sample) && return last_col
    throw(ArgumentError("Could not find a reaction-SMILES column. Inspected: $(cols). Last-column sample: $(sample)"))
end

function _compute_fingerprint(rxn_smiles::AbstractString, backend::Symbol)::BitVector
    if backend === :drfp
        return drfp_fingerprint(rxn_smiles)
    elseif backend === :ecfp4_sum
        return ecfp4_reaction_fingerprint(rxn_smiles; mode=:sum)
    elseif backend === :ecfp4_diff
        return ecfp4_reaction_fingerprint(rxn_smiles; mode=:diff)
    else
        throw(ArgumentError("Unknown fingerprint backend: $(backend). Use :drfp, :ecfp4_sum, or :ecfp4_diff."))
    end
end

"""
    _read_reaction_table(path) -> DataFrame

Read a USPTO-style reaction table from disk. Format is inferred from the file
extension: `.csv` uses `CSV.jl`, `.parquet` uses `Parquet2.jl`.
"""
function _read_reaction_table(path::AbstractString)::DataFrame
    ext = lowercase(splitext(path)[2])
    if ext == ".csv"
        return CSV.read(path, DataFrame)
    elseif ext == ".parquet"
        return DataFrame(Parquet2.Dataset(path); copycols=true)
    else
        throw(ArgumentError("Unsupported reaction-table extension: $(ext). Use .csv or .parquet."))
    end
end

"""
    load_uspto_50k(path; backend=:drfp, cache=true) -> DBState

Load a reaction database (USPTO-50K format: a `rxn_smiles` column with
`reactants>>products` strings) and compute fingerprints in the requested
backend. Accepts both `.csv` and `.parquet` (HuggingFace-style) inputs.
Reactions that fail to canonicalise via RDKit are skipped with a warning.

When `cache=true` (default), the fingerprint vector is `Serialization.serialize`d
to `<path_dir>/uspto50k_<backend>.jls` and reused on subsequent calls iff the
cache file is newer than `path`.
"""
function load_uspto_50k(path::AbstractString; backend::Symbol=:drfp, cache::Bool=true)::DBState
    isfile(path) || throw(ArgumentError("Database file not found: $(path)"))
    cache_path = joinpath(dirname(path), "uspto50k_$(string(backend)).jls")

    if cache && isfile(cache_path) && mtime(cache_path) > mtime(path)
        @info "Loading cached fingerprints" cache_path backend
        return deserialize(cache_path)
    end

    df = _read_reaction_table(path)
    col = _find_smiles_column(df)
    @info "Loading reaction database" path rows=nrow(df) column=col backend

    canonical = String[]
    fps = BitVector[]
    n_skipped = 0
    for raw in df[!, col]
        rxn = String(string(raw))
        try
            canon = canonicalize_reaction_smiles(rxn)
            fp = _compute_fingerprint(canon, backend)
            push!(canonical, canon)
            push!(fps, fp)
        catch e
            n_skipped += 1
            n_skipped <= 5 && @warn "Skipped unparseable reaction" rxn err=sprint(showerror, e)
        end
    end
    n_skipped > 5 && @warn "Skipped $(n_skipped) total unparseable reactions"

    state = DBState(canonical, fps, backend)
    if cache
        serialize(cache_path, state)
        @info "Cached fingerprints" cache_path entries=length(fps)
    end
    return state
end
