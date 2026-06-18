using Parquet2
using DataFrames
using Serialization

const _USPTO_SMILES_COLUMNS = (:rxn_smiles, :reaction_smiles, :reactionSmiles, :smiles)

"""
    UsptoSmiles

Container for raw reaction SMILES strings loaded from a USPTO parquet file.
Each entry has the form `"reactants>>products"` (with reactants/products as
dot-separated SMILES). No canonicalisation, no fingerprints — that's left to
downstream consumers (PCFG estimator).
"""
struct UsptoSmiles
    rxn_smiles::Vector{String}
end

Base.length(u::UsptoSmiles) = length(u.rxn_smiles)

function _detect_smiles_column(df::DataFrame)::Symbol
    cols = Symbol.(names(df))
    for c in _USPTO_SMILES_COLUMNS
        c in cols && return c
    end
    error("USPTO parquet has no recognised SMILES column; expected one of " *
          "$(_USPTO_SMILES_COLUMNS), got $(cols)")
end

"""
    load_uspto_smiles(parquet_path; cache_path=nothing) -> UsptoSmiles

Load raw reaction SMILES from a USPTO-50K-style parquet file.

If `cache_path` is given and the file exists, deserialise from it; otherwise
read the parquet, materialise the SMILES column, and (optionally) cache to
disk for fast reload.
"""
function load_uspto_smiles(
        parquet_path::AbstractString;
        cache_path::Union{Nothing, AbstractString} = nothing
)::UsptoSmiles
    if cache_path !== nothing && isfile(cache_path)
        try
            cached = deserialize(cache_path)
            cached isa UsptoSmiles && return cached
        catch e
            @warn "USPTO smiles cache unreadable, recomputing" path=cache_path err=e
        end
    end
    isfile(parquet_path) || error("USPTO parquet not found at $(parquet_path)")
    ds = Parquet2.Dataset(parquet_path)
    df = DataFrame(ds; copycols = true)
    col = _detect_smiles_column(df)
    raw = String.(df[!, col])
    out = UsptoSmiles(raw)
    if cache_path !== nothing
        mkpath(dirname(cache_path))
        serialize(cache_path, out)
    end
    return out
end
