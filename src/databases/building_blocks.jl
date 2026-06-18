using Serialization

"""
    UsptoCanonCounts

Raw `canonical-SMILES → count` distribution mined from a USPTO reaction corpus.
one full pass over every reaction, every
molecule canonicalised by RDKit
"""
struct UsptoCanonCounts
    counts::Dict{String, Int}
    n_reactions_parsed::Int
    n_molecule_occurrences::Int
end

"""
    BuildingBlockVocabulary

Frequency-ranked list of `Molecule` building blocks suitable for use as grammar
terminals, plus enough provenance to plot a coverage-vs-vocab-size curve.

Fields:

  - `blocks` — vector of `(Molecule, count)` pairs, sorted by `count`
    descending. Deduplicated by the internal `to_SMILES(Molecule)` form so
    distinct RDKit canon SMILES that resolve to the same internal graph end up
    pooled (counts summed).
  - `canon_ranked` — full canon-SMILES frequency ranking from the source
    corpus, retained so coverage curves at `n ∈ {100, 256, 512, 1024}` etc. do
    not require re-walking USPTO.
  - `n_reactions_parsed`, `n_molecule_occurrences` — corpus totals.
  - `n_top_requested` — the `top_n` parameter the result was built with.
  - `n_converted`, `n_conversion_failed` — how many of the `top_n` canon
    SMILES survived `molecule_from_smiles` (charged/isotope/aromatic-only
    failures land in `n_conversion_failed`).
"""
struct BuildingBlockVocabulary
    blocks::Vector{Tuple{Molecule, Int}}
    canon_ranked::Vector{Tuple{String, Int}}
    n_reactions_parsed::Int
    n_molecule_occurrences::Int
    n_top_requested::Int
    n_converted::Int
    n_conversion_failed::Int
end

"""
    estimate_canon_counts(uspto; cache_path=nothing, show_progress=false)

Walk every reaction in `uspto`, split into molecules, canonicalise each with
`Chem.MolToSmiles`, and accumulate canonical-SMILES counts. RDKit parse
failures are dropped silently (mirrors `parse_molecule_shape`).
"""
function estimate_canon_counts(
        uspto::UsptoSmiles;
        cache_path::Union{Nothing, AbstractString} = nothing,
        show_progress::Bool = false
)::UsptoCanonCounts
    if cache_path !== nothing && isfile(cache_path)
        try
            cached = deserialize(cache_path)
            cached isa UsptoCanonCounts && return cached
        catch e
            @warn "Canon-counts cache unreadable, recomputing" path=cache_path err=e
        end
    end

    chem = _RDKit_Chem_PCFG[]
    counts = Dict{String, Int}()
    n_reactions_parsed = 0
    n_occurrences = 0
    nrxn = length(uspto.rxn_smiles)

    for (i, rxn) in enumerate(uspto.rxn_smiles)
        local reactants, products
        try
            reactants, products = split_reaction_smiles(rxn)
        catch
            continue
        end
        n_reactions_parsed += 1
        for mol_smiles in Iterators.flatten((reactants, products))
            mol = chem.MolFromSmiles(String(mol_smiles))
            mol === nothing && continue
            for atom in mol.GetAtoms()
                atom.SetAtomMapNum(0)
            end
            canon = String(chem.MolToSmiles(mol))
            counts[canon] = get(counts, canon, 0) + 1
            n_occurrences += 1
        end
        if show_progress && i % 5000 == 0
            @info "canon scan" reactions_done=i of=nrxn unique_canon=length(counts)
        end
    end

    out = UsptoCanonCounts(counts, n_reactions_parsed, n_occurrences)
    if cache_path !== nothing
        mkpath(dirname(cache_path))
        serialize(cache_path, out)
    end
    return out
end

"""
    build_vocabulary(canon; top_n=512) -> BuildingBlockVocabulary
    build_vocabulary(uspto; top_n=512, canon_cache_path=nothing, vocab_cache_path=nothing)

Take the top `top_n` canonical SMILES by frequency, convert each into the
internal `Molecule` form via `molecule_from_smiles`, drop conversion failures,
then deduplicate by internal `to_SMILES` (summing counts of canon SMILES that
collapse to the same internal graph). Returns a ranked `BuildingBlockVocabulary`.

If `vocab_cache_path` is given on the `UsptoSmiles` overload and the cache
exists with `n_top_requested >= top_n`, the cached vocabulary is sliced to
`top_n` and returned; otherwise it is rebuilt and re-serialised.
"""
function build_vocabulary(
        canon::UsptoCanonCounts;
        top_n::Int = 512
)::BuildingBlockVocabulary
    canon_ranked = sort!(collect(canon.counts); by = last, rev = true)
    capped = canon_ranked[1:min(top_n, length(canon_ranked))]

    bucket = Dict{String, Tuple{Molecule, Int}}()
    n_converted = 0
    n_conversion_failed = 0
    for (canon_smiles, c) in capped
        mol = molecule_from_smiles(canon_smiles)
        if mol === nothing
            n_conversion_failed += 1
            continue
        end
        n_converted += 1
        key = to_SMILES(mol)
        if haskey(bucket, key)
            existing_mol, existing_c = bucket[key]
            bucket[key] = (existing_mol, existing_c + c)
        else
            bucket[key] = (mol, c)
        end
    end

    blocks = sort!(collect(values(bucket)); by = last, rev = true)

    return BuildingBlockVocabulary(
        blocks,
        Tuple{String, Int}[(s, c) for (s, c) in canon_ranked],
        canon.n_reactions_parsed,
        canon.n_molecule_occurrences,
        top_n,
        n_converted,
        n_conversion_failed,
    )
end

function build_vocabulary(
        uspto::UsptoSmiles;
        top_n::Int = 512,
        canon_cache_path::Union{Nothing, AbstractString} = nothing,
        vocab_cache_path::Union{Nothing, AbstractString} = nothing,
        show_progress::Bool = false
)::BuildingBlockVocabulary
    if vocab_cache_path !== nothing && isfile(vocab_cache_path)
        try
            cached = deserialize(vocab_cache_path)
            if cached isa BuildingBlockVocabulary && cached.n_top_requested >= top_n
                blocks_sliced = cached.blocks[1:min(top_n, length(cached.blocks))]
                return BuildingBlockVocabulary(
                    blocks_sliced,
                    cached.canon_ranked,
                    cached.n_reactions_parsed,
                    cached.n_molecule_occurrences,
                    top_n,
                    cached.n_converted,
                    cached.n_conversion_failed,
                )
            end
        catch e
            @warn "Vocabulary cache unreadable, recomputing" path=vocab_cache_path err=e
        end
    end

    canon = estimate_canon_counts(uspto;
        cache_path = canon_cache_path, show_progress = show_progress)
    vocab = build_vocabulary(canon; top_n = top_n)

    if vocab_cache_path !== nothing
        mkpath(dirname(vocab_cache_path))
        serialize(vocab_cache_path, vocab)
    end
    return vocab
end

"""
    coverage_curve(canon, ns) -> Vector{Tuple{Int, Float64}}

For each `n` in `ns`, return the fraction of molecule occurrences in `canon`
covered by its top `n` canonical SMILES. Used to plot MoLeR-style
coverage-vs-vocab-size curves.
"""
function coverage_curve(canon::UsptoCanonCounts, ns::AbstractVector{Int})
    total = canon.n_molecule_occurrences
    ranked = sort!(collect(values(canon.counts)); rev = true)
    cum = cumsum(ranked)
    return [(n, n >= length(cum) ? 1.0 : cum[n] / total) for n in ns]
end

coverage_curve(vocab::BuildingBlockVocabulary, ns::AbstractVector{Int}) =
    let total = vocab.n_molecule_occurrences,
        ranked = sort!([c for (_, c) in vocab.canon_ranked]; rev = true),
        cum = cumsum(ranked)
        [(n, n >= length(cum) ? 1.0 : cum[n] / total) for n in ns]
    end

"""
    block_counts_from_vocab(vocab) -> Dict{Molecule, Int}

Convenience: build the `Dict{Molecule, Int}` expected by `apply_pcfg!`'s
`:pcfg_block_counts` option from a `BuildingBlockVocabulary`. Counts are the
per-block USPTO occurrence frequencies stored on `vocab.blocks` (already
internal-graph-deduplicated).
"""
function block_counts_from_vocab(vocab::BuildingBlockVocabulary)::Dict{Molecule, Int}
    return Dict{Molecule, Int}(mol => c for (mol, c) in vocab.blocks)
end

"""
    shuffled_block_counts(block_counts; seed) -> Dict{Molecule, Int}

Random-vocabulary control: keep exactly the same molecule set and the same
multiset of counts, but permute which molecule gets which count (seeded, so it
is reproducible). The vocabulary (the `:building_blocks` terminals) is therefore
unchanged — only the per-block frequency *content* is destroyed. Comparing a
real per-block run against a shuffled one isolates whether the database's
frequency information drives reachability, versus merely having the blocks
present / the pool being a given size.
"""
function shuffled_block_counts(
        block_counts::Dict{Molecule, Int}; seed::Int
)::Dict{Molecule, Int}
    mols = collect(keys(block_counts))
    vals = collect(values(block_counts))
    # deterministic Fisher–Yates with a small inline LCG (avoids a Random dep).
    state = UInt64(seed) * 0x9e3779b97f4a7c15 + UInt64(1)
    @inbounds for i in length(vals):-1:2
        state = state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
        j = Int(state >> 33) % i + 1
        vals[i], vals[j] = vals[j], vals[i]
    end
    return Dict{Molecule, Int}(m => v for (m, v) in zip(mols, vals))
end

"""
    merge_block_counts(a, b) -> Dict{Molecule, Int}

Union two per-block count dictionaries, summing counts for molecules that occur
in both (matched by `Molecule` identity, i.e. internal graph equality). Used to
build the combined USPTO ∪ Rhea vocabulary: pass the merged dict as
`:pcfg_block_counts` and `collect(keys(merged))` as `:building_blocks`.
"""
function merge_block_counts(
        a::Dict{Molecule, Int}, b::Dict{Molecule, Int}
)::Dict{Molecule, Int}
    out = copy(a)
    for (m, c) in b
        out[m] = get(out, m, 0) + c
    end
    return out
end

"""
    merge_block_counts_normalized(a, b; method=:rank, scale=1000) -> Dict{Molecule, Int}

Source-aware union of two per-block count dicts. Plain `merge_block_counts` sums
raw counts, so a high-frequency corpus (Rhea water ≈ 16 000) swamps a
low-frequency one (USPTO formic acid ≈ 57) and dilutes the rarer database out of
the combined pool. This normalises each database's counts to a common scale
first and takes the per-molecule maximum of the two normalised scores, so a block
that is prominent in *either* corpus stays prominent after the merge.

`method`:
- `:rank` / `:quantile` — empirical percentile rank within each database (most
  frequent block → 1.0, least → 1/n); robust to the heavy tails of corpus
  frequency distributions.

Returns a `Dict{Molecule, Int}` on a `[1, scale]` integer scale, consumed by
`apply_pcfg!` under `:pcfg_block_counts` exactly like the raw merge.
"""
function merge_block_counts_normalized(
        a::Dict{Molecule, Int}, b::Dict{Molecule, Int};
        method::Symbol = :rank, scale::Int = 1000
)::Dict{Molecule, Int}
    method in (:rank, :quantile) ||
        throw(ArgumentError("merge_block_counts_normalized: unknown method $(method)"))
    na = _percentile_rank_scores(a)
    nb = _percentile_rank_scores(b)
    out = Dict{Molecule, Int}()
    for m in union(keys(na), keys(nb))
        s = max(get(na, m, 0.0), get(nb, m, 0.0))
        out[m] = max(1, round(Int, s * scale))
    end
    return out
end

"""
    _percentile_rank_scores(counts) -> Dict{Molecule, Float64}

Empirical percentile rank of each molecule by count: `score = (#blocks with
count ≤ this) / n`, so the most frequent block scores `1.0` and equally-frequent
blocks share a score. Empty input yields an empty dict.
"""
function _percentile_rank_scores(counts::Dict{Molecule, Int})::Dict{Molecule, Float64}
    n = length(counts)
    n == 0 && return Dict{Molecule, Float64}()
    sorted = sort(collect(counts); by = last)
    scores = Dict{Molecule, Float64}()
    i = 1
    while i <= n
        j = i
        while j < n && last(sorted[j + 1]) == last(sorted[i])
            j += 1
        end
        r = j / n
        for k in i:j
            scores[first(sorted[k])] = r
        end
        i = j + 1
    end
    return scores
end
