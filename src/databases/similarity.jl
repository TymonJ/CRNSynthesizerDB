using Statistics: mean

"""
    nearest_db_similarity(rxn_fp, db; k=5) -> Float64

Top-`k` mean Tanimoto similarity between a query reaction fingerprint and the
database. Top-`k` mean (Coley 2017, DRFP paper) is preferred over the bare
maximum because a single near-duplicate can spuriously match; the mean over the
`k` best neighbours is a more stable signal.

For databases smaller than `k`, the mean is taken over all entries.
"""
function nearest_db_similarity(rxn_fp::BitVector, db::DBState; k::Int=5)::Float64
    isempty(db.fps) && return 0.0
    sims = [tanimoto(rxn_fp, fp) for fp in db.fps]
    sort!(sims; rev=true)
    return mean(sims[1:min(k, length(sims))])
end

function _query_fingerprint(rxn_smiles::AbstractString, backend::Symbol)::BitVector
    if backend === :drfp
        return drfp_fingerprint(rxn_smiles)
    elseif backend === :ecfp4_sum
        return ecfp4_reaction_fingerprint(rxn_smiles; mode=:sum)
    elseif backend === :ecfp4_diff
        return ecfp4_reaction_fingerprint(rxn_smiles; mode=:diff)
    else
        throw(ArgumentError("Unknown fingerprint backend: $(backend)"))
    end
end

"""
    reaction_similarity(reaction::Reaction, db::DBState; k=5) -> Float64

End-to-end query: extract reaction SMILES from a Wijers `Reaction`, fingerprint
it in the database's backend, and return top-`k` mean Tanimoto.
"""
function reaction_similarity(reaction::Reaction, db::DBState; k::Int=5)::Float64
    rxn_smiles = reaction_smiles(reaction)
    fp = _query_fingerprint(rxn_smiles, db.backend)
    return nearest_db_similarity(fp, db; k=k)
end

"""
    network_similarity(network::ReactionNetwork, db::DBState; k=5) -> Float64

Mean of `reaction_similarity` over all reactions in the network. For 1–2
reaction CRNs (Wijers' benchmark scale) the mean and the minimum are nearly
identical; mean is chosen so the term degrades gracefully if one reaction in a
larger network is novel.
"""
function network_similarity(network::ReactionNetwork, db::DBState; k::Int=5)::Float64
    isempty(network.reactions) && return 0.0
    return mean(reaction_similarity(r, db; k=k) for r in network.reactions)
end
