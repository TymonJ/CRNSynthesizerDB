using PyCall

const _DRFP = Ref{PyObject}()

function __init_fingerprints__()
    _DRFP[] = pyimport("drfp")
    return nothing
end

# DRFP — Probst et al. 2022, "Reaction classification and yield prediction
"""
    drfp_fingerprint(rxn_smiles; n_folded_length=2048, radius=2) -> BitVector

Compute the Differential Reaction FingerPrint of a `reactants>>products`
SMILES string. 

The input is canonicalised first via RDKit"""
function drfp_fingerprint(rxn_smiles::AbstractString; ssh -T git@github.com
                          n_folded_length::Int=2048,
                          radius::Int=2)::BitVector
    canon = canonicalize_reaction_smiles(rxn_smiles)
    raw = _DRFP[].DrfpEncoder.encode([canon];
                                     n_folded_length=n_folded_length,
                                     radius=radius)
    arr = convert(Vector{UInt8}, raw[1])
    return BitVector(arr .!= 0x00)
end

# ─────────────────────────────────────────────────────────────────────────────
# ECFP4 sum / diff — Coley et al. 2017 baseline
# ─────────────────────────────────────────────────────────────────────────────

"""
    ecfp4_reaction_fingerprint(rxn_smiles; mode=:sum, n_bits=2048, radius=2) -> BitVector

Reaction fingerprint built from per-molecule ECFP4 (Morgan, radius 2). """
function ecfp4_reaction_fingerprint(rxn_smiles::AbstractString;
                                    mode::Symbol=:sum,
                                    n_bits::Int=2048,
                                    radius::Int=2)::BitVector
    sides = split(String(rxn_smiles), ">>")
    length(sides) == 2 || throw(ArgumentError("Reaction SMILES must contain exactly one '>>': $(rxn_smiles)"))

    side_or(side) = begin
        bv = falses(n_bits)
        for s in filter(!isempty, split(side, "."))
            mol = _RDKit_Chem[].MolFromSmiles(String(s))
            mol === nothing && throw(ArgumentError("RDKit failed to parse SMILES: $(s)"))
            fp = _RDKit_AllChem[].GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
            for bit in fp.GetOnBits()
                bv[bit + 1] = true
            end
        end
        bv
    end

    lhs = side_or(sides[1])
    rhs = side_or(sides[2])

    if mode === :sum
        return vcat(lhs, rhs)
    elseif mode === :diff
        return lhs .⊻ rhs
    else
        throw(ArgumentError("ecfp4_reaction_fingerprint mode must be :sum or :diff (got $(mode))"))
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# Molecule-level ECFP4 (single-species Morgan fingerprint)
# ─────────────────────────────────────────────────────────────────────────────

"""
    mol_ecfp4(smiles; n_bits=2048, radius=2) -> BitVector

ECFP4 (Morgan, radius 2) fingerprint of a single molecule SMILES, computed on the
RDKit-canonicalised molecule (so explicit-atom forms like `[H]-[O]-[H]` and
implicit forms like `O` agree). Used for per-species nearest-neighbour similarity
against a database's building-block vocabulary.
"""
function mol_ecfp4(smiles::AbstractString; n_bits::Int=2048, radius::Int=2)::BitVector
    canon = canonicalize_smiles(smiles)
    mol = _RDKit_Chem[].MolFromSmiles(canon)
    mol === nothing && throw(ArgumentError("RDKit failed to parse SMILES: $(smiles)"))
    fp = _RDKit_AllChem[].GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    bv = falses(n_bits)
    for bit in fp.GetOnBits()
        bv[bit + 1] = true
    end
    return bv
end

# ─────────────────────────────────────────────────────────────────────────────
# Tanimoto similarity (bit vectors)
# ─────────────────────────────────────────────────────────────────────────────

"""
    tanimoto(a::BitVector, b::BitVector) -> Float64

Tanimoto/Jaccard coefficient: `|a ∩ b| / |a ∪ b|`. Returns `0.0` when both
vectors are empty (a defensive choice — a true 0/0 has no meaningful answer).
"""
function tanimoto(a::BitVector, b::BitVector)::Float64
    length(a) == length(b) || throw(DimensionMismatch("Tanimoto requires equal-length BitVectors (got $(length(a)) and $(length(b)))"))
    inter = count(a .& b)
    uni = count(a .| b)
    return uni == 0 ? 0.0 : inter / uni
end
