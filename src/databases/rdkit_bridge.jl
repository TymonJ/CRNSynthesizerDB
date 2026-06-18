using PyCall

const _RDKit_Chem = Ref{PyObject}()
const _RDKit_AllChem = Ref{PyObject}()
const _RDKit_DataStructs = Ref{PyObject}()

function __init_rdkit_bridge__()
    _RDKit_Chem[] = pyimport("rdkit.Chem")
    _RDKit_AllChem[] = pyimport("rdkit.Chem.AllChem")
    _RDKit_DataStructs[] = pyimport("rdkit.DataStructs")
    return nothing
end

"""
    wijers_to_rdkit_smiles(smiles::AbstractString) -> String

Translate Wijers' explicit-bond SMILES (Unicode `≡` for triple, `≣` for
quadruple) into the ASCII form RDKit accepts (`#` and `\$` respectively).
Single (`-`) and double (`=`) bonds are already RDKit-compatible.
"""
function wijers_to_rdkit_smiles(smiles::AbstractString)::String
    s = String(smiles)
    s = replace(s, '≡' => '#')
    s = replace(s, '≣' => '\$')
    return s
end

"""
    canonicalize_smiles(smiles::AbstractString) -> String

Round-trip a SMILES string through RDKit (`MolFromSmiles → MolToSmiles`) to obtain
its canonical form. Used to normalise both Wijers' explicit-atom candidates
(`[H]-[O]-[H]`) and standard USPTO entries (`O`) to the same representation before
fingerprinting.

Wijers' Unicode triple/quadruple bond characters (`≡`, `≣`) are translated to
RDKit's ASCII form (`#`, `\$`) before parsing.

Throws `ArgumentError` when RDKit cannot parse the input.
"""
function canonicalize_smiles(smiles::AbstractString)::String
    rdkit_input = wijers_to_rdkit_smiles(smiles)
    mol = _RDKit_Chem[].MolFromSmiles(rdkit_input)
    mol === nothing && throw(ArgumentError("RDKit failed to parse SMILES: $(smiles)"))
    return _RDKit_Chem[].MolToSmiles(mol)
end

"""
    canonicalize_reaction_smiles(rxn_smiles::AbstractString) -> String

Canonicalise a `reactants>>products` reaction SMILES by canonicalising each
molecule independently. Stoichiometric duplicates are preserved (RDKit
convention).
"""
function canonicalize_reaction_smiles(rxn_smiles::AbstractString)::String
    sides = split(String(rxn_smiles), ">>")
    length(sides) == 2 || throw(ArgumentError("Reaction SMILES must contain exactly one '>>': $(rxn_smiles)"))
    canon_side(side) = isempty(side) ? "" :
        join(canonicalize_smiles.(filter(!isempty, split(side, "."))), ".")
    return canon_side(sides[1]) * ">>" * canon_side(sides[2])
end
