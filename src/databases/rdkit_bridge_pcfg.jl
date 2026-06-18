using PyCall

const _RDKit_Chem_PCFG = Ref{PyObject}()
const _RDKit_RxnReactions = Ref{PyObject}()

function __init_rdkit_bridge_pcfg__()
    _RDKit_Chem_PCFG[]    = pyimport("rdkit.Chem")
    _RDKit_RxnReactions[] = pyimport("rdkit.Chem.rdChemReactions")
    return nothing
end

"""
    MoleculeShape

Lightweight summary of one molecule's structural surface used for PCFG weight
estimation. All fields are derived from the RDKit-parsed molecule with
explicit hydrogens added (so H counts match the Wijers grammar's explicit-H
representation).
"""
struct MoleculeShape
    atom_symbols::Vector{String}    # one entry per atom (with explicit H)
    bond_orders::Vector{Int}        # rounded bond.GetBondTypeAsDouble()
    n_rings::Int                    # SSSR ring count
    n_branches::Int                 # parenthesis groups in canonical SMILES
    n_atoms::Int                    # length(atom_symbols)
end

"""
    parse_molecule_shape(smiles) -> Union{MoleculeShape, Nothing}

Parse one molecule SMILES with RDKit, add explicit hydrogens, and return its
surface shape. Returns `nothing` on parse failure (RDKit returns None) so
callers can skip without crashing the batch.
"""
function parse_molecule_shape(smiles::AbstractString)::Union{MoleculeShape, Nothing}
    chem = _RDKit_Chem_PCFG[]
    mol = chem.MolFromSmiles(String(smiles))
    mol === nothing && return nothing
    mol_h = chem.AddHs(mol)
    # Kekulize so aromatic bonds resolve to alternating single/double
    # (otherwise RDKit reports 1.5 which rounds to 2 and inflates doubles).
    try
        chem.Kekulize(mol_h, clearAromaticFlags = true)
    catch
        # leave as aromatic if kekulization fails (rare, e.g. exotic ring systems)
    end

    atoms_py = mol_h.GetAtoms()
    atom_symbols = String[a.GetSymbol() for a in atoms_py]

    bonds_py = mol_h.GetBonds()
    bond_orders = Int[round(Int, b.GetBondTypeAsDouble()) for b in bonds_py]

    ring_info = mol_h.GetRingInfo()
    n_rings = pyconvert_int(ring_info.NumRings())

    canon = chem.MolToSmiles(mol)  # use no-H form for branch counting
    n_branches = count('(', canon)

    return MoleculeShape(atom_symbols, bond_orders, n_rings, n_branches, length(atom_symbols))
end

# small helper — PyCall returns Python ints which become Julia Ints under most
# operations, but a few PyObject paths leak through; force conversion
pyconvert_int(x) = x isa Integer ? Int(x) : Int(pycall(pybuiltin("int"), Int, x))

"""
    molecule_from_smiles(smiles) -> Union{Molecule, Nothing}

Convert a standard SMILES string into the internal `Molecule` representation
(explicit hydrogens, integer bond orders). Returns `nothing` on RDKit parse
failure, kekulisation failure, or any atom with non-zero formal charge or
isotope label (the internal `Atom` type cannot carry that information).

Designed to make USPTO-derived molecules canonicalise identically to the
hand-written fixtures used in the benchmarks (so `==` succeeds via
`to_SMILES`).
"""
function molecule_from_smiles(smiles::AbstractString)::Union{Molecule, Nothing}
    chem = _RDKit_Chem_PCFG[]
    mol = chem.MolFromSmiles(String(smiles))
    mol === nothing && return nothing
    mol_h = chem.AddHs(mol)
    try
        chem.Kekulize(mol_h, clearAromaticFlags = true)
    catch
        return nothing
    end

    atoms_py = mol_h.GetAtoms()
    atoms = Atom[]
    for a in atoms_py
        pyconvert_int(a.GetFormalCharge()) == 0 || return nothing
        pyconvert_int(a.GetIsotope())      == 0 || return nothing
        push!(atoms, Atom(String(a.GetSymbol())))
    end

    bonds = Bond[]
    for b in mol_h.GetBonds()
        ord = round(Int, b.GetBondTypeAsDouble())
        bt = if ord == 1
            single
        elseif ord == 2
            double
        elseif ord == 3
            triple
        elseif ord == 4
            quadruple
        else
            return nothing
        end
        from_idx = pyconvert_int(b.GetBeginAtomIdx()) + 1
        to_idx   = pyconvert_int(b.GetEndAtomIdx()) + 1
        push!(bonds, Bond(from_idx, to_idx, bt))
    end

    return Molecule(atoms, bonds)
end

"""
    split_reaction_smiles(rxn_smiles) -> Tuple{Vector{String}, Vector{String}}

Split a `"reactants>>products"` reaction SMILES into the molecule SMILES on
each side. Empty (whitespace-only) molecules are dropped.
"""
function split_reaction_smiles(rxn_smiles::AbstractString)::Tuple{Vector{String}, Vector{String}}
    sides = split(String(rxn_smiles), ">>")
    length(sides) == 2 || throw(ArgumentError(
        "Reaction SMILES must contain exactly one '>>': $(rxn_smiles)"))
    splitside(s) = String.(filter(!isempty, split(s, ".")))
    return splitside(sides[1]), splitside(sides[2])
end
