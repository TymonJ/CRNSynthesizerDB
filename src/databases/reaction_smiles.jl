"""
    reaction_smiles(reaction::Reaction) -> String

Convert a Wijers `Reaction` into a `reactants>>products` SMILES string in
RDKit/USPTO convention. Stoichiometric coefficients are conveyed by *duplicating
molecules* (e.g. `2 H₂` becomes `[H]-[H].[H]-[H]`); reaction SMILES has no
syntax for explicit coefficients.

Empty sides are emitted as the empty string, so a degradation reaction
`A → ∅` round-trips to `"<A>>>"`.
"""
function reaction_smiles(reaction::Reaction)::String
    lhs = String[s for (n, m) in reaction.inputs  for s in fill(to_SMILES(m), n)]
    rhs = String[s for (n, m) in reaction.outputs for s in fill(to_SMILES(m), n)]
    return join(lhs, ".") * ">>" * join(rhs, ".")
end
