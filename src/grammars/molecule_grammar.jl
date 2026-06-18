function SMILES_combine_chain(bond, structure, chain)
    structure * bond * chain
end

function SMILES_grammar(
        atoms::Vector{Atom}; settings::SynthesizerSettings = SynthesizerSettings()
)
    grammar = @csgrammar begin
        molecule = chain

        chain = atom * ringbonds
        chain = SMILES_combine_chain(bond, structure, chain)
        # chain = structure * bond * chain

        structure = atom * ringbonds * branches

        branch = "(" * bond * chain * ")"
        branches = ""
        branches = branch * branches

        ringbond = bond * digit
        ringbonds = ""
        ringbonds = ringbond * ringbonds

        digit = "1" | "2" # | "3" | "4" | "5" | "6" | "7" | "8" | "9"

        bond = "-" | "=" | "≡" # | "≣"
    end

    for atom in atoms
        atom_str = "[" * string(atom) * "]"
        grammar = add_rule!(grammar, :(atom = $atom_str))
    end

    if !(
        haskey(settings.options, :disable_valid_smiles) &&
        settings.options[:disable_valid_smiles]
    )
        atom_dict, bond_dict = generate_atom_bond_dicts(grammar)
        digit_to_grammar = generate_digit_to_grammar(grammar)
        grammar_data = GrammarData(atom_dict, bond_dict, digit_to_grammar)
        addconstraint!(grammar, ValidSMILES(grammar_data))
    end

    # Make the ringbonds list tail ended
    addconstraint!(grammar, Ordered((@c_rulenode 10{a, 10{b, c}}), [:a, :b]))
    addconstraint!(grammar, Forbidden((@c_rulenode 10{a, 10{a, c}})))

    return grammar
end

"""
    building_block_grammar(atoms, blocks; fallback=true, settings=…)

Molecule-synthesis grammar whose `:molecule` non-terminal includes one
terminal-literal rule per `Molecule` in `blocks` (the USPTO-derived building-
block vocabulary).

  - `fallback=true` — union with `SMILES_grammar(atoms; settings)`. The
    search can either pick a building-block terminal or fall back to
    atom-level chain construction. ValidSMILES + ordering constraints from
    `SMILES_grammar` remain active for the chain path; the block rules are
    leaves so the constraints don't touch them.
  - `fallback=false` — pure-vocabulary mode. The grammar contains only
    `:molecule = <block>` rules. The search picks one block per program; no
    atom-level fallback. Lighter grammar but molecules outside the vocabulary
    are unreachable.

`interpret_molecule` already returns `rule` directly when `rule isa Molecule`
(`src/interpreters/molecule_interpreter.jl`), so no interpreter changes are
needed regardless of mode.
"""
function building_block_grammar(
        atoms::Vector{Atom},
        blocks::Vector{Molecule};
        fallback::Bool = true,
        settings::SynthesizerSettings = SynthesizerSettings()
)
    grammar = fallback ?
        SMILES_grammar(atoms; settings = settings) :
        ContextSensitiveGrammar()

    for bb in blocks
        add_rule!(grammar, :(molecule = $bb))
    end

    return grammar
end
