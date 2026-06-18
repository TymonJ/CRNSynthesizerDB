using HerbGrammar: ContextSensitiveGrammar, isprobabilistic, init_probabilities!,
                   normalize!
using Serialization

"""
    UsptoSurfaceStats

Surface-level histograms collected from a USPTO reaction corpus by parsing each
unique molecule SMILES with RDKit (explicit hydrogens). Used to estimate
PCFG rule weights for the molecule and reaction grammars.

  - `atom_counts`           — element symbol → number of times an atom of that
                              element appeared (Hs counted, atom-mapping ignored).
  - `bond_order_counts`     — rounded bond order (1, 2, 3, ...) → count.
  - `ring_count_counts`     — number of SSSR rings per molecule → count.
  - `branch_count_counts`   — number of `(` groups per canonical SMILES → count.
  - `chain_length_counts`   — atoms (incl. explicit H) per molecule → count.
  - `mol_list_size_counts`  — |molecule_list| per reaction side → count (each
                              reaction contributes twice, reactant + product).
  - `mol_atom_bag_counts`   — atom-multiset key (e.g. `"C1H4"`, `"H2O1"`) →
                              number of times a molecule with that atomic
                              composition appeared in USPTO. Built from
                              `MoleculeShape.atom_symbols` (with explicit H).
  - `n_molecules_parsed`    — total successfully parsed molecules.
  - `n_molecules_skipped`   — total RDKit parse failures.
  - `n_reactions_parsed`    — total reactions successfully split into
                              reactant/product lists.
"""
struct UsptoSurfaceStats
    atom_counts::Dict{String, Int}
    bond_order_counts::Dict{Int, Int}
    ring_count_counts::Dict{Int, Int}
    branch_count_counts::Dict{Int, Int}
    chain_length_counts::Dict{Int, Int}
    mol_list_size_counts::Dict{Int, Int}
    mol_atom_bag_counts::Dict{String, Int}
    n_molecules_parsed::Int
    n_molecules_skipped::Int
    n_reactions_parsed::Int
end

"""
    _atom_bag_key(atom_symbols) -> String

Canonical "molecular formula"-style key from a vector of atom symbols (each
atom listed once, including explicit H). Sorted alphabetically by element so
"H2O1" matches whether the symbols come in `[O, H, H]` or `[H, O, H]` order.
Used as the per-molecule lookup key for `mol_atom_bag_counts`.
"""
function _atom_bag_key(atom_symbols::AbstractVector{<:AbstractString})::String
    d = Dict{String, Int}()
    for s in atom_symbols
        s_str = String(s)
        d[s_str] = get(d, s_str, 0) + 1
    end
    parts = sort(collect(d); by = first)
    io = IOBuffer()
    for (sym, c) in parts
        print(io, sym, c)
    end
    return String(take!(io))
end

_atom_bag_key(mol::Molecule)::String =
    _atom_bag_key(String[a.name for a in mol.atoms])

function _accumulate_shape!(stats_dicts, shape::MoleculeShape)
    atom_counts, bond_counts, ring_counts, branch_counts, length_counts,
        atom_bag_counts = stats_dicts
    for sym in shape.atom_symbols
        atom_counts[sym] = get(atom_counts, sym, 0) + 1
    end
    for ord in shape.bond_orders
        bond_counts[ord] = get(bond_counts, ord, 0) + 1
    end
    ring_counts[shape.n_rings] = get(ring_counts, shape.n_rings, 0) + 1
    branch_counts[shape.n_branches] = get(branch_counts, shape.n_branches, 0) + 1
    length_counts[shape.n_atoms] = get(length_counts, shape.n_atoms, 0) + 1
    bag_key = _atom_bag_key(shape.atom_symbols)
    atom_bag_counts[bag_key] = get(atom_bag_counts, bag_key, 0) + 1
    return nothing
end

"""
    estimate_uspto_surface_stats(uspto::UsptoSmiles; cache_path=nothing,
                                  show_progress=false) -> UsptoSurfaceStats

Walk every reaction in `uspto`, split into molecules, deduplicate, parse each
unique molecule with RDKit (`MolFromSmiles → AddHs`), and accumulate surface
statistics. Reactant- and product-side molecules are both counted (each
contributes once per reaction it appears in — duplicate molecules across
reactions all contribute).

If `cache_path` is given and the file exists, deserialise from it.
"""
function estimate_uspto_surface_stats(
        uspto::UsptoSmiles;
        cache_path::Union{Nothing, AbstractString} = nothing,
        show_progress::Bool = false
)::UsptoSurfaceStats
    if cache_path !== nothing && isfile(cache_path)
        try
            cached = deserialize(cache_path)
            cached isa UsptoSurfaceStats && return cached
        catch e
            @warn "USPTO surface-stats cache unreadable, recomputing" path=cache_path err=e
        end
    end

    atom_counts    = Dict{String, Int}()
    bond_counts    = Dict{Int, Int}()
    ring_counts    = Dict{Int, Int}()
    branch_counts  = Dict{Int, Int}()
    length_counts  = Dict{Int, Int}()
    mol_list_size_counts = Dict{Int, Int}()
    atom_bag_counts = Dict{String, Int}()
    stats_dicts = (atom_counts, bond_counts, ring_counts, branch_counts,
                   length_counts, atom_bag_counts)

    parsed = 0
    skipped = 0
    n_reactions_parsed = 0
    shape_cache = Dict{String, Union{MoleculeShape, Nothing}}()

    nrxn = length(uspto.rxn_smiles)
    for (i, rxn) in enumerate(uspto.rxn_smiles)
        local reactants, products
        try
            reactants, products = split_reaction_smiles(rxn)
        catch
            continue
        end
        n_reactions_parsed += 1
        mol_list_size_counts[length(reactants)] =
            get(mol_list_size_counts, length(reactants), 0) + 1
        mol_list_size_counts[length(products)] =
            get(mol_list_size_counts, length(products), 0) + 1
        for mol_smiles in Iterators.flatten((reactants, products))
            shape = get!(shape_cache, mol_smiles) do
                parse_molecule_shape(mol_smiles)
            end
            if shape === nothing
                skipped += 1
            else
                _accumulate_shape!(stats_dicts, shape)
                parsed += 1
            end
        end
        if show_progress && i % 5000 == 0
            @info "surface stats" reactions_done=i of=nrxn parsed_mols=parsed
        end
    end

    out = UsptoSurfaceStats(
        atom_counts, bond_counts, ring_counts, branch_counts, length_counts,
        mol_list_size_counts, atom_bag_counts,
        parsed, skipped, n_reactions_parsed
    )
    if cache_path !== nothing
        mkpath(dirname(cache_path))
        serialize(cache_path, out)
    end
    return out
end

# ── Surface stats → grammar log-probabilities ────────────────────────────────

"""
    _count_for_rule(rule, type, stats, atom_set) -> Real

Look up the surface-stats count that should weight `rule` (a value from
`grammar.rules`) given its non-terminal `type` (a value from `grammar.types`).
Returns `0` for any rule the heuristic doesn't recognise — the Laplace pseudo-
count `α` in `log_probs_from_surface_stats` makes those uniform within their
non-terminal.

Semantics per non-terminal:

  - `:atom`      — `"[X]"` rule weighted by `atom_counts[X]` (restricted to
                   `atom_set` if non-`nothing`).
  - `:bond`      — `"-"`, `"="`, `"≡"` weighted by `bond_order_counts[1/2/3]`.
  - `:digit`     — `"d"` weighted by molecules with ≥ d rings (so "1" ≥ "2").
  - `:ringbonds` — `""` (no rings) weighted by `ring_count_counts[0]`; recurse
                   weighted by total ringbond expansions across the corpus.
  - `:branches`  — analogous to `:ringbonds` but for parenthesised branches.
  - `:chain`     — leaf (`atom * ringbonds`) weighted by molecule count;
                   recurse (`SMILES_combine_chain(…)`) weighted by total
                   chain extensions ≈ Σ count × (atoms − 1).
  - `:molecule_list` — recursion (`vcat([molecule], molecule_list)`) weighted
                       by Σ k·c over `mol_list_size_counts` (one recursion per
                       molecule in the list); base case (`Vector{Molecule}()`)
                       weighted by Σ c (= 2 · n_reactions_parsed).
  - `:molecule`  — rule body is a `Molecule` literal; weighted by USPTO's
                   `mol_atom_bag_counts[<atom-bag key>]` — how often a
                   molecule with the same atomic composition (e.g. `C1H4`,
                   `H2O1`) appeared in the corpus.
  - everything else — 0 (Laplace fallback → uniform).
"""
function _count_for_rule(rule, type::Symbol, stats::UsptoSurfaceStats,
                          atom_set::Union{Nothing, Vector{String}};
                          disable_atom_bag::Bool = false,
                          block_counts::Union{Nothing, Dict{Molecule, Int}} = nothing)::Real
    if type === :atom && rule isa AbstractString
        sym = strip(String(rule), ['[', ']'])
        atom_set !== nothing && !(sym in atom_set) && return 0
        return get(stats.atom_counts, sym, 0)

    elseif type === :bond && rule isa AbstractString
        ord = rule == "-" ? 1 : rule == "=" ? 2 : rule == "≡" ? 3 : 0
        ord == 0 && return 0
        return get(stats.bond_order_counts, ord, 0)

    elseif type === :digit && rule isa AbstractString
        d = tryparse(Int, rule)
        d === nothing && return 0
        return sum((c for (k, c) in stats.ring_count_counts if k >= d); init = 0)

    elseif type === :ringbonds
        if rule isa AbstractString && isempty(rule)
            return get(stats.ring_count_counts, 0, 0)
        else
            return sum((c * k for (k, c) in stats.ring_count_counts); init = 0)
        end

    elseif type === :branches
        if rule isa AbstractString && isempty(rule)
            return get(stats.branch_count_counts, 0, 0)
        else
            return sum((c * k for (k, c) in stats.branch_count_counts); init = 0)
        end

    elseif type === :chain
        if rule isa Expr && rule.head === :call &&
           length(rule.args) == 3 && rule.args[1] === :* &&
           rule.args[2] === :atom && rule.args[3] === :ringbonds
            return stats.n_molecules_parsed
        else
            return sum((c * max(n - 1, 0) for (n, c) in stats.chain_length_counts); init = 0)
        end

    elseif type === :molecule_list
        is_recursion = rule isa Expr && rule.head === :call &&
                       length(rule.args) >= 1 && rule.args[1] === :vcat
        if is_recursion
            return sum((k * c for (k, c) in stats.mol_list_size_counts); init = 0)
        else
            return sum((c for (k, c) in stats.mol_list_size_counts); init = 0)
        end

    elseif type === :molecule
        if block_counts !== nothing
            rule isa Molecule || return 0
            return get(block_counts, rule, 0)
        end
        disable_atom_bag && return 0
        rule isa Molecule || return 0
        key = _atom_bag_key(rule)
        return get(stats.mol_atom_bag_counts, key, 0)
    end

    return 0
end

"""
    log_probs_from_surface_stats(grammar, stats; atom_set, α=1.0) -> Vector{Float64}

Compute Laplace-smoothed log-probabilities for every rule in `grammar`,
normalised per non-terminal (so each `:type` block sums to 1 in linear space).
`α` is the Laplace pseudo-count: rules unrecognised by `_count_for_rule`
within a non-terminal end up uniform at `α / (α * n_rules_in_type)`.

Log-probabilities are floored at `log(eps(Float64))` to avoid `-Inf` entering
the MLFS priority queue.
"""
function log_probs_from_surface_stats(
        grammar::ContextSensitiveGrammar,
        stats::UsptoSurfaceStats;
        atom_set::Union{Nothing, Vector{String}} = nothing,
        α::Real = 1.0,
        disable_atom_bag::Bool = false,
        block_counts::Union{Nothing, Dict{Molecule, Int}} = nothing
)::Vector{Float64}
    log_probs = fill(0.0, length(grammar.rules))
    floor_lp = log(eps(Float64))
    for (nt, idxs) in grammar.bytype
        counts = Float64[
            float(_count_for_rule(grammar.rules[i], nt, stats, atom_set;
                                  disable_atom_bag = disable_atom_bag,
                                  block_counts = block_counts)) + α
            for i in idxs
        ]
        total = sum(counts)
        for (i, idx) in enumerate(idxs)
            p = counts[i] / total
            log_probs[idx] = max(log(p), floor_lp)
        end
    end
    return log_probs
end

"""
    set_grammar_log_probabilities!(grammar, log_probs) -> grammar

Attach a precomputed log-probability vector to `grammar`. Length must match
`grammar.rules`. Calls `normalize!` so each non-terminal's children sum to 1
in linear space.
"""
function set_grammar_log_probabilities!(
        grammar::ContextSensitiveGrammar, log_probs::AbstractVector{<:Real}
)
    length(log_probs) == length(grammar.rules) || error(
        "log_probs length $(length(log_probs)) ≠ rules length $(length(grammar.rules))"
    )
    grammar.log_probabilities = collect(Real, log_probs)
    normalize!(grammar)
    return grammar
end

"""
    apply_uniform_log_probabilities!(grammar) -> grammar

Per-non-terminal uniform distribution. Wraps `init_probabilities!` but resets
any existing distribution first so calling this on an already-probabilistic
grammar does the expected thing.
"""
function apply_uniform_log_probabilities!(grammar::ContextSensitiveGrammar)
    grammar.log_probabilities = nothing
    init_probabilities!(grammar)
    return grammar
end

"""
    apply_pcfg!(grammar, settings) -> grammar

Attach log-probabilities to `grammar` based on `settings`. No-op unless
`settings.iterator == MostLikelyFirst`. Source of probabilities, in order:

  1. `settings.options[:pcfg_log_probabilities]` — explicit per-rule vector
  2. `settings.options[:pcfg_surface_stats]` — `UsptoSurfaceStats` (added in D3).
     Optional companion `settings.options[:pcfg_block_counts] =
     Dict{Molecule, Int}` enables per-block weighting for `:molecule` rules
     (Phase 5); when present, it *replaces* the atom-bag formula weighting on
     the `:molecule` non-terminal.
  3. fallback: per-non-terminal uniform
"""
function apply_pcfg!(grammar::ContextSensitiveGrammar, settings::SynthesizerSettings)
    settings.iterator == MostLikelyFirst || return grammar
    opts = settings.options
    if haskey(opts, :pcfg_log_probabilities)
        set_grammar_log_probabilities!(grammar, opts[:pcfg_log_probabilities])
    elseif haskey(opts, :pcfg_surface_stats)
        stats = opts[:pcfg_surface_stats]::UsptoSurfaceStats
        atom_set = get(opts, :pcfg_atom_set, nothing)
        α = Float64(get(opts, :pcfg_alpha, 1.0))
        disable_atom_bag = Bool(get(opts, :pcfg_disable_atom_bag, false))
        block_counts = get(opts, :pcfg_block_counts, nothing)
        log_probs = log_probs_from_surface_stats(grammar, stats;
            atom_set = atom_set, α = α, disable_atom_bag = disable_atom_bag,
            block_counts = block_counts)
        set_grammar_log_probabilities!(grammar, log_probs)
    else
        apply_uniform_log_probabilities!(grammar)
    end
    return grammar
end
