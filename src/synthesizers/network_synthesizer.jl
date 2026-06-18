"""
    molecule_synthesis_grammar(settings, atoms)

Pick the molecule-stage grammar based on `settings.options`:

  - if `:building_blocks => Vector{Molecule}` is supplied, filter the blocks to
    those whose atoms are a subset of the problem's atom set (downstream
    constraints like `BalancedReaction` index atom counts by the problem atoms
    only, so a block with an out-of-scope atom would `KeyError`), then return
    `building_block_grammar(atoms, filtered; fallback=…, settings=settings)`.
    `:bb_fallback` (default `true`) controls union-with-`SMILES_grammar` vs
    pure-vocabulary mode.
  - otherwise return the standard atom-level `SMILES_grammar(atoms; settings)`.

This is the only seam the building-blocks integration needs at the molecule
synthesis stage — `interpret_molecule` already handles both rule shapes.
"""
function molecule_synthesis_grammar(
        settings::SynthesizerSettings, atoms::Vector{Atom}
)
    blocks = get(settings.options, :building_blocks, nothing)
    blocks === nothing && return SMILES_grammar(atoms; settings = settings)
    allowed = Set(a.name for a in atoms)
    filtered = Molecule[bb for bb in blocks if all(a.name in allowed for a in bb.atoms)]
    fb = Bool(get(settings.options, :bb_fallback, true))
    isempty(filtered) && return SMILES_grammar(atoms; settings = settings)
    return building_block_grammar(atoms, filtered; fallback = fb, settings = settings)
end

function synthesize_networks(
        atoms::Vector{Atom}, settings::SynthesizerSettings;
        problem = ProblemDefinition()
)::Vector{ReactionNetwork}
    grammar = network_grammar(atoms; problem = problem, settings = settings)
    apply_pcfg!(grammar, settings)
    iterator = get_iterator(settings, grammar, :network)
    interpreter = x -> interpret_network(x, grammar)

    candidates = Vector{ReactionNetwork}()
    find_programs!(iterator, settings, interpreter, candidates)

    if haskey(settings.options, :unique_candidates) && settings.options[:unique_candidates]
        candidates = unique(candidates)
    end

    return candidates
end

function synthesize_networks(
        molecules::Vector{Molecule},
        settings::SynthesizerSettings;
        problem = ProblemDefinition(),
        job = nothing
)::Vector{ReactionNetwork}
    molecules = filter(molecules) do molecule
        return !(molecule in problem.known_molecules)
    end
    grammar = network_grammar(molecules; problem = problem, settings = settings)
    apply_pcfg!(grammar, settings)

    iterator = get_iterator(settings, grammar, :network)
    interpreter = x -> interpret_network(x, grammar)

    candidates = Vector{ReactionNetwork}()
    find_programs!(iterator, settings, interpreter, candidates)

    if haskey(settings.options, :unique_candidates) && settings.options[:unique_candidates]
        candidates = unique(candidates)
    end

    return candidates
end

function synthesize_networks(
        reactions::Vector{Reaction}, settings::SynthesizerSettings;
        problem = ProblemDefinition()
)::Vector{ReactionNetwork}
    grammar = network_grammar(reactions; problem = problem, settings = settings)
    apply_pcfg!(grammar, settings)
    iterator = get_iterator(settings, grammar, :network)
    interpreter = x -> interpret_network(x, grammar)

    candidates = Vector{ReactionNetwork}()
    find_programs!(iterator, settings, interpreter, candidates)

    if haskey(settings.options, :unique_candidates) && settings.options[:unique_candidates]
        candidates = unique(candidates)
    end

    return candidates
end

function synthesize_networks(
        problem::ProblemDefinition, settings::SynthesizerSettings
)::Vector{ReactionNetwork}
    return synthesize_networks(get_atoms(problem), settings; problem = problem)
end

function synthesize_networks(
        problem::ProblemDefinition,
        molecule_settings::SynthesizerSettings,
        network_settings::SynthesizerSettings;
        initial_molecules_count::Int = 100,
        pbar = nothing
)
    molecule_job = nothing
    network_job = nothing
    if !isnothing(pbar)
        molecule_job = addjob!(pbar)
        network_job = addjob!(pbar)
    end

    start_time = time()

    molecules = Set{Molecule}()
    molecule_grammar = molecule_synthesis_grammar(molecule_settings, get_atoms(problem))
    apply_pcfg!(molecule_grammar, molecule_settings)
    molecule_iterator = get_iterator(molecule_settings, molecule_grammar, :molecule)

    networks = Vector{ReactionNetwork}()

    function run_network_search!()::Bool
        networks_grammar = network_grammar(
            collect(molecules); problem = problem, settings = network_settings
        )
        apply_pcfg!(networks_grammar, network_settings)
        network_iterator = get_iterator(network_settings, networks_grammar, :network)
        for network_program in network_iterator
            network = interpret_network(network_program, networks_grammar)

            push!(networks, network)

            if !isnothing(pbar)
                update!(network_job)
                yield()
            end

            if check_stop_condition(network_settings, start_time, networks, network)
                return true
            end
        end
        return false
    end

    stop_condition = false
    network_search_ran = false
    for molecule_program in molecule_iterator
        molecule = interpret_molecule(molecule_program, molecule_grammar)

        if !(molecule in problem.known_molecules)
            push!(molecules, molecule)

            if !isnothing(pbar)
                update!(molecule_job)
                yield()
            end
        end

        if length(molecules) < initial_molecules_count &&
           !check_stop_condition(molecule_settings, start_time, molecules, molecule)
            continue
        end

        network_search_ran = true
        stop_condition = run_network_search!()

        if stop_condition ||
           check_stop_condition(molecule_settings, start_time, molecules, molecule)
            break
        end
    end

    # Pool-exhaust fallback: if the molecule iterator was exhausted before the
    # pool ever reached `initial_molecules_count` (e.g. pure-vocabulary mode with
    # fewer in-scope blocks than the threshold), the network search above never
    # ran. Fire it once on whatever molecules were collected so the cell still
    # produces candidates instead of returning an empty stream.
    if !stop_condition && !network_search_ran && !isempty(molecules)
        run_network_search!()
    end

    if !isnothing(pbar)
        removejob!(pbar, molecule_job)
        removejob!(pbar, network_job)
    end

    if haskey(network_settings.options, :unique_candidates) &&
       network_settings.options[:unique_candidates]
        networks = unique(networks)
    end

    return networks, molecules
end

function synthesize_networks_2(
        problem::ProblemDefinition,
        reaction_settings::SynthesizerSettings,
        network_settings::SynthesizerSettings;
        initial_reactions_count::Int = 100,
        pbar = nothing
)
    reaction_job = nothing
    network_job = nothing
    if !isnothing(pbar)
        reaction_job = addjob!(pbar)
        network_job = addjob!(pbar)
    end

    start_time = time()

    reactions = Set{Reaction}()
    reactions_grammar = reaction_grammar(get_atoms(problem); settings = reaction_settings)
    apply_pcfg!(reactions_grammar, reaction_settings)
    reaction_iterator = get_iterator(reaction_settings, reactions_grammar, :reaction)

    networks = Vector{ReactionNetwork}()

    stop_condition = false
    for reaction_program in reaction_iterator
        reaction = interpret_reaction(reaction_program, reactions_grammar)
        push!(reactions, reaction)
        if !isnothing(pbar)
            update!(reaction_job)
            yield()
        end
        if length(reactions) < initial_reactions_count &&
           !check_stop_condition(reaction_settings, start_time, reactions, reaction)
            continue
        end

        networks_grammar = network_grammar(
            collect(reactions); problem = problem, settings = network_settings
        )
        apply_pcfg!(networks_grammar, network_settings)
        network_iterator = get_iterator(network_settings, networks_grammar, :network)
        for network_program in network_iterator
            network = interpret_network(network_program, networks_grammar)

            push!(networks, network)

            if !isnothing(pbar)
                update!(network_job)
                yield()
            end

            if check_stop_condition(network_settings, start_time, networks, network)
                stop_condition = true
                break
            end
        end

        if stop_condition ||
           check_stop_condition(reaction_settings, start_time, reactions, reaction)
            break
        end
    end

    if !isnothing(pbar)
        removejob!(pbar, reaction_job)
        removejob!(pbar, network_job)
    end

    if haskey(network_settings.options, :unique_candidates) &&
       network_settings.options[:unique_candidates]
        networks = unique(networks)
    end

    return networks, reactions
end

function synthesize_networks(
        problem::ProblemDefinition,
        molecule_settings::SynthesizerSettings,
        reaction_settings::SynthesizerSettings,
        network_settings::SynthesizerSettings;
        initial_molecules_count::Int = 10,
        initial_reactions_count::Int = 1000,
        pbar = nothing
)
    start_time = time()

    molecules = Set{Molecule}()
    for molecule in problem.known_molecules
        push!(molecules, molecule)
    end
    for molecule in get_molecules(problem)
        push!(molecules, molecule)
    end
    check_stop_condition(
        molecule_settings, start_time, molecules, nothing; check_all_candidates = true
    )

    molecule_grammar = molecule_synthesis_grammar(molecule_settings, get_atoms(problem))
    apply_pcfg!(molecule_grammar, molecule_settings)
    molecule_iterator = get_iterator(molecule_settings, molecule_grammar, :molecule)

    reactions = Vector{Reaction}()

    networks = Vector{ReactionNetwork}()

    stop_condition = false
    for molecule_program in molecule_iterator
        molecule = interpret_molecule(molecule_program, molecule_grammar)
        push!(molecules, molecule)

        if length(molecules) < initial_molecules_count &&
           !check_stop_condition(molecule_settings, start_time, molecules, molecule)
            continue
        end

        reactions_grammar = reaction_grammar(
            collect(molecules); settings = reaction_settings)
        apply_pcfg!(reactions_grammar, reaction_settings)
        reaction_iterator = get_iterator(reaction_settings, reactions_grammar, :reaction)
        for reaction_program in reaction_iterator
            reaction = interpret_reaction(reaction_program, reactions_grammar)
            push!(reactions, reaction)

            # molecules = Set(synthesize_molecules(get_atoms(problem), molecule_settings))
            # for molecule in get_molecules(problem)
            #     push!(molecules, molecule)
            # end
            # reactions = synthesize_reactions(unique(molecules), reaction_settings)

            if length(reactions) < initial_reactions_count &&
               !check_stop_condition(reaction_settings, start_time, reactions, reaction)
                # if length(reactions) < initial_reactions_count
                continue
            end

            # println("Found $(length(reactions)) reactions so far.")

            networks_grammar = network_grammar(
                collect(reactions); problem = problem, settings = network_settings
            )
            apply_pcfg!(networks_grammar, network_settings)
            network_iterator = get_iterator(network_settings, networks_grammar, :network)
            for network_program in network_iterator
                network = interpret_network(network_program, networks_grammar)

                push!(networks, network)

                if check_stop_condition(network_settings, start_time, networks, network)
                    stop_condition = true
                    break
                end
            end

            if stop_condition ||
               check_stop_condition(reaction_settings, start_time, reactions, reaction)
                break
            end
        end

        if stop_condition ||
           check_stop_condition(molecule_settings, start_time, molecules, molecule)
            break
        end
    end

    if haskey(network_settings.options, :unique_candidates) &&
       network_settings.options[:unique_candidates]
        networks = unique(networks)
    end

    # TEMP
    return networks, reactions, molecules
    # return networks
end
