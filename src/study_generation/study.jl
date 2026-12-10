module Study

import Dates
import YAML
import CSV
import JLD2
import DataFrames
import SHA
import UUIDs
import Random

include("config_writer.jl")
include("provenance.jl")
include("jobs.jl")
include("templates.jl")

export generate_study

const DEFAULT_TEMPLATE = "config.yaml"

const MANIFEST_METADATA = ("project", "study_id", "template", "simulation", "replica", "config", "output_file", "config_sha256")
const CORE_FIELDS = [
    "system.beta", "system.ensemble", "lattice.geometry", "lattice.extent", "lattice.pbc",
    "model.family", "model.nspecies", "model.hopping.kind", "model.hopping.J",
    "model.hopping.alpha", "model.hopping.distance_cutoff", "model.onsite.U", "model.onsite.mu",
    "model.density_density.kind", "model.density_density.V", "model.density_density.alpha",
    "model.density_density.distance_cutoff", "model.disorder.kind", "model.disorder.strength",
    "model.disorder.distribution", "model.disorder.seed", "worldlines.initial_density",
    "worldlines.maxocc", "worldlines.init_seed", "run.seed", "run.blocks",
    "run.samples_per_block", "run.burnin_blocks", "sampler.multiworm_order",
]

function get_field(config, path)
    node = config
    for part in split(path, '.')
        node isa AbstractDict && haskey(node, part) || return missing
        node = node[part]
    end
    node
end

# Keep scalar columns directly usable; encode structured values as YAML cells.
manifest_value(value) = value === nothing || ismissing(value) ? missing :
    value isa AbstractDict || value isa AbstractVector ? strip(YAML.write(value)) : value

function result_path(config, simulation)
    value = get_field(config, "run.output_file")
    (ismissing(value) || value === nothing) && return missing
    value isa AbstractString && !isempty(strip(value)) ||
        throw(ArgumentError("run.output_file must be a nonempty path"))
    isabspath(value) ? normpath(value) : normpath(joinpath(simulation, value))
end

function check_destination(destination, overwrite)
    if ispath(destination) || islink(destination)
        overwrite || throw(ArgumentError("Output already exists: $destination; use overwrite=true to replace it"))
        !islink(destination) && isdir(destination) ||
            throw(ArgumentError("overwrite requires a directory, not a file or symlink: $destination"))
    end
end

function mapping(value, label)
    value isa AbstractDict || throw(ArgumentError("$label must be a mapping"))
    all(k -> k isa AbstractString, keys(value)) ||
        throw(ArgumentError("$label must have string keys"))
    value
end

function set_field!(config, path, value)
    parts = split(path, '.')
    any(isempty, parts) && throw(ArgumentError("Invalid field path: $path"))
    node = config
    for part in parts[1:end-1]
        node isa AbstractDict && haskey(node, part) ||
            throw(ArgumentError("Unknown field path: $path"))
        node = node[part]
    end
    node isa AbstractDict && haskey(node, last(parts)) ||
        throw(ArgumentError("Unknown field path: $path"))
    old = node[last(parts)]
    # Null-valued template fields deliberately allow a user-specified type.
    compatible = old === nothing || value === nothing ||
        (old isa Bool ? value isa Bool :
         old isa Integer ? value isa Integer && !(value isa Bool) :
         old isa Number ? value isa Number && !(value isa Bool) :
         old isa AbstractString ? value isa AbstractString :
         old isa AbstractVector ? value isa AbstractVector :
         old isa AbstractDict ? value isa AbstractDict : false)
    compatible || throw(ArgumentError("Incompatible value type for $path"))
    node[last(parts)] = deepcopy(value)
end

"""Validate the study power law and normalize its parameters to `Float64`."""
function parse_beta_scaling(value)
    scaling = mapping(value, "beta_scaling")
    Set(keys(scaling)) == Set(("kind", "A", "z")) ||
        throw(ArgumentError("beta_scaling must contain exactly kind, A, and z"))
    isequal(scaling["kind"], "power_law") ||
        throw(ArgumentError("beta_scaling.kind must be power_law"))
    A, z = scaling["A"], scaling["z"]
    A isa Real && !(A isa Bool) && isfinite(Float64(A)) && Float64(A) > 0 ||
        throw(ArgumentError("beta_scaling.A must be finite and positive"))
    z isa Real && !(z isa Bool) && isfinite(Float64(z)) ||
        throw(ArgumentError("beta_scaling.z must be finite"))
    return (A=Float64(A), z=Float64(z) + 0.0)
end

"""Apply β = A L^z to the expanded configuration, where `lattice.extent == [L]`."""
function apply_beta_scaling!(config, scaling)
    extent = get_field(config, "lattice.extent")
    extent isa AbstractVector && length(extent) == 1 &&
        only(extent) isa Integer && !(only(extent) isa Bool) && only(extent) > 0 ||
        throw(ArgumentError("beta_scaling requires lattice.extent to contain one positive integer"))
    beta = scaling.A * Float64(only(extent))^scaling.z
    isfinite(beta) && beta > 0 ||
        throw(ArgumentError("beta_scaling produced a nonpositive or nonfinite beta for L=$(only(extent))"))
    config["system"]["beta"] = beta
end

"""
    generate_study(path; overwrite=false, validate_config=nothing) -> String

Generate `sim1/config.yaml`, etc. from a study YAML file. Relative paths are
resolved against the study file. A nonblank `project` string is required and
stored in the study snapshot and manifest, not in simulation configs.
Writes a native DataFrame under the `manifest` key in `manifest.jld2`, plus
`manifest.csv` with structured values serialized as YAML cells. The `template`
column records the bundled name (including its group) or absolute custom path.
Each study also includes `jobfile` and all bundled `.slurm` launchers.
Ordinary sweep paths are sorted alphabetically. `correlated_sweeps` is a list
of nonempty field mappings whose equal-length value lists advance together.
These groups follow ordinary sweep paths in their listed order; independent
axes form a Cartesian product, with the last axis varying fastest.
Optional `beta_scaling` with `kind: power_law` computes `system.beta` as
`A * L^z` from the final one-dimensional lattice extent `L`.
`replicas` repeats each combination, randomizing
`run.seed` by default; `randomize_seeds` selects which of the three seed fields
to randomize. Without these options, seeds are preserved unless explicitly overridden.
An optional `validate_config(config)` callback validates each configuration
dictionary before any output is written; it must throw on invalid input.
Returns the absolute output directory. Set `overwrite=true` to replace an existing
directory and all its contents after generation succeeds. Files and symlinks are rejected.
"""
function generate_study(path::AbstractString; overwrite::Bool=false, validate_config=nothing)
    _generate_study(path; overwrite, validate_config)
end

"""Generate a study with an optional internal configuration-resolution step."""
function _generate_study(path::AbstractString; overwrite::Bool=false, validate_config=nothing,
                         resolve_config=nothing, extra_allowed=())
    source = abspath(path)
    study_text = read(source, String)
    study = mapping(YAML.load(study_text), "Study")
    allowed = ("project", "template", "output_dir", "overrides", "sweep", "correlated_sweeps", "beta_scaling", "replicas", "randomize_seeds", "seed_generation_seed", "multiwormqmc_path", "jobs", "append_date", extra_allowed...)
    for key in keys(study)
        key in allowed || throw(ArgumentError("Unknown study option: $key"))
    end
    project = get(study, "project", nothing)
    project isa AbstractString && !isempty(strip(project)) ||
        throw(ArgumentError("project must be a nonempty string"))
    output = get(study, "output_dir", nothing)
    output isa AbstractString && !isempty(strip(output)) ||
        throw(ArgumentError("output_dir must be a nonempty path"))
    resolve(p) = abspath(joinpath(dirname(source), p))
    append_date = get(study, "append_date", true)
    append_date isa Bool || throw(ArgumentError("append_date must be true or false"))
    date_suffix = append_date ? "_" * string(Dates.today()) : ""
    destination = append_date ? rstrip(normpath(resolve(output)), '/') * date_suffix : resolve(output)
    if append_date && haskey(study, "jobs")
        jobs = mapping(study["jobs"], "jobs")
        if haskey(jobs, "run_dir")
            run_dir = jobs["run_dir"]
            run_dir isa AbstractString && isabspath(run_dir) ||
                throw(ArgumentError("jobs.run_dir must be an absolute execution directory"))
            jobs["run_dir"] = rstrip(normpath(run_dir), '/') * date_suffix
        end
    end
    check_destination(destination, overwrite)
    template_path = get(study, "template", DEFAULT_TEMPLATE)
    template_path isa AbstractString && !isempty(strip(template_path)) ||
        throw(ArgumentError("template must be a nonempty filename or path"))
    if is_bundled_template_reference(template_path)
        template_path = resolve_bundled_template(template_path)
        template_name = relpath(template_path, CONFIG_TEMPLATE_DIR)
    else
        template_path = resolve(template_path)
        template_name = template_path
    end
    template_text = read(template_path, String)
    template = mapping(YAML.load(template_text), "Template")
    beta_scaling = haskey(study, "beta_scaling") ? parse_beta_scaling(study["beta_scaling"]) : nothing
    if beta_scaling !== nothing
        beta = get_field(template, "system.beta")
        beta isa Real && !(beta isa Bool) ||
            throw(ArgumentError("beta_scaling requires a numeric system.beta in the template"))
    end
    overrides = mapping(get(study, "overrides", Dict()), "overrides")
    sweep = mapping(get(study, "sweep", Dict()), "sweep")
    correlated_sweeps = get(study, "correlated_sweeps", [])
    correlated_sweeps isa AbstractVector ||
        throw(ArgumentError("correlated_sweeps must be a list of field mappings"))
    for (i, group) in enumerate(correlated_sweeps)
        mapping(group, "Correlated sweep group $i")
        isempty(group) && throw(ArgumentError("Correlated sweep group $i must not be empty"))
    end
    fields = vcat(collect(keys(overrides)), collect(keys(sweep)))
    for group in correlated_sweeps
        append!(fields, keys(group))
    end
    sort!(fields)
    for field in fields
        field in MANIFEST_METADATA &&
            throw(ArgumentError("Field path conflicts with manifest metadata: $field"))
        if beta_scaling !== nothing
            field == "beta_scaling" &&
                throw(ArgumentError("Field path conflicts with manifest metadata: $field"))
            (field == "system.beta" || startswith("system.beta", field * ".") ||
             startswith(field, "system.beta.")) &&
                throw(ArgumentError("Field $field conflicts with beta_scaling"))
        end
    end
    for (i, field) in enumerate(fields), other in fields[i+1:end]
        field == other && throw(ArgumentError(
            "Field $field appears more than once across overrides, sweep, and correlated_sweeps"))
        startswith(other, field * ".") &&
            throw(ArgumentError("Overlapping field paths: $field and $other"))
    end
    replicas = get(study, "replicas", 1)
    replicas isa Integer && !(replicas isa Bool) && 1 <= replicas <= typemax(Int) ||
        throw(ArgumentError("replicas must be a positive integer"))
    haskey(study, "randomize_seeds") && !haskey(study, "replicas") &&
        throw(ArgumentError("randomize_seeds requires replicas"))
    seed_fields = get(study, "randomize_seeds", haskey(study, "replicas") ? ["run.seed"] : String[])
    valid_seeds = ("run.seed", "worldlines.init_seed", "model.disorder.seed")
    seed_fields isa AbstractVector && all(f -> f isa AbstractString && f in valid_seeds, seed_fields) ||
        throw(ArgumentError("randomize_seeds must be a list of supported seed paths"))
    haskey(study, "replicas") && isempty(seed_fields) &&
        throw(ArgumentError("randomize_seeds must select at least one seed field"))
    length(unique(seed_fields)) == length(seed_fields) ||
        throw(ArgumentError("randomize_seeds contains duplicate fields"))
    for seed_field in seed_fields
        for field in fields
            (field == seed_field || startswith(seed_field, field * ".") || startswith(field, seed_field * ".")) &&
                throw(ArgumentError("Randomized seed $seed_field conflicts with override or sweep $field"))
        end
        set_field!(deepcopy(template), seed_field, 1)
    end
    # A private RNG avoids changing the caller's default RNG state.
    generation_seed = get(study, "seed_generation_seed", nothing)
    if haskey(study, "seed_generation_seed")
        haskey(study, "replicas") || throw(ArgumentError("seed_generation_seed requires replicas"))
        generation_seed isa Integer && !(generation_seed isa Bool) && 0 <= generation_seed <= typemax(Int) ||
            throw(ArgumentError("seed_generation_seed must be a nonnegative integer fitting Int"))
    end
    seed_rng = generation_seed === nothing ? Random.Xoshiro() : Random.Xoshiro(generation_seed)
    used_seeds = Set{Int}()
    function fresh_seed()
        while true
            seed = rand(seed_rng, 1:typemax(Int))
            if !(seed in used_seeds)
                push!(used_seeds, seed)
                return seed
            end
        end
    end
    base = deepcopy(template)
    for field in sort!(collect(keys(overrides)))
        set_field!(base, field, overrides[field])
    end
    # Each ordinary field is one axis; each correlated group is one joint axis.
    sweep_axes = AbstractDict[Dict(field => sweep[field]) for field in sort!(collect(keys(sweep)))]
    append!(sweep_axes, correlated_sweeps)
    axis_fields = [sort!(collect(keys(axis))) for axis in sweep_axes]
    for (i, axis) in enumerate(sweep_axes)
        for field in axis_fields[i]
            values = axis[field]
            values isa AbstractVector && !isempty(values) ||
                throw(ArgumentError("Sweep $field must be a nonempty list of values"))
            length(values) == length(axis[first(axis_fields[i])]) || throw(ArgumentError(
                "Correlated sweep group $(i - length(sweep)) must have equal-length value lists"))
            for value in values
                set_field!(deepcopy(base), field, value)
            end
        end
    end

    configs = Any[]
    replica_numbers = Int[]
    config_metadata = Dict{String,Any}[]
    function expand(config, index)
        if index > length(sweep_axes)
            beta_scaling === nothing || apply_beta_scaling!(config, beta_scaling)
            for replica in 1:replicas
                instance = deepcopy(config)
                for field in seed_fields
                    set_field!(instance, field, fresh_seed())
                end
                resolved = resolve_config === nothing ?
                    (config=instance, manifest=Dict{String,Any}()) : resolve_config(instance)
                resolved isa NamedTuple && haskey(resolved, :config) &&
                    haskey(resolved, :manifest) || throw(ArgumentError(
                    "Configuration resolution must return config and manifest"))
                resolved.config isa AbstractDict ||
                    throw(ArgumentError("Resolved config must be a mapping"))
                metadata = mapping(resolved.manifest, "Resolved manifest fields")
                validate_config === nothing || validate_config(deepcopy(resolved.config))
                push!(configs, resolved.config)
                push!(replica_numbers, replica)
                push!(config_metadata, deepcopy(metadata))
            end
            return
        end
        axis = sweep_axes[index]
        paths = axis_fields[index]
        for row in eachindex(axis[first(paths)])
            next = deepcopy(config)
            for field in paths
                set_field!(next, field, axis[field][row])
            end
            expand(next, index + 1)
        end
    end
    expand(base, 1)
    study_id = string(UUIDs.uuid4())
    simulations = ["sim$i" for i in eachindex(configs)]
    config_texts = [config_yaml(config) for config in configs]
    manifest = DataFrames.DataFrame(
        project=fill(project, length(configs)),
        study_id=fill(study_id, length(configs)),
        template=fill(template_name, length(configs)),
        simulation=simulations,
        replica=replica_numbers,
        config=["$simulation/config.yaml" for simulation in simulations],
        output_file=[result_path(config, simulation) for (config, simulation) in zip(configs, simulations)],
        config_sha256=[bytes2hex(SHA.sha256(text)) for text in config_texts],
    )
    for field in unique(vcat(CORE_FIELDS, fields))
        manifest[!, field] = [deepcopy(get_field(config, field)) for config in configs]
    end
    if beta_scaling !== nothing
        label = "(power_law, $(beta_scaling.A), $(beta_scaling.z))"
        manifest[!, "beta_scaling"] = fill(label, length(configs))
    end
    metadata_fields = isempty(config_metadata) ? String[] : sort!(collect(keys(first(config_metadata))))
    for metadata in config_metadata
        sort!(collect(keys(metadata))) == metadata_fields || throw(ArgumentError(
            "Resolved manifest fields must be identical for every configuration"))
    end
    for field in metadata_fields
        field in names(manifest) &&
            throw(ArgumentError("Resolved manifest field conflicts with existing field: $field"))
        manifest[!, field] = [deepcopy(metadata[field]) for metadata in config_metadata]
    end
    csv_manifest = DataFrames.DataFrame()
    for field in names(manifest)
        csv_manifest[!, field] = manifest_value.(manifest[!, field])
    end

    jobfile = jobfile_text(study, destination, simulations)
    provenance = software_provenance(study, source)
    provenance["study_id"] = study_id

    # Stage the complete study before publishing it to the requested location.
    mkpath(dirname(destination))
    staging = mktempdir(dirname(destination); prefix=".wormweaver-")
    try
        write(joinpath(staging, "study.yaml"), study_text)
        write(joinpath(staging, "jobfile"), jobfile)
        slurm_dir = joinpath(@__DIR__, "..", "..", "templates", "slurm")
        for name in sort(readdir(slurm_dir))
            template = joinpath(slurm_dir, name)
            endswith(name, ".slurm") && isfile(template) || continue
            cp(template, joinpath(staging, name))
        end
        YAML.write_file(joinpath(staging, "provenance.yaml"), provenance)
        write(joinpath(staging, "template.yaml"), template_text)
        for (i, config) in enumerate(configs)
            folder = joinpath(staging, "sim$i")
            mkdir(folder)
            write(joinpath(folder, "config.yaml"), config_texts[i])
        end
        JLD2.jldsave(joinpath(staging, "manifest.jld2"); manifest)
        CSV.write(joinpath(staging, "manifest.csv"), csv_manifest)
        check_destination(destination, overwrite)
        if isdir(destination)
            # Retain the old directory until publication succeeds; restore on error.
            backup_root = mktempdir(dirname(destination); prefix=".wormweaver-backup-")
            backup = joinpath(backup_root, "previous")
            try
                mv(destination, backup; force=false)
                try
                    mv(staging, destination; force=false)
                catch
                    mv(backup, destination; force=false)
                    rethrow()
                end
                rm(backup; recursive=true)
            finally
                # If recovery failed, leave the backup available for recovery.
                isempty(readdir(backup_root)) && rm(backup_root)
            end
        else
            mv(staging, destination; force=false)
        end
    finally
        isdir(staging) && rm(staging; recursive=true)
    end
    combinations = div(length(configs), replicas)
    jobs = get(study, "jobs", Dict())
    mode = get(jobs, "mode", "direct")
    run_dir = get(jobs, "run_dir", destination)
    println("Created $(length(configs)) simulations: $combinations parameter combinations × $replicas replicas")
    println("Directory: $destination")
    println("Job mode: $mode")
    println("\nSubmit from the study directory on the execution machine:")
    println("  cd ", shell_quote(run_dir))
    for name in sort(readdir(destination))
        endswith(name, ".slurm") && isfile(joinpath(destination, name)) || continue
        println("  sbatch ", name)
    end
    println("Choose one account script. No jobs have been submitted.")
    destination
end

end
