# Multi-file batch discovery, JLD2 serialization, and batch execution framework.

######################################
######### Types & Constants ##########
######################################

"""
    BatchResult

Result of processing a single file in a batch operation (`success`, `filename`, `message`).

# Fields
- `success::Bool`: `true` if processing succeeded without throwing an error
- `filename::String`: Processed input filename
- `message::String`: Summary status or error message
"""
struct BatchResult
    success::Bool
    filename::String
    message::String
end

const EEGFUN_FORMAT_VERSION = 1

mutable struct BatchContext
    output_dir::Union{String,Nothing}
end

######################################
########### User Functions ###########
######################################

"""
    save_data(filepath::AbstractString, data::Union{EegFunData,AbstractVector{<:EegFunData}}; overwrite::Bool = true) -> String

Save an `EegFunData` object (or vector of `EegFunData` objects) to a `.jld2` file under `"data"`
with `"format_version" = EEGFUN_FORMAT_VERSION`, creating parent directories if needed.
Appends `.jld2` when `filepath` has no file extension, and returns the saved file path.
"""
function save_data(filepath::AbstractString, data::Union{EegFunData,AbstractVector{<:EegFunData}}; overwrite::Bool = true)::String
    out_path = String(filepath)
    isempty(splitext(out_path)[2]) && (out_path *= ".jld2")
    endswith(lowercase(out_path), ".jld2") || @minimal_error("save_data requires a .jld2 file path, got: $out_path")
    if isfile(out_path) && !overwrite
        @minimal_error("File already exists and overwrite = false: $out_path")
    end
    dir = dirname(out_path)
    !isempty(dir) && mkpath(dir)
    stored = data isa AbstractVector ? (data isa Vector ? data : collect(data)) : data
    jldsave(out_path; data = stored, format_version = EEGFUN_FORMAT_VERSION)
    return out_path
end

"""
    read_data(filepath::AbstractString)

Read `EegFunData` (or a vector of `EegFunData`) from a JLD2 file, returning `nothing` if the file
is missing, empty, or contains no `EegFunData` objects.
"""
function read_data(filepath::AbstractString)::Union{EegFunData,Vector{<:EegFunData},Nothing}
    path = String(filepath)
    if !isfile(path)
        @minimal_warning "File does not exist: $path"
        return nothing
    end
    jldopen(path, "r"; typemap = _eegfun_jld2_typemap) do file
        if haskey(file, "format_version")
            v = file["format_version"]
            if v > EEGFUN_FORMAT_VERSION
                @minimal_warning "File $path was written with EegFun format_version $v, but this version only supports up to $EEGFUN_FORMAT_VERSION."
            end
        end
        haskey(file, "data") && return _read_data(file["data"])
        keys_list = collect(keys(file))
        isempty(keys_list) && return nothing
        data = length(keys_list) == 1 ? file[keys_list[1]] : Dict(k => file[k] for k in keys_list)
        return _read_data(data)
    end
end

"""
    read_all_data(path_pattern::AbstractString, participant_selection = participants())
    read_all_data(::Type{T}, path_pattern::AbstractString, participant_selection = participants())

Find and load EEG data from `.jld2` files in `dirname(path_pattern)` whose names contain
`basename(path_pattern)`, optionally filtered by `participant_selection`.
"""
function read_all_data(path_pattern::AbstractString, @nospecialize(participant_selection = participants()))
    input_dir, pattern = _split_path_pattern(String(path_pattern))
    files = _find_batch_files(pattern, input_dir, participant_selection)
    data = _read_all_data_core(EegFunData, files, input_dir)
    isempty(data) && return data
    T = typeof(data[1])
    return all(x -> x isa T, data) ? Vector{T}(data) : data
end

function read_all_data(::Type{T}, path_pattern::AbstractString, @nospecialize(participant_selection = participants())) where {T}
    input_dir, pattern = _split_path_pattern(String(path_pattern))
    files = _find_batch_files(pattern, input_dir, participant_selection)
    return _read_all_data_core(T, files, input_dir)
end

"""
    group_by_condition(items::AbstractVector{T}) -> OrderedDict{Int, Vector{T}}

Group items by their `.condition` field into a condition-sorted `OrderedDict`.
"""
function group_by_condition(items::AbstractVector{T}) where {T}
    grouped = Dict{Int,Vector{T}}()
    for item in items
        push!(get!(() -> T[], grouped, item.condition), item)
    end
    return OrderedDict(sort!(collect(grouped), by = first))
end

"""
    batch_process(process_fn::Function, file_pattern::String, input_dir::String, output_dir::String,
                  participant_selection, operation_name::String;
                  filename_modifier::Function = identity, parallel::Bool = false)

Apply `process_fn(input_path, output_path)` across all `.jld2` files in `input_dir` matching
`file_pattern` and `participant_selection`.
"""
function batch_process(
    process_fn::Function,
    file_pattern::String,
    input_dir::String,
    output_dir::String,
    @nospecialize(participant_selection),
    operation_name::String;
    filename_modifier::Function = identity,
    parallel::Bool = false,
)
    files = _find_batch_files(file_pattern, input_dir, participant_selection)
    if isempty(files)
        @minimal_warning "No JLD2 files found matching pattern '$file_pattern' in $input_dir"
        return nothing
    end
    @info "Found $(length(files)) JLD2 files matching pattern '$file_pattern'"
    results = _run_batch_operation(
        process_fn,
        files,
        input_dir,
        output_dir;
        operation_name = operation_name,
        filename_modifier = filename_modifier,
        parallel = parallel,
    )
    return _log_batch_summary(results, output_dir)
end

"""
    batch_transform(fn::Function, file_pattern::AbstractString;
                    input_dir = pwd(), output_dir,
                    participant_selection = participants(),
                    condition_selection = nothing,
                    filename_modifier = identity,
                    overwrite = false,
                    log_file = "batch_transform.log",
                    parallel = false)

Apply an in-memory transformation chain `fn(data)` to each `.jld2` file in `input_dir`
matching `file_pattern` and `participant_selection`, reading each file once and writing
the transformed result once to `output_dir`.

When `overwrite = false` (default), existing output files in `output_dir` are skipped
before reading the corresponding input file.

# Arguments
- `fn::Function`: Function accepting the loaded `EegFunData` (or `Vector{<:EegFunData}`) and
  returning the transformed `EegFunData` (or `AbstractVector{<:EegFunData}`).
- `file_pattern::AbstractString`: Filename substring or regex pattern matching `.jld2` files.

# Keyword Arguments
- `input_dir::AbstractString = pwd()`: Directory containing input `.jld2` files.
- `output_dir::AbstractString`: Destination directory for transformed `.jld2` files (required; created if missing).
- `participant_selection = participants()`: Participant filter predicate or ID selection.
- `condition_selection = nothing`: Optional condition filter applied after loading and before calling `fn`.
- `filename_modifier::Function = identity`: Optional function transforming each input basename to its output basename.
- `overwrite::Bool = false`: If `false`, skip files whose output already exists in `output_dir`.
- `log_file::AbstractString = "batch_transform.log"`: Log filename moved into `output_dir` on completion.
- `parallel::Bool = false`: Process files concurrently across Julia threads when `Threads.nthreads() > 1`.

# Returns
- `NamedTuple` `(success = n_processed, skipped = n_skipped, errors = n_errors)`, or `nothing`
  if no matching files were found.

# Details
Use `batch_transform` instead of chaining separate file-pattern batch calls (`lowpass_filter`,
`rereference`, `subset`, `resample`, `baseline`) whenever you want to run several post-processing
steps across participant `.jld2` files without saving large intermediate folders to disk.

Each matching file is processed independently inside a `try/catch` so a single bad file never
aborts the batch. Your transform function `fn` receives the object loaded by `read_data`
(typically `Vector{EpochData}` or `Vector{ErpData}`) and must return the transformed `EegFunData`
or `AbstractVector{<:EegFunData}`; returning `nothing` is recorded as a per-file error rather than
writing an empty `.jld2` file.

# Examples
```julia
# Minimal 2-step chain using Julia's do-block syntax (passes an anonymous function as `fn`):
EegFun.batch_transform("erps"; input_dir = "./preprocessed", output_dir = "./erps_30hz") do erps
    erps = EegFun.lowpass_filter(erps, 30.0)
    EegFun.baseline!(erps, (-0.2, 0.0))
    return erps
end

# Multi-step epoch preparation with skip-if-exists caching (`overwrite = false` is the default):
res = EegFun.batch_transform(
    "epochs_good";
    input_dir = "./preprocessed",
    output_dir = "./epochs_128hz",
    participant_selection = EegFun.participants_not([33]),
    overwrite = false,
) do eps
    eps = EegFun.lowpass_filter(eps, 30.0)
    EegFun.rereference!(eps, [:M1, :M2])
    eps = EegFun.subset(eps; channel_selection = EegFun.channels_not([:M1, :M2]))
    EegFun.resample!(eps, 128)
    EegFun.baseline!(eps, (-0.2, 0.0))
    return eps
end
```

# See Also
- [`batch_process`](@ref), [`read_all_data`](@ref), [`save_data`](@ref)
"""
function batch_transform(
    fn::Function,
    file_pattern::AbstractString;
    input_dir::AbstractString = pwd(),
    output_dir::AbstractString,
    @nospecialize(participant_selection = participants()),
    condition_selection = nothing,
    filename_modifier::Function = identity,
    overwrite::Bool = false,
    log_file::AbstractString = "batch_transform.log",
    parallel::Bool = false,
)
    in_dir = String(input_dir)
    out_dir = String(output_dir)
    pattern = String(file_pattern)
    n_skipped = Threads.Atomic{Int}(0)
    summary = _with_batch_logging("transform", log_file, in_dir, out_dir) do ctx
        return _batch_jld2_files(
            Union{EegFunData,AbstractVector{<:EegFunData}},
            ctx,
            out_dir,
            pattern,
            in_dir,
            participant_selection,
            "Transforming";
            condition_selection = condition_selection,
            filename_modifier = filename_modifier,
            expected_label = "EegFunData or Vector{<:EegFunData}",
            overwrite = overwrite,
            parallel = parallel,
            skipped_counter = n_skipped,
        ) do data
            out = fn(data)
            if !(out isa Union{EegFunData,AbstractVector{<:EegFunData}})
                return BatchResult(false, "", "Transform function must return EegFunData or AbstractVector{<:EegFunData}, got $(typeof(out))")
            end
            stored = out isa AbstractVector ? (out isa Vector ? out : collect(out)) : out
            return (stored, "Transformed successfully")
        end
    end
    isnothing(summary) && return nothing
    sk = n_skipped[]
    return (success = summary.success - sk, skipped = sk, errors = summary.errors)
end

function JLD2.rconvert(::Type{AnalysisInfo}, nt::NamedTuple)
    rep = collect(Symbol, get(nt, :repaired_channels, Symbol[]))
    return AnalysisInfo(;
        reference = get(nt, :reference, :none),
        hp_filter = Float64(get(nt, :hp_filter, 0.0)),
        lp_filter = Float64(get(nt, :lp_filter, 0.0)),
        sample_rate = Float64(get(nt, :sample_rate, 0.0)),
        n_ica_components_removed = Int(get(nt, :n_ica_components_removed, 0)),
        n_channels_repaired = Int(get(nt, :n_channels_repaired, length(rep))),
        repaired_channels = rep,
    )
end

function JLD2.rconvert(::Type{LmmStatsResult}, nt::NamedTuple)
    tp = collect(Float64, nt.time_points)
    default_sr = length(tp) > 1 && tp[2] > tp[1] ? 1.0 / (tp[2] - tp[1]) : 100.0
    if hasproperty(nt, :epochs) && !hasproperty(nt, :layout)
        ep = nt.epochs
        fname = isnothing(ep) ? "LMM" : String(ep.file)
        lay = isnothing(ep) ? nothing : ep.layout
        sr = isnothing(ep) ? default_sr : Float64(ep.sample_rate)
        ainfo = isnothing(ep) ? nothing : ep.analysis_info
    else
        fname = String(get(nt, :file, "LMM"))
        lay = get(nt, :layout, nothing)
        sr = Float64(get(nt, :sample_rate, default_sr))
        ainfo = get(nt, :analysis_info, nothing)
    end
    return LmmStatsResult(
        fname,
        nt.coefficients,
        nt.channels,
        tp,
        nt.beta,
        nt.se,
        nt.z_values,
        nt.p_parametric,
        nt.p_corrected,
        nt.null_max,
        nt.tested,
        nt.singular_fits,
        nt.fit_status,
        nt.inference,
        lay,
        sr,
        ainfo,
    )
end

function JLD2.rconvert(::Type{EegConfig}, nt::NamedTuple)
    return EegConfig(;
        artifact_value_abs_criterion = Float64(get(nt, :artifact_value_abs_criterion, 100.0)),
        artifact_value_z_criterion = Float64(get(nt, :artifact_value_z_criterion, 0.0)),
        extreme_value_abs_criterion = Float64(get(nt, :extreme_value_abs_criterion, 500.0)),
        artifact_interval_start = get(nt, :artifact_interval_start, nothing),
        artifact_interval_end = get(nt, :artifact_interval_end, nothing),
    )
end

######################################
######### Internal Functions #########
######################################

function _extract_participant_id(filename::String)
    name_without_ext, _ = splitext(basename(filename))
    m = match(r"(?:^|[^a-zA-Z])(?:sub|subj|subject|participant|part|pp|vp)[_-]?(\d+)"i, name_without_ext)
    !isnothing(m) && return parse(Int, m.captures[1])
    m_sp = match(r"^[sp][_-]?(\d+)(?:[_-]|$)"i, name_without_ext)
    !isnothing(m_sp) && return parse(Int, m_sp.captures[1])
    m_lead = match(r"^(\d+)(?:[_-]|$)", name_without_ext)
    !isnothing(m_lead) && return parse(Int, m_lead.captures[1])
    cu = codeunits(name_without_ext)
    i = length(cu)
    while i >= 1 && !(0x30 <= cu[i] <= 0x39)
        i -= 1
    end
    if i >= 1
        end_idx = i
        while i >= 1 && (0x30 <= cu[i] <= 0x39)
            i -= 1
        end
        return parse(Int, SubString(name_without_ext, i + 1, end_idx))
    end
    participant = Int(hash(filename) % 1_000_000_000)
    @info "  No numeric participant ID found in filename, using hash: $participant"
    return participant
end

function _matches_batch_pattern(filename::String, pattern::String, rx::Union{Regex,Nothing})::Bool
    endswith(lowercase(filename), ".jld2") || return false
    if !occursin("grand_av", lowercase(pattern)) && occursin(r"^grand_av(?:erage|g)(?:_|\.)", lowercase(filename))
        return false
    end
    return isnothing(rx) ? contains(filename, pattern) : occursin(rx, filename)
end

function _find_batch_files(pattern::String, dir::String, @nospecialize(participant_selection = participants()))
    part_func = _to_participant_func(participant_selection)
    rx = occursin(r"[\^$\\\[\]|+?()*]", pattern) ? Regex(pattern) : nothing
    files = filter(f -> _matches_batch_pattern(f, pattern, rx), readdir(dir))
    sort!(files; by = _natural_sort_key)
    ids = Int[_extract_participant_id(f) for f in files]
    return files[part_func(ids)]
end

_find_batch_files(rx::Regex, dir::String, @nospecialize(participant_selection = participants())) =
    _find_batch_files(rx.pattern, dir, participant_selection)

function _eegfun_jld2_typemap(f, path::AbstractString, params)
    path == "EegFun.LmmStatsResult" && return JLD2.Upgrade(LmmStatsResult)
    path == "EegFun.AnalysisInfo" && return JLD2.Upgrade(AnalysisInfo)
    path == "EegFun.RideResult" && return JLD2.Upgrade(RideResult)
    path == "EegFun.FilterInfo" && return JLD2.Upgrade(FilterInfo)
    path == "EegFun.EegConfig" && return JLD2.Upgrade(EegConfig)
    return JLD2.default_typemap(f, path, params)
end

function _read_data(data::Vector{Any})::Union{Vector{<:EegFunData},Nothing}
    (isempty(data) || !all(x -> x isa EegFunData, data)) && return nothing
    T = mapreduce(typeof, typejoin, data)
    return T[x for x in data]
end

function _read_data(data::Dict)::Union{EegFunData,Vector{<:EegFunData},Nothing}
    values_found = EegFunData[]
    for value in values(data)
        result = _read_data(value)
        isnothing(result) && continue
        if result isa Vector{<:EegFunData}
            append!(values_found, result)
        elseif result isa EegFunData
            push!(values_found, result)
        end
    end
    return isempty(values_found) ? nothing : _single_or_vector(values_found)
end

_read_data(data::Union{EegFunData,Vector{<:EegFunData}}) = data

_read_data(::Any)::Nothing = nothing

_single_or_vector(v::Vector) = length(v) == 1 ? v[1] : v

function _condition_select(data, condition_selection::Function = conditions())
    isempty(data) && return data
    return data isa AbstractVector{<:EegFunData} ? data[get_selected_conditions(data, condition_selection)] :
           data[condition_selection(1:length(data))]
end

function _condition_select(data, condition_selection::Vector{Int})
    isempty(data) && return data
    if data isa AbstractVector{<:EegFunData} &&
       all(>(0), condition_selection) &&
       all(d -> hasfield(typeof(d), :condition) && d.condition isa Integer && d.condition > 0, data)
        cond_nums = Int[Int(d.condition) for d in data]
        all(c -> c in cond_nums, condition_selection) && return data[_match_condition_indices(data, condition_selection)]
    end
    return data[condition_selection]
end

_condition_select(data, condition_selection::Int) = _condition_select(data, [condition_selection])

_condition_select(data, ::Nothing) = _condition_select(data, x -> trues(length(x)))

function _read_all_data_core(::Type{T}, files::Vector{String}, input_dir::String) where {T}
    all_data = T[]
    sorted_files = sort(files, by = _natural_sort_key)
    n_files = length(sorted_files)
    for (i, file) in enumerate(sorted_files)
        @info "Loading: $file ($i/$n_files)"
        file_data = read_data(joinpath(input_dir, file))
        isnothing(file_data) && continue
        if file_data isa Vector{<:T}
            append!(all_data, file_data)
        elseif file_data isa T
            push!(all_data, file_data)
        else
            @minimal_warning "  Skipping $file: data is not of type $T"
        end
    end
    return all_data
end

function _split_path_pattern(path_pattern::String)
    d = dirname(path_pattern)
    return isempty(d) ? pwd() : d, basename(path_pattern)
end

function _participant_group_key(d)
    d.file in ("grand_avg", "grand_average") && return (d.file, nothing)
    df = _first_df(d)
    if !isnothing(df) && !isempty(df) && hasproperty(df, :participant)
        return (d.file, df[1, :participant])
    end
    return (d.file, nothing)
end

function _condition_participant_ids(items::AbstractVector)
    isempty(items) && return Int[]
    file_ids = Int[_extract_participant_id(basename(d.file)) for d in items]
    if length(items) > 1 ? allunique(file_ids) : any(isdigit, splitext(basename(items[1].file))[1])
        return file_ids
    end
    if all(d -> (df = _first_df(d); !isnothing(df) && !isempty(df) && hasproperty(df, :participant)), items)
        return [_first_df(d)[1, :participant] for d in items]
    end
    return file_ids
end

function _group_by_participant_file(items::AbstractVector{T})::Union{Nothing,Vector{Vector{T}}} where {T}
    length(items) <= 1 && return nothing
    cond_nums = Int[d.condition for d in items]
    allunique(cond_nums) && return nothing
    by_part = OrderedDict{Any,Vector{T}}()
    for item in items
        push!(get!(() -> T[], by_part, _participant_group_key(item)), item)
    end
    length(by_part) > 1 || return nothing
    return collect(values(by_part))
end

_validate_input_dir(dir::String) = isdir(dir) ? nothing : "Input directory does not exist: $dir"

function _validate_condition_groups(groups::AbstractVector)
    isempty(groups) && return "Condition groups cannot be empty"
    all_conditions = Set{Int}()
    for (group_idx, group) in enumerate(groups)
        isempty(group) && return "Condition group $group_idx cannot be empty"
        unique_group = unique(group)
        if length(unique_group) != length(group)
            duplicates = [x for x in group if count(==(x), group) > 1]
            @minimal_warning "Group $group_idx contains duplicate conditions: $duplicates. Only unique conditions will be used."
            @info "  Group $group_idx: $(group) → $(unique_group) (removed duplicates)"
        end
        if groups isa Vector{<:Vector}
            groups[group_idx] = unique_group
        end
        overlap = [c for c in unique_group if c in all_conditions]
        if !isempty(overlap)
            @minimal_warning "Condition(s) $overlap appear in multiple groups. This may not be intended."
        end
        union!(all_conditions, unique_group)
    end
    return nothing
end

function _validate_condition_pairs(pairs::AbstractVector)
    isempty(pairs) && return "Condition pairs cannot be empty"
    for (i, pair) in enumerate(pairs)
        (pair isa Tuple || pair isa AbstractVector) || return "Condition pair $i must be a Tuple or Vector, got $(typeof(pair))"
        length(pair) == 2 || return "Condition pair $i must contain exactly 2 conditions, got $(length(pair))"
        (pair[1] isa Integer && pair[2] isa Integer) || return "Condition pair $i elements must be integers"
        if pair[1] == pair[2]
            @minimal_warning "Condition pair $i: ($(pair[1]), $(pair[2])) has identical conditions. Difference will be zero."
        end
    end
    return nothing
end

function _exec_batch_file(process_fn::Function, file::String, input_dir::String, output_dir::String, filename_modifier::Function)
    input_path = joinpath(input_dir, file)
    output_path = joinpath(output_dir, filename_modifier(file))
    try
        return process_fn(input_path, output_path)
    catch e
        msg = sprint(showerror, e)
        @minimal_warning "Error processing $file: $msg"
        return BatchResult(false, file, "Exception: $msg")
    end
end

function _run_batch_operation(
    process_fn::Function,
    files::Vector{String},
    input_dir::String,
    output_dir::String;
    operation_name::String = "Processing",
    filename_modifier::Function = identity,
    parallel::Bool = false,
)
    n_files = length(files)
    results = Vector{BatchResult}(undef, n_files)
    if parallel && n_files > 1 && Threads.nthreads() > 1
        Threads.@threads for i = 1:n_files
            results[i] = _exec_batch_file(process_fn, files[i], input_dir, output_dir, filename_modifier)
        end
    else
        for (i, file) in enumerate(files)
            @info "$operation_name: $file ($i/$n_files)"
            res = _exec_batch_file(process_fn, file, input_dir, output_dir, filename_modifier)
            results[i] = res
            if res.success
                @info "  $(res.message)"
            else
                @minimal_warning "  $(res.message)"
            end
        end
    end
    return results
end

function _log_batch_summary(results::Vector{BatchResult}, output_dir::String)
    n_success = count(r -> r.success, results)
    n_error = length(results) - n_success
    @info ""
    @info "Batch operation complete! Processed $n_success files successfully, $n_error errors"
    @info "Output saved to: $output_dir"
    return (success = n_success, errors = n_error)
end

function _cleanup_logging(log_file::String, output_dir::Union{String,Nothing})
    close_global_logging()
    if !isnothing(output_dir) && isdir(output_dir) && isfile(log_file)
        dest = joinpath(output_dir, basename(log_file))
        abspath(log_file) != abspath(dest) && mv(log_file, dest, force = true)
    elseif isfile(log_file)
        rm(log_file; force = true)
    end
end

function _with_batch_logging(f::Function, description::AbstractString, log_file::AbstractString, input_dir::AbstractString, output_dir)
    setup_global_logging(log_file)
    ctx = BatchContext(output_dir)
    try
        @info "Batch $description started at $(now())"
        error_msg = _validate_input_dir(input_dir)
        !isnothing(error_msg) && @minimal_error(error_msg)
        return f(ctx)
    finally
        _cleanup_logging(String(log_file), ctx.output_dir)
    end
end

function _prepare_output_dir!(ctx::BatchContext, default_dir::AbstractString)
    ctx.output_dir = something(ctx.output_dir, String(default_dir))
    mkpath(ctx.output_dir)
    return ctx.output_dir
end

function _batch_jld2_files(
    transform_fn::F,
    ::Type{ExpectedT},
    ctx::BatchContext,
    default_dir::AbstractString,
    file_pattern::String,
    input_dir::String,
    @nospecialize(participant_selection),
    operation_name::String;
    condition_selection = nothing,
    filename_modifier::Function = identity,
    expected_label::String = string(ExpectedT),
    overwrite::Bool = true,
    parallel::Bool = false,
    skipped_counter::Union{Nothing,Threads.Atomic{Int}} = nothing,
) where {F,ExpectedT}
    out_dir = _prepare_output_dir!(ctx, default_dir)
    process_fn = function (filepath::String, output_path::String)
        fname = basename(filepath)
        if !overwrite && isfile(output_path)
            !isnothing(skipped_counter) && Threads.atomic_add!(skipped_counter, 1)
            return BatchResult(true, fname, "Skipped (already exists: $(basename(output_path)))")
        end
        data = read_data(filepath)
        isnothing(data) && return BatchResult(false, fname, "No data variables found")
        data isa ExpectedT || return BatchResult(false, fname, "Invalid data type: expected $expected_label, got $(typeof(data))")
        !isnothing(condition_selection) && (data = _condition_select(data, condition_selection))
        res = transform_fn(data)
        res isa BatchResult && return BatchResult(res.success, fname, res.message)
        out_data, msg = res
        jldsave(output_path; data = out_data, format_version = EEGFUN_FORMAT_VERSION)
        return BatchResult(true, fname, msg)
    end
    return batch_process(
        process_fn,
        file_pattern,
        input_dir,
        out_dir,
        participant_selection,
        operation_name;
        filename_modifier = filename_modifier,
        parallel = parallel,
    )
end
