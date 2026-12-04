# Core data preparation and t-statistic kernels for EEG/ERP statistical testing.

######################################
########### User Functions ###########
######################################

"""
    prepare_stats(erps::AbstractVector{<:ErpData}; design = nothing, mu::Real = 0.0, condition_selection = conditions(), channel_selection = channels(), interval_selection::Interval = times(), baseline_interval::Interval = nothing, analysis_interval::Interval = times())

Prepare `ErpData` for statistical testing (`permutation_test` and `analytic_test`).

Supports two-condition comparisons (`design = :paired` or `:independent`) and one-sample tests against `mu`
(`design = :onesample`, e.g. for `lrp` or `condition_difference` waves). When `design` is `nothing`, `:onesample`
is inferred if 1 condition is selected and `:paired` if 2 conditions are selected.

# Returns
- `StatisticalData`: Prepared data structure ready for statistical testing
"""
function prepare_stats(
    erps::AbstractVector{<:ErpData};
    design::Union{Symbol,Nothing} = nothing,
    mu::Real = 0.0,
    condition_selection = conditions(),
    channel_selection = channels(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
    analysis_interval::Interval = times(),
)
    eff_design, condition1, condition2, selected_cond_nums = _select_stats_conditions(erps, design, mu, condition_selection, "ERPs")
    mu_f = Float64(mu)

    sample_sel = _interval_to_samples(interval_selection)
    ref1 = subset(condition1[1]; channel_selection = channel_selection, sample_selection = sample_sel)

    display_electrodes = channel_labels(ref1)
    display_rows = findall(_to_sample_func(sample_sel)(condition1[1].data))
    (isempty(display_electrodes) || isempty(display_rows)) && @minimal_error "No data matched the selection criteria!"

    bl_range = isnothing(baseline_interval) ? nothing : _validate_baseline_interval(condition1[1], baseline_interval)

    cond1_stacked = _extract_baselined_erp_array(condition1, display_electrodes, display_rows, bl_range)
    if eff_design == :onesample
        cond2_stacked = fill(mu_f, size(cond1_stacked))
        is_jk = all(_is_jackknife_subaverage, condition1)
        epochs1 = sum(erp.n_epochs for erp in condition1)
        is_jk && (epochs1 = div(epochs1, max(1, length(condition1) - 1)))
        condition1_avg =
            _grand_avg_from_stacked!(ref1, cond1_stacked, display_electrodes, selected_cond_nums[1], epochs1; is_jackknife = is_jk)
        df_null = DataFrame(:time => copy(condition1_avg.data[!, :time]))
        for el in display_electrodes
            df_null[!, el] = fill(mu_f, nrow(df_null))
        end
        condition2_avg =
            ErpData("null", 0, _format_null_label(mu_f), df_null, copy(ref1.layout), ref1.sample_rate, copy(ref1.analysis_info), epochs1)
    else
        ref2 = subset(condition2[1]; channel_selection = channel_selection, sample_selection = sample_sel)
        cond2_stacked = _extract_baselined_erp_array(condition2, display_electrodes, display_rows, bl_range)
        is_jk = all(_is_jackknife_subaverage, condition1) && all(_is_jackknife_subaverage, condition2)
        epochs1 = sum(erp.n_epochs for erp in condition1)
        epochs2 = sum(erp.n_epochs for erp in condition2)
        if is_jk
            epochs1 = div(epochs1, max(1, length(condition1) - 1))
            epochs2 = div(epochs2, max(1, length(condition2) - 1))
        end
        condition1_avg =
            _grand_avg_from_stacked!(ref1, cond1_stacked, display_electrodes, selected_cond_nums[1], epochs1; is_jackknife = is_jk)
        condition2_avg =
            _grand_avg_from_stacked!(ref2, cond2_stacked, display_electrodes, selected_cond_nums[2], epochs2; is_jackknife = is_jk)
    end

    se_cond1, se_cond2, se_diff = _compute_display_se(cond1_stacked, cond2_stacked, eff_design; is_jackknife = is_jk)

    if isnothing(analysis_interval) || analysis_interval isa AllSelection
        time_points = copy(condition1_avg.data[!, :time])
        condition1_array = cond1_stacked
        condition2_array = cond2_stacked
    else
        analysis_mask = _to_sample_func(_interval_to_samples(analysis_interval))(condition1_avg.data)
        any(analysis_mask) || @minimal_error "No data matched the analysis interval criteria!"
        time_points = condition1_avg.data[analysis_mask, :time]
        condition1_array = cond1_stacked[:, :, analysis_mask]
        condition2_array = cond2_stacked[:, :, analysis_mask]
    end

    return StatisticalData(
        [condition1_avg, condition2_avg],
        AnalysisData(eff_design, [condition1_array, condition2_array], time_points),
        se_cond1,
        se_cond2,
        se_diff,
    )
end

"""
    prepare_stats(file_pattern::String, design = nothing; input_dir::String = pwd(), participant_selection = participants(), kwargs...) -> Union{StatisticalData,TFStatisticalData}

Load ERP or time-frequency `.jld2` files matching `file_pattern` and forward to the typed `prepare_stats` method.
"""
function prepare_stats(
    file_pattern::String,
    design::Union{Symbol,Nothing} = nothing;
    input_dir::String = pwd(),
    participant_selection = participants(),
    kwargs...,
)
    all_data = read_all_data(joinpath(input_dir, file_pattern), participant_selection)
    isempty(all_data) && @minimal_error "No valid data found matching pattern '$file_pattern' in $input_dir"

    first_item = first(all_data)
    if first_item isa TimeFreqData
        return prepare_stats(Vector{TimeFreqData}(all_data); design = design, kwargs...)
    elseif first_item isa ErpData
        return prepare_stats(Vector{ErpData}(all_data); design = design, kwargs...)
    else
        @minimal_error "Unsupported data type: $(typeof(first_item)). Expected ErpData or TimeFreqData."
    end
end

######################################
######### Internal Functions #########
######################################

@inline _is_paired_like(design::Symbol)::Bool = design === :paired || design === :onesample

_format_null_label(mu::Float64)::String = iszero(mu) ? "0" : (isinteger(mu) ? string(Int(mu)) : string(mu))

function _select_stats_conditions(items::AbstractVector, design::Union{Symbol,Nothing}, mu::Real, condition_selection, label::String)
    isfinite(mu) || @minimal_error "Null value `mu` must be finite, got $mu"
    isempty(items) && @minimal_error "Cannot prepare stats from empty $label"

    by_cond = group_by_condition(items)
    all_cond_nums = collect(keys(by_cond))
    rep_items = [first(by_cond[num]) for num in all_cond_nums]
    selected_indices = get_selected_conditions(rep_items, condition_selection)
    selected_cond_nums = all_cond_nums[selected_indices]

    eff_design = if isnothing(design)
        if length(selected_cond_nums) == 1
            :onesample
        elseif length(selected_cond_nums) == 2
            :paired
        else
            @minimal_error "Statistical tests require 1 condition (:onesample) or 2 conditions (:paired / :independent), got $(length(selected_cond_nums)): $selected_cond_nums. Use condition_selection to select 1 or 2 conditions."
        end
    else
        design === :one_sample ? :onesample : design
    end

    eff_design ∈ (:paired, :independent, :onesample) ||
        @minimal_error "design must be :paired, :independent, or :onesample, got :$eff_design"
    (eff_design != :onesample && !iszero(mu)) && @minimal_error "Keyword `mu` is only supported when design = :onesample"

    if eff_design == :onesample
        length(selected_cond_nums) == 1 ||
            @minimal_error "One-sample statistical test requires exactly 1 selected condition, got $(length(selected_cond_nums)): $selected_cond_nums. Use condition_selection to select 1 condition."
        cond1 = by_cond[selected_cond_nums[1]]
        length(cond1) >= 2 || @minimal_error "One-sample design requires at least 2 participants, got $(length(cond1))"
        vps1 = _condition_participant_ids(cond1)
        (!allunique(vps1) && length(unique(vps1)) > 1) && @minimal_error "Duplicate participant IDs found within condition"
        _have_same_structure(cond1) || @minimal_error("Condition 1: $label have inconsistent structure")
        return eff_design, cond1, nothing, selected_cond_nums
    end

    length(selected_cond_nums) == 2 ||
        @minimal_error "Two-condition statistical tests (:$eff_design) require exactly 2 conditions, got $(length(selected_cond_nums)): $selected_cond_nums. Use design = :onesample for a single condition or condition_selection to select 2 conditions."

    cond1 = by_cond[selected_cond_nums[1]]
    cond2 = by_cond[selected_cond_nums[2]]

    vps1 = _condition_participant_ids(cond1)
    vps2 = _condition_participant_ids(cond2)

    if eff_design == :paired
        (length(cond1) >= 2 && length(cond2) >= 2) ||
            @minimal_error "Paired design requires at least 2 participants per condition, got ($(length(cond1)), $(length(cond2)))"
        if vps1 != vps2
            if length(vps1) == length(vps2) && allunique(vps1) && allunique(vps2) && Set(vps1) == Set(vps2)
                perm = Int[findfirst(==(vp), vps2) for vp in vps1]
                cond2 = cond2[perm]
            else
                @minimal_error "Paired design requires same participants in both conditions"
            end
        elseif !allunique(vps1) && length(unique(vps1)) > 1
            @minimal_error "Duplicate participant IDs found within condition"
        end
    else
        (length(vps1) >= 2 && length(vps2) >= 2) || @minimal_error "Independent design requires at least 2 participants per group"
    end

    _have_same_structure(cond1) || @minimal_error("Condition 1: $label have inconsistent structure")
    _have_same_structure(cond2) || @minimal_error("Condition 2: $label have inconsistent structure")
    _have_same_structure(cond1[1], cond2[1]) || @minimal_error("Condition 1 vs. 2: $label have inconsistent structure")

    return eff_design, cond1, cond2, selected_cond_nums
end

@inline function _fill_baselined_slice!(
    data::Array{Float64,3},
    p::Int,
    e::Int,
    col::Vector{Float64},
    rows::Vector{Int},
    bl_range::Union{Tuple{Int,Int},Nothing},
)
    bl_mean = 0.0
    if !isnothing(bl_range)
        bl_start, bl_stop = bl_range
        bl_sum = 0.0
        @inbounds @simd for idx = bl_start:bl_stop
            bl_sum += col[idx]
        end
        bl_mean = bl_sum / (bl_stop - bl_start + 1)
    end
    @inbounds @simd for t in eachindex(rows)
        data[p, e, t] = col[rows[t]] - bl_mean
    end
end

@inline _fill_baselined_slice!(
    data::Array{Float64,3},
    p::Int,
    e::Int,
    col::AbstractVector,
    rows::Vector{Int},
    bl_range::Union{Tuple{Int,Int},Nothing},
) = _fill_baselined_slice!(data, p, e, Float64[Float64(x) for x in col], rows, bl_range)

function _extract_baselined_erp_array(
    erps::AbstractVector{<:ErpData},
    electrodes::Vector{Symbol},
    rows::Vector{Int},
    bl_range::Union{Tuple{Int,Int},Nothing},
)
    data = Array{Float64,3}(undef, length(erps), length(electrodes), length(rows))
    for (p, erp) in enumerate(erps)
        df = erp.data
        for (e, el) in enumerate(electrodes)
            _fill_baselined_slice!(data, p, e, df[!, el], rows, bl_range)
        end
    end
    return data
end

_is_jackknife_subaverage(erp::ErpData)::Bool = occursin(r"_jackknife_\d+$", erp.condition_name)

_is_jackknife_prepared(prepared::StatisticalData)::Bool =
    !isempty(prepared.data) && (
        prepared.analysis.design == :onesample ? endswith(prepared.data[1].condition_name, "_jackknife") :
        (length(prepared.data) >= 2 && all(e -> endswith(e.condition_name, "_jackknife"), prepared.data))
    )

function _grand_avg_from_stacked!(
    ref::ErpData,
    stacked::Array{Float64,3},
    electrodes::Vector{Symbol},
    cond_num::Int,
    total_epochs::Int;
    is_jackknife::Bool = false,
)
    n_p, _, n_t = size(stacked)
    inv_n = 1.0 / n_p
    df = ref.data
    for (e, el) in enumerate(electrodes)
        col = Vector{Float64}(undef, n_t)
        @inbounds for t = 1:n_t
            s = 0.0
            @simd for p = 1:n_p
                s += stacked[p, e, t]
            end
            col[t] = s * inv_n
        end
        df[!, el] = col
    end
    cname = is_jackknife ? replace(ref.condition_name, r"_jackknife_\d+$" => "_jackknife") : ref.condition_name
    return ErpData("grand_avg", cond_num, "grand_avg_$(cname)", df, ref.layout, ref.sample_rate, ref.analysis_info, total_epochs)
end

function _compute_display_se(cond1::Array{Float64,3}, cond2::Array{Float64,3}, design::Symbol; is_jackknife::Bool = false)
    n1, n_e, n_t = size(cond1)
    n2 = size(cond2, 1)
    se1 = Matrix{Float64}(undef, n_e, n_t)
    se2 = Matrix{Float64}(undef, n_e, n_t)
    se_diff = Matrix{Float64}(undef, n_e, n_t)
    inv_n1_var = 1.0 / ((n1 - 1) * n1)
    inv_n2_var = 1.0 / ((n2 - 1) * n2)

    @inbounds for t = 1:n_t, e = 1:n_e
        s1 = 0.0
        @simd for p = 1:n1
            s1 += cond1[p, e, t]
        end
        m1 = s1 / n1
        ss1 = 0.0
        @simd for p = 1:n1
            d = cond1[p, e, t] - m1
            ss1 += d * d
        end
        v1 = max(ss1 * inv_n1_var, 0.0)
        se1[e, t] = sqrt(v1)

        s2 = 0.0
        @simd for p = 1:n2
            s2 += cond2[p, e, t]
        end
        m2 = s2 / n2
        ss2 = 0.0
        @simd for p = 1:n2
            d = cond2[p, e, t] - m2
            ss2 += d * d
        end
        v2 = max(ss2 * inv_n2_var, 0.0)
        se2[e, t] = sqrt(v2)

        if _is_paired_like(design)
            md = m1 - m2
            ssd = 0.0
            @simd for p = 1:n1
                dd = (cond1[p, e, t] - cond2[p, e, t]) - md
                ssd += dd * dd
            end
            se_diff[e, t] = sqrt(max(ssd * inv_n1_var, 0.0))
        else
            se_diff[e, t] = sqrt(v1 + v2)
        end
    end
    if is_jackknife
        jk1 = Float64(n1 - 1)
        jk2 = Float64(n2 - 1)
        se1 .*= jk1
        se2 .*= jk2
        if _is_paired_like(design)
            se_diff .*= jk1
        else
            @inbounds for i in eachindex(se_diff)
                se_diff[i] = hypot(se1[i], se2[i])
            end
        end
    end
    return se1, se2, se_diff
end

function _t_stat_kernel!(
    t_flat::AbstractVector{Float64},
    se_flat::Union{Nothing,AbstractVector{Float64}},
    d1_flat::AbstractMatrix{Float64},
    d2_flat::AbstractMatrix{Float64},
    design::Symbol;
    is_jackknife::Bool = false,
)
    n_voxels = size(d1_flat, 2)
    store_se = !isnothing(se_flat)

    if _is_paired_like(design)
        n_p = size(d1_flat, 1)
        df = Float64(n_p - 1)
        inv_n = 1.0 / n_p
        inv_var_se = 1.0 / (df * n_p)
        jk_scale = is_jackknife ? df : 1.0

        @inbounds for v = 1:n_voxels
            sum_diff = 0.0
            @simd for p = 1:n_p
                sum_diff += d1_flat[p, v] - d2_flat[p, v]
            end
            mean_diff = sum_diff * inv_n

            ss_diff = 0.0
            @simd for p = 1:n_p
                d = (d1_flat[p, v] - d2_flat[p, v]) - mean_diff
                ss_diff += d * d
            end

            se = sqrt(max(ss_diff * inv_var_se, 0.0)) * jk_scale
            t_flat[v] = se == 0.0 ? (mean_diff == 0.0 ? NaN : copysign(Inf, mean_diff)) : (mean_diff / se)
            if store_se
                se_flat[v] = se
            end
        end
        return df
    else
        n_A = size(d1_flat, 1)
        n_B = size(d2_flat, 1)
        df = Float64(n_A + n_B - 2)
        inv_A = 1.0 / n_A
        inv_B = 1.0 / n_B
        se_scale = (inv_A + inv_B) / df
        jk_w1 = is_jackknife ? Float64((n_A - 1)^2) : 1.0
        jk_w2 = is_jackknife ? Float64((n_B - 1)^2) : 1.0

        @inbounds for v = 1:n_voxels
            sum1 = 0.0
            @simd for p = 1:n_A
                sum1 += d1_flat[p, v]
            end
            sum2 = 0.0
            @simd for p = 1:n_B
                sum2 += d2_flat[p, v]
            end
            mean1 = sum1 * inv_A
            mean2 = sum2 * inv_B

            ss1 = 0.0
            @simd for p = 1:n_A
                d1 = d1_flat[p, v] - mean1
                ss1 += d1 * d1
            end
            ss2 = 0.0
            @simd for p = 1:n_B
                d2 = d2_flat[p, v] - mean2
                ss2 += d2 * d2
            end

            se = sqrt(max((jk_w1 * ss1 + jk_w2 * ss2) * se_scale, 0.0))
            diff_mean = mean1 - mean2
            t_flat[v] = se == 0.0 ? (diff_mean == 0.0 ? NaN : copysign(Inf, diff_mean)) : (diff_mean / se)
            if store_se
                se_flat[v] = se
            end
        end
        return df
    end
end

function _compute_t_matrix(
    data1::Array{Float64,M},
    data2::Array{Float64,M},
    design::Symbol;
    tail::Symbol = :both,
    t_matrix_buffer::Union{Nothing,Array{Float64}} = nothing,
    compute_p_values::Bool = true,
    compute_se::Bool = true,
    is_jackknife::Bool = false,
) where {M}
    grid_dims = Base.tail(size(data1))
    empty_dims = ntuple(_ -> 0, Val(M - 1))
    n_voxels = prod(grid_dims)

    t_matrix = isnothing(t_matrix_buffer) ? Array{Float64,M - 1}(undef, grid_dims) : t_matrix_buffer
    se_matrix = compute_se ? Array{Float64,M - 1}(undef, grid_dims) : Array{Float64,M - 1}(undef, empty_dims)

    df = _t_stat_kernel!(
        vec(t_matrix),
        compute_se ? vec(se_matrix) : nothing,
        reshape(data1, size(data1, 1), n_voxels),
        reshape(data2, size(data2, 1), n_voxels),
        design;
        is_jackknife = is_jackknife,
    )

    p_matrix = compute_p_values ? _compute_p_matrix(t_matrix, df, tail) : Array{Float64,M - 1}(undef, empty_dims)
    return t_matrix, df, p_matrix, se_matrix
end

function _compute_t_matrix(prepared::StatisticalData; tail::Symbol = :both, compute_p_values::Bool = true, compute_se::Bool = true)
    is_jk = _is_jackknife_prepared(prepared)
    return _compute_t_matrix(
        prepared.analysis.data[1],
        prepared.analysis.data[2],
        prepared.analysis.design;
        tail = tail,
        compute_p_values = compute_p_values,
        compute_se = compute_se,
        is_jackknife = is_jk,
    )
end

function _critical_t_scalar(df::Real, alpha::Real, tail::Symbol)
    dist = TDist(df)
    tail == :both && return quantile(dist, 1.0 - alpha / 2.0)
    tail == :right && return quantile(dist, 1.0 - alpha)
    tail == :left && return quantile(dist, alpha)
    @minimal_error("tail must be :both, :left, or :right, got :$tail")
end

function _compute_critical_t_values(df::Real, matrix_size::NTuple{N,Int}, alpha::Real = 0.05, tail::Symbol = :both) where {N}
    critical_t_values = Array{Float64,N}(undef, matrix_size)
    if !isfinite(df) || df <= 0
        fill!(critical_t_values, NaN)
        return critical_t_values
    end
    fill!(critical_t_values, _critical_t_scalar(df, alpha, tail))
    return critical_t_values
end

function _compute_p_matrix(
    t_matrix::Array{Float64,N},
    df::Float64,
    tail::Symbol,
    p_matrix_buffer::Union{Nothing,Array{Float64,N}} = nothing,
) where {N}
    p_matrix = isnothing(p_matrix_buffer) ? Array{Float64,N}(undef, size(t_matrix)) : p_matrix_buffer
    dist = TDist(df)
    if tail == :both
        @inbounds for i in eachindex(t_matrix)
            t_val = t_matrix[i]
            p_matrix[i] = isnan(t_val) ? NaN : 2.0 * ccdf(dist, abs(t_val))
        end
    elseif tail == :left
        @inbounds for i in eachindex(t_matrix)
            t_val = t_matrix[i]
            p_matrix[i] = isnan(t_val) ? NaN : cdf(dist, t_val)
        end
    else
        @inbounds for i in eachindex(t_matrix)
            t_val = t_matrix[i]
            p_matrix[i] = isnan(t_val) ? NaN : ccdf(dist, t_val)
        end
    end
    return p_matrix
end
