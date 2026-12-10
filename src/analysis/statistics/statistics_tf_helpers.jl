# Time-frequency (4D: participants × electrodes × frequencies × time) statistical preparation and helpers.

######################################
########### User Functions ###########
######################################

"""
    prepare_stats(tfs::AbstractVector{<:TimeFreqData}; design = nothing, mu::Real = 0.0, condition_selection = conditions(), channel_selection = channels(), frequency_selection = nothing, interval_selection = nothing, baseline_interval = nothing, baseline_method = nothing, analysis_interval = nothing)

Prepare `TimeFreqData` for statistical testing (`permutation_test` and `analytic_test`).

Supports two-condition comparisons (`design = :paired` or `:independent`) and one-sample tests against `mu`
(`design = :onesample`, e.g. for dB-baselined single-condition TF maps). When `design` is `nothing`, `:onesample`
is inferred if 1 condition is selected and `:paired` if 2 conditions are selected.

# Returns
- `TFStatisticalData`: Prepared data structure ready for statistical testing
"""
function prepare_stats(
    tfs::AbstractVector{<:TimeFreqData};
    design::Union{Symbol,Nothing} = nothing,
    mu::Real = 0.0,
    condition_selection = conditions(),
    channel_selection = channels(),
    frequency_selection::Interval = nothing,
    interval_selection::Interval = nothing,
    baseline_interval::Interval = nothing,
    baseline_method::Union{Symbol,Nothing} = nothing,
    analysis_interval::Interval = nothing,
)
    eff_design, condition1, condition2, selected_cond_nums = _select_stats_conditions(tfs, design, mu, condition_selection, "TF data")
    mu_f = Float64(mu)

    ref_tf = condition1[1]
    all_electrodes = channel_labels(ref_tf)
    all_freqs = Float64.(sort(unique(ref_tf.data_power.freq)))
    all_times = Float64.(sort(unique(ref_tf.data_power.time)))

    electrodes = all_electrodes[_to_channel_func(channel_selection)(all_electrodes)]
    isempty(electrodes) && @minimal_error "No channels matched the channel selection."

    frequencies, _ = _filter_axis_interval(all_freqs, frequency_selection, "No frequencies matched the frequency selection.")
    display_times, time_mask = _filter_axis_interval(all_times, interval_selection, "No time points matched the interval selection.")
    time_points, analysis_mask =
        _filter_axis_interval(display_times, analysis_interval, "No time points matched the analysis interval criteria!")

    if !isnothing(baseline_interval)
        for tf in condition1
            _check_tf_not_baselined(tf.baseline)
        end
        if !isnothing(condition2)
            for tf in condition2
                _check_tf_not_baselined(tf.baseline)
            end
        end
        is_itc_data = all(_is_itc, condition1) && (isnothing(condition2) || all(_is_itc, condition2))
        eff_method = isnothing(baseline_method) ? (is_itc_data ? :absolute : :db) : baseline_method
        _validate_tf_baseline_method(eff_method)
        if is_itc_data && eff_method ∉ (:absolute, :zscore)
            @minimal_warning "Baseline method :$eff_method is a power ratio and is unusual for ITC values; consider baseline_method = :absolute."
        end
        bl_tuple = _resolve_tf_baseline_window(ref_tf, baseline_interval)::Tuple{Float64,Float64}
        b_start, b_end = _validate_and_resolve_tf_baseline_times(all_times, bl_tuple)
        base_range = b_start:b_end

        full_data1 = _baseline_tf_4d!(_extract_tf_array(condition1, electrodes, frequencies, all_times), base_range, eff_method)
        display_data1 = isnothing(time_mask) ? full_data1 : full_data1[:, :, :, time_mask]
        if eff_design == :onesample
            display_data2 = fill(mu_f, size(display_data1))
        else
            full_data2 = _baseline_tf_4d!(_extract_tf_array(condition2, electrodes, frequencies, all_times), base_range, eff_method)
            display_data2 = isnothing(time_mask) ? full_data2 : full_data2[:, :, :, time_mask]
        end
        bl_info = BaselineInfo(method = eff_method, window = bl_tuple)
    else
        display_data1 = _extract_tf_array(condition1, electrodes, frequencies, display_times)
        display_data2 =
            eff_design == :onesample ? fill(mu_f, size(display_data1)) :
            _extract_tf_array(condition2, electrodes, frequencies, display_times)
        bl_info = ref_tf.baseline
    end

    condition1_avg = _create_tf_grand_average(
        condition1[1],
        display_data1,
        electrodes,
        frequencies,
        display_times,
        selected_cond_nums[1];
        baseline = bl_info,
    )
    condition2_avg = if eff_design == :onesample
        _create_tf_grand_average(
            condition1[1],
            display_data2,
            electrodes,
            frequencies,
            display_times,
            0;
            baseline = bl_info,
            file = "null",
            condition_name = _format_null_label(mu_f),
        )
    else
        _create_tf_grand_average(
            condition2[1],
            display_data2,
            electrodes,
            frequencies,
            display_times,
            selected_cond_nums[2];
            baseline = bl_info,
        )
    end

    data1 = isnothing(analysis_mask) ? display_data1 : display_data1[:, :, :, analysis_mask]
    data2 = isnothing(analysis_mask) ? display_data2 : display_data2[:, :, :, analysis_mask]

    return TFStatisticalData([condition1_avg, condition2_avg], TFAnalysisData(eff_design, [data1, data2], frequencies, time_points))
end

function prepare_stats(
    ::Type{TimeFreqData},
    file_pattern::String,
    design::Union{Symbol,Nothing} = nothing;
    input_dir::String = pwd(),
    participant_selection = participants(),
    kwargs...,
)
    all_tfs = read_all_data(TimeFreqData, joinpath(input_dir, file_pattern), participant_selection)
    isempty(all_tfs) && @minimal_error "No valid TF data found matching pattern '$file_pattern' in $input_dir"
    return prepare_stats(all_tfs; design = design, kwargs...)
end

######################################
######### Internal Functions #########
######################################

function _filter_axis_interval(values::Vector{Float64}, sel::Interval, empty_msg::String)
    (isnothing(sel) || sel isa AllSelection) && return values, nothing
    lo, hi = sel isa TimeSelection ? (sel.start, sel.stop) : (sel[1], sel[2])
    mask = (values .>= lo) .& (values .<= hi)
    filtered = values[mask]
    isempty(filtered) && @minimal_error(empty_msg)
    return filtered, mask
end

function _baseline_tf_4d!(data::Array{Float64,4}, base_range::UnitRange{Int}, method::Symbol)
    n_p, n_e, _, _ = size(data)
    _foreach_chunk(n_p * n_e) do idx_range
        for idx in idx_range
            p = mod1(idx, n_p)
            e = cld(idx, n_p)
            _tf_baseline_grid!(@view(data[p, e, :, :]), base_range, method)
        end
    end
    return data
end

function _extract_tf_array(
    tfs::AbstractVector{<:TimeFreqData},
    electrodes::Vector{Symbol},
    frequencies::Vector{Float64},
    time_points::Vector{Float64},
)
    n_participants = length(tfs)
    n_electrodes = length(electrodes)
    n_freqs = length(frequencies)
    n_time = length(time_points)

    first_df = tfs[1].data_power
    if n_freqs > 0 &&
       n_time > 0 &&
       nrow(first_df) == n_freqs * n_time &&
       first_df.time[1] == first_df.time[min(n_freqs, end)] &&
       isapprox(first_df.time[1], time_points[1]; atol = 1e-6) &&
       isapprox(first_df.time[end], time_points[end]; atol = 1e-6) &&
       isapprox(first_df.freq[1], frequencies[1]; atol = 1e-6) &&
       isapprox(first_df.freq[end], frequencies[end]; atol = 1e-6) &&
       all(tf -> nrow(tf.data_power) == n_freqs * n_time, tfs)
        data = Array{Float64,4}(undef, n_participants, n_electrodes, n_freqs, n_time)
        for (p_idx, tf) in enumerate(tfs), (e_idx, elec) in enumerate(electrodes)
            copyto!(@view(data[p_idx, e_idx, :, :]), tf.data_power[!, elec]::Vector{Float64})
        end
        return data
    end

    all_freqs = unique(first_df.freq)
    all_times = unique(first_df.time)
    n_all_f = length(all_freqs)
    n_all_t = length(all_times)

    is_regular =
        n_all_f > 0 &&
        n_all_t > 0 &&
        nrow(first_df) == n_all_f * n_all_t &&
        first_df.time[1] == first_df.time[min(n_all_f, end)] &&
        all(
            tf -> nrow(tf.data_power) == n_all_f * n_all_t && tf.data_power.time == first_df.time && tf.data_power.freq == first_df.freq,
            tfs,
        )

    if is_regular
        rf_map = Dict{Float64,Int}(round(f, digits = 6) => i for (i, f) in enumerate(all_freqs))
        rt_map = Dict{Float64,Int}(round(t, digits = 6) => i for (i, t) in enumerate(all_times))
        f_idxs = Int[get(rf_map, round(f, digits = 6), 0) for f in frequencies]
        t_idxs = Int[get(rt_map, round(t, digits = 6), 0) for t in time_points]

        if all(>(0), f_idxs) && all(>(0), t_idxs)
            data = Array{Float64,4}(undef, n_participants, n_electrodes, n_freqs, n_time)
            for (p_idx, tf) in enumerate(tfs), (e_idx, elec) in enumerate(electrodes)
                src = reshape(tf.data_power[!, elec]::Vector{Float64}, n_all_f, n_all_t)
                @inbounds for (ti, st) in enumerate(t_idxs), (fi, sf) in enumerate(f_idxs)
                    data[p_idx, e_idx, fi, ti] = src[sf, st]
                end
            end
            return data
        end
    end

    data = fill(NaN, n_participants, n_electrodes, n_freqs, n_time)
    rounded_freqs = round.(frequencies, digits = 6)
    rounded_times = round.(time_points, digits = 6)

    for (p_idx, tf) in enumerate(tfs)
        row_index = _tf_build_row_index(tf.data_power)
        for (e_idx, elec) in enumerate(electrodes)
            col_data = tf.data_power[!, elec]::Vector{Float64}
            @inbounds for (ti, rt) in enumerate(rounded_times), (fi, rf) in enumerate(rounded_freqs)
                row = get(row_index, (rf, rt), 0)
                if row > 0
                    data[p_idx, e_idx, fi, ti] = col_data[row]
                end
            end
        end
    end
    return data
end

function _create_tf_grand_average(
    ref_tf::TimeFreqData,
    data_4d::Array{Float64,4},
    electrodes::Vector{Symbol},
    frequencies::Vector{Float64},
    time_points::Vector{Float64},
    cond_num::Int;
    baseline::Union{BaselineInfo,Nothing} = ref_tf.baseline,
    file::String = "grand_average",
    condition_name::String = ref_tf.condition_name,
)
    n_p, _, n_freqs, n_time = size(data_4d)
    n_rows = n_freqs * n_time
    inv_n = 1.0 / n_p

    time_col = repeat(time_points, inner = n_freqs)
    freq_col = repeat(frequencies, outer = n_time)

    power_df = DataFrame(time = time_col, freq = freq_col, copycols = false)
    phase_df = DataFrame(time = copy(time_col), freq = copy(freq_col), copycols = false)

    for (e_idx, elec) in enumerate(electrodes)
        col = Vector{Float64}(undef, n_rows)
        idx = 0
        @inbounds for t = 1:n_time, f = 1:n_freqs
            s = 0.0
            @simd for p = 1:n_p
                s += data_4d[p, e_idx, f, t]
            end
            idx += 1
            col[idx] = s * inv_n
        end
        power_df[!, elec] = col
        phase_df[!, elec] = fill(NaN, n_rows)
    end

    sub_layout =
        electrodes == ref_tf.layout.data.label ? copy(ref_tf.layout) :
        subset_layout(ref_tf.layout; channel_selection = channels(electrodes))
    return TimeFreqData(
        file,
        cond_num,
        condition_name,
        power_df,
        phase_df,
        sub_layout,
        ref_tf.sample_rate,
        ref_tf.method,
        baseline,
        copy(ref_tf.analysis_info),
    )
end

function _compute_t_matrix_tf(
    data1::Array{Float64,4},
    data2::Array{Float64,4},
    design::Symbol;
    tail::Symbol = :both,
    compute_p_values::Bool = true,
    t_matrix_buffer::Union{Nothing,Array{Float64,3}} = nothing,
)
    t_mat, df, p_mat, _ = _compute_t_matrix(
        data1,
        data2,
        design;
        tail = tail,
        t_matrix_buffer = t_matrix_buffer,
        compute_p_values = compute_p_values,
        compute_se = false,
    )
    return t_mat, df, p_mat
end

_compute_t_matrix_tf(prepared::TFStatisticalData; tail::Symbol = :both, compute_p_values::Bool = true) = _compute_t_matrix_tf(
    prepared.analysis.data[1],
    prepared.analysis.data[2],
    prepared.analysis.design;
    tail = tail,
    compute_p_values = compute_p_values,
)
