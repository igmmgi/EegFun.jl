# Demo: Plotting RSA Results
# Shows how to visualise Representational Similarity Analysis results:
# RDM heatmaps, dissimilarity timecourses, and model correlations.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# LOAD DATA AND COMPUTE RSA
#######################################################################

dat = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

EegFun.highpass_filter!(dat, 0.1)
EegFun.lowpass_filter!(dat, 30.0)

epoch_cfg = [
    EegFun.EpochCondition(name = "Cond 1", trigger_sequences = [[1]]),
    EegFun.EpochCondition(name = "Cond 2", trigger_sequences = [[2]]),
    EegFun.EpochCondition(name = "Cond 3", trigger_sequences = [[3]]),
    EegFun.EpochCondition(name = "Cond 4", trigger_sequences = [[5]]),
]
epochs = EegFun.extract_epochs(dat, epoch_cfg, (-0.25, 0.8))
EegFun.baseline!(epochs, (-0.2, 0.0))

# Compute time-resolved RSA
rsa_result = EegFun.rsa(epochs)

#######################################################################
# RDM HEATMAPS (SINGLE TIME, MULTI-TIMEPOINT GRID, & TIME-AVERAGED)
#######################################################################

# Convenience dispatcher (defaults to :rdm, or :correlations if models are attached)
EegFun.plot_rsa(rsa_result)

# Average RDM across time (default :Blues sequential colormap, diagonal top-left to bottom-right)
EegFun.plot_rdm_heatmap(rsa_result)

# RDM at a single latency (300 ms post-stimulus)
EegFun.plot_rdm_heatmap(rsa_result, time_point = 0.3)

# Multi-timepoint RDM grid with shared color scale
EegFun.plot_rdm_heatmap(rsa_result, time_point = [0.1, 0.25, 0.4, 0.55])

#######################################################################
# DISSIMILARITY TIMECOURSE
#######################################################################

# Mean off-diagonal dissimilarity ± SE across all condition pairs
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = :mean)

# All unique condition pairs (or via dispatcher: plot_rsa(rsa_result; plot_type = :timecourse))
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = :all)

# Specific condition pairs
EegFun.plot_rdm_timecourse(rsa_result, condition_pairs = [(1, 2), (1, 3), (2, 4)])

#######################################################################
# MODEL CORRELATIONS
#######################################################################

# Build theoretical model RDMs and compare against the neural RDM time series
category_model = EegFun.create_rdm([:A, :A, :B, :B]; method = :categorical)
graded_model = EegFun.create_rdm([1.0, 2.0, 3.0, 4.0]; method = :difference)

rsa_models = EegFun.compare_models(rsa_result, [category_model, graded_model]; model_names = ["Category", "Graded"], n_permutations = 100)

# Plot model correlation timecourses with significance bars
EegFun.plot_model_correlations(rsa_models)
