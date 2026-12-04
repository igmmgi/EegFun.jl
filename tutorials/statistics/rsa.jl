# Demo: Representational Similarity Analysis (RSA)
# Shows RSA analysis with multiple participants, dissimilarity measures,
# grand averaging with noise ceiling, RDM heatmaps, and timecourse visualization.

using EegFun
using GLMakie

@info EegFun.section("Representational Similarity Analysis (RSA)")
println("Basic RSA analysis...")

# Create synthetic data for multiple participants
all_participant_epochs =
    [[EegFun.create_synthetic_epochs(p, c, "condition_$c", 100; n_timepoints = 250, sample_rate = 250) for c = 1:3] for p = 1:5]

# Perform RSA for each participant using batch method
all_rsa_results = EegFun.rsa(all_participant_epochs; dissimilarity_measure = :correlation, average_trials = true)
all_rsa_results =
    EegFun.rsa(all_participant_epochs; dissimilarity_measure = :correlation, average_trials = true, normalize_method = :zscore)

# Compute grand average with noise ceiling
grand_avg_rsa = EegFun.grand_average(all_rsa_results)

# RSA Plots
EegFun.plot_rdm_heatmap(grand_avg_rsa, time_point = 0.0, plot_title = "Grand Average RDM")
EegFun.plot_rdm_heatmap(grand_avg_rsa, plot_title = "Grand Average RDM (time-averaged)")
EegFun.plot_rdm_timecourse(grand_avg_rsa, plot_title = "Dissimilarity Over Time")
