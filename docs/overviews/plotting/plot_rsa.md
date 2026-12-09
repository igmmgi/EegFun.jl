Representational Similarity Analysis (RSA) plotting functions inspect pairwise neural dissimilarity matrices (RDMs), track how dissimilarity between condition pairs evolves over time, and compare observed neural RDMs against theoretical model RDMs.

## Plotting Functions

| Function | Purpose |
| --- | --- |
| `plot_rdm_heatmap(rsa_result)` | Display an RDM as a heatmap at one time point or averaged across time |
| `plot_rdm_timecourse(rsa_result)` | Plot pairwise dissimilarity over time |
| `plot_model_correlations(rsa_result)` | Plot neural-to-model RDM correlations over time |

## Parameters

| Parameter | Function | Description |
| --- | --- | --- |
| `time_point` | `plot_rdm_heatmap` | Specific time (seconds or index); `nothing` averages across time |
| `condition_pairs` | `plot_rdm_timecourse` | Pairs to plot (`:all` plots every pair) |
| `colorbar_plot` | All | Show or hide colorbar |
| `colormap` | All | Colormap for the heatmap |
