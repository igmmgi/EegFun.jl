Representational Similarity Analysis (RSA) characterizes neural representational geometry by computing pairwise dissimilarities between multichannel patterns across experimental conditions and tracking how that structure evolves over time.

## Workflow

1. Extract spatial or spatiotemporal patterns across electrodes for each condition.
2. Compute pairwise dissimilarity (such as correlation distance) between all condition pairs to form a Representational Dissimilarity Matrix (RDM) at each time point.
3. Test representational structure statistically across time.
4. Correlate neural RDMs with theoretical model RDMs, behavioral similarity ratings, or data from other measurement modalities.

Because RDMs abstract away the native sensor space, RSA evaluates multivariate activity across all channels while allowing direct comparisons across cognitive models, behavior, and imaging modalities.
