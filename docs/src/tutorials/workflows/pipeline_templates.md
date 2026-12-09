# Pipeline Templates

`generate_pipeline_template` and `generate_config_template` scaffold paired Julia pipeline scripts and TOML parameter files for batch EEG preprocessing studies.

## Pipeline Templates

`generate_pipeline_template` writes a Julia script structured with a participant loop, logging and error handling, configurable numbered processing steps and subsections, and TOML configuration loading.

## Configuration Templates

`generate_config_template` writes a TOML file containing the preprocessing parameter blocks:

- **Files**: input and output directory paths.
- **Filter**: high-pass, low-pass, and ICA-specific filter cutoffs.
- **EOG**: EOG channel names and correlation thresholds.
- **EEG**: artifact and extreme-value detection thresholds.
- **ICA**: whether to run ICA and data-percentage settings.
- **Layout**: neighbor distance criterion.
- **Epoch**: epoch start and end timing parameters.

## Typical Setup

1. Generate both template files.
2. Fill in study-specific paths and thresholds in the TOML config.
3. Add or adjust processing steps in the generated Julia script.
4. Run the pipeline across participants.


## Code Examples

::: details Show Code

```julia
# Demo: Pipeline Templates
# Shows how to generate scaffold files for custom preprocessing pipelines
# and configuration templates.

# Note: EegFun.example_path() resolves bundled example data paths.
# When using your own data, simply pass the file path directly, e.g.:
# dat = EegFun.read_raw_data("/path/to/your/data.bdf")

using EegFun
using GLMakie

#######################################################################
# GENERATE A PIPELINE TEMPLATE
#######################################################################

# Generate a basic pipeline template with default settings
# This creates a .jl file with all the boilerplate: logging, config loading,
# error handling, and a structured loop for custom processing steps
EegFun.generate_pipeline_template("my_custom_pipeline.jl")

# Generate with a custom function name and more steps
EegFun.generate_pipeline_template(
    "my_pipeline.jl",
    "my_preprocess";
    options = EegFun.PipelineTemplateOptions(num_steps = 8, subsections_per_step = 3),
)


#######################################################################
# GENERATE A CONFIG TEMPLATE
#######################################################################

# Generate a TOML configuration template with all available settings
EegFun.generate_config_template(filename = "my_config.toml")

# The generated config includes sections for:
# - files (input/output paths)
# - filter (highpass, lowpass, ICA-specific filters)
# - eog (EOG channel configuration and thresholds)
# - eeg (artifact and extreme value thresholds)
# - ica (whether to apply, percentage of data)
# - layout (neighbor criterion)
# - epoch timing (start/end times)

# You can read and inspect a config file
# cfg = EegFun.read_config("my_config.toml")
# EegFun.print_config(cfg)


#######################################################################
# CLEANUP
#######################################################################

# Remove generated template files (for demo purposes)
isfile("my_custom_pipeline.jl") && rm("my_custom_pipeline.jl")
isfile("my_pipeline.jl") && rm("my_pipeline.jl")
isfile("my_config.toml") && rm("my_config.toml")
```

:::

## See Also

- [API Reference](../../reference/index.md)
