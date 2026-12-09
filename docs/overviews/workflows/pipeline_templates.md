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
