`plot_erp_measurement_gui` opens an interactive window for exploring ERP measurements with live visual feedback on the waveform. Adjust the analysis interval, baseline window, measurement type, and channel directly to check how parameter choices affect amplitude and latency metrics before running batch analyses or when demonstrating measurement trade-offs in class.

## Relationship to `erp_measurements`

Once you settle on an analysis window, baseline, and measurement definition in the GUI, pass the same parameters to `EegFun.erp_measurements()` for reproducible batch extraction across participants.

The examples below cover launching the GUI with all conditions overlaid, inspecting a single condition, and opening the viewer with pre-configured channel, measurement type, and interval settings.
