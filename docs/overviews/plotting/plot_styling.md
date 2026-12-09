Plot appearance in EegFun can be customized at the figure level with Makie themes (`EegFun.theme_eegfun()`, `with_theme`, `Theme`) or per call via function keyword arguments.

## Theming Precedence

EegFun applies `EegFun.theme_eegfun()` per figure rather than mutating your global Makie theme, resolving styling in the following order:

1. **Function keyword arguments (`kwargs`)**: highest priority; always override active themes (e.g., `color`, `colormap`, `linewidth`, `plot_title_fontsize`).
2. **User themes (`with_theme` / `set_theme!`)**: override EegFun defaults for colors, palettes, fonts, and backgrounds (e.g., `theme_ggplot2()`, `theme_dark()`, or a custom `Theme(...)`).
3. **`EegFun.theme_eegfun()`**: built-in per-figure defaults applied when no custom theme or keyword override is given.

## Common Customizations

- **Palettes and colormaps**: set `palette = (color = [...],)` for multi-condition line plots (`plot_erp`) and `colormap = :inferno` for scalp maps (`plot_topography`).
- **Font scaling**: pass `theme_fontsize` to scale all figure fonts together, or `plot_title_fontsize` for titles only.
- **Publication layouts**: combine a `Theme(fontsize = ..., palette = ..., linewidth = ...)` block with layout options such as `layout = :grid`, `yreversed = true`, and `legend_channel`.

