Makie figures created interactively with `GLMakie` can be exported as high-resolution rasters (PNG) or vector graphics (SVG, PDF) using `CairoMakie`.

## Backends

| Backend | Purpose |
|---------|---------|
| `GLMakie` | Interactive display (windows, zooming, panning) |
| `CairoMakie` | Raster and true vector export |

Load `using CairoMakie` without activating it, and pass `backend = CairoMakie` directly inside `save()`.

## File Formats

| Format | Type | Key Option |
|--------|------|------------|
| PNG | Raster | `px_per_unit`: scale pixel resolution (e.g., `4` for print quality) |
| SVG | Vector | `pt_per_unit`: scale canvas size in points |
| PDF | Vector | `pt_per_unit`: scale canvas size in points |

## PNG (Raster)

```julia
save("figure.png", fig)                    # default resolution
save("figure.png", fig; px_per_unit = 4)   # high resolution
save("figure.png", fig; update = false)    # save current interactive view as-is
```

## SVG & PDF (Vector)

Always pass `backend = CairoMakie` when saving vector formats. Otherwise, `save()` uses the active `GLMakie` backend and embeds a rasterized bitmap instead of vector geometry.

```julia
save("figure.svg", fig; backend = CairoMakie)
save("figure.pdf", fig; backend = CairoMakie)
save("figure.pdf", fig; backend = CairoMakie, pt_per_unit = 1.5)  # larger
```

## Quick Reference

```julia
using GLMakie      # interactive work
using CairoMakie   # loaded but not activated

# ... create your plot ...
save("raster.png", fig; px_per_unit = 4)                          # high-res PNG
save("vector.svg", fig; backend = CairoMakie)                     # true vector SVG
save("vector.pdf", fig; backend = CairoMakie, pt_per_unit = 1.5)  # scaled PDF
```
