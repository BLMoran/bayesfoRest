# Built-in colour palettes

Ready-made palettes for every bayesfoRest plot. Pass one to
`color_palette` either by name (`"ocean"`) or as an object
(`bf_palettes$ocean`).

- General: `classic`, `ocean`, `woodland`, `sunset`, `berry`, `earth`,
  `nordic`

- Colourblind-friendly: `cb_okabe_ito`, `cb_tol`, `cb_ibm`, `cb_dusk`,
  `greyscale`

## Usage

``` r
bf_palettes
```

## Format

A named list of `bf_palette` objects.

## Details

Each palette is a character vector of colours named by the part of the
plot it is used for:

- `study`: study densities; also "favours intervention" and the main
  posterior in
  [`overall_plot()`](https://blmoran.github.io/bayesfoRest/reference/overall_plot.md)
  and
  [`sensitivity_plot()`](https://blmoran.github.io/bayesfoRest/reference/sensitivity_plot.md)

- `pooled`: pooled effect

- `prediction`: prediction interval

- `control`: "favours control"

- `shrinkage`: shrinkage estimates

- `tau`: heterogeneity posterior and null range shading

- `overall`: overall effect in subgroup plots

Outlines are darkened versions of the fill unless `study_outline` or
`prediction_outline` is also given. Plots that compare groups
([`ecdf_model_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_model_plot.md),
[`ecdf_prior_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_prior_plot.md)
and subgroups in
[`funnel_plot()`](https://blmoran.github.io/bayesfoRest/reference/funnel_plot.md))
use the colours in the order listed.

`color_palette` also accepts your own colours, unnamed (used in the
order above) or named (parts left out keep their default), and paletteer
names such as `"ggsci::nrc_npg"`. An individual `color_*` argument
always overrides the palette.

`cb_okabe_ito` is from Okabe and Ito; `cb_tol` and `cb_ibm` are adapted
from Paul Tol's and IBM's colourblind-safe palettes.

## See also

[`bf_show_palettes()`](https://blmoran.github.io/bayesfoRest/reference/bf_show_palettes.md)
to preview them.

## Examples

``` r
bf_palettes$cb_okabe_ito
#> <bf_palette> cb_okabe_ito (colourblind-friendly)
#>      study              #56B4E9
#>      pooled             #0072B2
#>      prediction         #E69F00
#>      control            #D55E00
#>      shrinkage          #CC79A7
#>      tau                #009E73
#>      overall            #000000

if (FALSE) { # \dontrun{
bayes_forest(model = fit, data = dat, measure = "OR",
             color_palette = "ocean")

# Built-in palette with one colour changed
bayes_forest(model = fit, data = dat, measure = "OR",
             color_palette = "ocean", color_study_posterior = "grey70")

# Your own colours
bayes_forest(model = fit, data = dat, measure = "OR",
             color_palette = c(study = "#A8DADC", pooled = "#1D3557"))
} # }
```
