# Colour Palettes

``` r

library(bayesfoRest)
```

bayesfoRest comes with 12 colour palettes, five of them
colourblind-friendly. Pass one to `color_palette` by name:

``` r

bayes_forest(
  model = model_bin,
  data = binary_es,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  n_ctrl = N_Control,
  n_int = N_Intervention,
  event_ctrl = Event_Control,
  event_int = Event_Intervention,
  xlim = c(0.1, 3.5),
  color_palette = "ocean"
)
```

The examples here use `model_bin` and `binary_es` from
[`vignette("bayesfoRest")`](https://blmoran.github.io/bayesfoRest/articles/bayesfoRest.md).

`color_palette` works in
[`bayes_forest()`](https://blmoran.github.io/bayesfoRest/reference/bayes_forest.md),
[`forest_sens_plot()`](https://blmoran.github.io/bayesfoRest/reference/forest_sens_plot.md),
[`sensitivity_plot()`](https://blmoran.github.io/bayesfoRest/reference/sensitivity_plot.md),
[`overall_plot()`](https://blmoran.github.io/bayesfoRest/reference/overall_plot.md),
[`funnel_plot()`](https://blmoran.github.io/bayesfoRest/reference/funnel_plot.md),
[`ecdf_model_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_model_plot.md)
and
[`ecdf_prior_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_prior_plot.md).
Risk of bias plots keep their standard colours.

## See the palettes

``` r

bf_show_palettes()
```

![Grid of colour swatches for the 12 built-in palettes, one row per
palette and one column per part of the
plot.](palettes_files/figure-html/show-all-1.png)

To see the hex codes for one palette, print it:

``` r

bf_palettes$ocean
#> <bf_palette> ocean
#>      study              #6BBAE1
#>      pooled             #0171CA
#>      prediction         #EDB244
#>      control            #E4694F
#>      shrinkage          #83539B
#>      tau                #2C9C8D
#>      overall            #0B3954
```

## Colourblind-friendly palettes

``` r

bf_show_palettes(colorblind_only = TRUE)
```

![Grid of colour swatches for the five colourblind-friendly
palettes.](palettes_files/figure-html/show-cb-1.png)

| Palette | Notes |
|----|----|
| `cb_okabe_ito` | The Okabe-Ito palette |
| `cb_tol` | Adapted from Paul Tol’s palettes |
| `cb_ibm` | Adapted from the IBM palette. Its control and shrinkage colours are close for people with blue-yellow colour blindness, which is rare |
| `cb_dusk` | Softer blues, gold and plum |
| `greyscale` | For black-and-white printing |

## What each colour is used for

Each palette names its colours by the part of the plot they are used
for:

| Name | Used for |
|----|----|
| `study` | Study densities and “favours intervention”. Also the main posterior in [`overall_plot()`](https://blmoran.github.io/bayesfoRest/reference/overall_plot.md) and [`sensitivity_plot()`](https://blmoran.github.io/bayesfoRest/reference/sensitivity_plot.md), and the points in [`funnel_plot()`](https://blmoran.github.io/bayesfoRest/reference/funnel_plot.md) |
| `pooled` | Pooled effect |
| `prediction` | Prediction interval |
| `control` | “Favours control” |
| `shrinkage` | Shrinkage estimates |
| `tau` | Heterogeneity posterior and null range shading |
| `overall` | Overall effect in subgroup plots |

Outlines are a darker version of the fill.

## Change individual colours

An individual `color_*` argument overrides the palette:

``` r

bayes_forest(
  model = model_bin,
  data = binary_es,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  n_ctrl = N_Control,
  n_int = N_Intervention,
  event_ctrl = Event_Control,
  event_int = Event_Intervention,
  color_palette = "ocean",
  color_study_posterior = "grey70"
)
```

To reuse a change across several plots, edit a copy of the palette:

``` r

my_ocean <- bf_palettes$ocean
my_ocean["pooled"] <- "#1D3557"

bf_show_palettes(list(ocean = bf_palettes$ocean, my_ocean = my_ocean))
```

![](palettes_files/figure-html/edit-1.png)

``` r

overall_plot(
  model = model_bin,
  data = binary_es,
  measure = "OR",
  add_tau = TRUE,
  color_palette = my_ocean
)
```

## Use your own colours

Give a vector named by part of the plot. Any part you leave out keeps
its default colour:

``` r

my_colours <- c(
  study = "#A8DADC",
  pooled = "#1D3557",
  prediction = "#F4A261",
  shrinkage = "#6D597A"
)

bayes_forest(
  model = model_bin,
  data = binary_es,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  n_ctrl = N_Control,
  n_int = N_Intervention,
  event_ctrl = Event_Control,
  event_int = Event_Intervention,
  color_palette = my_colours
)
```

You can set `intervention`, `study_outline` and `prediction_outline` in
the same way. Unnamed colours are used in the order of the table above.

## Plots that compare groups

[`ecdf_model_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_model_plot.md),
[`ecdf_prior_plot()`](https://blmoran.github.io/bayesfoRest/reference/ecdf_prior_plot.md)
and
[`funnel_plot()`](https://blmoran.github.io/bayesfoRest/reference/funnel_plot.md)
with `subgroup = TRUE` give each group its own colour, taken from the
palette in order. If there are more groups than colours, the palette is
blended to make enough.

``` r

priors <- list(
  vague = list(
    name = "Vague",
    mu_prior = bf_normal(0, 10),
    tau_prior = bf_half_cauchy(0, 1)),
  weakreg = list(
    name = "Weakly Regularising",
    mu_prior = bf_normal(0, 1),
    tau_prior = bf_half_cauchy(0, 0.5)),
  informative = list(
    name = "Informative",
    mu_prior = bf_normal(0, 0.5),
    tau_prior = bf_half_cauchy(0, 0.3))
)

ecdf_prior_plot(
  model = model_bin,
  data = binary_es,
  priors = priors,
  measure = "OR",
  color_palette = "cb_okabe_ito"
)
```

To choose the colour for each group, name the vector by group:

``` r

ecdf_prior_plot(
  model = model_bin,
  data = binary_es,
  priors = priors,
  measure = "OR",
  color_palette = c(
    "Vague" = "#BBBBBB",
    "Weakly Regularising" = "#4477AA",
    "Informative" = "#EE6677")
)
```

## Use a paletteer palette

Any discrete palette from
[paletteer](https://emilhvitfeldt.github.io/paletteer/) works as
`"package::palette"`. Some palettes need their source package installed.

``` r

bayes_forest(
  model = model_bin,
  data = binary_es,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  n_ctrl = N_Control,
  n_int = N_Intervention,
  event_ctrl = Event_Control,
  event_int = Event_Intervention,
  color_palette = "ggsci::nrc_npg"
)
```

Choose one with at least six colours. In forest plots they are used in
this order: study outline, study, pooled, (unused), overall, shrinkage.
Prediction intervals keep their default colour.
