# Preview colour palettes

Preview colour palettes

## Usage

``` r
bf_show_palettes(palettes = bf_palettes, colorblind_only = FALSE)
```

## Arguments

- palettes:

  A named list of palettes. Default is all of
  [bf_palettes](https://blmoran.github.io/bayesfoRest/reference/bf_palettes.md).

- colorblind_only:

  Logical. Show only the colourblind-friendly palettes. Default is
  FALSE.

## Value

A ggplot object.

## Examples

``` r
bf_show_palettes()

bf_show_palettes(colorblind_only = TRUE)

```
