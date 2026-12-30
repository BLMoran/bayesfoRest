#' Built-in colour palettes
#'
#' @description
#' Ready-made palettes for every bayesfoRest plot. Pass one to `color_palette`
#' either by name (`"ocean"`) or as an object (`bf_palettes$ocean`).
#'
#' * General: `classic`, `ocean`, `woodland`, `sunset`, `berry`, `earth`,
#'   `nordic`
#' * Colourblind-friendly: `cb_okabe_ito`, `cb_tol`, `cb_ibm`, `cb_dusk`,
#'   `greyscale`
#'
#' @details
#' Each palette is a character vector of colours named by the part of the plot
#' it is used for:
#'
#' * `study`: study densities; also "favours intervention" and the main
#'   posterior in [overall_plot()] and [sensitivity_plot()]
#' * `pooled`: pooled effect
#' * `prediction`: prediction interval
#' * `control`: "favours control"
#' * `shrinkage`: shrinkage estimates
#' * `tau`: heterogeneity posterior and null range shading
#' * `overall`: overall effect in subgroup plots
#'
#' Outlines are darkened versions of the fill unless `study_outline` or
#' `prediction_outline` is also given. Plots that compare groups
#' ([ecdf_model_plot()], [ecdf_prior_plot()] and subgroups in [funnel_plot()])
#' use the colours in the order listed.
#'
#' `color_palette` also accepts your own colours, unnamed (used in the order
#' above) or named (parts left out keep their default), and paletteer names
#' such as `"ggsci::nrc_npg"`. An individual `color_*` argument always
#' overrides the palette.
#'
#' `cb_okabe_ito` is from Okabe and Ito; `cb_tol` and `cb_ibm` are adapted from
#' Paul Tol's and IBM's colourblind-safe palettes.
#'
#' @format A named list of `bf_palette` objects.
#'
#' @seealso [bf_show_palettes()] to preview them.
#'
#' @examples
#' bf_palettes$cb_okabe_ito
#'
#' \dontrun{
#' bayes_forest(model = fit, data = dat, measure = "OR",
#'              color_palette = "ocean")
#'
#' # Built-in palette with one colour changed
#' bayes_forest(model = fit, data = dat, measure = "OR",
#'              color_palette = "ocean", color_study_posterior = "grey70")
#'
#' # Your own colours
#' bayes_forest(model = fit, data = dat, measure = "OR",
#'              color_palette = c(study = "#A8DADC", pooled = "#1D3557"))
#' }
#'
#' @export
bf_palettes <- list(
  classic = c(
    study = "#1E90FF", pooled = "#0000FF", prediction = "#FFA500",
    control = "#B22222", shrinkage = "#A020F0", tau = "#77BB41",
    overall = "#00008B",
    study_outline = "#0000FF", prediction_outline = "#EE7600"),
  ocean = c(
    study = "#6BBAE1", pooled = "#0171CA", prediction = "#EDB244",
    control = "#E4694F", shrinkage = "#83539B", tau = "#2C9C8D",
    overall = "#0B3954"),
  woodland = c(
    study = "#90B67C", pooled = "#4C642D", prediction = "#EF9A17",
    control = "#B76B54", shrinkage = "#7B5E8E", tau = "#4B8F89",
    overall = "#2A3A24"),
  sunset = c(
    study = "#F78068", pooled = "#C8455A", prediction = "#E5B53A",
    control = "#3E7CAC", shrinkage = "#7D3C78", tau = "#52ACA3",
    overall = "#4A1942"),
  berry = c(
    study = "#C77EBC", pooled = "#8F317B", prediction = "#EDAE32",
    control = "#3A8288", shrinkage = "#484FAC", tau = "#7CA454",
    overall = "#3C1642"),
  earth = c(
    study = "#C9A26C", pooled = "#606250", prediction = "#58919B",
    control = "#AB3810", shrinkage = "#6F3C7E", tau = "#858817",
    overall = "#3E2723"),
  nordic = c(
    study = "#86B6DC", pooled = "#326995", prediction = "#E0B35A",
    control = "#BE575C", shrinkage = "#917CB6", tau = "#7CA670",
    overall = "#2E3440"),
  cb_okabe_ito = c(
    study = "#56B4E9", pooled = "#0072B2", prediction = "#E69F00",
    control = "#D55E00", shrinkage = "#CC79A7", tau = "#009E73",
    overall = "#000000"),
  cb_tol = c(
    study = "#66CCEE", pooled = "#4477AA", prediction = "#CCBB44",
    control = "#EE6677", shrinkage = "#AA3377", tau = "#BBBBBB",
    overall = "#222255"),
  cb_ibm = c(
    study = "#648FFF", pooled = "#785EF0", prediction = "#FFB000",
    control = "#FE6100", shrinkage = "#DC267F", tau = "#999999",
    overall = "#000000"),
  cb_dusk = c(
    study = "#79B4F4", pooled = "#3760BB", prediction = "#EFB226",
    control = "#D04758", shrinkage = "#7A2B7A", tau = "#A6A18A",
    overall = "#14213D"),
  greyscale = c(
    study = "#BDBDBD", pooled = "#5A5A5A", prediction = "#9B9B9B",
    control = "#3D3D3D", shrinkage = "#000000", tau = "#7A7A7A",
    overall = "#202020")) |>
  purrr::imap(\(colors, name) structure(
    colors,
    class = "bf_palette",
    palette_name = name,
    colorblind = name == "greyscale" || startsWith(name, "cb_")))


#' Preview colour palettes
#'
#' @param palettes A named list of palettes. Default is all of [bf_palettes].
#' @param colorblind_only Logical. Show only the colourblind-friendly palettes.
#'   Default is FALSE.
#'
#' @return A ggplot object.
#'
#' @examples
#' bf_show_palettes()
#' bf_show_palettes(colorblind_only = TRUE)
#'
#' @export
bf_show_palettes <- function(palettes = bf_palettes, colorblind_only = FALSE) {
  if (isTRUE(colorblind_only)) {
    palettes <- purrr::keep(palettes, \(p) isTRUE(attr(p, "colorblind")))
  }

  swatches <- palettes |>
    purrr::imap(\(p, name) {
      colors <- palette_drop_outlines(palette_colors(p))
      tibble::tibble(
        palette = name,
        role = names(colors) %||% as.character(seq_along(colors)),
        color = unname(colors))
    }) |>
    purrr::list_rbind() |>
    dplyr::mutate(
      palette = factor(.data$palette, levels = rev(names(palettes))),
      role = factor(.data$role, levels = unique(.data$role)))

  ggplot2::ggplot(
    swatches,
    ggplot2::aes(x = .data$role, y = .data$palette, fill = .data$color)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1.5) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}


#' @export
print.bf_palette <- function(x, ...) {
  colors <- palette_colors(x)
  cli::cat_line(
    "<bf_palette> ", attr(x, "palette_name"),
    if (isTRUE(attr(x, "colorblind"))) " (colourblind-friendly)")
  purrr::iwalk(colors, \(color, role) {
    swatch <- cli::make_ansi_style(color, bg = TRUE)
    cli::cat_line(swatch("    "), " ", format(role, width = 19), color)
  })
  invisible(x)
}


#' Colours in a `color_palette` value, as a plain character vector
#'
#' @param color_palette A built-in palette name, a paletteer name
#'   ("package::palette"), or a vector of colours.
#'
#' @noRd
palette_colors <- function(color_palette) {
  if (is.factor(color_palette) || !is.character(color_palette) ||
      length(color_palette) == 0) {
    cli::cli_abort(
      "{.arg color_palette} must be a palette name or a character vector of colours.")
  }

  if (is_paletteer_name(color_palette)) {
    return(as.character(paletteer::paletteer_d(color_palette)))
  }

  if (length(color_palette) == 1 && color_palette %in% names(bf_palettes)) {
    color_palette <- bf_palettes[[color_palette]]
  }

  colors <- stats::setNames(as.character(color_palette), names(color_palette))
  invalid <- purrr::discard(unname(colors), is_color)
  if (length(invalid) > 0) {
    cli::cli_abort(c(
      "{.arg color_palette} contains unknown palettes or colours: {.val {invalid}}.",
      "i" = "Built-in palettes: {.val {names(bf_palettes)}}."))
  }
  colors
}

#' @noRd
is_paletteer_name <- function(x) {
  is.character(x) && length(x) == 1 && grepl("::", x, fixed = TRUE)
}

#' @noRd
is_color <- function(x) {
  !is.na(x) &&
    !inherits(try(grDevices::col2rgb(x), silent = TRUE), "try-error")
}

#' @noRd
palette_drop_outlines <- function(colors) {
  if (is.null(names(colors))) return(colors)
  colors[!endsWith(names(colors), "_outline")]
}

#' @noRd
darken_color <- function(color, amount = 0.4) {
  channels <- grDevices::col2rgb(color)[, 1] * (1 - amount)
  grDevices::rgb(channels[1], channels[2], channels[3], maxColorValue = 255)
}


#' Colours for each part of a plot
#'
#' @return Named list of colours. Roles the palette does not cover are absent.
#'
#' @noRd
palette_role_colors <- function(color_palette) {
  roles <- c("study", "pooled", "prediction", "control", "shrinkage", "tau",
             "overall")
  colors <- palette_colors(color_palette)

  if (is.null(names(colors))) {
    # paletteer palettes keep the positions used before built-in palettes existed
    positions <- if (is_paletteer_name(color_palette)) {
      c("study_outline", "study", "pooled", NA, "overall", "shrinkage")
    } else {
      roles
    }
    n <- min(length(colors), length(positions))
    colors <- stats::setNames(colors[seq_len(n)], positions[seq_len(n)])
    colors <- colors[!is.na(names(colors))]
  }

  allowed <- c(roles, "intervention", "study_outline", "prediction_outline")
  unknown <- setdiff(names(colors), allowed)
  if (length(unknown) > 0) {
    cli::cli_abort(c(
      "Unknown name{?s} in {.arg color_palette}: {.val {unknown}}.",
      "i" = "Allowed names: {.val {allowed}}."))
  }

  colors <- as.list(colors[!duplicated(names(colors))])
  if (!is.null(colors[["study"]])) {
    colors$intervention <- colors[["intervention"]] %||% colors[["study"]]
    colors$study_outline <- colors[["study_outline"]] %||%
      darken_color(colors[["study"]])
  }
  if (!is.null(colors[["prediction"]])) {
    colors$prediction_outline <- colors[["prediction_outline"]] %||%
      darken_color(colors[["prediction"]])
  }
  colors
}


#' Translate a palette into values for a function's `color_*` arguments
#'
#' @param color_palette Palette, or NULL for no changes.
#' @param supplied Names of arguments the user set, which are left alone.
#' @param args Named character vector: argument name = palette role.
#'
#' @return Named list of colours to assign.
#'
#' @noRd
palette_args <- function(color_palette, supplied, args) {
  if (is.null(color_palette)) return(list())
  colors <- palette_role_colors(color_palette)
  args[!names(args) %in% supplied] |>
    purrr::map(\(role) colors[[role]]) |>
    purrr::compact()
}


#' One colour per group, for plots that compare groups
#'
#' Vectors named by group are returned unchanged. Otherwise colours are used in
#' order, and interpolated when there are more groups than colours.
#'
#' @noRd
palette_group_colors <- function(color_palette, groups) {
  colors <- palette_colors(color_palette)
  roles <- c(names(bf_palettes$classic), "intervention")
  if (!is.null(names(colors)) &&
      (any(names(colors) %in% groups) || !all(names(colors) %in% roles))) {
    return(colors)
  }

  colors <- unname(palette_drop_outlines(colors))
  n <- length(groups)
  colors <- if (n <= length(colors)) {
    colors[seq_len(n)]
  } else if (length(colors) == 1) {
    rep(colors, n)
  } else {
    grDevices::colorRampPalette(colors)(n)
  }
  stats::setNames(colors, groups)
}
