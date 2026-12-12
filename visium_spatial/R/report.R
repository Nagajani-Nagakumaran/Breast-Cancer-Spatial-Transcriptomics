# Presentation helpers for reader-facing tables. Exported CSVs are written from the
# unformatted data; these functions are used only for display.

fmt_int <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_num <- function(x, digits = 1) formatC(x, format = "f", digits = digits, big.mark = ",")
fmt_pct <- function(x, digits = 1) paste0(fmt_num(x, digits), "%")

# Integer display, with one decimal only where a value is not a whole number (e.g. a median of 9,720.5).
fmt_count <- function(x) ifelse(abs(x - round(x)) < 1e-9, fmt_int(x), fmt_num(x, 1))

yes_no <- function(x) ifelse(x, "Yes", "No")

# Numbered tables: "Table <notebook>.<n>" in the main text, "Table <notebook>.A<n>" in appendices.
report_table <- function(x, number, caption, align = NULL) {
  knitr::kable(x, format = "pipe", align = align, row.names = FALSE,
               caption = paste0("**Table ", number, ".** ", caption))
}

# Count with its percentage, e.g. "80 (6.7)".
fmt_n_pct <- function(n, pct, digits = 1) paste0(fmt_int(n), " (", fmt_num(pct, digits), ")")

# Horizontal colour bar and legend spacing used under spatial maps.
colourbar_guide <- function(width_mm = 48, height_mm = 3.5) {
  ggplot2::guide_colourbar(title.position = "top", title.hjust = .5,
                           barwidth = grid::unit(width_mm, "mm"), barheight = grid::unit(height_mm, "mm"))
}
map_theme <- ggplot2::theme(legend.title = ggplot2::element_text(size = 9.5),
                            legend.text = ggplot2::element_text(size = 9),
                            legend.margin = ggplot2::margin(0, 0, 0, 0),
                            legend.box.spacing = grid::unit(2, "pt"),
                            plot.margin = ggplot2::margin(2, 4, 2, 4))
