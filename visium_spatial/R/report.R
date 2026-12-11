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
