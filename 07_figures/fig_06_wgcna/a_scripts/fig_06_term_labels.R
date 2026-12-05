# =============================================================================
# fig_06_term_labels.R
# Short display names for GO terms in Figures 6 and 6b (sourced by both
# fig_06_FINAL.R and fig_06b_FINAL.R).
#
# Keyed by GO ID, so the same term gets the same name in both figures and
# in every module. Terms not listed here keep their full GO name (first
# letter capitalised). The companion xlsx files keep the full GO
# Description alongside the label used on the plot.
#
# Rough space available:
#   Fig 6  panel C bars        ~50 characters on one line
#   Fig 6b module labels       2 lines of ~26 characters
# =============================================================================

GO_TERM_SHORT <- c(
  # muscle
  "GO:0043161" = "Proteasomal protein catabolism",                    # proteasome-mediated ubiquitin-dependent protein catabolic process
  "GO:1903749" = "Protein targeting to mitochondria (pos. reg.)",     # positive regulation of establishment of protein localization to mitochondrion
  "GO:0070646" = "Small protein removal (e.g. deubiquitination)",     # protein modification by small protein removal
  "GO:0034976" = "Response to ER stress",                             # response to endoplasmic reticulum stress
  "GO:0042176" = "Regulation of protein catabolism",                  # regulation of protein catabolic process
  "GO:0051246" = "Regulation of protein metabolism",                  # regulation of protein metabolic process
  "GO:0015986" = "ATP synthesis (proton motive force)",               # proton motive force-driven ATP synthesis
  # plasma
  "GO:0072378" = "Fibrin clot formation"                              # blood coagulation, fibrin clot formation
)

# Display label: short name if listed, otherwise the GO name with its
# first letter capitalised (keeps ATP, RNA, ... as written)
go_display_label <- function(id, description) {
  dplyr::coalesce(unname(GO_TERM_SHORT[id]),
                  sub("^(.)", "\\U\\1", description, perl = TRUE))
}
