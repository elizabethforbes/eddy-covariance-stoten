# =============================================================================
# ms_figures.R: the ONLY source of manuscript figures
#
# Builds every figure in the paper (Figs. 2-7) and the supplementary figures
# from the fitted models and data created by the analysis scripts, with one
# shared text style and one table of print sizes.
#
# Run AFTER all analysis scripts (see analysis_pipeline.qmd). It needs:
#   data1, bam_NEE, bam_GPP, gamm_Reco_smoothed     (gam_avgdaily_cropstage_*.r)
#   cumul_daily_plot, cumul_with_harvest, harvest_doy_by_year, mgmt_colors,
#   p_cumNEE, p_cumNECB                              (gam_cumulative_carbon_analysis.r)
#   chamber_daily_mngmnt, pred_grid, p_emm, p1, p2   (gam_finalmodels_chambers.r)
#   p_som, p_cdepths, p_ndepths, pp_*                (soilgeochemistry.r)
#
# Text sizes: figures are saved at their final printed size (mm), so the
# sizes below are true printed point sizes. Elsevier asks for >= 7 pt
# (>= 6 pt for sub/superscripts).
#
# Fig. 1 (site map) is not generated here: the code and coordinates are
# withheld to protect farmer privacy. The anonymized map is provided as
# figures_submission/fig1_fieldmaps.jpg.
# =============================================================================

library(here)
library(tidyverse)
library(patchwork)

# Plotting functions this script uses (definitions live in these files)
source(here("R scripts", "plot_databymanagement.r"))       # plot_management_comparison()
source(here("R scripts", "ms_plot_timeseries_ECfluxes.r")) # plot_timeseries_with_stages(), stage_colors
source(here("R scripts", "ms_plot_te_difference.R"))       # plot_te_difference()

# -----------------------------------------------------------------------------
# Shared style
# -----------------------------------------------------------------------------

# Field colors used in every figure
field_colors <- c("conventional" = "tomato", "organic" = "#E69F00")
field_labels <- c("conventional" = "Conventional", "organic" = "Organic")

# Text sizes in printed points. Added with `&` to a patchwork (or `+` to a
# single plot), this sets the size of every text element while keeping each
# plot's other theme settings (angles, bold strips, legend position).
pub_text <- function(base = 8) {
  theme(
    text            = element_text(size = base),
    axis.title      = element_text(size = base, face = "plain"),
    axis.text       = element_text(size = base - 1),
    axis.text.x     = element_text(size = base - 1),
    axis.text.y     = element_text(size = base - 1),
    strip.text      = element_text(size = base),
    legend.title    = element_text(size = base),
    legend.text     = element_text(size = base - 1),
    plot.title      = element_text(size = base + 1),
    plot.subtitle   = element_text(size = base - 1),
    plot.caption    = element_text(size = base - 1),
    plot.tag        = element_text(size = base + 1, face = "bold")
  )
}

# Set the size of text drawn inside panels (geom_text / geom_label layers),
# in printed points.
set_geom_text_pt <- function(p, pt = 7) {
  if (inherits(p, "patchwork")) {
    p$patches$plots <- lapply(p$patches$plots, set_geom_text_pt, pt = pt)
  }
  if (!is.null(p$layers)) {
    for (i in seq_along(p$layers)) {
      if (inherits(p$layers[[i]]$geom, c("GeomText", "GeomLabel"))) {
        p$layers[[i]]$aes_params$size <- pt / .pt
      }
    }
  }
  p
}

# "grain_fill" -> "grain fill"
stage_label <- function(x) gsub("_", " ", x)

# Axis titles with units, as plotmath (renders the same on every system).
# `v` is a string ("NEE") or a quoted expression (quote(R[eco])).
lab_umol <- function(v) bquote(.(v) ~ "(" * mu * "mol" ~ CO[2] ~ m^-2 ~ s^-1 * ")")
lab_gC_d <- function(v) bquote(.(v) ~ "(g C" ~ m^-2 ~ d^-1 * ")")
lab_gC   <- function(v) bquote(.(v) ~ "(g C" ~ m^-2 * ")")
lab_kg   <- function(v) bquote(.(v) ~ "(kg" ~ m^-2 * ")")
no_x_text <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# -----------------------------------------------------------------------------
# Print sizes: one row per figure. width_mm: 90 = single column,
# 140 = 1.5 column, 190 = full page width.
# -----------------------------------------------------------------------------
fig_specs <- tribble(
  ~object,          ~file,                                   ~width_mm, ~height_mm,
  "fig2",           "fig2_allfluxesbystage",                  90,       175,
  "fig3",           "fig3_timeseries",                       190,       200,
  "fig4",           "fig4_teDifference",                     190,        95,
  "fig5",           "fig5_NEEandNECB_cumulative",            190,       100,
  "fig6",           "fig6_chambers_timeseries",              190,       110,
  "fig7",           "fig7_OM_Cstock_Nstock",                 190,        95,
  "figS1a",         "figS1a_management_allevents",           190,        90,
  "figS1b",         "figS1b_tillage_planting",               190,        80,
  "figS2a",         "figS2a_partialeffects_tillage",         140,       110,
  "figS5a",         "figS5a_chambers_yeareffect",            140,        90,
  "figS5b",         "figS5b_chambers_soilmoisture",          140,       110,
  "figS7",          "figS7_droughtconditions",               140,       170,
  "figS8",          "figS8_soil_partialeffects",             190,       160
)

# Save every figure that exists, at its print size.
#   device = "tiff" (600 dpi, LZW-compressed) or "pdf" (vector).
save_figures <- function(dir = here("final_figures"), device = c("tiff", "pdf"),
                         dpi = 600, only = NULL) {
  device <- match.arg(device)
  specs  <- if (is.null(only)) fig_specs else dplyr::filter(fig_specs, object %in% only)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (i in seq_len(nrow(specs))) {
    s <- specs[i, ]
    if (!exists(s$object)) { message("Skipping ", s$object, " (not built)"); next }
    path <- file.path(dir, paste0(s$file, ".", device))
    set.seed(42)  # fixed jitter, so points don't move between saves
    if (device == "tiff") {
      ggsave(path, get(s$object), width = s$width_mm, height = s$height_mm,
             units = "mm", dpi = dpi, compression = "lzw", bg = "white")
    } else {
      ggsave(path, get(s$object), width = s$width_mm, height = s$height_mm,
             units = "mm", device = cairo_pdf, bg = "white")
    }
    message("Saved ", path)
  }
  invisible(specs)
}

# =============================================================================
# Fig. 2: Mean daily fluxes by crop stage and management (EC)
# =============================================================================
fig2_panel <- function(var, ylab) {
  plot_management_comparison(data1, flux_var = var) +
    scale_x_discrete(labels = stage_label) +
    scale_fill_manual(values = field_colors, labels = field_labels, name = "Management") +
    scale_colour_manual(values = field_colors, guide = "none") +
    labs(title = NULL, subtitle = NULL, y = ylab)
}
fig2 <- suppressMessages(fig2_panel("NEE",  lab_umol("NEE")) /
        fig2_panel("GPP",  lab_umol("GPP")) /
        fig2_panel("Reco", lab_umol(quote(R[eco])))) +
  plot_layout(guides = "collect") &
  pub_text() &
  theme(legend.position = "bottom")
# stage labels only under the bottom panel (applied after pub_text so they stick)
fig2[[1]] <- fig2[[1]] + no_x_text
fig2[[2]] <- fig2[[2]] + no_x_text

# =============================================================================
# Fig. 3: Gap-filled daily time series, colored by crop stage
# =============================================================================
fig3_panel <- function(var, ylab) {
  suppressMessages(
    plot_timeseries_with_stages(data1, flux_var = var) +
      scale_colour_manual(values = stage_colors, name = "Crop stage",
                          labels = stage_label, na.translate = FALSE) +
      scale_x_date(date_breaks = "3 months", date_labels = "%b %Y") +
      scale_fill_viridis_c(name = "Air temperature (°C)", alpha = 0.2) +
      labs(y = ylab)
  )
}
fig3 <- fig3_panel("NEE_gapfilled",  lab_gC_d("NEE")) /
        fig3_panel("GPP_gapfilled",  lab_gC_d("GPP")) /
        fig3_panel("Reco_gapfilled", lab_gC_d(quote(R[eco]))) +
  plot_layout(guides = "collect") &
  pub_text() &
  theme(legend.position = "bottom")
# dates only under the bottom panel
fig3[[1]] <- fig3[[1]] + no_x_text
fig3[[2]] <- fig3[[2]] + no_x_text

# =============================================================================
# Fig. 4: Organic minus conventional across temperature x VPD
#
# Green = organic higher; purple = conventional higher (green/purple, so the
# palette doesn't reuse the gold that means "organic" in the other figures).
# The figure caption should state the color meaning.
# =============================================================================
te_colors <- c(green = "#1B7837", purple = "#762A83")

recolor_te <- function(p, better_direction) {
  old  <- p$scales$get_scales("fill")
  low  <- if (better_direction == "negative") te_colors[["green"]] else te_colors[["purple"]]
  high <- if (better_direction == "negative") te_colors[["purple"]] else te_colors[["green"]]
  suppressMessages(
    p + scale_fill_gradient2(low = low, mid = "white", high = high, midpoint = 0,
                             name = old$name, limits = old$limits,
                             oob = scales::squish, na.value = "grey92")
  )
}

# Fig. 4 styling: adjust here
te_corner_labels <- list(bl = "Cool,\nhumid", br = "Warm,\nhumid",
                         tl = "Cool,\ndry",   tr = "Hot,\ndry")
te_label_alpha <- 0.6    # white box behind corner labels (0 = no box)
te_point_alpha <- 0.10   # observation points
te_point_size  <- 0.4

style_te_layers <- function(p) {
  for (i in seq_along(p$layers)) {
    g <- p$layers[[i]]$geom
    if (inherits(g, "GeomLabel")) {
      p$layers[[i]]$aes_params$fill <- scales::alpha("white", te_label_alpha)
    }
    if (inherits(g, "GeomPoint")) {
      p$layers[[i]]$aes_params$alpha <- te_point_alpha
      p$layers[[i]]$aes_params$size  <- te_point_size
    }
  }
  p
}

fig4_panel <- function(model, flux_var, temp_var, climate_var, better, title) {
  p <- plot_te_difference(
    model = model, data = data1, flux_var = flux_var,
    temp_var = temp_var, climate_var = climate_var,
    better_direction = better, layout = "temp_vpd",
    corner_labels = te_corner_labels
  )
  p <- recolor_te(p, better)
  p <- style_te_layers(p)
  p <- set_geom_text_pt(p, 7)
  p + labs(title = title, subtitle = NULL) +
    theme(legend.position = "bottom")
}

fig4 <- fig4_panel(bam_NEE, "NEE", "air_temperature", "VPD", "negative", "NEE") +
  (fig4_panel(bam_GPP, "GPP", "air_temperature", "VPD", "positive", "GPP") + ylab(NULL)) +
  (fig4_panel(gamm_Reco_smoothed, "R[eco]", "air_temperature_7", "VPD_7", "neutral",
              expression(R[eco])) + ylab(NULL)) +
  plot_layout(guides = "keep") &
  pub_text()

# =============================================================================
# Fig. 5: Cumulative NEE and NECB, with year-end totals
# Totals are calculated here from the same data (no hand-placed labels), so
# they always match Table 6.
# =============================================================================
end_labels <- function(dat, value, se) {
  dat %>%
    group_by(management, year) %>%
    slice_max(doy, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(management, year, doy,
              y     = {{ value }},
              label = sprintf("%.0f ± %.0f", {{ value }}, 1.96 * {{ se }})) %>%
    mutate(ypos = if_else(management == "conventional", 590, 520))  # key in empty top-left corner
}
label_colors <- c("conventional" = "#B03A2E", "organic" = "#A86A00")

add_end_labels <- function(p, labs_df) {
  for (m in names(label_colors)) {
    p <- p + geom_text(data = dplyr::filter(labs_df, management == m),
                       aes(x = 5, y = ypos, label = label),
                       hjust = 0, vjust = 1, colour = label_colors[[m]], size = 7 / .pt,
                       inherit.aes = FALSE)
  }
  p
}

nee_labels  <- end_labels(cumul_daily_plot,   cumNEE_g, cumNEE_g_se)
necb_labels <- end_labels(cumul_with_harvest, cumNECB,  cumNEE_se)

fig5 <- (add_end_labels(p_cumNEE, nee_labels) +
           labs(y = lab_gC("Cumulative NEE"))) +
  (add_end_labels(p_cumNECB, necb_labels) +
     labs(y = lab_gC("Cumulative NECB")) +
     guides(colour = "none", fill = "none")) +   # one shared legend
  plot_layout(guides = "collect") &
  pub_text() &
  theme(legend.position = "bottom")

# =============================================================================
# Fig. 6: Chamber NEE and Reco, 2019 and 2020, with model predictions
# One facet per year (drops the empty winter), month labels only.
# =============================================================================
ch_obs  <- chamber_daily_mngmnt %>%
  mutate(date = as.Date(date), yr = format(date, "%Y"))
ch_pred <- pred_grid %>%
  mutate(date = as.Date(date), yr = as.character(year))

fig6_panel <- function(obs_var, fit, lo, hi, ylab) {
  ggplot() +
    geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
    geom_ribbon(data = ch_pred,
                aes(x = date, ymin = .data[[lo]], ymax = .data[[hi]], fill = management),
                alpha = 0.2) +
    geom_line(data = ch_pred,
              aes(x = date, y = .data[[fit]], colour = management), linewidth = 0.7) +
    geom_point(data = ch_obs,
               aes(x = date, y = .data[[obs_var]], colour = management),
               alpha = 0.6, size = 1) +
    facet_grid(. ~ yr, scales = "free_x", space = "free_x") +
    scale_x_date(date_breaks = "1 month", date_labels = "%b") +
    scale_colour_manual(values = field_colors, labels = field_labels, name = "Management") +
    scale_fill_manual(values = field_colors, labels = field_labels, name = "Management") +
    labs(x = NULL, y = ylab) +
    theme_bw() +
    theme(panel.grid.minor = element_blank())
}

fig6 <- (fig6_panel("NEE_umolm2sec_mean", "NEE_fit", "NEE_lower", "NEE_upper",
                    lab_umol("NEE")) /
         fig6_panel("Rs_umolm2sec_mean", "Rs_fit", "Rs_lower", "Rs_upper",
                    lab_umol(quote(R[eco])))) +
  plot_layout(guides = "collect") &
  pub_text() &
  theme(legend.position = "bottom")
# year strips only on the top row
fig6[[2]] <- fig6[[2]] + theme(strip.text = element_blank(), strip.background = element_blank())

# =============================================================================
# Fig. 7: Soil organic matter, C stock and N stock by depth
# =============================================================================
fig7_fix <- function(p, ylab, xlab = NULL) {
  p + labs(y = ylab, x = xlab, fill = "Management", colour = "Management") +
    scale_fill_manual(values = field_colors, labels = field_labels, name = "Management") +
    scale_colour_manual(values = field_colors, labels = field_labels, name = "Management")
}
fig7 <- suppressMessages(
  fig7_fix(p_som,     "Organic matter (%)") +
  fig7_fix(p_cdepths, lab_kg("Carbon stock"), "Sample depth (cm)") +
  fig7_fix(p_ndepths, lab_kg("Nitrogen stock"))
) +
  plot_layout(guides = "collect") &
  pub_text() &
  theme(legend.position = "bottom")

# =============================================================================
# Supplementary figures (each built only if its source objects exist)
# =============================================================================

# Fig. S1a/S1b: management timelines. Needs p_mgmt_events and p_tillage_planting,
# named in plot_managementevents_Gantt.r (see PIPELINE_EDITS.md, edit 4).
source(here("R scripts", "plot_managementevents_Gantt.r"))
if (exists("p_mgmt_events"))      figS1a <- p_mgmt_events + pub_text()
if (exists("p_tillage_planting")) figS1b <- p_tillage_planting + pub_text()

# Fig. S2a: partial effect of days since tillage (EC models)
source(here("R scripts", "ms_plot_partialeffects_tillage.r"))
if (all(sapply(c("t1", "t2", "t3"), exists))) {
  figS2a <- t1 + t2 + t3 + plot_layout(ncol = 2) & pub_text()
}

# Fig. S5a/S5b: chamber year effect and soil-moisture partial effects
if (exists("p_emm")) figS5a <- p_emm + pub_text()
if (exists("p1") && exists("p2")) figS5b <- p1 + p2 + plot_layout(ncol = 1) & pub_text()

# Fig. S7: climate and drought conditions
source(here("R scripts", "ms_plot_droughtconditions.r"))
figS7 <- p_temp / p_vpd / p_vwc / p_drought & pub_text()

# Fig. S8: soil model partial effects
if (all(sapply(c("pp_som", "pp_ratio", "pp_cstock", "pp_nstock"), exists))) {
  figS8 <- wrap_plots(pp_som, pp_ratio, pp_cstock, pp_nstock, ncol = 2) & pub_text()
}

# Not built here yet (still made inside their own scripts):
#   Fig. S2b (Reco with vs. without the tillage term; base-R plot in
#   gam_avgdaily_cropstage_Reco.r), Fig. S3 (ERA5 bias correction;
#   gapfill_VPDandAirT_forcumulative.r), Fig. S6 (in situ soil moisture;
#   supporting_data_viz.r).

# To save everything at print size:
save_figures()                  # TIFF, 600 dpi, into final_figures/
# save_figures(device = "pdf")    # vector PDFs
# save_figures(only = "fig4")     # just one
