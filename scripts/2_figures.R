# ============================================================
# 2. FIGURES
#
# Makes Figures 1-4, S1 and S3. Run 1_models.R first (or use the saved
# output/model_results.rds that comes with this repository).
#
# Reads:  output/model_results.rds, data/invertebrates_by_taxon.csv,
#         data/snail_bootstraps.csv, data/metabolism_daily.csv
# Writes: figures/Figure_*.pdf and .png
# ============================================================
library(tidyverse)
library(patchwork)
library(grid)

dir.create("figures", showWarnings = FALSE)
results <- readRDS("output/model_results.rds")

# ------------------------------------------------------------
# Shared settings
# ------------------------------------------------------------
TREATMENTS <- c("Ambient", "+P", "+N")
COLORS     <- c("Ambient" = "grey70", "+P" = "#FFD827", "+N" = "#49B7FF")
TEMPS      <- c("11" = 9.7, "18" = 10.3, "9" = 12.7, "6" = 15.1)
C_PER_DM   <- 0.5                                      # g C per g dry mass

temp_factor      <- function(stream) factor(TEMPS[as.character(stream)], levels = sort(TEMPS))
treatment_factor <- function(year) factor(year, levels = 2015:2017, labels = TREATMENTS)

paper_theme <- theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 6, color = "black"),
        axis.title = element_text(size = 8),
        plot.margin = margin(6, 6, 6, 6, unit = "pt"),
        legend.title = element_blank(), legend.text = element_text(size = 8),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.justification = c("left", "top"))
no_x_axis <- theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

save_figure <- function(name, plot, width, height, pdf_device = pdf) {
  ggsave(paste0("figures/", name, ".pdf"), plot, device = pdf_device, width = width, height = height)
  ggsave(paste0("figures/", name, ".png"), plot, width = width, height = height, dpi = 600, bg = "white")
}

LAB_BIOMASS    <- expression(paste("Biomass (mg DM ", m^{-2}, ")"))
LAB_PRODUCTION <- expression(paste("Production (mg DM ", m^{-2}, " d"^{-1}, ")"))
LAB_INVERT     <- expression(paste("Invertebrate production (mg DM ", m^{-2}, " d"^{-1}, ")"))
LAB_TEMP       <- "Stream temperature (\u00B0C)"

# Boxes and points by stream temperature and treatment (Figures 2, 3 and S3)
box_panel <- function(boxes, points, y_title, y_max, legend = FALSE, x_title = NULL) {
  ggplot(boxes, aes(temp_f, y, fill = treatment)) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.7, outlier.shape = NA, linewidth = 0.32) +
    geom_point(data = points, aes(temp_f, y, color = treatment), inherit.aes = FALSE, show.legend = FALSE,
               position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8, seed = 123),
               size = 1.6, stroke = 0.4, alpha = 0.7) +
    scale_fill_manual(values = COLORS) + scale_color_manual(values = COLORS) +
    coord_cartesian(ylim = c(NA, y_max)) +
    labs(x = x_title, y = y_title) +
    paper_theme + theme(legend.position = if (legend) c(0.03, 0.99) else "none")
}

# ------------------------------------------------------------
# Figure 1: relative biomass of each taxon
# ------------------------------------------------------------
taxon_colors <- c(
  ACAR = "#8c8c8c", AMPU = "#e31a1c", CHAET = "#a6761d", COPEPODA = "#1f78b4", DIAM = "#1f7a1f",
  DICRA = "#843c39", EMP = "#ff7f00", EUCL = "#fdbf6f", EUMI = "#fee8c8", LIMN = "#969696",
  METRI = "#008080", MICRO = "#a8dd93", OLIGO = "#ffe600", ORTHO = "#525252", OSTRACODA = "#6baed6",
  PARA = "#b15928", PRO = "#e7ba52", PSEUDOD = "#ad494a", RHEO = "#3fb8a0", SIM = "#6a3d9a",
  TANY = "#fb9a99", THIEN = "#9e9ac8", TIPU = "#cab2d6")

composition <- read.csv("data/invertebrates_by_taxon.csv") %>%
  mutate(biomass = rowMeans(across(starts_with("biomass_"))),
         taxon = if_else(taxon == "GAST", "AMPU", taxon),            # Ampullaceana balthica
         treatment = treatment_factor(year),
         temp_label = factor(paste0(TEMPS[as.character(stream)], "\u00B0C"),
                             levels = paste0(sort(TEMPS), "\u00B0C"))) %>%
  group_by(stream, year) %>%
  mutate(percent = 100 * biomass / sum(biomass)) %>%
  ungroup()
backgrounds <- tibble(temp_label = factor(levels(composition$temp_label), levels = levels(composition$temp_label)),
                      color = c("#0050FF", "#2171B5", "#F4A3B4", "#B2182B"))

fig_1 <- ggplot(composition, aes(treatment, percent)) +
  geom_rect(data = backgrounds, inherit.aes = FALSE, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = backgrounds$color, alpha = 0.2) +
  geom_col(aes(fill = taxon), color = "black", width = 0.75) +
  facet_wrap(~ temp_label, nrow = 1) +
  scale_fill_manual(values = taxon_colors) +
  labs(x = NULL, y = "Relative biomass (%)", fill = "Taxon") +
  theme_minimal() +
  theme(axis.ticks.y = element_line(color = "black"), axis.ticks.length = unit(0.15, "cm"),
        axis.title = element_text(size = 13, face = "bold"),
        axis.text = element_text(size = 13, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 14, face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        panel.spacing = unit(1, "lines"))
save_figure("Figure_1", fig_1, 7.2, 5.05, cairo_pdf)

# ------------------------------------------------------------
# Figures 2 and 3: biomass and production, with and without snails
# Boxes are posterior distributions; points are the observed values
# ------------------------------------------------------------
biomass_production_figure <- function(comm, max_biomass, max_production) {
  boxes  <- results$posterior_means %>% filter(community == comm) %>% mutate(temp_f = temp_factor(stream))
  points <- results$data %>% filter(community == comm) %>% mutate(temp_f = temp_factor(stream))
  one <- function(resp, ...) box_panel(filter(boxes, response == resp), filter(points, response == resp), ...)
  (one("biomass", LAB_BIOMASS, max_biomass, legend = TRUE) + no_x_axis) /
    one("production", LAB_INVERT, max_production, x_title = LAB_TEMP)
}
# One biomass and one production value (15.1 C, +P, last date) are above the axes of Figure 2
save_figure("Figure_2", biomass_production_figure("all", 15000, 350), 3.3, 5.2)
save_figure("Figure_3", biomass_production_figure("no_snails", 7000, 150), 3.3, 5.2)

# ------------------------------------------------------------
# Figure 4: GPP and invertebrate production, with lines of constant TTE
# Colored and dashed lines are least-squares fits, for display only
# ------------------------------------------------------------
gpp_panel <- function(comm, tag, x_title = NULL, by_treatment = TRUE) {
  d     <- results$data %>% filter(response == "production", community == comm) %>%
    mutate(production_C = y * C_PER_DM / 1000)
  lines <- tibble(TTE = c(0.3, 1, 3), x = 0.115, y = TTE / 100 * x)
  p <- ggplot(d, aes(GPP, production_C)) +
    geom_abline(intercept = log10(lines$TTE / 100), slope = 1, linewidth = 0.3, linetype = "dotted") +
    geom_text(data = lines, aes(x, y, label = paste0(TTE, "%")), size = 6 / .pt, angle = 27,
              hjust = 0, vjust = -0.45) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.6, color = "black", stroke = 0.4) +
    coord_cartesian(xlim = c(0.1, 10), ylim = c(0.0002, 0.5)) +
    scale_x_log10() +
    scale_y_log10(breaks = c(0.0005, 0.01, 0.1, 0.5), labels = scales::label_number()) +
    annotate("text", x = Inf, y = Inf, label = tag, hjust = 1.6, vjust = 1.7, size = 11 / .pt) +
    scale_fill_manual(values = COLORS) + scale_color_manual(values = COLORS) +
    labs(x = x_title, y = expression(paste("Secondary production ", "(g C "*m^"-2"*" "*d^"-1"*")"))) +
    paper_theme +
    theme(legend.position = if (by_treatment) c(0.03, 1.0) else "none",
          legend.key.height = unit(0.45, "cm"), legend.key.width = unit(0.45, "cm"))
  if (by_treatment) {
    p + geom_smooth(aes(color = treatment), method = "lm", formula = y ~ x, se = FALSE,
                    linewidth = 0.5, show.legend = FALSE)
  } else {
    p + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5, color = "black",
                    linetype = "dashed", show.legend = FALSE)
  }
}
fig_4 <- (gpp_panel("all", "A") + theme(axis.title.x = element_blank())) /
  gpp_panel("no_snails", "B", by_treatment = FALSE,
            x_title = expression(paste("Gross Primary Production ", "(g C "*m^"-2"*" "*d^"-1"*")")))
save_figure("Figure_4", fig_4, 3.3, 5.2)

# ------------------------------------------------------------
# Figure S1: daily stream temperature and discharge, July 1-2 to early August
# ------------------------------------------------------------
stream_labels <- setNames(paste0("S", names(TEMPS), "\n", TEMPS, "\u00B0C"), names(TEMPS))
physical <- read.csv("data/metabolism_daily.csv") %>%
  filter(day_of_year >= 183) %>%
  mutate(stream = factor(stream, levels = names(TEMPS)), treatment = treatment_factor(year),
         discharge = 1000 * discharge_m3_s)                              # L/s
physical_panel <- function(y, y_title, legend) {
  ggplot(physical, aes(stream, .data[[y]], fill = treatment)) +
    geom_boxplot(outlier.shape = 21, linewidth = 0.4) +
    scale_fill_manual(values = c("grey90", "gold1", "steelblue1"), labels = c("Amb", "+P", "+N")) +
    scale_x_discrete(labels = stream_labels) +
    labs(x = "Stream", y = y_title) +
    theme_bw(base_size = 13) +
    theme(legend.position = if (legend) "top" else "none", legend.title = element_blank(),
          axis.text = element_text(color = "black"))
}
fig_S1 <- (physical_panel("temp_C", "Stream temperature (\u00B0C)", TRUE) +
             theme(axis.title.x = element_blank(), axis.text.x = element_blank())) /
  physical_panel("discharge", "Discharge (L/s)", FALSE)
save_figure("Figure_S1", fig_S1, 6.2, 7.1, cairo_pdf)

# ------------------------------------------------------------
# Figure S3: snails only
# Boxes are 1000 bootstrap estimates of the June-August mean; points are the mean for each date
# or interval. No model is fitted, because snails were absent on some dates.
# ------------------------------------------------------------
snail_long <- read.csv("data/snail_bootstraps.csv") %>%
  mutate(replicate = row_number(), temp_f = temp_factor(stream), treatment = treatment_factor(year)) %>%
  pivot_longer(matches("^(biomass|production)_"), names_to = c("response", "time"), names_sep = "_",
               values_to = "y")
snail_boxes  <- snail_long %>% group_by(response, temp_f, treatment, replicate) %>%
  summarise(y = mean(y), .groups = "drop")
snail_points <- snail_long %>% group_by(response, temp_f, treatment, time) %>%
  summarise(y = mean(y), .groups = "drop")
# One biomass (19,076) and one production (383) value (15.1 C, +P, last date) are above the axes
fig_S3 <- (box_panel(filter(snail_boxes, response == "biomass"), filter(snail_points, response == "biomass"),
                     LAB_BIOMASS, 10500, legend = TRUE) + no_x_axis) /
  box_panel(filter(snail_boxes, response == "production"), filter(snail_points, response == "production"),
            LAB_PRODUCTION, 300, x_title = LAB_TEMP)
save_figure("Figure_S3", fig_S3, 3.3, 5.2)
