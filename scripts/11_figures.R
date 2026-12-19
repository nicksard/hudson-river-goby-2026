# =============================================================================
# 11_figures.R
#
# Hudson River round goby (Neogobius melanostomus) -- RADseq
# Manuscript Figures 1-5, numbered as the text cites them, in one folder
#
# Author:   Nick Sard
# Code assistance: Claude (Anthropic)
# Created:  2026-11-18
# Updated:  2026-12-19 (renumbered; Figure 1 is now a map; one set of colors
#           and text sizes for all five figures; Figures 4 and 5 drawn here)
#
# Description:
#   Collects the five figures the manuscript cites into results/figures/ as
#   Figure1.png ... Figure5.png. All five are drawn here from the result tables,
#   so they share one theme and one set of colors:
#
#     Figure 1  Study-area map + fish collected by site and year   here (02)
#     Figure 2  Length by date of capture and age class            here (02)
#     Figure 3  Pairwise Fst among cohorts + PCA                   here (03)
#     Figure 4  Locus sweep                                        here (09)
#     Figure 5  LD and sibship Nb against sample size              here (10)
#
#   Colors mean the same thing throughout: birth cohort runs light to dark from
#   2021 to 2024 (Figure 3); sibship results are blue and linkage
#   disequilibrium results orange (Figures 4 and 5). Blue and orange are also
#   the river and canal in Figure 1 and the two ends of the FST scale.
#
#   Figure 1 is drawn in kilometres from a local origin, so it needs no
#   mapping packages. The base layer (data/map/basemap.csv) is Natural Earth
#   1:10m rivers, states and provinces (public domain); two short
#   gaps in the inset (canal near Syracuse, Hudson below 41.3 N) are joined
#   with generalized lines. Site points
#   and their sources are in data/map/site_coordinates.csv; they mark sites at
#   the scale of the figure and are moved onto the generalized river line, so
#   they are not exact capture positions.
#
#   Figures 1 and 2 use every fish collected (371), not only the 321 analysed.
#   The negative-control well renamed in 00_config.R (2024999) is not a fish.
#
# Inputs:   results/02_metadata/sample_metadata.csv                   (02)
#           data/map/site_coordinates.csv, data/map/basemap.csv
#           results/03_popgen/cohort/{pairwise_fst,pca_scores}.csv     (03)
#           results/03_popgen/pca_variance.csv                         (03)
#           results/09_colony/colony_run_metrics.csv                   (09, optional)
#           results/10_sampling_sensitivity/sampling_by_run.csv        (10, optional)
# Outputs:  results/figures/Figure1.png ... Figure5.png
#           results/figures/figure_list.csv   file, source and caption of each
#
# Usage:    source("scripts/11_figures.R")   # in the RStudio project
# =============================================================================

source("scripts/00_config.R")

need_pkgs(c("dplyr", "readr", "tidyr", "ggplot2", "gridExtra"))
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})

log_start("11_figures")

output_dir <- project_path("results/figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fst_file      <- file.path(paths$dir_popgen, "cohort", "pairwise_fst.csv")
pca_file      <- file.path(paths$dir_popgen, "cohort", "pca_scores.csv")
variance_file <- file.path(paths$dir_popgen, "pca_variance.csv")
locus_sweep_file <- project_path("results/09_colony/colony_run_metrics.csv")   ### CHANGED: table, not picture
sample_size_file <- project_path("results/10_sampling_sensitivity/sampling_by_run.csv")   ### CHANGED: table, not picture
map_sites_file   <- project_path("data/map/site_coordinates.csv")   ### NEW
basemap_file     <- project_path("data/map/basemap.csv")            ### NEW

for (f in c(paths$sample_meta, map_sites_file, basemap_file, fst_file, pca_file, variance_file)) {
  need(file.exists(f), "Input not found: ", f, "\n  Run 02 and 03 first (scripts/run_all.R).")
}

### CHANGED: one set of colors for the whole manuscript (checked for the common
### color-vision types). Cohorts are ordered in time, so they run light to dark.
cohort_colours <- c(`2021` = "#E8A82E", `2022` = "#D6506A",
                    `2023` = "#8A4FBF", `2024` = "#26408F")
sibship_colour <- "#1F5F99"
ld_colours     <- c(all = "#F0A060", corrected = "#D55E00", different = "#8C3D00")

### CHANGED: black text, 18 pt or larger. Figures 2-5 are all 13 in wide, so
### their text prints at one size (about 9 pt across a 6.5 in page).
figure_width <- 13
theme_figure <- theme_bw(base_size = 18) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92"),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.7),
        axis.ticks = element_line(colour = "black"),
        text = element_text(colour = "black"),
        axis.text = element_text(colour = "black", size = 18),
        axis.title = element_text(colour = "black", size = 20),
        legend.text = element_text(colour = "black", size = 18),
        legend.title = element_text(colour = "black", size = 18),
        strip.text = element_text(colour = "black", size = 20, face = "bold"),
        strip.background = element_rect(fill = "grey92", colour = "black"),
        plot.tag = element_text(face = "bold", size = 24))
text_18 <- 18 / .pt   # geom_text size that prints at 18 pt

site_label <- function(site) gsub("_", " ", site)


# =============================================================================
# Fish collected (Figures 1 and 2)
# =============================================================================
sample_metadata <- read_csv(paths$sample_meta, col_types = sample_id_col_types,
                            show_col_types = FALSE)
not_fish <- qc_exclusions$sample[grepl("not a fish", qc_exclusions$reason)]
collected <- sample_metadata %>%
  filter(!(sample %in% not_fish), !is.na(collection_year)) %>%
  mutate(collection_year = as.integer(collection_year))
msg(sprintf("  fish collected: %d (expected 371)", nrow(collected)))
if (nrow(collected) != 371)
  msg("  !! count differs from the manuscript; check the workbook before sharing Figures 1 and 2")


# =============================================================================
# Figure 1. Study-area map with fish collected by site and year   ### NEW
# =============================================================================
map_sites <- read_csv(map_sites_file, show_col_types = FALSE)
basemap   <- read_csv(basemap_file, show_col_types = FALSE)

# Longitude/latitude -> kilometres from 42.15 N, 73.75 W. Good to well under
# 1% over the 155 km shown.
to_km <- function(d) d %>% mutate(x = (lon + 73.75) * 111.32 * cos(42.15 * pi / 180),
                                  y = (lat - 42.15) * 111.1)
map_sites <- to_km(map_sites)
rivers    <- to_km(basemap %>% filter(layer == "river"))
hudson <- rivers %>% filter(name == "Hudson", y > -72, y < 84)
mohawk <- rivers %>% filter(name == "Mohawk", x > -24)

### NEW: the 1:10m river line is generalized, so true positions fall up to
### 1.7 km to either side of it. Move each point to the nearest spot on the line.
snap_to_line <- function(px, py, path) {
  n <- nrow(path); dx <- diff(path$x); dy <- diff(path$y)
  t <- pmin(1, pmax(0, ((px - path$x[-n]) * dx + (py - path$y[-n]) * dy) / pmax(dx^2 + dy^2, 1e-9)))
  sx <- path$x[-n] + t * dx; sy <- path$y[-n] + t * dy
  best <- which.min((sx - px)^2 + (sy - py)^2)
  c(sx[best], sy[best])
}
for (i in seq_len(nrow(map_sites))) {
  on_canal <- map_sites$site[i] == "Erie_Canal"
  point <- snap_to_line(map_sites$x[i], map_sites$y[i],
                        if (on_canal) mohawk %>% filter(x < max(x) - 2) else hudson)
  map_sites$x[i] <- point[1]; map_sites$y[i] <- point[2]
}
# Poesten Kill and Mill Creek enter next to Troy and Albany, so their triangles
# sit just off the line on the east bank, where they enter
creek_offset <- c(Poesten_Kill = 2.4, Mill_Creek = 2.4, Hannacroix = 0, Black_Creek = 0)   # km east
creeks <- map_sites %>% filter(map_type == "tributary") %>%
  left_join(collected %>% count(region, name = "n"), by = c("site" = "region")) %>%
  mutate(x = x + creek_offset[site], label_x = x + 2.6,
         label = sprintf("%s (%d)", label, n))

site_counts <- collected %>%
  filter(!is.na(region)) %>%
  mutate(site = group_sites(region), year = collection_year) %>%
  count(site, year, name = "n")

# Rows of the bubble panel: river order, with the pooled tributaries last
mainstem <- map_sites %>% filter(map_type == "mainstem") %>% arrange(desc(y))
row_table <- tibble(site = c(mainstem$site, "Tributaries"),
                    label = c(mainstem$label, "Tributaries")) %>%
  mutate(row_y = seq(65, -17, length.out = n()))   ### CHANGED: room for the year totals
unplaced <- setdiff(site_counts$site, row_table$site)
need(!length(unplaced), "Sites with no row in Figure 1 (site_coordinates.csv / site_group_map): ",
     paste(unplaced, collapse = ", "))
creeks_missing <- setdiff(names(site_group_map)[site_group_map == "Tributaries"], map_sites$site)
need(!length(creeks_missing), "Tributaries without coordinates: ", paste(creeks_missing, collapse = ", "))

### Text in this figure is 8 pt or larger at 7 in wide (size x 2.845 = points)
year_x  <- setNames(c(-84.5, -71.5, -58.5, -45.5), 2021:2024)
total_x <- -28
bubbles <- site_counts %>% left_join(row_table, by = "site") %>%
  mutate(x = year_x[as.character(year)])
totals  <- bubbles %>% group_by(site, row_y) %>% summarise(n = sum(n), .groups = "drop")
year_totals <- bubbles %>% group_by(x) %>% summarise(n = sum(n), .groups = "drop") %>%   ### NEW
  bind_rows(tibble(x = total_x, n = sum(bubbles$n)))
totals_y <- -27
leaders <- mainstem %>% left_join(row_table %>% select(site, row_y), by = "site")
dam_y      <- mean(row_table$row_y[row_table$site %in% c("Erie_Canal", "Troy")])
dam_on_map <- to_km(tibble(lat = 42.7515, lon = -73.6870))   # Federal Dam at Troy
dam_snap   <- snap_to_line(dam_on_map$x, dam_on_map$y, hudson)
dam_on_map$x <- dam_snap[1]; dam_on_map$y <- dam_snap[2]
dam_colour <- "#B2182B"


# New York State inset, its own small plot
state <- basemap %>% filter(layer == "state")
inset_lines <- basemap %>% filter(layer %in% c("river", "canal"), lat > 40.5, lon > -79.8)
inset <- ggplot() +   ### CHANGED: neighboring states, Canada and the lakes
  geom_polygon(data = basemap %>% filter(layer == "us_state"), aes(lon, lat, group = piece),
               fill = "grey86", colour = "grey97", linewidth = 0.25) +
  geom_polygon(data = basemap %>% filter(layer == "canada"), aes(lon, lat, group = piece),
               fill = "grey74", colour = "grey60", linewidth = 0.2) +
  geom_polygon(data = state, aes(lon, lat, group = piece), fill = "white", colour = "grey20", linewidth = 0.4) +   ### CHANGED: white, like the main panel
  geom_path(data = inset_lines %>% filter(name != "Hudson"), aes(lon, lat, group = piece),
            colour = "#D55E00", linewidth = 0.6) +
  geom_path(data = inset_lines %>% filter(name == "Hudson"), aes(lon, lat, group = piece),
            colour = "#1F5F99", linewidth = 0.6) +
  annotate("rect", xmin = -74.35, xmax = -73.6, ymin = 41.5, ymax = 42.9, fill = NA, colour = "black", linewidth = 0.5) +
  annotate("text", x = -76.35, y = 42.62, label = "New York", size = 3.5, fontface = "bold") +
  annotate("text", x = -78.0, y = 44.75, label = "CANADA", size = 3, colour = "grey25", fontface = "bold") +
  annotate("text", x = -77.75, y = 43.68, label = "Lake Ontario", size = 2.85, colour = "#1F5F99", fontface = "italic") +
  annotate("text", x = -77.4, y = 41.25, label = "USA", size = 3, colour = "grey25", fontface = "bold") +
  coord_quickmap(xlim = c(-79.95, -71.75), ylim = c(40.4, 45.4), expand = FALSE) +
  theme_void() +
  theme(panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.4),
        panel.background = element_rect(fill = "#DCEAF5", colour = NA))

figure1 <- ggplot() +
  # bubble panel
  geom_segment(data = row_table, aes(x = -87, xend = total_x, y = row_y, yend = row_y), colour = "grey90") +
  annotate("segment", x = -118, xend = total_x + 4, y = dam_y, yend = dam_y, linetype = "dashed", colour = dam_colour) +
  annotate("text", x = -118, y = dam_y + 1.6, label = "Federal Dam", hjust = 0, size = 3, colour = dam_colour) +
  geom_point(data = bubbles, aes(x, row_y, size = n), shape = 21, fill = "#A9CBE6", colour = "black") +   ### CHANGED: tint of the river blue
  ### CHANGED: every count sits to the right of its dot, on white so it reads clearly
  geom_rect(data = bubbles, aes(xmin = x + 0.7 + 0.36 * sqrt(n), ymin = row_y - 1.7, ymax = row_y + 1.7,
                                xmax = x + 1.7 + 0.36 * sqrt(n) + 1.9 * nchar(n)), fill = "white") +
  geom_text(data = bubbles, aes(x + 1.2 + 0.36 * sqrt(n), row_y, label = n), hjust = 0, size = 3.5) +
  geom_rect(data = totals, aes(xmin = total_x - 3.6, xmax = total_x + 3.6, ymin = row_y - 1.7, ymax = row_y + 1.7), fill = "white") +
  geom_text(data = totals, aes(total_x, row_y, label = n), size = 3.7, fontface = "bold") +
  geom_text(data = row_table, aes(-90, row_y, label = label), hjust = 1, size = 3.6) +
  annotate("point", x = -108.3, y = row_table$row_y[row_table$site == "Tributaries"], shape = 24, size = 2.2, fill = "white") +
  annotate("text", x = c(year_x, total_x), y = 75, label = c(names(year_x), "All"), size = 3.7, fontface = "bold") +
  ### NEW: totals by year, so no separate table of sample sizes is needed
  annotate("segment", x = -87, xend = total_x + 4, y = totals_y + 4.4, yend = totals_y + 4.4, linewidth = 0.4) +
  annotate("text", x = -90, y = totals_y, label = "All sites", hjust = 1, size = 3.7, fontface = "bold") +
  geom_text(data = year_totals, aes(x, totals_y, label = n), size = 3.7, fontface = "bold") +
  # river, leaders and sites
  # canal first, so the river is drawn over its end
  geom_path(data = mohawk, aes(x, y, group = piece), colour = "#D55E00", linewidth = 1.1, lineend = "round") +
  geom_path(data = hudson, aes(x, y, group = piece), colour = "#4A90C2", linewidth = 1.6, lineend = "round") +
  geom_segment(data = leaders, aes(x = total_x + 4, xend = x, y = row_y, yend = y), colour = "grey45", linewidth = 0.3) +
  annotate("segment", x = dam_on_map$x - 5, xend = dam_on_map$x + 5, y = dam_on_map$y, yend = dam_on_map$y,
           linewidth = 2, colour = dam_colour) +
  annotate("text", x = dam_on_map$x + 6.2, y = dam_on_map$y + 0.6, label = "Federal Dam", hjust = 0, size = 3.1,
           colour = dam_colour, fontface = "bold") +
  geom_point(data = creeks, aes(x, y), shape = 24, size = 2.2, fill = "white") +
  geom_point(data = mainstem, aes(x, y), shape = 21, size = 2.4, fill = "black") +
  geom_text(data = creeks, aes(label_x, y - 0.6, label = label),
            hjust = 0, size = 2.9, fontface = "italic") +
  annotate("text", x = -11.5, y = 81, label = "Erie Canal", size = 4, colour = "#B34F00", fontface = "bold") +
  annotate("text", x = -11.2, y = -14, label = "Hudson River", size = 4.4, colour = "#1F5F99", angle = 86, fontface = "bold.italic") +
  # scale bar and north arrow
  annotate("segment", x = 6, xend = 26, y = -68, yend = -68, linewidth = 1) +
  annotate("text", x = 16, y = -65, label = "20 km", size = 3.1) +
  annotate("segment", x = 24, xend = 24, y = -58, yend = -48, arrow = grid::arrow(length = grid::unit(2, "mm")), linewidth = 0.6) +
  annotate("text", x = 24, y = -45.5, label = "N", size = 3.2, fontface = "bold") +
  annotation_custom(ggplotGrob(inset), xmin = -118, xmax = -62, ymin = -72, ymax = -33) +
  scale_size_area(max_size = 12, guide = "none") +
  coord_fixed(xlim = c(-120, 31), ylim = c(-73, 85), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA),
                       panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5),
                       plot.margin = margin(4, 4, 4, 4))
ggsave(file.path(output_dir, "Figure1.png"), figure1, width = 7, height = 7.3, dpi = 300)
msg(sprintf("  Figure 1: %d rows, %d fish", nrow(row_table), sum(site_counts$n)))


# =============================================================================
# Figure 3. Pairwise Fst among cohorts (A) and PCA of all fish (B)
# =============================================================================
fst_pairs <- read_csv(fst_file, col_types = cols(group1 = "c", group2 = "c"),
                      show_col_types = FALSE)
cohort_levels <- sort(unique(c(fst_pairs$group1, fst_pairs$group2)))
n_pairs <- nrow(fst_pairs)
alpha_corrected <- 0.05 / n_pairs
fst_pairs <- fst_pairs %>%
  mutate(group1 = factor(group1, levels = cohort_levels),
         group2 = factor(group2, levels = rev(cohort_levels)),
         significant = if ("p_perm" %in% names(.)) p_perm < alpha_corrected else FALSE,
         label = paste0(sprintf("%.4f", Fst), ifelse(significant, "*", "")))
if (!"p_perm" %in% names(fst_pairs))
  msg("  !! no permutation p-values in ", fst_file, "; Figure 3A has no significance marks")

fst_limit <- max(abs(fst_pairs$Fst))
panel_fst <- ggplot(fst_pairs, aes(group1, group2, fill = Fst)) +   ### CHANGED: colors, text; values are in the cells, so no color bar
  geom_tile(colour = "black") +
  geom_text(aes(label = sub("-", "\u2212", label)), size = text_18) +
  scale_fill_gradient2(low = "#7FB0D8", mid = "white", high = "#F08A3C", midpoint = 0,
                       limits = c(-fst_limit, fst_limit), guide = "none") +
  labs(x = "Birth cohort", y = "Birth cohort", tag = "A",
       title = expression("Pairwise " * F[ST])) +
  coord_fixed() +
  theme_figure + theme(panel.grid = element_blank(), plot.title = element_text(size = 20, hjust = 0.5))

pca_scores <- read_csv(pca_file, col_types = sample_id_col_types, show_col_types = FALSE) %>%
  filter(group != "unassigned") %>%
  mutate(group = factor(group, levels = cohort_levels)) %>%
  add_count(group, name = "cohort_n") %>% arrange(desc(cohort_n))   ### NEW: small cohorts drawn on top
pca_variance <- read_csv(variance_file, show_col_types = FALSE)$pct_variance
panel_pca <- ggplot(pca_scores, aes(Axis1, Axis2, colour = group)) +
  geom_point(size = 3, alpha = 0.75) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 1.1, show.legend = FALSE) +
  scale_colour_manual(values = cohort_colours, name = "Birth cohort") +
  labs(x = sprintf("PC1 (%.1f%%)", pca_variance[1]),
       y = sprintf("PC2 (%.1f%%)", pca_variance[2]), tag = "B") +
  guides(colour = guide_legend(override.aes = list(size = 4.5, alpha = 1))) +
  theme_figure + theme(legend.position = "bottom",
                       plot.margin = margin(6, 16, 6, 6))   # room for the last axis label

figure3 <- gridExtra::arrangeGrob(panel_fst, panel_pca, ncol = 2, widths = c(1, 1.15))
ggsave(file.path(output_dir, "Figure3.png"), figure3, width = figure_width, height = 6.8, dpi = 300)
msg(sprintf("  Figure 3: %d cohort pairs (* = permutation p < %.4f), %d fish in the PCA",
            n_pairs, alpha_corrected, nrow(pca_scores)))


# =============================================================================
# Figure 4. Sibship results against the number of loci   ### CHANGED: drawn here
# =============================================================================
comma <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
missing_input <- function(number, file, step) {
  msg("  !! Figure ", number, " skipped: run ", step, " first (", basename(file), " missing)")
  old <- file.path(output_dir, paste0("Figure", number, ".png"))
  if (file.exists(old)) file.remove(old)   # never leave a stale figure behind
}

if (!file.exists(locus_sweep_file)) {
  missing_input(4, locus_sweep_file, "09_colony_summary.R")
} else {
  locus_runs <- read_csv(locus_sweep_file, show_col_types = FALSE) %>%
    filter(part == "locus_sweep" | is_primary)
  panel_loci <- function(column, label, tag, y_breaks = waiver()) {
    ggplot(locus_runs, aes(num_loci, .data[[column]])) +
      stat_summary(fun = mean, geom = "line", colour = sibship_colour, linewidth = 1.1) +
      geom_point(size = 3.5, shape = 21, fill = "#A9CBE6", colour = sibship_colour, stroke = 1) +
      scale_x_log10(breaks = sort(unique(locus_runs$num_loci)), labels = comma) +
      scale_y_continuous(labels = comma, breaks = y_breaks) +
      labs(x = "Number of loci", y = label, tag = tag) +
      theme_figure + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  }
  figure4 <- gridExtra::arrangeGrob(
    panel_loci("Nb", expression("Sibship " * N[b]), "A"),
    panel_loci("Np_Chao1", expression(N[p] * " (Chao1)"), "B"),
    panel_loci("n_fs", "Full-sibling pairs", "C", y_breaks = c(0, 1)),
    panel_loci("n_hs", "Half-sibling pairs", "D"), ncol = 2)
  ggsave(file.path(output_dir, "Figure4.png"), figure4, width = figure_width, height = 11, dpi = 300)
  msg(sprintf("  Figure 4: %d runs, %d panel sizes", nrow(locus_runs), n_distinct(locus_runs$num_loci)))
}


# =============================================================================
# Figure 5. LD and sibship Nb against sample size   ### CHANGED: drawn here
# =============================================================================
# COLONY found no related pair in any subsample, so sibship Nb has no finite
# estimate. The old figure parked those runs at 10,000, which looked like a flat
# estimate. What the data do give is a one-sided 95% lower bound,
# 2n(n - 1)/3 (Appendix S1), drawn here with arrows because Nb lies above it.
if (!file.exists(sample_size_file)) {
  missing_input(5, sample_size_file, "10_sampling_sensitivity.R")
} else {
  sampling <- read_csv(sample_size_file, show_col_types = FALSE)
  need(all(c("n_fs", "n_hs") %in% names(sampling)) && !anyNA(sampling$n_hs),
       "Figure 5 needs all COLONY subsample runs (06b); some are not downloaded.")
  need(all(sampling$n_fs + sampling$n_hs == 0),
       "Some subsamples now contain related pairs; the Figure 5 lower bound only applies when none do.")
  ld_points <- sampling %>%
    select(n_fish, all = LD_Nb_all, corrected = LD_Nb_all_waples, different = LD_Nb_diff) %>%
    pivot_longer(-n_fish, names_to = "estimate", values_to = "nb")
  ld_medians <- ld_points %>% group_by(estimate, n_fish) %>% summarise(nb = median(nb), .groups = "drop")
  bound <- tibble(n_fish = sort(unique(sampling$n_fish))) %>% mutate(nb = 2 * n_fish * (n_fish - 1) / 3)
  nudge <- 2.5   # fish; keeps the bound clear of the LD points at n = 25
  bound_shown <- bound %>% mutate(n_fish = n_fish + nudge)
  ld_labels <- ld_medians %>% filter(n_fish == max(n_fish)) %>%
    mutate(label = c(all = "LD, all pairs", corrected = "LD, corrected",
                     different = "LD, different scaffolds")[estimate])
  figure5 <- ggplot(mapping = aes(n_fish, nb)) +
    geom_segment(data = bound_shown, aes(xend = n_fish, yend = nb * 1.75), colour = sibship_colour,
                 linewidth = 1.1, arrow = grid::arrow(length = grid::unit(3.5, "mm"), type = "closed")) +
    geom_line(data = bound_shown, colour = sibship_colour, linewidth = 1.1, linetype = "dashed") +
    geom_point(data = bound_shown, colour = sibship_colour, size = 3.5) +
    geom_line(data = ld_medians, aes(colour = estimate, linewidth = estimate)) +
    geom_point(data = ld_points, aes(colour = estimate), size = 3, alpha = 0.7) +
    geom_text(data = ld_labels, aes(label = label), hjust = 0, nudge_x = 7, size = text_18) +
    annotate("text", x = 173, y = max(bound$nb), hjust = 0, vjust = 0.75, size = text_18, lineheight = 0.95,
             label = "Sibship lower bound\n(no siblings found)") +
    scale_colour_manual(values = ld_colours, guide = "none") +
    scale_linewidth_manual(values = c(all = 1, corrected = 1.8, different = 1), guide = "none") +
    scale_x_continuous(breaks = bound$n_fish, limits = c(22, 230)) +
    scale_y_log10(breaks = c(300, 1000, 3000, 10000, 30000), labels = comma, limits = c(300, 40000)) +
    labs(x = "Number of fish sampled from the 2023 cohort", y = expression(N[b] * " (log scale)")) +
    theme_figure + theme(axis.title.x = element_text(hjust = 0.3))
  ggsave(file.path(output_dir, "Figure5.png"), figure5, width = figure_width, height = 7.5, dpi = 300)
  msg(sprintf("  Figure 5: %d subsamples, none with related pairs; lower bound at n = %d is %s",
              nrow(sampling), max(bound$n_fish), comma(round(max(bound$nb)))))
}


# =============================================================================
# Figure 2. Length by date of capture and age class
# =============================================================================
# Plotted against day of the year so the four years share one axis. Open
# symbols are the age-ambiguous fish removed from the strict cohorts.
length_data <- collected %>%
  filter(!is.na(length_mm), !is.na(age), !is.na(collection_date)) %>%
  mutate(collection_date = as.Date(collection_date),
         day = as.Date(format(collection_date, "2000-%m-%d")),   # common year
         ### CHANGED: color and shape are age; light fill = ambiguous. The panels are
         ### years, so coloring by birth cohort would repeat year and age.
         symbol = factor(paste0("Age ", age, ifelse(age_ambiguous %in% TRUE, ", ambiguous", "")),
                         levels = c("Age 0", "Age 0, ambiguous", "Age 1", "Age 1, ambiguous")),
         ### NEW: ages drawn 2.5 days either side of the true date so neither hides the other
         day = day + ifelse(age == "1", 2.5, -2.5)) %>%
  arrange(symbol)
need(!anyNA(length_data$symbol), "Figure 2: an age other than 0 or 1; add it to the symbols.")
n_dropped <- nrow(collected) - nrow(length_data)
if (n_dropped) msg("  Figure 2: ", n_dropped, " fish lack length, age or date and are not plotted")

age_fill <- c(`Age 0` = "#1F5F99", `Age 0, ambiguous` = "#B5D3EC",
              `Age 1` = "#D55E00", `Age 1, ambiguous` = "#FBCDA4")
age_line <- c("#123C63", "#1F5F99", "#8C3D00", "#D55E00")
figure2 <- ggplot(length_data, aes(day, length_mm, fill = symbol, colour = symbol, shape = symbol)) +
  geom_point(size = 3.2, stroke = 0.7) +
  facet_wrap(~ collection_year, nrow = 1) +
  scale_fill_manual(values = age_fill, name = NULL, drop = FALSE) +
  scale_colour_manual(values = setNames(age_line, names(age_fill)), name = NULL, drop = FALSE) +
  scale_shape_manual(values = setNames(c(21, 21, 24, 24), names(age_fill)), name = NULL, drop = FALSE) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b", expand = expansion(mult = 0.08)) +
  scale_y_continuous(breaks = seq(25, 125, 25)) +
  labs(x = "Date of capture", y = "Total length (mm)") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 5))) +
  theme_figure + theme(legend.position = "bottom", panel.spacing = grid::unit(10, "pt"))
ggsave(file.path(output_dir, "Figure2.png"), figure2, width = figure_width, height = 6.5, dpi = 300)
msg(sprintf("  Figure 2: %d fish, %d-%d mm, %d age-ambiguous",
            nrow(length_data), min(length_data$length_mm), max(length_data$length_mm),
            sum(grepl("ambiguous", length_data$symbol))))


# =============================================================================
# Figure list
# =============================================================================
figure_list <- tibble(
  figure = paste("Figure", 1:5),
  file   = paste0("Figure", 1:5, ".png"),
  source = c("11_figures.R (02 metadata)", "11_figures.R (02 metadata)",
             "11_figures.R (03 popgen)", "11_figures.R (09 sibship)",
             "11_figures.R (10 sample size)"),
  caption = c(   ### CHANGED: order and wording match the manuscript
    "Study area and number of round goby collected at each site in each year, 2021-2024 (371 fish). Circles are sites on the Hudson River and Erie Canal, listed from upstream to downstream; triangles are the mouths of the four small tributaries pooled in the bottom row, with the number of fish from each in parentheses. Poughkeepsie includes fish from Lloyd and Twaalfkill. The dashed line and the bar on the river mark the Federal Dam at Troy. Inset: New York State, with the Erie Canal in orange, the Hudson River in blue and the mapped area outlined.",
    "Total length against date of capture for every fish collected, by year, with age 0 in blue and age 1 in orange, estimated from otoliths; the two ages are offset slightly so that both show. Light symbols are fish whose length overlapped the other age class within 30 days (removed from the strict cohorts).",
    "(A) Pairwise FST between birth cohorts; * marks pairs significant by permutation after Bonferroni correction. (B) Principal components analysis of all analyzed fish, colored by birth cohort, with 95% ellipses.",
    "Sibship results against the number of loci: (A) sibship Nb, (B) number of parents (Chao1), (C) full-sibling pairs and (D) half-sibling pairs. Points are replicate runs; lines join the means.",
    "Linkage disequilibrium (LD) and sibship results for Nb against the number of fish sampled from the 2023 cohort. Orange points are LD estimates from five random draws at each sample size and lines join their medians. COLONY found no related pair in any draw, so sibship Nb has no finite estimate; blue points are the one-sided 95% lower bound given no related pairs (Appendix S1), and arrows show that Nb lies above it."),
  present = file.exists(file.path(output_dir, paste0("Figure", 1:5, ".png")))
)
write_csv(figure_list, file.path(output_dir, "figure_list.csv"))
msg("\n  figures written to ", output_dir, ": ",
    paste(figure_list$figure[figure_list$present], collapse = ", "))

msg("\n=== 11_figures.R complete ===")
log_end()
