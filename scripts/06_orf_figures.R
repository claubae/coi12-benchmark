#!/usr/bin/env Rscript
# env: envs/orf_check.yml
#
# Figures and summary statistics of the reading-frame check
# (outputs of 05_check_reading_frame.R).
#
# Usage:
#   Rscript scripts/06_orf_figures.R <orf_check_folder> [figures_folder]
#
#   orf_check_folder : output folder of 05 (needs orf_check_results.csv)
#   figures_folder   : default <orf_check_folder>/figures
#
# Outputs (figures_folder):
#   00_summary_panel.png        all figures together
#   01_best_frame.png           sequences per chosen frame
#   02_decision.png             why each frame was chosen
#   03_stops_per_frame.png      internal stop codons in each frame
#   04_proportions_CI95.png     % per category with 95 % CI (Wilson), log scale
#   05_off_frame_by_length.png  % outside the majority frame by sequence length
#   06_frame_by_genetic_code.png chosen frame within each mitochondrial code
#   07_flagged_by_phylum.png    phyla of sequences with stops in every frame
#   08_infographic.png          key numbers in one image
#   summary_statistics.csv      proportions with 95 % CI
#
# 95 % CI: Wilson score interval (Brown, Cai & DasGupta 2001, Statistical
# Science 16:101-133, https://doi.org/10.1214/ss/1009213286)

suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 06_orf_figures.R <orf_check_folder> [figures_folder]")
in_dir  <- args[1]
fig_dir <- if (length(args) >= 2) args[2] else file.path(in_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

res <- read_csv(file.path(in_dir, "orf_check_results.csv"), show_col_types = FALSE) |>
  filter(reason != "too_short")
n_all <- nrow(res)
majority <- as.integer(names(which.max(table(res$best_frame[res$reason == "unique"]))))

theme_set(theme_bw(base_size = 12) +
            theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank()))
col_frame  <- c("+1" = "#E69F00", "+2" = "#0072B2", "+3" = "#009E73")
col_reason <- c(unique = "#0072B2", tie_majority = "#56B4E9", tie_first = "#E69F00",
                flagged = "#D55E00")
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

wilson <- function(x, n, z = 1.96) {
  p <- x / n; d <- 1 + z^2 / n
  c0 <- (p + z^2 / (2 * n)) / d
  h  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  tibble(pct = 100 * p, ci_low = 100 * pmax(0, c0 - h), ci_high = 100 * pmin(1, c0 + h))
}

# ---------------------------------------------------------------------------
# Summary statistics
# ---------------------------------------------------------------------------
cats <- list(
  "Frame +2"                         = res$best_frame == 2 & res$reason != "flagged",
  "Frame +1"                         = res$best_frame == 1 & res$reason != "flagged",
  "Frame +3"                         = res$best_frame == 3 & res$reason != "flagged",
  "Outside +2 (total)"               = res$best_frame != 2 & res$reason != "flagged",
  "Flagged: stops in all 3 frames"   = res$reason == "flagged",
  "Resolved by tie-break"            = res$reason %in% c("tie_majority", "tie_first")
)
stats <- imap_dfr(cats, \(m, k) bind_cols(tibble(category = k, n = sum(m), total = n_all),
                                         wilson(sum(m), n_all)))
write_csv(stats, file.path(fig_dir, "summary_statistics.csv"))
print(stats)

# ---------------------------------------------------------------------------
# 01 Best frame
# ---------------------------------------------------------------------------
p1 <- res |> count(frame = paste0("+", best_frame)) |>
  mutate(pct = 100 * n / sum(n)) |>
  ggplot(aes(frame, n, fill = frame)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%s\n(%.3g %%)", fmt(n), pct)), vjust = -0.2, size = 3.6) +
  scale_fill_manual(values = col_frame) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), labels = fmt) +
  labs(title = "Chosen reading frame", x = "Frame", y = "Sequences")
ggsave(file.path(fig_dir, "01_best_frame.png"), p1, width = 5.5, height = 4.5, dpi = 300)

# ---------------------------------------------------------------------------
# 02 Decision
# ---------------------------------------------------------------------------
p2 <- res |> count(reason) |> mutate(pct = 100 * n / sum(n)) |>
  ggplot(aes(reorder(reason, n), n, fill = reason)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%s (%.3g %%)", fmt(n), pct)), hjust = -0.1, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = col_reason) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35)), labels = fmt) +
  labs(title = "How the frame was chosen", x = NULL, y = "Sequences")
ggsave(file.path(fig_dir, "02_decision.png"), p2, width = 7, height = 3.8, dpi = 300)

# ---------------------------------------------------------------------------
# 03 Internal stops per frame (random sample of up to 50,000 for speed)
# ---------------------------------------------------------------------------
set.seed(1)
p3 <- res |> slice_sample(n = min(n_all, 50000)) |>
  pivot_longer(c(trad_1, trad_2, trad_3), names_to = "frame", values_to = "stops") |>
  mutate(frame = paste0("+", sub("trad_", "", frame))) |>
  ggplot(aes(frame, stops, fill = frame)) +
  geom_boxplot(width = 0.5, outlier.size = 0.4, show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "white", size = 2.5) +
  scale_fill_manual(values = col_frame) +
  labs(title = "Internal stop codons per frame",
       subtitle = "Diamond = mean; the correct frame stays at 0",
       x = "Frame", y = "Internal stop codons")
ggsave(file.path(fig_dir, "03_stops_per_frame.png"), p3, width = 5.5, height = 4.5, dpi = 300)

# ---------------------------------------------------------------------------
# 04 Proportions with 95 % CI (log scale)
# ---------------------------------------------------------------------------
p4 <- stats |> filter(n > 0) |>
  mutate(category = factor(category, rev(category)),
         group = case_when(category == "Frame +2" ~ "Assumed frame",
                           grepl("Flagged", category) ~ "Flagged",
                           TRUE ~ "Other frame / tie-break")) |>
  ggplot(aes(pct, category, colour = group)) +
  geom_errorbar(aes(xmin = pmax(ci_low, 1e-4), xmax = ci_high), width = 0.25,
                linewidth = 0.8, orientation = "y") +
  geom_point(size = 3.2) +
  geom_text(aes(label = sprintf("%s seq. - %s %%", fmt(n),
                                formatC(signif(pct, ifelse(pct > 99, 6, 2)), format = "fg"))),
            vjust = -1.1, size = 3.3, show.legend = FALSE) +
  scale_x_log10(labels = \(x) paste0(format(x, scientific = FALSE, drop0trailing = TRUE), " %"),
                expand = expansion(mult = 0.18)) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = c("Assumed frame" = "#0072B2",
                                 "Other frame / tie-break" = "#E69F00", "Flagged" = "#D55E00")) +
  labs(title = "How many sequences are NOT in frame +2?",
       subtitle = sprintf("%s sequences - point = proportion, bar = 95 %% CI (Wilson)", fmt(n_all)),
       x = "% of sequences (log scale)", y = NULL, colour = NULL) +
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "04_proportions_CI95.png"), p4, width = 10, height = 5.5, dpi = 300)

# ---------------------------------------------------------------------------
# 05 Off-frame by length
# ---------------------------------------------------------------------------
br  <- c(0, 200, 300, 310, 312, 313, 314, 316, 330, Inf)
lab <- c("<200", "200-299", "300-309", "310-311", "312", "313", "314-315", "316-329", "330+")
by_len <- res |> filter(reason != "flagged") |>
  mutate(range = cut(length, br, labels = lab, right = FALSE)) |>
  group_by(range) |>
  summarise(n = n(), off = sum(best_frame != majority), .groups = "drop") |>
  filter(n >= 30) |>
  mutate(wilson(off, n))
write_csv(by_len, file.path(fig_dir, "off_frame_by_length.csv"))
p5 <- ggplot(by_len, aes(range, pct)) +
  geom_col(fill = "#E69F00", alpha = 0.85, width = 0.7) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2, colour = "grey30") +
  geom_text(aes(y = ci_high, label = sprintf("%s\nof %s", fmt(off), fmt(n))),
            vjust = -0.3, size = 2.9, lineheight = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(title = sprintf("Sequences outside frame +%d by length", majority),
       subtitle = "Ranges with 30 or more sequences - bar = 95 % CI (Wilson)",
       x = "Sequence length (bp)", y = sprintf("%% outside frame +%d", majority))
ggsave(file.path(fig_dir, "05_off_frame_by_length.png"), p5, width = 9, height = 5, dpi = 300)

# ---------------------------------------------------------------------------
# 06 Frame by mitochondrial genetic code
# ---------------------------------------------------------------------------
by_code <- res |>
  mutate(frame = ifelse(reason == "flagged", "flagged", paste0("+", best_frame)),
         code = paste0("Code ", mitocode)) |>
  count(code, mitocode, frame) |>
  group_by(code) |> mutate(total = sum(n), pct = 100 * n / total) |> ungroup() |>
  mutate(code_lab = sprintf("%s\n(n = %s)", code, fmt(total)),
         code_lab = fct_reorder(code_lab, mitocode))
p6 <- ggplot(by_code, aes(code_lab, pct, fill = frame)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(values = c(col_frame, flagged = "#D55E00")) +
  labs(title = "Chosen frame within each mitochondrial genetic code",
       subtitle = "NCBI translation tables",
       x = NULL, y = "% of sequences", fill = "Frame") +
  theme(axis.text.x = element_text(size = 8))
ggsave(file.path(fig_dir, "06_frame_by_genetic_code.png"), p6, width = 11, height = 5, dpi = 300)

# ---------------------------------------------------------------------------
# 07 Flagged sequences by phylum
# ---------------------------------------------------------------------------
flag <- res |> filter(reason == "flagged") |>
  mutate(phylum = coalesce(phylum, "unknown")) |>
  count(phylum, mitocode) |>
  mutate(phylum = sprintf("%s (code %s)", phylum, mitocode)) |>
  slice_max(n, n = 15, with_ties = FALSE)
p7 <- if (nrow(flag) > 0) {
  ggplot(flag, aes(reorder(phylum, n), n)) +
    geom_col(fill = "#D55E00", width = 0.65) +
    geom_text(aes(label = n), hjust = -0.2, size = 3.4) +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Sequences with stops in all frames, by phylum",
         subtitle = "Possible NUMTs, pseudogenes, indels or a wrong genetic code",
         x = NULL, y = "Sequences")
} else {
  ggplot() + annotate("text", x = 0, y = 0, label = "No flagged sequences") + theme_void()
}
ggsave(file.path(fig_dir, "07_flagged_by_phylum.png"), p7, width = 8, height = 5, dpi = 300)

# ---------------------------------------------------------------------------
# 08 Infographic
# ---------------------------------------------------------------------------
pct_of <- function(k) stats$pct[stats$category == k]
cards <- tibble(
  x = c(1, 2, 3, 1, 2, 3), y = c(2, 2, 2, 1, 1, 1),
  number = c(fmt(n_all),
             sprintf("%.3f %%", pct_of("Frame +2")),
             fmt(stats$n[stats$category == "Outside +2 (total)"]),
             fmt(stats$n[stats$category == "Flagged: stops in all 3 frames"]),
             fmt(stats$n[stats$category == "Resolved by tie-break"]),
             as.character(n_distinct(res$mitocode))),
  text = c("sequences checked", "in frame +2\n(the assumed frame)",
           "in another frame\n(+1 or +3)", "flagged\n(stops in all 3 frames)",
           "resolved by tie-break\n(several frames without stops)",
           "mitochondrial genetic\ncodes applied (NCBI)"),
  colour = c("#4D4D4D", "#0072B2", "#E69F00", "#D55E00", "#56B4E9", "#009E73")
)
p8 <- ggplot(cards) +
  geom_tile(aes(x, y, fill = colour), width = 0.94, height = 0.9, alpha = 0.12) +
  geom_tile(aes(x, y, colour = colour), width = 0.94, height = 0.9, fill = NA, linewidth = 1.2) +
  geom_text(aes(x, y + 0.13, label = number, colour = colour), size = 10, fontface = "bold") +
  geom_text(aes(x, y - 0.2, label = text), size = 4, colour = "grey25", lineheight = 0.95) +
  scale_fill_identity() + scale_colour_identity() +
  labs(title = "Reading-frame check",
       subtitle = "Frame = the one without internal stop codons, using each taxon's mitochondrial code") +
  theme_void(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey40"),
        plot.margin = margin(15, 15, 10, 15))
ggsave(file.path(fig_dir, "08_infographic.png"), p8, width = 12, height = 6, dpi = 300)

# ---------------------------------------------------------------------------
# 00 Panel (if patchwork is installed)
# ---------------------------------------------------------------------------
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  panel <- p8 / (p1 | p2) / (p4 | p5) / (p6 | p7) + plot_annotation(tag_levels = "A")
  ggsave(file.path(fig_dir, "00_summary_panel.png"), panel, width = 16, height = 22, dpi = 200)
}
message("Figures in: ", fig_dir)
