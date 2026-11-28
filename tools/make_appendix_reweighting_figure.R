#!/usr/bin/env Rscript

library(ggplot2)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
results <- file.path(root, "out", "epm_empirical_fixed_20261111", "prediction.csv")
predictions <- readr::read_csv(
  results,
  col_select = c(workflow, calibration_policy, arm, dimension, n_items, target_type, target, r2, n),
  col_types = readr::cols(.default = readr::col_character(), dimension = readr::col_integer(),
                          n_items = readr::col_integer(), r2 = readr::col_double(), n = readr::col_integer()),
  num_threads = 1L, progress = FALSE
)
selected <- subset(predictions, workflow %in% c("full_ordinal", "full_nominal") &
                     calibration_policy == "fixed" & dimension == 2 & target_type == "scale_direct" &
                     arm %in% c("selected_uniform", "selected_consensus_weights"))
stopifnot(nrow(selected) == 64L, all(selected$n == 7076L),
          !anyDuplicated(selected[c("workflow", "target", "arm")]))
changes <- merge(subset(selected, arm == "selected_consensus_weights"),
                 subset(selected, arm == "selected_uniform"),
                 by = c("target", "workflow", "n_items"), suffixes = c("_consensus", "_uniform"))
changes$delta <- changes$r2_consensus - changes$r2_uniform
ordinal <- subset(changes, workflow == "full_ordinal")
nominal <- subset(changes, workflow == "full_nominal")
stopifnot(nrow(ordinal) == 16L, setequal(ordinal$target, nominal$target),
          nrow(nominal) == 16L, all(is.finite(changes$delta)),
          all(ordinal$n_items == 113L), all(nominal$n_items == 108L))

scales <- ordinal$target[order(ordinal$delta)]
changes$row <- match(changes$target, scales)
changes$selection <- factor(changes$workflow, levels = c("full_ordinal", "full_nominal"),
                            labels = c("Ordinal selection (113 items)", "Nominal selection (108 items)"))
figure <- ggplot(changes, aes(x = delta, y = row)) +
  geom_hline(yintercept = seq_along(scales), colour = "grey91", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey38", linewidth = 0.45) +
  geom_line(aes(group = target), colour = "grey63", linewidth = 0.42) +
  geom_point(aes(shape = selection), size = 2.45, stroke = 0.65, fill = "white") +
  scale_shape_manual(values = c(16, 23), name = NULL) +
  scale_x_continuous(breaks = seq(-0.15, 0.25, by = 0.05),
                     labels = function(x) ifelse(abs(x) < 1e-9, "0", sprintf("%.2f", x)),
                     limits = c(-0.15, 0.26), expand = expansion(mult = c(0.012, 0.012))) +
  scale_y_continuous(breaks = seq_along(scales), labels = gsub("_", " ", scales),
                     expand = expansion(add = 0.6)) +
  labs(x = expression("Change in test " * R^2 * " (consensus minus uniform weights)"), y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text = element_text(colour = "black"), axis.title.x = element_text(margin = margin(t = 7)),
        legend.position = "top", legend.margin = margin(0, 0, 1, 0),
        legend.box.spacing = grid::unit(2, "pt"), plot.margin = margin(6, 10, 6, 6))

output <- file.path(root, "out", "figures_epm_ordinal")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output, "figure_A1_scale_reweighting.pdf"), figure, width = 6.5, height = 5.2,
       device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(file.path(output, "figure_A1_scale_reweighting.png"), figure, width = 6.5, height = 5.2,
       dpi = 600, bg = "white")
