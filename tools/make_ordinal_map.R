#!/usr/bin/env Rscript

library(ggplot2)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
results <- file.path(root, "out", "epm_empirical_fixed_20261111")
design <- file.path(root, "out", "revised_16pf_design_20261006")
assignment <- read.csv(file.path(design, "participant_partitions.csv"))
item_key <- read.csv(file.path(design, "item_key_and_training_distribution.csv"))
arms <- c("all_uniform", "selected_uniform", "selected_consensus_weights")

coordinates <- read.csv(file.path(results, "coordinates.csv"))
coordinates <- subset(coordinates, workflow == "full_ordinal" & calibration_policy == "fixed" &
                        arm %in% arms, select = c(arm, participant_id, b1, b2))
full <- subset(coordinates, arm == arms[1])
test_ids <- with(assignment, participant_id[partition == "test"])
stopifnot(nrow(full) == 2000L, !anyDuplicated(full$participant_id), all(full$participant_id %in% test_ids))
maps <- full
for (selected_arm in arms[-1]) {
  selected <- subset(coordinates, arm == selected_arm)
  stopifnot(!anyDuplicated(selected$participant_id), setequal(full$participant_id, selected$participant_id))
  selected <- selected[match(full$participant_id, selected$participant_id), ]
  for (axis in c("b1", "b2")) {
    if (cor(full[[axis]], selected[[axis]]) < 0) selected[[axis]] <- -selected[[axis]]
  }
  maps <- rbind(maps, selected)
}

domains <- c("Imagination", "Anxiety")
key <- subset(item_key, scale_name %in% domains)
responses <- readr::read_delim(
  file.path(root, "artifacts_10052026", "data", "psychometric_matrix_without_missings.csv"),
  delim = ";", col_select = tidyselect::all_of(c("participant_id", key$item_id)),
  col_types = readr::cols(participant_id = readr::col_character(), .default = readr::col_integer()),
  num_threads = 1L, progress = FALSE
)
rows <- match(full$participant_id, responses$participant_id)
answers <- as.matrix(responses[rows, key$item_id])
stopifnot(!anyDuplicated(responses$participant_id), !anyNA(rows), !anyDuplicated(key$item_id),
          all(table(factor(key$scale_name, levels = domains)) == 10L),
          all(key$keyed_sign %in% c(-1, 1)), all(answers %in% 1:5))
reverse <- key$keyed_sign == -1
answers[, reverse] <- 6 - answers[, reverse]

items <- subset(read.csv(file.path(results, "item_selection.csv")),
                workflow == "full_ordinal" & calibration_policy == "fixed")
n_selected <- sum(items$selected_twonn)
panels <- c(sprintf("Full questionnaire\n%d items, uniform weights", nrow(items)),
            sprintf("TwoNN selection\n%d items, uniform weights", n_selected),
            sprintf("TwoNN selection\n%d items, consensus weights", n_selected))
maps$panel <- factor(maps$arm, arms, panels)
participants <- match(maps$participant_id, full$participant_id)
plot_data <- do.call(rbind, lapply(domains, function(domain) {
  scores <- rowMeans(answers[, key$scale_name == domain, drop = FALSE])
  data.frame(maps, domain = domain, observed_score = scores[participants])
}))
plot_data$domain <- factor(plot_data$domain, levels = domains)
panel_labels <- unique(plot_data[c("domain", "panel")])
panel_labels$letter <- LETTERS[seq_len(nrow(panel_labels))]

figure <- ggplot(plot_data, aes(b1, b2, colour = observed_score)) +
  geom_point(size = 0.55) +
  geom_text(data = panel_labels, aes(label = letter), x = -Inf, y = Inf, inherit.aes = FALSE,
            hjust = -0.4, vjust = 1.2, size = 3.0, fontface = "bold") +
  facet_grid(rows = vars(domain), cols = vars(panel)) +
  coord_equal() +
  scale_colour_gradient(low = "grey95", high = "black", limits = c(1, 5), breaks = 1:5) +
  labs(x = "Principal component 1", y = "Principal component 2", colour = "Observed scores") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey91"),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom", legend.key.width = grid::unit(1.4, "cm"))

output <- file.path(root, "out", "figures_epm_ordinal")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output, "ordinal_respondent_map.pdf"), figure, width = 7.2, height = 5.15,
       device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(file.path(output, "ordinal_respondent_map.png"), figure, width = 7.2, height = 5.15,
       dpi = 600, bg = "white")
