args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (file.exists("0_setup.R")) "." else "dim_psychometric")
source(file.path(root, "tools/revised_study_core.R"))
data_dir <- file.path(root, "data")
if (!file.exists(file.path(data_dir, "psychometric_matrix_without_missings.csv"))) {
  data_dir <- file.path(root, "artifacts_10052026/data")
}
output <- if (length(args)) args[[1L]] else file.path(root, "out/revised_16pf_design_v2")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
data_path <- file.path(data_dir, "psychometric_matrix_without_missings.csv")
spec_path <- file.path(data_dir, "16pf_scale_spec.csv")
wording_path <- file.path(data_dir, "QBank.csv")
signature <- list(seed = 20261002L, proportions = c(train = .6, validation = .2, test = .2),
  hashes = tools::md5sum(c(data_path, spec_path, wording_path,
    file.path(root, "tools/revised_study_core.R"), file.path(root, "tools/twonn_core.R"),
    file.path(root, "tools/prepare_revised_16pf.R"))),
  R_version = R.version.string)
manifest_path <- file.path(output, "design_manifest.rds")
if (file.exists(manifest_path) && !identical(readRDS(manifest_path)$signature, signature)) {
  stop("Existing design uses different inputs or code; supply a new output directory.")
}
raw <- readr::read_csv2(data_path, show_col_types = FALSE)
spec <- readr::read_csv(spec_path, col_types = readr::cols(.default = readr::col_character()), show_col_types = FALSE)
wording <- readr::read_csv2(wording_path, show_col_types = FALSE)
stopifnot("participant_id" %in% names(raw), !anyNA(raw$participant_id), !anyDuplicated(raw$participant_id))
items <- setdiff(names(raw), "participant_id")
X <- as.matrix(raw[items])
rownames(X) <- as.character(raw$participant_id)
X <- study_response_matrix(X)
expand <- function(value) {
  parts <- strsplit(value, ":", fixed = TRUE)[[1L]]
  if (length(parts) == 1L) as.integer(parts) else seq.int(as.integer(parts[1L]), as.integer(parts[2L]))
}
key <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) {
  positive <- paste0(spec$dataset_prefix[i], expand(spec$positive_items[i]))
  negative <- paste0(spec$dataset_prefix[i], expand(spec$negative_items[i]))
  data.frame(item_id = c(positive, negative), scale_name = spec$scale_name[i],
    original_factor = spec$original_16pf_factor[i], keyed_sign = c(rep(1L, length(positive)), rep(-1L, length(negative))))
}))
stopifnot(!anyDuplicated(key$item_id), setequal(key$item_id, items))
key <- key[match(items, key$item_id), ]
key$item_text <- gsub('^"+|"+$', "", wording$Description[match(items, wording$Field)])
key$wording_available <- !is.na(key$item_text) & nzchar(key$item_text)
partition <- study_partition(X, signature$seed, signature$proportions)
stopifnot(all(vapply(split(partition$assignment$partition, partition$assignment$profile_group),
  function(x) length(unique(x)) == 1L, logical(1L))))
training <- X[partition$indices$train, , drop = FALSE]
for (category in 1:5) key[[paste0("training_category_", category, "_proportion")]] <- colMeans(training == category)
key$training_mean <- colMeans(training)
key$training_sd <- apply(training, 2L, stats::sd)
key$constant_in_training <- key$training_sd <= 1e-12
utils::write.csv(partition$assignment, file.path(output, "participant_partitions.csv"), row.names = FALSE)
utils::write.csv(key, file.path(output, "item_key_and_training_distribution.csv"), row.names = FALSE)
summary <- data.frame(partition = names(partition$indices), n = lengths(partition$indices),
  achieved_proportion = partition$achieved_proportions, target_proportion = partition$target_proportions,
  profile_groups = vapply(names(partition$indices), function(s) {
    length(unique(partition$assignment$profile_group[partition$assignment$partition == s]))
  }, integer(1L)), row.names = NULL)
utils::write.csv(summary, file.path(output, "partition_summary.csv"), row.names = FALSE)
saveRDS(list(signature = signature, partition = partition, item_key = key,
  eligibility = "complete_163_item_matrix_with_unique_participant_ids_and_responses_in_1_to_5",
  validation_scope = "internal_partition_of_previously_explored_dataset",
  test_evaluation_started = FALSE, created = Sys.time(), session = sessionInfo()), manifest_path)
print(summary, row.names = FALSE)
cat("Distinct profiles:", partition$n_profiles, "Repeated rows:", partition$n_repeated_rows, "\n")
cat("Constant training items:", sum(key$constant_in_training), "\n")
cat("Items without wording in QBank:", paste(key$item_id[!key$wording_available], collapse = ", "), "\n")
