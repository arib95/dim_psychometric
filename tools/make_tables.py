"""Build the three EPM tables from the fixed-calibration results."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

ARMS = ("all_uniform", "selected_uniform", "selected_consensus_weights", "reconstruction_uniform")
DIMENSIONS = (2, 3, 5, 10)
OUTCOMES = ("Distance ρ", "Neighbour overlap (%)", "Mean scale-score R²", "Item R²")
RANDOM_SCHEMES = ("unrestricted", "domain_matched")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        yield from csv.DictReader(file)


def build_table_1(diagnostics):
    estimates = defaultdict(dict)
    for row in read_csv(diagnostics):
        key = row["sample"], row["arm"]
        if row["block"] in estimates[key] or int(row["n"]) != 250:
            raise ValueError(f"Unexpected diagnostic block {key} {row['block']}")
        estimates[key][row["block"]] = float(row["estimate"])
    searches = [f"search_{i:03}" for i in range(1, 21)]
    conditions = [(163, "Uniform", [ARMS[0]]), (163, "Search-specific", searches),
                  (113, "Uniform", [ARMS[1]]), (113, "Consensus", [ARMS[2]])]
    rows = [["Items", "Weights", "Calibration", "Test"]]
    for count, label, arms in conditions:
        result = [count, label]
        for sample, expected_blocks in (("calibration", 1), ("test", 24)):
            values = [estimates[sample, arm] for arm in arms]
            if any(len(blocks) != expected_blocks for blocks in values):
                raise ValueError(f"Missing diagnostic blocks for {sample}, {label}")
            result.append(f"{median(median(blocks.values()) for blocks in values):.2f}")
        rows.append(result)
    return rows


def geometry_and_prediction(run):
    metrics = {}
    scale_scores = defaultdict(dict)
    item_errors = defaultdict(dict)
    for row in read_csv(run / "geometry.csv"):
        if row["workflow"] not in ("full_ordinal", "full_nominal") or row["reference"] != "raw_ordinal_all_items":
            continue
        key = row["workflow"], int(row["dimension"]), row["arm"]
        if key in metrics or row["calibration_policy"] != "fixed" or int(row["panel_n"]) != 2000:
            raise ValueError(f"Unexpected geometry result for {key}")
        metrics[key] = [float(row["distance_spearman"]), 100 * float(row["expected_neighbour_overlap"])]
    for row in read_csv(run / "prediction.csv"):
        key = row["workflow"], int(row["dimension"]), row["arm"]
        if key not in metrics:
            continue
        if row["calibration_policy"] != "fixed" or int(row["n"]) != 7076:
            raise ValueError(f"Unexpected prediction sample for {key}")
        if row["target_type"] == "scale_direct":
            results = scale_scores[key]
            value = float(row["r2"])
        elif row["target_type"] == "item_reconstruction":
            results = item_errors[key]
            value = float(row["mse"]) * int(row["n"]), float(row["denominator"])
        else:
            continue
        if row["target"] in results:
            raise ValueError(f"Duplicate target for {key}: {row['target']}")
        results[row["target"]] = value
    for key, values in metrics.items():
        if len(scale_scores[key]) != 16 or len(item_errors[key]) != 163:
            raise ValueError(f"Incomplete prediction results for {key}")
        errors, denominators = zip(*item_errors[key].values())
        values.extend((mean(scale_scores[key].values()), 1 - sum(errors) / sum(denominators)))
    return metrics


def build_table_2(metrics):
    rows = [["Outcome", "PCs", "Full set", "TwoNN uniform", "TwoNN consensus", "Recon.", "Random", "Matched random"]]
    for index, outcome in enumerate(OUTCOMES):
        precision = 2 if index == 1 else 4
        for dimension in DIMENSIONS:
            values = [metrics["full_ordinal", dimension, arm][index] for arm in ARMS]
            for scheme in RANDOM_SCHEMES:
                draws = [metrics["full_ordinal", dimension, f"random_{scheme}_{i:03}"][index] for i in range(1, 101)]
                values.append(median(draws))
            rows.append([outcome, dimension, *(f"{number:.{precision}f}" for number in values)])
    return rows


def build_table_a1(metrics, run):
    counts = defaultdict(dict)
    for row in read_csv(run / "item_selection.csv"):
        if row["workflow"] not in ("full_ordinal", "full_nominal"):
            continue
        items = counts[row["workflow"]]
        if row["item_id"] in items or row["calibration_policy"] != "fixed":
            raise ValueError(f"Unexpected selection record for {row['workflow']}, {row['item_id']}")
        items[row["item_id"]] = (row["selected_twonn"] == "TRUE", row["selected_reconstruction"] == "TRUE")
    rows = [["Item selection", "Items", "Distance ρ", "Neighbour overlap (%)", "Mean scale-score R²"]]
    for workflow, label, arm in (("full_ordinal", "Full questionnaire", ARMS[0]),
                                 ("full_ordinal", "TwoNN (ordinal)", ARMS[1]),
                                 ("full_ordinal", "Linear reconstruction", ARMS[3]),
                                 ("full_nominal", "TwoNN (nominal)", ARMS[1]),
                                 ("full_nominal", "Linear reconstruction", ARMS[3])):
        items = counts[workflow]
        if len(items) != 163:
            raise ValueError(f"Incomplete item-selection results for {workflow}")
        if arm == ARMS[0]:
            count = len(items)
        elif arm == ARMS[1]:
            count = sum(twonn for twonn, _ in items.values())
        else:
            count = sum(reconstruction for _, reconstruction in items.values())
        distance, overlap, scale_r2, _ = metrics[workflow, 2, arm]
        rows.append([label, count, f"{distance:.3f}", f"{overlap:.2f}", f"{scale_r2:.3f}"])
    return rows


def main():
    root = Path(__file__).resolve().parents[1]
    fixed = root / "out" / "epm_empirical_fixed_20261111"
    diagnostic = root / "out" / "epm_ordinal_weight_diagnostic_20261124" / "twonn_by_block.csv"
    output = root / "out" / "tables"
    output.mkdir(parents=True, exist_ok=True)
    metrics = geometry_and_prediction(fixed)
    tables = {
        "table_1": build_table_1(diagnostic),
        "table_2": build_table_2(metrics),
        "table_A1": build_table_a1(metrics, fixed),
    }
    for name, table in tables.items():
        with (output / f"{name}.csv").open("w", encoding="utf-8", newline="") as file:
            csv.writer(file, lineterminator="\n").writerows(table)


if __name__ == "__main__":
    main()
