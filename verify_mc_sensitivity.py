#!/usr/bin/env python3
"""Independent standard-library check of mc_sensitivity.csv and
group_weight_sensitivity.csv.

Rebuild groups from codon rules, evaluate eight position/section bins,
and sample with a different seed. No import from mc_sensitivity.py and
no reading of codon_groups.csv. The classes of repeated groups are derived
here from the codon counts of each group: identical counts, or counts in
equal ratios, with the largest or smallest group by codon number as the
representative. Before sampling, both tables are checked exactly: one
seed and one trial count for all rows, Wilson bounds recomputed from the
tail counts, counts within 0..N_Trials, and repeated fields equal. Optional
--output and --weights-output save the audit tables.
"""
import argparse
import csv
from fractions import Fraction
import itertools
import math
import os
from pathlib import Path
import random

SERVICE = {"ATG", "TAA", "TAG", "TGA"}
MODELS = ("relabel20", "fixed_atg_met19")
STATS = ("S2", "S4sense", "S4pos")
WEIGHT_ROWS = (
    ("S2", "identical_once", "any"),
    ("S4sense", "identical_once", "any"),
    ("S4pos", "identical_once", "any"),
    ("S4sense", "proportional_once", "largest"),
    ("S4pos", "proportional_once", "largest"),
    ("S4sense", "proportional_once", "smallest"),
    ("S4pos", "proportional_once", "smallest"),
)


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def build_problem(folder):
    amino = read_rows(folder / "amino_acids_nucleons.csv")
    names = sorted(row["Amino_Acid"] for row in amino)
    if len(set(names)) != 20 or len(names) != 20:
        raise ValueError("Expected 20 unique profiles")
    lookup = {row["Amino_Acid"]: (int(row["Protons"]), int(row["Neutrons"])) for row in amino}
    assignment = {}
    for row in read_rows(folder / "genetic_code_codons.csv"):
        for raw_codon in row["Codons"].split(";"):
            codon = raw_codon.strip()
            if codon in assignment:
                raise ValueError("Duplicate codon")
            assignment[codon] = row["Product"]
    codons = ["".join(chars) for chars in itertools.product("ACGT", repeat=3)]
    if set(assignment) != set(codons) or assignment["ATG"] != "Methionine":
        raise ValueError("Invalid standard-code assignments")
    if {c for c in codons if assignment[c] == "STOP"} != SERVICE - {"ATG"}:
        raise ValueError("Invalid stop assignments")
    if set(assignment.values()) - {"STOP"} != set(names):
        raise ValueError("Profiles and codon assignments disagree")
    families = [a + b for a in "ACGT" for b in "ACGT"]
    octet = {family for family in families
             if len({assignment[family + c] for c in "ACGT"}) == 1
             and assignment[family + "A"] != "STOP"}
    if len(octet) != 8:
        raise ValueError("Expected eight fourfold families")
    bins = []
    bin_tags = []
    for section in ("I", "II"):
        for letter in "ACGT":
            selected = [c for c in codons if c[2] == letter
                        and ((c[:2] in octet) == (section == "I")) and c not in SERVICE]
            bins.append(tuple(names.index(assignment[c]) for c in selected))
            bin_tags.append((section, letter))
    groups = []
    for section in ("all", "I", "II"):
        for letters in ("ACGT", "GT", "CG", "AC", "AT", "AG", "CT", "C", "G", "T", "A"):
            members = tuple(i for i, (s, letter) in enumerate(bin_tags)
                            if (section == "all" or s == section) and letter in letters)
            headline = letters == "ACGT" or (section == "all" and len(letters) == 2)
            groups.append((members, headline))
    assert len(groups) == 33 and sum(h for _, h in groups) == 9
    return names, [lookup[name] for name in names], names.index("Methionine"), bins, groups


def weight_selections(bins, groups):
    """Groups (indices) kept by each rule for repeated groups.

    Two groups are identical when every amino acid has the same codon count
    in both; they are proportional when all their counts stand in one ratio.
    Ratios are taken to the count of the lowest-indexed amino acid.
    """
    compositions, sizes = [], []
    for members, _ in groups:
        counts = {}
        for b in members:
            for amino_acid in bins[b]:
                counts[amino_acid] = counts.get(amino_acid, 0) + 1
        compositions.append(frozenset(counts.items()))
        sizes.append(sum(counts.values()))
    identical, identical_headline, ratio_classes = {}, {}, {}
    for g, (composition, (_, headline)) in enumerate(zip(compositions, groups)):
        identical.setdefault(composition, g)
        if headline:
            identical_headline.setdefault(composition, g)
        reference = dict(composition)[min(dict(composition))]
        ratios = frozenset((a, Fraction(c, reference)) for a, c in composition)
        ratio_classes.setdefault(ratios, []).append(g)
    largest = [max(members, key=lambda g: (sizes[g], -g)) for members in ratio_classes.values()]
    smallest = [min(members, key=lambda g: (sizes[g], g)) for members in ratio_classes.values()]
    return {
        ("S2", "identical_once", "any"): sorted(identical_headline.values()),
        ("S4", "identical_once", "any"): sorted(identical.values()),
        ("S4", "proportional_once", "largest"): sorted(largest),
        ("S4", "proportional_once", "smallest"): sorted(smallest),
    }


def group_distances(p, n, bins, groups):
    """Distances of T, P, N and Delta to the nearest multiple of 37."""
    bin_p = [sum(p[i] for i in members) for members in bins]
    bin_n = [sum(n[i] for i in members) for members in bins]
    result = []
    for members, _ in groups:
        gp = sum(bin_p[i] for i in members)
        gn = sum(bin_n[i] for i in members)
        # Nearest multiple, with the balanced residue in [-18, 18].
        result.append([abs((quantity + 18) % 37 - 18) for quantity in (gp + gn, gp, gn, gp - gn)])
    return result


def evaluate(distances, groups):
    s2 = total = nonzero = 0
    for (_, headline), group in zip(groups, distances):
        for distance in group:
            total += distance
            nonzero += distance != 0
            if headline and distance == 0:
                s2 += 1
    return s2, total, nonzero


def evaluate_weights(distances, selections):
    """(zero count, distance sum, positive count) of every selection."""
    result = {}
    for key, chosen in selections.items():
        values = [d for g in chosen for d in distances[g]]
        zeros = sum(1 for d in values if d == 0)
        result[key] = (zeros, sum(values), len(values) - zeros)
    return result


def statistics_and_tails(raw, observed):
    count, total, positive = raw
    reference_count, reference_total, reference_positive = observed
    mean_positive = Fraction(total, positive) if positive else Fraction(0)
    reference_positive_mean = (Fraction(reference_total, reference_positive)
                               if reference_positive else Fraction(0))
    return ((count, total / 132, float(mean_positive)),
            (count >= reference_count, total <= reference_total,
             mean_positive <= reference_positive_mean))


def weight_statistics_and_tails(raw, observed, selections):
    values, tails = [], []
    for statistic, rule, representative in WEIGHT_ROWS:
        key = ("S2" if statistic == "S2" else "S4", rule, representative)
        zeros, total, positive = raw[key]
        reference_zeros, reference_total, reference_positive = observed[key]
        if statistic == "S2":
            values.append(zeros)
            tails.append(zeros >= reference_zeros)
        elif statistic == "S4sense":
            values.append(total / (4 * len(selections[key])))
            tails.append(total <= reference_total)
        else:
            mean = Fraction(total, positive) if positive else Fraction(0)
            reference = (Fraction(reference_total, reference_positive)
                         if reference_positive else Fraction(0))
            values.append(float(mean))
            tails.append(mean <= reference)
    return values, tails


def sample_assignment(rng, model, fixed):
    targets = list(range(20))
    if model == "fixed_atg_met19":
        targets.remove(fixed)
    elif model != "relabel20":
        raise ValueError("Unknown model")
    labels = targets.copy()
    rng.shuffle(labels)
    mapping = dict(zip(targets, labels))
    return [mapping.get(i, i) for i in range(20)]


def simulate(profiles, fixed, bins, groups, selections, model, trials, seed):
    p0 = [p for p, _ in profiles]
    n0 = [n for _, n in profiles]
    observed_distances = group_distances(p0, n0, bins, groups)
    observed = evaluate(observed_distances, groups)
    if observed != (13, 636, 104):
        raise AssertionError("Unexpected observed statistics")
    obs_values, _ = statistics_and_tails(observed, observed)
    observed_weights = evaluate_weights(observed_distances, selections)
    obs_weight_values, _ = weight_statistics_and_tails(observed_weights, observed_weights, selections)
    count = 3 + len(WEIGHT_ROWS)
    means, m2, hits = [0.0] * count, [0.0] * count, [0] * count
    empty = 0
    weight_empty = [0] * len(WEIGHT_ROWS)
    rng = random.Random(seed)
    step = max(1, trials // 10)
    for trial in range(1, trials + 1):
        order = sample_assignment(rng, model, fixed)
        distances = group_distances([p0[i] for i in order], [n0[i] for i in order], bins, groups)
        raw = evaluate(distances, groups)
        values, tail = statistics_and_tails(raw, observed)
        raw_weights = evaluate_weights(distances, selections)
        weight_values, weight_tail = weight_statistics_and_tails(raw_weights, observed_weights,
                                                                 selections)
        values, tail = list(values) + weight_values, list(tail) + weight_tail
        empty += raw[2] == 0
        for j, (statistic, rule, representative) in enumerate(WEIGHT_ROWS):
            key = ("S2" if statistic == "S2" else "S4", rule, representative)
            weight_empty[j] += raw_weights[key][2] == 0
        for j in range(count):
            delta = values[j] - means[j]
            means[j] += delta / trial
            m2[j] += delta * (values[j] - means[j])
            hits[j] += tail[j]
        if trial % step == 0 or trial == trials:
            print(f"Verify {model}: {trial:,}/{trials:,}", flush=True)
    summary = [{"Observed": value, "Null_Mean": means[j],
                "Null_SD": math.sqrt(max(0.0, m2[j] / (trials - 1))), "Tail_Count": hits[j],
                "P_MC": (hits[j] + 1) / (trials + 1)}
               for j, value in enumerate(list(obs_values) + obs_weight_values)]
    main_rows = [{"Statistic": name, **summary[j], "All_Zero_Trials": empty}
                 for j, name in enumerate(STATS)]
    weight_rows = []
    for j, (statistic, rule, representative) in enumerate(WEIGHT_ROWS):
        key = ("S2" if statistic == "S2" else "S4", rule, representative)
        weight_rows.append({"Statistic": statistic, "Group_Rule": rule,
                            "Representative": representative,
                            "N_Groups": len(selections[key]), **summary[3 + j],
                            "Observed_Positive_Count": observed_weights[key][2],
                            "All_Zero_Trials": weight_empty[j]})
    return main_rows, weight_rows


def wilson_bounds(hits, trials):
    """95% Wilson score interval for hits/trials, with the usual end rules."""
    z = 1.959963984540054
    rate = hits / trials
    scale = 1 + z * z / trials
    centre = rate + z * z / (2 * trials)
    spread = z * math.sqrt(rate * (1 - rate) / trials + z * z / (4 * trials * trials))
    low = 0.0 if hits == 0 else max(0.0, (centre - spread) / scale)
    high = 1.0 if hits == trials else min(1.0, (centre + spread) / scale)
    return low, high


def check_reference_consistency(main_rows, weight_rows):
    """Exact checks of the saved tables that need no sampling."""
    rows = main_rows + weight_rows
    for field in ("Seed", "N_Trials"):
        if len({int(r[field]) for r in rows}) != 1:
            raise ValueError("All reference rows must share one " + field)
    for r in rows:
        label = r["Null_Model"] + "/" + r["Statistic"] + "/" + r.get("Group_Rule", "all_groups")
        trials, hits, empty = int(r["N_Trials"]), int(r["Tail_Count"]), int(r["All_Zero_Trials"])
        if not (0 <= hits <= trials and 0 <= empty <= trials):
            raise ValueError("Counts outside 0..N_Trials: " + label)
        numbers = [float(r[f]) for f in ("Observed", "Null_Mean", "Null_SD", "P_MC", "CI_Low", "CI_High")]
        if not all(math.isfinite(x) for x in numbers) or float(r["Null_SD"]) < 0:
            raise ValueError("Invalid numeric field: " + label)
        low, high = wilson_bounds(hits, trials)
        if not (math.isclose(float(r["CI_Low"]), low, rel_tol=1e-9, abs_tol=1e-15)
                and math.isclose(float(r["CI_High"]), high, rel_tol=1e-9, abs_tol=1e-15)):
            raise ValueError("Wilson interval does not match Tail_Count and N_Trials: " + label)
    for model in MODELS:
        # Model-level fields are repeated in the three rows of mc_sensitivity.csv.
        model_rows = [r for r in main_rows if r["Null_Model"] == model]
        for field in ("Observed_Positive_Count", "All_Zero_Trials"):
            if len({int(r[field]) for r in model_rows}) != 1:
                raise ValueError("Unequal " + field + " within " + model)
        # S4sense and S4pos of one rule and representative use the same groups.
        for _, rule, representative in WEIGHT_ROWS[1:]:
            pair = [r for r in weight_rows if r["Statistic"] in ("S4sense", "S4pos")
                    and (r["Null_Model"], r["Group_Rule"], r["Representative"])
                    == (model, rule, representative)]
            if len(pair) != 2:
                raise ValueError("Expected S4sense and S4pos for " + model + "/" + rule + "/" + representative)
            for field in ("N_Groups", "N_Values", "Observed_Positive_Count", "All_Zero_Trials"):
                if len({int(r[field]) for r in pair}) != 1:
                    raise ValueError("Unequal " + field + " for " + model + "/" + rule + "/" + representative)


def standard_errors_apart(first, second, se):
    if se == 0:
        return 0.0 if first == second else math.inf
    return abs(first - second) / se


def compare(result, ref, trials, label, failures):
    """Statistical comparison of one verification row with its reference row."""
    name = result["Statistic"]
    if not math.isclose(result["Observed"], float(ref["Observed"]), rel_tol=0, abs_tol=1e-12):
        raise AssertionError("Observed value mismatch: " + label)
    if ref["Tail"] != (">=" if name == "S2" else "<="):
        raise AssertionError("Reference tail direction mismatch: " + label)
    count, nref = int(ref["Tail_Count"]), int(ref["N_Trials"])
    if not 0 <= count <= nref or not math.isclose(float(ref["P_MC"]), (count + 1) / (nref + 1), rel_tol=1e-12):
        raise AssertionError("Invalid reference p or tail count: " + label)
    pref, pver = float(ref["P_MC"]), result["P_MC"]
    tail_se = math.sqrt(pref * (1 - pref) / nref + pver * (1 - pver) / trials)
    mean_se = math.sqrt(float(ref["Null_SD"]) ** 2 / nref + result["Null_SD"] ** 2 / trials)
    pz = standard_errors_apart(pref, pver, tail_se)
    mz = standard_errors_apart(float(ref["Null_Mean"]), result["Null_Mean"], mean_se)
    passed = pz <= 5 and mz <= 5
    if not passed:
        failures.append(label)
    print(f"{label}: tail {pz:.3f} MC SE, mean {mz:.3f} MC SE; passed={passed}", flush=True)
    return {"Reference_P_MC": pref, "P_MC_SE_Difference": pz,
            "Reference_Null_Mean": float(ref["Null_Mean"]),
            "Mean_MC_SE_Difference": mz, "Passed": passed}


def write_table(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=here)
    parser.add_argument("--reference", type=Path, default=here / "mc_sensitivity.csv")
    parser.add_argument("--weights-reference", type=Path,
                        default=here / "group_weight_sensitivity.csv")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--weights-output", type=Path)
    parser.add_argument("--trials", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=12345)
    args = parser.parse_args()
    if args.trials < 2:
        parser.error("--trials must be at least 2")
    # Reports must not replace each other or either reference table.
    reports = [os.path.normcase(str(p.resolve())) for p in (args.output, args.weights_output)
               if p is not None]
    references = {os.path.normcase(str(p.resolve())) for p in (args.reference, args.weights_reference)}
    if len(set(reports)) != len(reports):
        parser.error("--output and --weights-output must name different files")
    if set(reports) & references:
        parser.error("a report path must differ from both reference tables")
    reference_rows = read_rows(args.reference)
    reference = {(r["Null_Model"], r["Statistic"]): r for r in reference_rows}
    expected = set(itertools.product(MODELS, STATS))
    if len(reference_rows) != 6 or set(reference) != expected:
        raise ValueError("Reference must contain all six model/statistic combinations")
    weight_reference_rows = read_rows(args.weights_reference)
    weight_reference = {(r["Null_Model"], r["Statistic"], r["Group_Rule"], r["Representative"]): r
                        for r in weight_reference_rows}
    weight_expected = {(model,) + row for model in MODELS for row in WEIGHT_ROWS}
    if len(weight_reference_rows) != len(weight_expected) or set(weight_reference) != weight_expected:
        raise ValueError("Weights reference must contain all fourteen model/statistic/rule rows")
    all_reference_rows = reference_rows + weight_reference_rows
    if any(int(r["N_Trials"]) < 2 for r in all_reference_rows):
        raise ValueError("Invalid reference trial count")
    if any(int(r["Seed"]) == args.seed for r in all_reference_rows):
        parser.error("Use a verification seed different from the reference seed")
    check_reference_consistency(reference_rows, weight_reference_rows)
    _, profiles, fixed, bins, groups = build_problem(args.data_dir)
    selections = weight_selections(bins, groups)
    standard_p = [p for p, _ in profiles]
    standard_n = [n for _, n in profiles]
    observed_positive = evaluate(group_distances(standard_p, standard_n, bins, groups), groups)[2]
    output, weight_output, failures = [], [], []
    for model in MODELS:
        results, weight_results = simulate(profiles, fixed, bins, groups, selections,
                                           model, args.trials, args.seed)
        for result in results:
            label = model + "/" + result["Statistic"]
            if int(reference[(model, result["Statistic"])]["Observed_Positive_Count"]) != observed_positive:
                raise AssertionError("Positive count mismatch: " + label)
            check = compare(result, reference[(model, result["Statistic"])], args.trials, label, failures)
            output.append({"Null_Model": model, **result, "N_Trials": args.trials, "Seed": args.seed,
                           **check})
        for result in weight_results:
            key = (model, result["Statistic"], result["Group_Rule"], result["Representative"])
            ref = weight_reference[key]
            label = "/".join(key)
            if (int(ref["N_Groups"]) != result["N_Groups"]
                    or int(ref["N_Values"]) != 4 * result["N_Groups"]
                    or int(ref["Observed_Positive_Count"]) != result["Observed_Positive_Count"]):
                raise AssertionError("Group or value counts mismatch: " + label)
            check = compare(result, ref, args.trials, label, failures)
            weight_output.append({"Null_Model": model, **result, "N_Trials": args.trials,
                                  "Seed": args.seed, **check})
    if args.output:
        write_table(args.output, output)
    if args.weights_output:
        write_table(args.weights_output, weight_output)
    if failures:
        raise AssertionError("Independent checks failed: " + ", ".join(failures))
    print("Independent sensitivity verification passed.")


if __name__ == "__main__":
    main()
