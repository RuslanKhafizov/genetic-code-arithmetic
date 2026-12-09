#!/usr/bin/env python3
"""Post hoc sensitivity checks for genetic-code arithmetic (standard library).

Compare S2, S4sense and the mean positive distance S4pos under relabel20
and fixed_atg_met19. The six main statistics in mc_significance.py are
unchanged. Repeated group entries retain their original multiplicities in
mc_sensitivity.csv.

group_weight_sensitivity.csv repeats the three statistics on the same
random codes with repeated groups counted once. Groups of identical
composition (the same number of codons of every amino acid, service codons
excluded) leave 19 of the 33 groups and 7 of the 9 S2 groups. Groups of
proportional composition (the halves and quarters of Octet I; Pyrimidine
and {C}) leave 15 classes, each represented once by its largest and once
by its smallest group.

modulus_scan_sensitivity.csv corrects S2 and S4sense for the choice of
the modulus. 37 is replaced by every modulus m of a preset family (all of
2..200, all of 2..100, the primes up to 97). For each m the standard code
and the M random codes, one per trial, form one sample of M+1 codes, and
a code's tail at m is the share of codes at least as extreme. A code's
best modulus is the one with the smallest tail; the corrected probability
is (b+1)/(M+1), where b random codes have a best tail no larger than that
of the standard code. CI_Low and CI_High are the Wilson interval for b/M
and only approximate here: the threshold comes from the same sample, and
its uncertainty is not included. The independent check with another seed
is the test of precision. The scan reads the same random codes twice and
takes about an hour per model.

An ordinary run writes all three tables next to the script. If --output,
--weights-output or --modulus-output is given, only the tables named on
the command line are computed and written. A run with its own --data-dir,
--trials or --seed must name its tables; give a trial run its own file
names.
"""
import argparse
from collections import Counter
import csv
import math
import os
from pathlib import Path
import random

MODULUS = 37
SERVICE = {"ATG", "TAA", "TAG", "TGA"}
MODELS = ("relabel20", "fixed_atg_met19")
STATISTICS = ("S2", "S4sense", "S4pos")
HEADLINES = {
    "ALL: {C, G, A, T}", "Keto: {G, T}", "Amino: {A, C}",
    "Strong: {C, G}", "Weak: {A, T}", "Purine: {A, G}",
    "Pyrimidine: {C, T}", "Octet I: {C, G, A, T}",
    "Octet II: {C, G, A, T}",
}
FIELDS = ("Null_Model", "Statistic", "Tail", "Observed", "Null_Mean",
          "Null_SD", "Tail_Count", "P_MC", "CI_Low", "CI_High",
          "N_Trials", "Seed", "Observed_Positive_Count", "All_Zero_Trials")
WEIGHT_FIELDS = ("Null_Model", "Statistic", "Group_Rule", "Representative",
                 "N_Groups", "N_Values", "Tail", "Observed", "Null_Mean",
                 "Null_SD", "Tail_Count", "P_MC", "CI_Low", "CI_High",
                 "N_Trials", "Seed", "Observed_Positive_Count", "All_Zero_Trials")
# Rows of group_weight_sensitivity.csv: (statistic, group rule, representative).
WEIGHT_ROWS = (
    ("S2", "identical_once", "any"),
    ("S4sense", "identical_once", "any"),
    ("S4pos", "identical_once", "any"),
    ("S4sense", "proportional_once", "largest"),
    ("S4pos", "proportional_once", "largest"),
    ("S4sense", "proportional_once", "smallest"),
    ("S4pos", "proportional_once", "smallest"),
)
# Standard code: (zero count, distance sum, positive count) of each selection.
EXPECTED_SELECTIONS = {
    ("S2", "identical_once", "any"): (8, 100, 20),
    ("S4", "identical_once", "any"): (13, 427, 63),
    ("S4", "proportional_once", "largest"): (10, 322, 50),
    ("S4", "proportional_once", "smallest"): (10, 339, 50),
}
SCAN_MODULI = tuple(range(2, 201))
SCAN_FAMILIES = (
    ("all_2_200", SCAN_MODULI),
    ("all_2_100", tuple(range(2, 101))),
    ("prime_2_97", tuple(m for m in range(2, 98) if all(m % d for d in range(2, m)))),
)
SCAN_FIELDS = ("Null_Model", "Statistic", "Moduli", "N_Moduli", "Tail", "Observed_37",
               "Tail_Count_37", "P_Nominal_37", "Best_Modulus", "Observed_Best",
               "Best_Tail_Count", "P_Nominal_Best", "Tail_Count", "P_Corrected",
               "CI_Low", "CI_High", "N_Trials", "Seed")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def load_problem(data_dir):
    amino_rows = read_csv(data_dir / "amino_acids_nucleons.csv")
    names = sorted(row["Amino_Acid"] for row in amino_rows)
    if len(names) != 20 or len(set(names)) != 20:
        raise ValueError("Expected 20 distinct amino acids")
    profiles = {row["Amino_Acid"]: (int(row["Protons"]), int(row["Neutrons"]))
                for row in amino_rows}
    index = {name: i for i, name in enumerate(names)}
    codon_to_product = {}
    for row in read_csv(data_dir / "genetic_code_codons.csv"):
        for codon in row["Codons"].split(";"):
            codon = codon.strip()
            if codon in codon_to_product:
                raise ValueError("Duplicate codon: " + codon)
            codon_to_product[codon] = row["Product"]
    codons = {a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    if set(codon_to_product) != codons:
        raise ValueError("Expected exactly the 64 DNA codons")
    if {c for c, product in codon_to_product.items() if product == "STOP"} != SERVICE - {"ATG"}:
        raise ValueError("Unexpected stop codons")
    if codon_to_product["ATG"] != "Methionine":
        raise ValueError("The reference ATG block must encode methionine")
    if set(codon_to_product.values()) - {"STOP"} != set(names):
        raise ValueError("Codon products and amino-acid profiles disagree")

    # Identical weight rows are evaluated once, with their full multiplicity.
    # This is an arithmetic optimisation, not a deduplicated statistic.
    all_rows, headline_rows = Counter(), Counter()
    seen_headlines = Counter()
    group_rows = read_csv(data_dir / "codon_groups.csv")
    if len(group_rows) != 33:
        raise ValueError("Expected 33 groups")
    for group in group_rows:
        group_codons = [c.strip() for c in group["Codon_List"].split(";")]
        if len(group_codons) != len(set(group_codons)) or not set(group_codons) <= codons:
            raise ValueError("Invalid codon list in " + group["Group_Name"])
        counts = Counter(index[codon_to_product[c]] for c in group_codons if c not in SERVICE)
        row = tuple(sorted(counts.items()))
        all_rows[row] += 1
        if group["Group_Name"] in HEADLINES:
            headline_rows[row] += 1
            seen_headlines[group["Group_Name"]] += 1
    if seen_headlines != Counter({name: 1 for name in HEADLINES}):
        raise ValueError("Expected each of the nine headline groups exactly once")
    compiled = [(row, multiplicity, headline_rows[row]) for row, multiplicity in all_rows.items()]
    selections = weight_selections(compiled)
    return names, [profiles[name] for name in names], index["Methionine"], compiled, selections


def weight_selections(compiled):
    """Distinct weight rows (indices into compiled) used by each group rule.

    Every distinct row stands for a class of identical groups. Rows that are
    integer multiples of one primitive row form a class of proportional
    groups; its largest and smallest members are the two representatives.
    """
    classes = {}
    for k, (row, _, _) in enumerate(compiled):
        factor = 0
        for _, weight in row:
            factor = math.gcd(factor, weight)
        primitive = tuple((i, weight // factor) for i, weight in row)
        classes.setdefault(primitive, []).append((factor, k))
    headline = [k for k, (_, _, headline_multiplicity) in enumerate(compiled)
                if headline_multiplicity > 0]
    headline_classes = [members for members in classes.values()
                        if any(compiled[k][2] > 0 for _, k in members)]
    if (len(compiled), len(headline), len(classes), len(headline_classes)) != (19, 7, 15, 7):
        raise ValueError("Unexpected structure of repeated groups")
    return {
        ("S2", "identical_once", "any"): headline,
        ("S4", "identical_once", "any"): list(range(len(compiled))),
        ("S4", "proportional_once", "largest"): sorted(max(m)[1] for m in classes.values()),
        ("S4", "proportional_once", "smallest"): sorted(min(m)[1] for m in classes.values()),
    }


def score(protons, neutrons, compiled, per_row=None):
    """Return S2, the integer sum of 132 distances, and the positive count.

    If per_row is a list, (zero count, distance sum) of every distinct row
    is appended to it.
    """
    s2 = distance_sum = positive_count = 0
    for row, multiplicity, headline_multiplicity in compiled:
        p = sum(weight * protons[i] for i, weight in row)
        n = sum(weight * neutrons[i] for i, weight in row)
        distances = []
        for value in (p, n, p + n, p - n):
            r = value % MODULUS
            distances.append(min(r, MODULUS - r))
        zeros = distances.count(0)
        s2 += headline_multiplicity * zeros
        distance_sum += multiplicity * sum(distances)
        positive_count += multiplicity * (4 - zeros)
        if per_row is not None:
            per_row.append((zeros, sum(distances)))
    return s2, distance_sum, positive_count


def selection_scores(per_row, selections):
    """(zero count, distance sum, positive count) of every selection."""
    result = {}
    for key, rows in selections.items():
        zeros = total = positive = 0
        for k in rows:
            row_zeros, row_total = per_row[k]
            zeros += row_zeros
            total += row_total
            positive += 4 - row_zeros
        result[key] = (zeros, total, positive)
    return result


def values_and_hits(raw, observed):
    count, total, positive = raw
    observed_count, observed_total, observed_positive = observed
    # Explicit convention: all distances zero => S4pos=0. Never drop a trial.
    pos_value = total / positive if positive else 0.0
    pos_hit = (positive == 0 or
               (observed_positive > 0 and total * observed_positive <= observed_total * positive))
    return ((count, total / 132, pos_value),
            (count >= observed_count, total <= observed_total, pos_hit))


def weight_values_and_hits(scores, observed, selections):
    """Values, tail hits and all-zero flags of the WEIGHT_ROWS statistics."""
    values, hits, empty = [], [], []
    for statistic, rule, representative in WEIGHT_ROWS:
        key = ("S2" if statistic == "S2" else "S4", rule, representative)
        zeros, total, positive = scores[key]
        _, observed_total, observed_positive = observed[key]
        if statistic == "S2":
            values.append(zeros)
            hits.append(zeros >= observed[key][0])
        elif statistic == "S4sense":
            values.append(total / (4 * len(selections[key])))
            hits.append(total <= observed_total)
        else:
            # Same convention as S4pos above: all distances zero => 0.
            values.append(total / positive if positive else 0.0)
            hits.append(positive == 0 or (observed_positive > 0 and
                                          total * observed_positive <= observed_total * positive))
        empty.append(positive == 0)
    return values, hits, empty


def permutation(rng, model, fixed_index):
    result = list(range(20))
    if model == "relabel20":
        rng.shuffle(result)
    elif model == "fixed_atg_met19":
        active = [i for i in result if i != fixed_index]
        shuffled = active[:]
        rng.shuffle(shuffled)
        for target, source in zip(active, shuffled):
            result[target] = source
    else:
        raise ValueError("Unknown model: " + model)
    return result


def wilson_interval(hits, trials):
    z = 1.959963984540054
    rate = hits / trials
    denom = 1 + z * z / trials
    centre = (rate + z * z / (2 * trials)) / denom
    half = z * math.sqrt(rate * (1 - rate) / trials + z * z / (4 * trials * trials)) / denom
    return (0.0 if hits == 0 else max(0.0, centre - half),
            1.0 if hits == trials else min(1.0, centre + half))


def run_model(profiles, fixed_index, compiled, selections, model, trials, seed):
    original_p = [p for p, _ in profiles]
    original_n = [n for _, n in profiles]
    per_row = []
    observed = score(original_p, original_n, compiled, per_row)
    if observed != (13, 636, 104):
        raise AssertionError("Unexpected reference scores: " + str(observed))
    observed_values, _ = values_and_hits(observed, observed)
    observed_selections = selection_scores(per_row, selections)
    if observed_selections != EXPECTED_SELECTIONS:
        raise AssertionError("Unexpected group-weight scores: " + str(observed_selections))
    observed_weight_values, _, _ = weight_values_and_hits(observed_selections, observed_selections,
                                                          selections)
    sums, squares, hits = [0.0] * 3, [0.0] * 3, [0] * 3
    all_zero = 0
    count = len(WEIGHT_ROWS)
    w_sums, w_squares, w_hits, w_empty = [0.0] * count, [0.0] * count, [0] * count, [0] * count
    rng = random.Random(seed)
    step = max(1, trials // 10)
    for trial in range(1, trials + 1):
        order = permutation(rng, model, fixed_index)
        per_row = []
        raw = score([original_p[i] for i in order], [original_n[i] for i in order], compiled, per_row)
        vals, hit = values_and_hits(raw, observed)
        all_zero += raw[2] == 0
        for j in range(3):
            sums[j] += vals[j]
            squares[j] += vals[j] * vals[j]
            hits[j] += hit[j]
        w_vals, w_hit, w_zero = weight_values_and_hits(selection_scores(per_row, selections),
                                                       observed_selections, selections)
        for j in range(count):
            w_sums[j] += w_vals[j]
            w_squares[j] += w_vals[j] * w_vals[j]
            w_hits[j] += w_hit[j]
            w_empty[j] += w_zero[j]
        if trial % step == 0 or trial == trials:
            print(f"{model}: {trial:,}/{trials:,}", flush=True)
    rows = []
    for j, statistic in enumerate(STATISTICS):
        lower, upper = wilson_interval(hits[j], trials)
        variance = max(0.0, (squares[j] - sums[j] * sums[j] / trials) / (trials - 1))
        rows.append(dict(zip(FIELDS, (
            model, statistic, ">=" if j == 0 else "<=", observed_values[j],
            sums[j] / trials, math.sqrt(variance), hits[j], (hits[j] + 1) / (trials + 1),
            lower, upper, trials, seed, observed[2], all_zero))))
    weight_rows = []
    for j, (statistic, rule, representative) in enumerate(WEIGHT_ROWS):
        key = ("S2" if statistic == "S2" else "S4", rule, representative)
        lower, upper = wilson_interval(w_hits[j], trials)
        variance = max(0.0, (w_squares[j] - w_sums[j] * w_sums[j] / trials) / (trials - 1))
        weight_rows.append(dict(zip(WEIGHT_FIELDS, (
            model, statistic, rule, representative, len(selections[key]), 4 * len(selections[key]),
            ">=" if statistic == "S2" else "<=", observed_weight_values[j],
            w_sums[j] / trials, math.sqrt(variance), w_hits[j], (w_hits[j] + 1) / (trials + 1),
            lower, upper, trials, seed, observed_selections[key][2], w_empty[j]))))
    return rows, weight_rows


def scan_layout(compiled):
    """Distinct rows for the modulus scan, headline rows first, with the
    distance weights of their 4 quantities and the S2 weights of the leading
    headline quantities."""
    ordered = sorted(compiled, key=lambda item: item[2] == 0)
    weights, headline_weights = [], []
    for _, multiplicity, headline_multiplicity in ordered:
        weights.extend([multiplicity] * 4)
        if headline_multiplicity:
            headline_weights.extend([headline_multiplicity] * 4)
    return ordered, weights, headline_weights


def scan_scores(protons, neutrons, layout):
    """S2(m) and the integer distance sum D(m) for every modulus in SCAN_MODULI."""
    ordered, weights, headline_weights = layout
    values = []
    for row, _, _ in ordered:
        p = sum(weight * protons[i] for i, weight in row)
        n = sum(weight * neutrons[i] for i, weight in row)
        values.extend((p, n, p + n, p - n))
    head = len(headline_weights)
    counts, sums = [], []
    for m in SCAN_MODULI:
        residues = [value % m for value in values]
        counts.append(sum([w for r, w in zip(residues[:head], headline_weights) if r == 0]))
        sums.append(sum([w * (r if r + r <= m else m - r) for r, w in zip(residues, weights)]))
    return counts, sums


def run_modulus_scan(profiles, fixed_index, compiled, model, trials, seed):
    """Rows of modulus_scan_sensitivity.csv for one null model.

    Pass 1 builds, for every modulus, the distribution of S2(m) and D(m)
    over the standard code and the random codes. Pass 2 draws the same
    random codes again and compares each code's best tail in every family
    with the best tail of the standard code.
    """
    layout = scan_layout(compiled)
    original_p = [p for p, _ in profiles]
    original_n = [n for _, n in profiles]
    observed_counts, observed_sums = scan_scores(original_p, original_n, layout)
    j37 = SCAN_MODULI.index(37)
    if (observed_counts[j37], observed_sums[j37]) != (13, 636):
        raise AssertionError("Unexpected reference scan scores at the modulus 37")
    count_hist = [[0] * 37 for _ in SCAN_MODULI]
    sum_hist = [[0] * (66 * m + 1) for m in SCAN_MODULI]
    for hist, value in zip(count_hist, observed_counts):
        hist[value] += 1
    for hist, value in zip(sum_hist, observed_sums):
        hist[value] += 1
    step = max(1, trials // 10)
    rng = random.Random(seed)
    for trial in range(1, trials + 1):
        order = permutation(rng, model, fixed_index)
        counts, sums = scan_scores([original_p[i] for i in order],
                                   [original_n[i] for i in order], layout)
        for hist, value in zip(count_hist, counts):
            hist[value] += 1
        for hist, value in zip(sum_hist, sums):
            hist[value] += 1
        if trial % step == 0 or trial == trials:
            print(f"{model} modulus scan, pass 1: {trial:,}/{trials:,}", flush=True)
    # Tail counts among the M+1 codes: S2(m) >= c, or D(m) <= d.
    count_tail = []
    for hist in count_hist:
        tail, running = [0] * 37, 0
        for c in range(36, -1, -1):
            running += hist[c]
            tail[c] = running
        count_tail.append(tail)
    sum_tail = []
    for hist in sum_hist:
        tail, running = [], 0
        for frequency in hist:
            running += frequency
            tail.append(running)
        sum_tail.append(tail)
    observed_tails = {"S2": [t[v] for t, v in zip(count_tail, observed_counts)],
                      "S4sense": [t[v] for t, v in zip(sum_tail, observed_sums)]}
    families = [(name, [SCAN_MODULI.index(m) for m in moduli]) for name, moduli in SCAN_FAMILIES]
    best, hits = {}, {}
    for name, indices in families:
        for statistic in ("S2", "S4sense"):
            tails = observed_tails[statistic]
            best[(name, statistic)] = min(indices, key=lambda j: (tails[j], SCAN_MODULI[j]))
            hits[(name, statistic)] = 0
    rng = random.Random(seed)
    for trial in range(1, trials + 1):
        order = permutation(rng, model, fixed_index)
        counts, sums = scan_scores([original_p[i] for i in order],
                                   [original_n[i] for i in order], layout)
        tails = {"S2": [t[v] for t, v in zip(count_tail, counts)],
                 "S4sense": [t[v] for t, v in zip(sum_tail, sums)]}
        for name, indices in families:
            for statistic in ("S2", "S4sense"):
                own = tails[statistic]
                threshold = observed_tails[statistic][best[(name, statistic)]]
                if min([own[j] for j in indices]) <= threshold:
                    hits[(name, statistic)] += 1
        if trial % step == 0 or trial == trials:
            print(f"{model} modulus scan, pass 2: {trial:,}/{trials:,}", flush=True)
    rows = []
    for name, indices in families:
        for statistic in ("S2", "S4sense"):
            j = best[(name, statistic)]
            tails = observed_tails[statistic]
            if statistic == "S2":
                observed_37, observed_best = observed_counts[j37], observed_counts[j]
            else:
                observed_37, observed_best = observed_sums[j37] / 132, observed_sums[j] / 132
            b = hits[(name, statistic)]
            # Approximate: the threshold is estimated from the same codes.
            lower, upper = wilson_interval(b, trials)
            rows.append(dict(zip(SCAN_FIELDS, (
                model, statistic, name, len(indices), ">=" if statistic == "S2" else "<=",
                observed_37, tails[j37] - 1, tails[j37] / (trials + 1), SCAN_MODULI[j],
                observed_best, tails[j] - 1, tails[j] / (trials + 1), b, (b + 1) / (trials + 1),
                lower, upper, trials, seed))))
    return rows


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, default=here)
    parser.add_argument("--output", type=Path,
                        help="path for the mc_sensitivity.csv table")
    parser.add_argument("--weights-output", type=Path,
                        help="path for the group_weight_sensitivity.csv table")
    parser.add_argument("--modulus-output", type=Path,
                        help="path for the modulus_scan_sensitivity.csv table")
    parser.add_argument("--trials", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    if args.trials < 2:
        parser.error("--trials must be at least 2")
    named = [p for p in (args.output, args.weights_output, args.modulus_output) if p is not None]
    # Only the full default run may write the published tables next to the script.
    unusual = (args.trials != parser.get_default("trials")
               or args.seed != parser.get_default("seed")
               or os.path.normcase(str(args.data_dir.resolve())) != os.path.normcase(str(here)))
    if not named and unusual:
        parser.error("a run with its own --data-dir, --trials or --seed must name its tables "
                     "with --output, --weights-output or --modulus-output")
    if not named:
        args.output = here / "mc_sensitivity.csv"
        args.weights_output = here / "group_weight_sensitivity.csv"
        args.modulus_output = here / "modulus_scan_sensitivity.csv"
    elif len({os.path.normcase(str(p.resolve())) for p in named}) != len(named):
        parser.error("--output, --weights-output and --modulus-output must name different files")
    _, profiles, fixed_index, compiled, selections = load_problem(args.data_dir)
    rows, weight_rows, scan_rows = [], [], []
    for model in MODELS:
        if args.output is not None or args.weights_output is not None:
            model_rows, model_weight_rows = run_model(profiles, fixed_index, compiled, selections,
                                                      model, args.trials, args.seed)
            rows.extend(model_rows)
            weight_rows.extend(model_weight_rows)
        if args.modulus_output is not None:
            scan_rows.extend(run_modulus_scan(profiles, fixed_index, compiled, model,
                                              args.trials, args.seed))
    if args.output is not None:
        write_table(args.output, FIELDS, rows)
    if args.weights_output is not None:
        write_table(args.weights_output, WEIGHT_FIELDS, weight_rows)
    if args.modulus_output is not None:
        write_table(args.modulus_output, SCAN_FIELDS, scan_rows)
    if rows:
        print("Model                 Statistic  Observed    Null mean    Tail       P_MC")
        for row in rows:
            print(f"{row['Null_Model']:21s} {row['Statistic']:9s} {row['Observed']:10.6f} "
                  f"{row['Null_Mean']:11.6f} {row['Tail_Count']:8d} {row['P_MC']:12.6g}")
    if args.output is not None:
        print(f"Wrote {args.output}")
    if weight_rows:
        print("Repeated groups counted once")
        print("Model                 Statistic  Rule               Representative  Groups"
              "  Observed    Null mean    Tail       P_MC")
        for row in weight_rows:
            print(f"{row['Null_Model']:21s} {row['Statistic']:9s} {row['Group_Rule']:18s} "
                  f"{row['Representative']:15s} {row['N_Groups']:6d} {row['Observed']:10.6f} "
                  f"{row['Null_Mean']:11.6f} {row['Tail_Count']:8d} {row['P_MC']:12.6g}")
    if args.weights_output is not None:
        print(f"Wrote {args.weights_output}")
    if scan_rows:
        print("Correction for the choice of modulus")
        print("Model                 Statistic  Moduli      Best  Observed     P_nominal"
              "    Tail   P_corrected")
        for row in scan_rows:
            print(f"{row['Null_Model']:21s} {row['Statistic']:9s} {row['Moduli']:11s} "
                  f"{row['Best_Modulus']:4d} {row['Observed_Best']:10.6f} "
                  f"{row['P_Nominal_Best']:11.6g} {row['Tail_Count']:7d} {row['P_Corrected']:12.6g}")
    if args.modulus_output is not None:
        print(f"Wrote {args.modulus_output}")


if __name__ == "__main__":
    main()
