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

modulus_scan_sensitivity.csv is checked by a second implementation of the
scan: the quantities of all 33 groups are recomputed for every code,
repeated values are merged per code, distances use the balanced residue,
the primes come from a sieve, and the same rules choose the best modulus.
Before sampling, the table is checked exactly, including its tail counts at
37 against mc_sensitivity.csv; a row whose best modulus is 37 must repeat
the count and value at 37. After sampling, the observed values must agree
exactly and the best moduli must coincide; the nominal tails at 37 and at
the reference best modulus must agree within 5 standard errors, and the
corrected probabilities on a log scale with an error that includes the
uncertainty of the estimated best tail. --without-scan skips this part,
which takes about an hour per model; --modulus-output saves its audit table.
"""
import argparse
from collections import Counter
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


def scan_families():
    """Moduli of the three preset families; the primes come from a sieve."""
    composite = set()
    for k in range(2, 98):
        composite.update(range(k * k, 98, k))
    return {"all_2_200": list(range(2, 201)), "all_2_100": list(range(2, 101)),
            "prime_2_97": [k for k in range(2, 98) if k not in composite]}


def scan_spectrum(p, n, bins, groups):
    """{modulus: (S2 count, distance sum)} for the moduli 2..200.

    All 132 quantities are recomputed; equal values are merged per code.
    """
    bin_p = [sum(p[i] for i in members) for members in bins]
    bin_n = [sum(n[i] for i in members) for members in bins]
    everything, headline = Counter(), Counter()
    for members, is_headline in groups:
        gp = sum(bin_p[i] for i in members)
        gn = sum(bin_n[i] for i in members)
        for quantity in (gp + gn, gp, gn, gp - gn):
            everything[quantity] += 1
            if is_headline:
                headline[quantity] += 1
    every_items, head_items = list(everything.items()), list(headline.items())
    result = {}
    for m in range(2, 201):
        half = m // 2
        result[m] = (sum([c for q, c in head_items if q % m == 0]),
                     sum([c * abs((q + half) % m - half) for q, c in every_items]))
    return result


def simulate_scan(profiles, fixed, bins, groups, model, trials, seed):
    """Best moduli and corrected probabilities for one model (two passes)."""
    p0 = [p for p, _ in profiles]
    n0 = [n for _, n in profiles]
    observed = scan_spectrum(p0, n0, bins, groups)
    if observed[37] != (13, 636):
        raise AssertionError("Unexpected observed scan values at 37")
    moduli = range(2, 201)
    frequency = {m: (Counter(), Counter()) for m in moduli}
    for m in moduli:
        frequency[m][0][observed[m][0]] += 1
        frequency[m][1][observed[m][1]] += 1
    rng = random.Random(seed)
    step = max(1, trials // 10)
    for trial in range(1, trials + 1):
        order = sample_assignment(rng, model, fixed)
        values = scan_spectrum([p0[i] for i in order], [n0[i] for i in order], bins, groups)
        for m in moduli:
            frequency[m][0][values[m][0]] += 1
            frequency[m][1][values[m][1]] += 1
        if trial % step == 0 or trial == trials:
            print(f"Verify {model} scan, pass 1: {trial:,}/{trials:,}", flush=True)
    # tail[m][k][x]: codes (of M+1) with S2 >= x (k = 0) or distance sum <= x (k = 1).
    tail = {}
    for m in moduli:
        counts = frequency[m][0]
        upper = list(itertools.accumulate(counts.get(x, 0) for x in range(36, -1, -1)))[::-1]
        sums = frequency[m][1]
        lower = list(itertools.accumulate(sums.get(x, 0) for x in range(max(sums) + 1)))
        tail[m] = (upper, lower)

    def tail_of(m, k, value):
        table = tail[m][k]
        if k == 1 and value >= len(table):
            return table[-1]
        return table[value]

    families = scan_families()
    best, threshold = {}, {}
    for name, members in families.items():
        for k, statistic in enumerate(("S2", "S4sense")):
            choice = min(members, key=lambda m: (tail_of(m, k, observed[m][k]), m))
            best[(name, statistic)] = choice
            threshold[(name, statistic)] = tail_of(choice, k, observed[choice][k])
    hits = Counter()
    rng = random.Random(seed)
    for trial in range(1, trials + 1):
        order = sample_assignment(rng, model, fixed)
        values = scan_spectrum([p0[i] for i in order], [n0[i] for i in order], bins, groups)
        for name, members in families.items():
            for k, statistic in enumerate(("S2", "S4sense")):
                own_best = min(tail_of(m, k, values[m][k]) for m in members)
                hits[(name, statistic)] += own_best <= threshold[(name, statistic)]
        if trial % step == 0 or trial == trials:
            print(f"Verify {model} scan, pass 2: {trial:,}/{trials:,}", flush=True)
    results = []
    for name, members in families.items():
        for k, statistic in enumerate(("S2", "S4sense")):
            choice = best[(name, statistic)]
            scale = 1 if k == 0 else Fraction(1, 132)
            b = hits[(name, statistic)]
            results.append({
                "Statistic": statistic, "Moduli": name, "N_Moduli": len(members),
                "Observed_37": float(observed[37][k] * scale),
                "Tail_Count_37": tail_of(37, k, observed[37][k]) - 1,
                "Best_Modulus": choice, "Observed_Best": float(observed[choice][k] * scale),
                "Best_Tail_Count": threshold[(name, statistic)] - 1,
                "Tail_Count": b, "P_Corrected": (b + 1) / (trials + 1)})
    # Tail counts of the standard code at every modulus (the code itself included).
    standard_tails = {(k, m): tail_of(m, k, observed[m][k]) for m in moduli for k in (0, 1)}
    return results, observed, standard_tails


def check_scan_reference(scan_rows, main_rows):
    """Exact checks of modulus_scan_sensitivity.csv that need no sampling."""
    families = scan_families()
    for field in ("Seed", "N_Trials"):
        if len({int(r[field]) for r in scan_rows + main_rows}) != 1:
            raise ValueError("The scan table must share " + field + " with mc_sensitivity.csv")
    for r in scan_rows:
        label = "/".join((r["Null_Model"], r["Statistic"], r["Moduli"]))
        trials = int(r["N_Trials"])
        counts = [int(r[f]) for f in ("Tail_Count_37", "Best_Tail_Count", "Tail_Count")]
        if not all(0 <= c <= trials for c in counts):
            raise ValueError("Counts outside 0..N_Trials: " + label)
        tail_37, best_tail, hits = counts
        for field, count in (("P_Nominal_37", tail_37), ("P_Nominal_Best", best_tail),
                             ("P_Corrected", hits)):
            if not math.isclose(float(r[field]), (count + 1) / (trials + 1), rel_tol=1e-12):
                raise ValueError(field + " does not match its count: " + label)
        low, high = wilson_bounds(hits, trials)
        if not (math.isclose(float(r["CI_Low"]), low, rel_tol=1e-9, abs_tol=1e-15)
                and math.isclose(float(r["CI_High"]), high, rel_tol=1e-9, abs_tol=1e-15)):
            raise ValueError("Wilson interval does not match Tail_Count and N_Trials: " + label)
        if r["Moduli"] not in families or int(r["N_Moduli"]) != len(families[r["Moduli"]]):
            raise ValueError("Unknown family or wrong number of moduli: " + label)
        if int(r["Best_Modulus"]) not in families[r["Moduli"]]:
            raise ValueError("Best modulus outside its family: " + label)
        if r["Tail"] != (">=" if r["Statistic"] == "S2" else "<="):
            raise ValueError("Wrong tail direction: " + label)
        # 37 belongs to every family, and every code at least as extreme as the
        # standard code at its best modulus has a best tail no larger than it.
        if not best_tail <= min(tail_37, hits):
            raise ValueError("Best tail inconsistent with the tail at 37 or the corrected count: "
                             + label)
        # If the best modulus is 37, its counts and values are those at 37.
        if int(r["Best_Modulus"]) == 37 and (
                best_tail != tail_37
                or not math.isclose(float(r["Observed_Best"]), float(r["Observed_37"]),
                                    rel_tol=0, abs_tol=1e-12)):
            raise ValueError("Best modulus 37 with counts or values unequal to those at 37: "
                             + label)
    main = {(r["Null_Model"], r["Statistic"]): r for r in main_rows}
    for model in MODELS:
        for statistic in ("S2", "S4sense"):
            rows = [r for r in scan_rows if (r["Null_Model"], r["Statistic"]) == (model, statistic)]
            for field in ("Observed_37", "Tail_Count_37"):
                if len({r[field] for r in rows}) != 1:
                    raise ValueError("Unequal " + field + " for " + model + "/" + statistic)
            if int(rows[0]["Tail_Count_37"]) != int(main[(model, statistic)]["Tail_Count"]):
                raise ValueError("Tail count at 37 differs from mc_sensitivity.csv: "
                                 + model + "/" + statistic)
            if not math.isclose(float(rows[0]["Observed_37"]),
                                float(main[(model, statistic)]["Observed"]), rel_tol=0, abs_tol=1e-12):
                raise ValueError("Observed value at 37 differs from mc_sensitivity.csv: "
                                 + model + "/" + statistic)


def compare_scan(result, spectrum, standard_tails, ref, trials, label, failures):
    """Comparison of one verification row of the scan with its reference row."""
    k = 0 if result["Statistic"] == "S2" else 1
    scale = 1 if k == 0 else Fraction(1, 132)
    if not math.isclose(result["Observed_37"], float(ref["Observed_37"]), rel_tol=0, abs_tol=1e-12):
        raise AssertionError("Observed value at 37 mismatch: " + label)
    reference_best = int(ref["Best_Modulus"])
    at_reference_best = float(spectrum[reference_best][k] * scale)
    if not math.isclose(at_reference_best, float(ref["Observed_Best"]), rel_tol=0, abs_tol=1e-12):
        raise AssertionError("Observed value at the reference best modulus mismatch: " + label)
    same_best = result["Best_Modulus"] == reference_best
    nref = int(ref["N_Trials"])
    # Nominal tail at 37: binomial error of both runs.
    p_ref = (int(ref["Tail_Count_37"]) + 1) / (nref + 1)
    p_ver = (result["Tail_Count_37"] + 1) / (trials + 1)
    z_37 = standard_errors_apart(p_ref, p_ver, math.sqrt(p_ref * (1 - p_ref) / nref
                                                         + p_ver * (1 - p_ver) / trials))
    # Nominal tail at the reference best modulus, estimated here independently.
    b_ref = (int(ref["Best_Tail_Count"]) + 1) / (nref + 1)
    b_ver = standard_tails[(k, reference_best)] / (trials + 1)
    z_best = standard_errors_apart(b_ref, b_ver, math.sqrt(b_ref * (1 - b_ref) / nref
                                                           + b_ver * (1 - b_ver) / trials))
    # Corrected probability on a log scale. Its relative error comes from the
    # count itself and from the estimated best tail of the standard code,
    # which sets the threshold: about 1/count + 1/(best tail) for each run.
    variance = (1 / (int(ref["Tail_Count"]) + 1) + 1 / (int(ref["Best_Tail_Count"]) + 1)
                + 1 / (result["Tail_Count"] + 1) + 1 / (result["Best_Tail_Count"] + 1))
    z_corrected = abs(math.log(float(ref["P_Corrected"])) - math.log(result["P_Corrected"])) / math.sqrt(variance)
    passed = same_best and z_37 <= 5 and z_best <= 5 and z_corrected <= 5
    if not passed:
        failures.append(label)
    print(f"{label}: best {result['Best_Modulus']} (reference {reference_best}), "
          f"tail at 37 {z_37:.3f} SE, tail at best {z_best:.3f} SE, "
          f"corrected {z_corrected:.3f} log-SE; passed={passed}", flush=True)
    return {"Reference_Best_Modulus": reference_best, "Same_Best_Modulus": same_best,
            "Reference_P_Corrected": float(ref["P_Corrected"]),
            "Tail_37_SE_Difference": z_37, "Tail_Best_SE_Difference": z_best,
            "Corrected_Log_SE_Difference": z_corrected, "Passed": passed}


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
    parser.add_argument("--modulus-reference", type=Path,
                        default=here / "modulus_scan_sensitivity.csv")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--weights-output", type=Path)
    parser.add_argument("--modulus-output", type=Path)
    parser.add_argument("--without-scan", action="store_true",
                        help="skip the check of modulus_scan_sensitivity.csv")
    parser.add_argument("--trials", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=12345)
    args = parser.parse_args()
    if args.trials < 2:
        parser.error("--trials must be at least 2")
    if args.without_scan and args.modulus_output is not None:
        parser.error("--modulus-output needs the scan check; drop --without-scan")
    # Reports must not replace each other or any reference table.
    reports = [os.path.normcase(str(p.resolve()))
               for p in (args.output, args.weights_output, args.modulus_output) if p is not None]
    references = {os.path.normcase(str(p.resolve()))
                  for p in (args.reference, args.weights_reference, args.modulus_reference)}
    if len(set(reports)) != len(reports):
        parser.error("--output, --weights-output and --modulus-output must name different files")
    if set(reports) & references:
        parser.error("a report path must differ from every reference table")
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
    scan_reference_rows, scan_reference = [], {}
    if not args.without_scan:
        scan_reference_rows = read_rows(args.modulus_reference)
        scan_reference = {(r["Null_Model"], r["Statistic"], r["Moduli"]): r
                          for r in scan_reference_rows}
        scan_expected = set(itertools.product(MODELS, ("S2", "S4sense"), scan_families()))
        if len(scan_reference_rows) != len(scan_expected) or set(scan_reference) != scan_expected:
            raise ValueError("Modulus reference must contain all twelve model/statistic/family rows")
    all_reference_rows = reference_rows + weight_reference_rows + scan_reference_rows
    if any(int(r["N_Trials"]) < 2 for r in all_reference_rows):
        raise ValueError("Invalid reference trial count")
    if any(int(r["Seed"]) == args.seed for r in all_reference_rows):
        parser.error("Use a verification seed different from the reference seed")
    check_reference_consistency(reference_rows, weight_reference_rows)
    if not args.without_scan:
        check_scan_reference(scan_reference_rows, reference_rows)
    _, profiles, fixed, bins, groups = build_problem(args.data_dir)
    selections = weight_selections(bins, groups)
    standard_p = [p for p, _ in profiles]
    standard_n = [n for _, n in profiles]
    observed_positive = evaluate(group_distances(standard_p, standard_n, bins, groups), groups)[2]
    output, weight_output, scan_output, failures = [], [], [], []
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
        if not args.without_scan:
            scan_results, spectrum, standard_tails = simulate_scan(profiles, fixed, bins, groups,
                                                                   model, args.trials, args.seed)
            for result in scan_results:
                key = (model, result["Statistic"], result["Moduli"])
                label = "/".join(key)
                check = compare_scan(result, spectrum, standard_tails, scan_reference[key],
                                     args.trials, label, failures)
                scan_output.append({"Null_Model": model, **result, "N_Trials": args.trials,
                                    "Seed": args.seed, **check})
    if args.output:
        write_table(args.output, output)
    if args.weights_output:
        write_table(args.weights_output, weight_output)
    if args.modulus_output:
        write_table(args.modulus_output, scan_output)
    if failures:
        raise AssertionError("Independent checks failed: " + ", ".join(failures))
    print("Independent sensitivity verification passed.")


if __name__ == "__main__":
    main()
