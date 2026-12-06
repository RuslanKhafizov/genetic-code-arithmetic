#!/usr/bin/env python3
"""Exact post hoc check: permutations among synonymous blocks of equal size.

Methionine stays at ATG. Every other amino acid is permuted only among the
standard synonymous blocks with the same number of codons, so isoleucine
(three codons) and tryptophan (one codon) keep their blocks. Blocks of one
size whose codons fall into the same groups are interchangeable, so the
permutations form equiprobable classes with identical group sums. Each class
is evaluated once for the seven summaries of mc_significance.py and
mc_sensitivity.py, and exact tail fractions over the classes are written.
No random numbers are used. Standard library only (Python 3.8 or newer).
"""
import argparse
import csv
from fractions import Fraction
import itertools
import math
from pathlib import Path

MODULUS = 37
STOPS = {"TAA", "TAG", "TGA"}
SERVICE = STOPS | {"ATG"}
FIXED = "Methionine"
MODEL = "equal_size_fixed_atg_met"
HEADLINES = (
    "ALL: {C, G, A, T}", "Keto: {G, T}", "Amino: {A, C}",
    "Strong: {C, G}", "Weak: {A, T}", "Purine: {A, G}",
    "Pyrimidine: {C, T}", "Octet I: {C, G, A, T}", "Octet II: {C, G, A, T}",
)
TAILS = (("S1", "event"), ("S2", ">="), ("S3", ">="), ("S4sense", "<="),
         ("S4pos", "<="), ("S4a", "<="), ("S4b", "<="))
FIELDS = ("Null_Model", "Statistic", "Tail", "Observed", "Null_Mean",
          "Tail_Classes", "N_Classes", "Tail_Fraction", "Permutations_Per_Class")
# Standard-code values of mc_significance.csv and mc_sensitivity.csv.
EXPECTED = {"S1": 1, "S2": 13, "S3": 14, "S4sense": Fraction(636, 132),
            "S4pos": Fraction(636, 104), "S4a": Fraction(734, 132),
            "S4b": Fraction(612, 132)}
EXPECTED_KEY1 = (1, 37, 0, 37)  # proton start, proton stop, neutron start, neutron stop


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def load_problem(data_dir):
    profiles = {row["Amino_Acid"]: (int(row["Protons"]), int(row["Neutrons"]))
                for row in read_csv(data_dir / "amino_acids_nucleons.csv")}
    if len(profiles) != 20:
        raise ValueError("Expected 20 distinct amino acids")
    product = {}
    for row in read_csv(data_dir / "genetic_code_codons.csv"):
        for codon in row["Codons"].split(";"):
            codon = codon.strip()
            if codon in product:
                raise ValueError("Duplicate codon: " + codon)
            product[codon] = row["Product"]
    codons = {a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    if set(product) != codons:
        raise ValueError("Expected exactly the 64 DNA codons")
    if {c for c, name in product.items() if name == "STOP"} != STOPS:
        raise ValueError("Unexpected stop codons")
    if sorted(c for c, name in product.items() if name == FIXED) != ["ATG"]:
        raise ValueError("Methionine must be encoded by ATG alone")
    if set(product.values()) - {"STOP"} != set(profiles):
        raise ValueError("Codon products and amino-acid profiles disagree")

    group_rows = read_csv(data_dir / "codon_groups.csv")
    if len(group_rows) != 33:
        raise ValueError("Expected 33 groups")
    names, members = [], []
    for row in group_rows:
        listed = [c.strip() for c in row["Codon_List"].split(";")]
        if len(listed) != len(set(listed)) or not set(listed) <= codons:
            raise ValueError("Invalid codon list in " + row["Group_Name"])
        names.append(row["Group_Name"])
        members.append(frozenset(listed))
    headline = []
    for name in HEADLINES:
        found = [i for i, group_name in enumerate(names) if group_name == name]
        if len(found) != 1:
            raise ValueError("Expected one group named " + name)
        headline.append(found[0])
    service_free = [i for i, group in enumerate(members) if not group & SERVICE]
    if len(service_free) != 17:
        raise ValueError("Expected 17 service-free groups")
    all_i, keto_i, amino_i = headline[0], headline[1], headline[2]
    if (members[all_i] & SERVICE != SERVICE or members[keto_i] & SERVICE != {"TAG", "ATG"}
            or members[amino_i] & SERVICE != {"TAA", "TGA"}):
        raise ValueError("Unexpected placement of service codons in ALL, Keto or Amino")

    blocks = {}
    for codon in sorted(codons):
        if product[codon] != "STOP":
            blocks.setdefault(product[codon], []).append(codon)
    return profiles, blocks, members, headline, service_free


def signature(block_codons, members):
    """Number of the block's non-service codons in each of the 33 groups."""
    return tuple(sum(c in group and c not in SERVICE for c in block_codons) for group in members)


def splits(items, sizes):
    """All ways to divide items into consecutive subsets of the given sizes."""
    if not sizes:
        yield ()
        return
    for chosen in itertools.combinations(items, sizes[0]):
        rest = [item for item in items if item not in chosen]
        for tail in splits(rest, sizes[1:]):
            yield (chosen,) + tail


def enumerate_classes(blocks, members):
    """Return the classes as amino-acid -> signature maps, and permutations per class."""
    by_size = {}
    for name in sorted(blocks):
        if name != FIXED:
            by_size.setdefault(len(blocks[name]), []).append(name)
    options_by_size = []
    per_class = total = 1
    for size in sorted(by_size):
        owners = by_size[size]
        counts = {}
        for owner in owners:
            key = signature(blocks[owner], members)
            counts[key] = counts.get(key, 0) + 1
        types = sorted(counts.items())
        options = []
        for split in splits(owners, [count for _, count in types]):
            mapping = {}
            for (key, _), chosen in zip(types, split):
                for amino_acid in chosen:
                    mapping[amino_acid] = key
            options.append(mapping)
        options_by_size.append(options)
        for _, count in types:
            per_class *= math.factorial(count)
        total *= math.factorial(len(owners))
    classes = []
    for combination in itertools.product(*options_by_size):
        mapping = {}
        for part in combination:
            mapping.update(part)
        classes.append(mapping)
    if len(classes) * per_class != total:
        raise AssertionError("Classes do not partition the permutations evenly")
    return classes, per_class


def distance(value):
    residue = value % MODULUS
    return min(residue, MODULUS - residue)


def quads(sums):
    return [(p, n, p + n, p - n) for p, n in sums]


def key_pair(total, difference):
    """Minimal nonnegative (start, stop) pair for Key 1, as in mc_significance.py."""
    start = ((-total - 3 * difference) * pow(4, -1, MODULUS)) % MODULUS
    while start + difference < 0:
        start += MODULUS
    return start, start + difference


def summaries(mapping, profiles, members, headline, service_free):
    pool = []
    for g in range(len(members)):
        pool.append((sum(key[g] * profiles[a][0] for a, key in mapping.items()),
                     sum(key[g] * profiles[a][1] for a, key in mapping.items())))
    all_i, keto_i, amino_i, octet_i = headline[0], headline[1], headline[2], headline[7]
    values = quads(pool)
    distances = [distance(v) for quad in values for v in quad]
    positive = sum(d > 0 for d in distances)
    p_start, p_stop = key_pair(pool[all_i][0], pool[keto_i][0] - pool[amino_i][0])
    n_start, n_stop = key_pair(pool[all_i][1], pool[keto_i][1] - pool[amino_i][1])
    met_p, met_n = profiles[FIXED]
    key0, key1 = [], []
    for g, (p, n) in enumerate(pool):
        atg = int("ATG" in members[g])
        stops = len(members[g] & STOPS)
        key0.append((p + atg * met_p, n + atg * met_n))
        key1.append((p + atg * p_start + stops * p_stop, n + atg * n_start + stops * n_stop))
    result = {
        "S1": int(pool[all_i][1] % MODULUS == 0 and sum(pool[octet_i]) % MODULUS == 0),
        "S2": sum(v % MODULUS == 0 for g in headline for v in values[g]),
        "S3": sum(v % MODULUS == 0 for g in service_free for v in values[g]),
        "S4sense": Fraction(sum(distances), len(distances)),
        "S4pos": Fraction(sum(distances), positive) if positive else Fraction(0),
        "S4a": Fraction(sum(distance(v) for quad in quads(key0) for v in quad), len(distances)),
        "S4b": Fraction(sum(distance(v) for quad in quads(key1) for v in quad), len(distances)),
    }
    # The neutron equality of the article: N_1(All) = T(Octet I).
    octet_equal = key1[all_i][1] == sum(pool[octet_i])
    return result, (p_start, p_stop, n_start, n_stop), tuple(pool), octet_equal


def in_tail(tail, value, observed):
    if tail == "event":
        return value == 1
    if tail == ">=":
        return value >= observed
    return value <= observed


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=here)
    parser.add_argument("--output", type=Path, default=here / "equal_size_permutations.csv")
    args = parser.parse_args()

    profiles, blocks, members, headline, service_free = load_problem(args.data_dir)
    standard = {name: signature(codons, members) for name, codons in blocks.items() if name != FIXED}
    observed, observed_key, _, observed_equal = summaries(
        standard, profiles, members, headline, service_free)
    if observed_key != EXPECTED_KEY1:
        raise AssertionError("Unexpected standard Key 1: " + str(observed_key))
    if observed != EXPECTED or not observed_equal:
        raise AssertionError("Unexpected standard summaries: " + str(observed))

    classes, per_class = enumerate_classes(blocks, members)
    if sum(mapping == standard for mapping in classes) != 1:
        raise AssertionError("The standard code must form exactly one class")
    n_classes = len(classes)
    tail_classes = {name: 0 for name, _ in TAILS}
    sums = {name: Fraction(0) for name, _ in TAILS}
    profiles_seen, s2_counts = set(), {}
    for mapping in classes:
        values, key, pool, equal = summaries(mapping, profiles, members, headline, service_free)
        if key != EXPECTED_KEY1 or not equal:
            raise AssertionError("Key 1 or the Octet I equality changed in a class")
        profiles_seen.add(pool)
        s2_counts[values["S2"]] = s2_counts.get(values["S2"], 0) + 1
        for name, tail in TAILS:
            sums[name] += values[name]
            tail_classes[name] += in_tail(tail, values[name], observed[name])

    rows = []
    for name, tail in TAILS:
        value = observed[name]
        rows.append(dict(zip(FIELDS, (
            MODEL, name, tail, value if isinstance(value, int) else float(value),
            float(sums[name] / n_classes), tail_classes[name], n_classes,
            float(Fraction(tail_classes[name], n_classes)), per_class))))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Classes: {n_classes}; permutations per class: {per_class:,}; "
          f"distinct 33-group pool profiles: {len(profiles_seen)}")
    print("Key 1 and the equality N_1(All) = T(Octet I) hold in every class.")
    print("S2 over classes: " + ", ".join(f"{k} in {v}" for k, v in sorted(s2_counts.items())))
    print("Statistic  Observed   Null mean   Tail classes  Fraction")
    for row in rows:
        print(f"{row['Statistic']:9s} {float(row['Observed']):9.4f} {row['Null_Mean']:11.4f} "
              f"{row['Tail_Classes']:6d} / {row['N_Classes']:<5d} {row['Tail_Fraction']:.4f}")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
