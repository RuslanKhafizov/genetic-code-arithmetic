#!/usr/bin/env python3
"""Independent standard-library check of equal_size_permutations.csv.

Every permutation of the model is enumerated within its block size: the
amino acids of each size are permuted over all blocks of that size (9!, 5!
and 3! orders; isoleucine, tryptophan and methionine at ATG stay fixed).
Blocks are described by how their codons fall into the eight octet/third-
letter bins. The script records, for every order, which kind of block each
amino acid occupies and the resulting bin sums, and combines the sizes.
The number of equiprobable classes and permutations per class are derived
here, twice: by counting distinct block-kind assignments and from the
factorials of the numbers of identical blocks. All three integer columns of
the CSV are then checked exactly. Groups are rebuilt from codon rules; the
script does not read codon_groups.csv, does not import
equal_size_permutations.py and derives Key 1 by direct search. Exits with an
error on any mismatch. Standard library only (Python 3.8 or newer).
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import itertools
import math
from pathlib import Path

STOPS = {"TAA", "TAG", "TGA"}
SERVICE = STOPS | {"ATG"}
FIXED = "Methionine"
LETTER_SETS = ("ACGT", "GT", "AC", "CG", "AT", "AG", "CT", "A", "C", "G", "T")
SECTIONS = {"All": ("I", "II"), "I": ("I",), "II": ("II",)}
HEADLINE = [("All", s) for s in ("ACGT", "GT", "AC", "CG", "AT", "AG", "CT")]
HEADLINE += [("I", "ACGT"), ("II", "ACGT")]
TAILS = {"S1": "event", "S2": ">=", "S3": ">=", "S4sense": "<=",
         "S4pos": "<=", "S4a": "<=", "S4b": "<="}
BINS = [(section, letter) for section in ("I", "II") for letter in "ACGT"]


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def build(folder):
    lookup = {row["Amino_Acid"]: (int(row["Protons"]), int(row["Neutrons"]))
              for row in read_rows(folder / "amino_acids_nucleons.csv")}
    assignment = {}
    for row in read_rows(folder / "genetic_code_codons.csv"):
        for raw in row["Codons"].split(";"):
            codon = raw.strip()
            if codon in assignment:
                raise ValueError("Duplicate codon")
            assignment[codon] = row["Product"]
    codons = ["".join(chars) for chars in itertools.product("ACGT", repeat=3)]
    if len(lookup) != 20 or set(assignment) != set(codons):
        raise ValueError("Expected 20 profiles and 64 codons")
    if {c for c in codons if assignment[c] == "STOP"} != STOPS or assignment["ATG"] != FIXED:
        raise ValueError("Unexpected service codons")
    if sum(assignment[c] == FIXED for c in codons) != 1:
        raise ValueError("Methionine must be encoded by ATG alone")
    families = {c[:2] for c in codons}
    octet = {f for f in families if len({assignment[f + x] for x in "ACGT"}) == 1
             and assignment[f + "A"] != "STOP"}
    if len(octet) != 8:
        raise ValueError("Expected eight fourfold families")

    def bin_of(codon):
        return BINS.index(("I" if codon[:2] in octet else "II", codon[2]))

    blocks = {}
    for codon in codons:
        if assignment[codon] != "STOP":
            blocks.setdefault(assignment[codon], []).append(codon)
    patterns = {name: tuple(sorted(Counter(bin_of(c) for c in cs if c not in SERVICE).items()))
                for name, cs in blocks.items()}
    groups = []
    for section, bins_allowed in SECTIONS.items():
        for letters in LETTER_SETS:
            groups.append(((section, letters),
                           [i for i, (sec, letter) in enumerate(BINS)
                            if sec in bins_allowed and letter in letters],
                           {c for c in codons if ("I" if c[:2] in octet else "II") in bins_allowed
                            and c[2] in letters}))
    return lookup, blocks, patterns, groups


def size_classes(owners, patterns, lookup):
    """Enumerate every order of the owners on their own blocks.

    Returns {block-kind assignment: [bin-sum vector, number of orders]} and the
    number of orders per assignment predicted from identical blocks."""
    kinds = sorted(set(patterns[b] for b in owners))
    kind_of_block = [kinds.index(patterns[b]) for b in owners]
    position = {amino_acid: i for i, amino_acid in enumerate(owners)}
    classes = {}
    for order in itertools.permutations(owners):
        vector = [0] * 16
        key = [0] * len(owners)
        for block_index, amino_acid in enumerate(order):
            p, n = lookup[amino_acid]
            for b, k in patterns[owners[block_index]]:
                vector[2 * b] += k * p
                vector[2 * b + 1] += k * n
            key[position[amino_acid]] = kind_of_block[block_index]
        key, vector = tuple(key), tuple(vector)
        if key in classes:
            if classes[key][0] != vector:
                raise AssertionError("One block-kind assignment gave two different sums")
            classes[key][1] += 1
        else:
            classes[key] = [vector, 1]
    predicted = 1
    for count in Counter(kind_of_block).values():
        predicted *= math.factorial(count)
    return classes, predicted


def key1_by_search(pool, keto, amino, keto_stops, amino_stops, keto_atg, amino_atg, limit=400):
    """Smallest ATG value a >= 0 with an equal non-negative stop value s that balances
    Keto and Amino and makes the full-table sum divisible by 37."""
    for a in range(limit):
        for s in range(limit):
            if keto + keto_stops * s + keto_atg * a != amino + amino_stops * s + amino_atg * a:
                continue
            if (pool + 3 * s + a) % 37 == 0:
                return a, s
    raise AssertionError("No Key 1 solution in the search range")


def statistics(vector, groups, lookup):
    def quad(p, n):
        return (p, n, p + n, p - n)

    def dist(v):
        return min(v % 37, 37 - v % 37)

    sums = {}
    for name, bin_list, _ in groups:
        sums[name] = (sum(vector[2 * b] for b in bin_list), sum(vector[2 * b + 1] for b in bin_list))
    member = {name: codon_set for name, _, codon_set in groups}
    keto, amino, all_ = ("All", "GT"), ("All", "AC"), ("All", "ACGT")
    key = []
    for j in (0, 1):
        key.append(key1_by_search(sums[all_][j], sums[keto][j], sums[amino][j],
                                  len(member[keto] & STOPS), len(member[amino] & STOPS),
                                  int("ATG" in member[keto]), int("ATG" in member[amino])))
    met = lookup[FIXED]
    pool_d, key0_d, key1_d = [], [], []
    for name, (p, n) in sums.items():
        atg = int("ATG" in member[name])
        stops = len(member[name] & STOPS)
        pool_d += [dist(v) for v in quad(p, n)]
        key0_d += [dist(v) for v in quad(p + atg * met[0], n + atg * met[1])]
        key1_d += [dist(v) for v in quad(p + atg * key[0][0] + stops * key[0][1],
                                         n + atg * key[1][0] + stops * key[1][1])]

    def zeros(names):
        return sum(v % 37 == 0 for name in names for v in quad(*sums[name]))

    service_free = [name for name, _, codon_set in groups if not codon_set & SERVICE]
    positive = [d for d in pool_d if d]
    n_all_key1 = sums[all_][1] + 3 * key[1][1] + key[1][0]
    t_octet = sum(sums[("I", "ACGT")])
    return {
        "S1": int(sums[all_][1] % 37 == 0 and t_octet % 37 == 0),
        "S2": zeros(HEADLINE),
        "S3": zeros(service_free),
        "S4sense": Fraction(sum(pool_d), len(pool_d)),
        "S4pos": Fraction(sum(positive), len(positive)) if positive else Fraction(0),
        "S4a": Fraction(sum(key0_d), len(key0_d)),
        "S4b": Fraction(sum(key1_d), len(key1_d)),
    }, tuple(key), n_all_key1 == t_octet, len(service_free)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=here)
    parser.add_argument("--reference", type=Path, default=here / "equal_size_permutations.csv")
    args = parser.parse_args()
    lookup, blocks, patterns, groups = build(args.data_dir)

    by_size = {}
    for name in sorted(blocks):
        if name != FIXED:
            by_size.setdefault(len(blocks[name]), []).append(name)
    per_size, per_class, total = [], 1, 1
    for size in sorted(by_size):
        owners = by_size[size]
        classes, predicted = size_classes(owners, patterns, lookup)
        counts = {count for _, count in classes.values()}
        if counts != {predicted}:
            raise AssertionError(f"Unequal or unexpected class sizes for blocks of size {size}")
        if len(classes) * predicted != math.factorial(len(owners)):
            raise AssertionError(f"Classes do not cover all orders for blocks of size {size}")
        per_size.append([vector for vector, _ in classes.values()])
        per_class *= predicted
        total *= math.factorial(len(owners))
    class_vectors = [tuple(map(sum, zip(*parts))) for parts in itertools.product(*per_size)]
    n_classes = len(class_vectors)
    if n_classes * per_class != total:
        raise AssertionError("Classes do not partition the permutations")

    standard = [0] * 16
    for name, block_pattern in patterns.items():
        p, n = lookup[name]
        for b, k in block_pattern:
            standard[2 * b] += k * p
            standard[2 * b + 1] += k * n
    observed, observed_key, observed_equal, n_free = statistics(tuple(standard), groups, lookup)
    if observed_key != ((1, 37), (0, 37)) or not observed_equal or n_free != 17:
        raise AssertionError("Unexpected standard Key 1, Octet I equality or group count")
    if tuple(standard) not in class_vectors:
        raise AssertionError("The standard code is missing from the classes")

    tail = Counter()
    sums = Counter()
    for vector in class_vectors:
        values, key, equal, _ = statistics(vector, groups, lookup)
        if key != observed_key or not equal:
            raise AssertionError("Key 1 or the Octet I equality changed in a class")
        for name, direction in TAILS.items():
            value = values[name]
            sums[name] += value
            if direction == "event":
                hit = value == 1
            elif direction == ">=":
                hit = value >= observed[name]
            else:
                hit = value <= observed[name]
            tail[name] += hit

    rows = read_rows(args.reference)
    if [row["Statistic"] for row in rows] != list(TAILS):
        raise AssertionError("Reference must list S1, S2, S3, S4sense, S4pos, S4a, S4b in order")
    for row in rows:
        name = row["Statistic"]
        checks = [
            row["Null_Model"] == "equal_size_fixed_atg_met",
            row["Tail"] == TAILS[name],
            int(row["N_Classes"]) == n_classes,
            int(row["Permutations_Per_Class"]) == per_class,
            int(row["Tail_Classes"]) == tail[name],
            math.isclose(float(row["Observed"]), float(observed[name]), rel_tol=0, abs_tol=1e-12),
            math.isclose(float(row["Tail_Fraction"]), tail[name] / n_classes, rel_tol=1e-12),
            math.isclose(float(row["Null_Mean"]), float(sums[name] / n_classes), rel_tol=1e-12),
        ]
        if not all(checks):
            raise AssertionError(name + " disagrees with the reference: " + str(checks))
        print(f"{name}: {tail[name]} of {n_classes} classes = {tail[name] * per_class:,} of "
              f"{total:,} permutations; observed and mean agree")
    multiplicity = Counter(Counter(class_vectors).values())
    print(f"Classes: {n_classes} of {per_class:,} permutations each, derived here; "
          f"distinct 33-group pool profiles: {len(set(class_vectors))}; classes per profile: "
          + ", ".join(f"{k} -> {v}" for k, v in sorted(multiplicity.items())))
    print("Independent equal-size verification passed.")


if __name__ == "__main__":
    main()
