# Arithmetic structure of the standard genetic code

This repository contains the preprint, datasets, figures, and
reproducibility code for the work on arithmetic structure of
nucleon quantities across codon groups of the standard genetic
code.

It provides:

1. The **preprint** in LaTeX source (`main.tex`,
   `references.bib`) and compiled PDF (`main.pdf`).

2. Four **figures** corresponding to on-screen panels of
   `visualization.html` and embedded in the preprint as Figures 1, 2, 3,
   and 4.

3. Five hand-curated **input datasets** describing the
   nucleon composition of the twenty canonical amino
   acids, the codon assignments of the standard genetic
   code, the codon assignments of all 27 NCBI translation
   tables (numbered 1–33, with gaps), the partitioning of
   codons into analytical groups, and the parametric keys
   used to handle start and stop codons.

4. The core analysis is reproduced by one self-contained
   Python script, `reproduce.py`, that consumes the five
   input datasets and generates eighteen computed
   datasets. The script uses only the Python standard
   library and produces deterministic, bit-for-bit
   identical output across runs. Seven further scripts —
   `controls.py`, `mc_significance.py`, `verify_mc.py`,
   `mc_sensitivity.py`, `verify_mc_sensitivity.py`,
   `equal_size_permutations.py`, and
   `verify_equal_size_permutations.py`
   — add supplementary specificity controls and a
   significance test (described in their own section
   below) and are not part of the core pipeline.

5. The eighteen **computed datasets** themselves,
   provided in the repository so that readers who do not
   wish to run the script can inspect the results
   directly.

6. An interactive **HTML visualization** of the genetic
   code table and its codon-group structure, used during
   the exploratory phase of the study. It is not required
   for reproducing any numerical result reported in the
   preprint.

7. A link to the **explainer page** for readers: a
   step-by-step account of the results and discussion of
   the preprint with an interactive code table. From release
   2.2.9 the page lives in a separate repository,
   [genetic-code-arithmetic-explainer](https://github.com/RuslanKhafizov/genetic-code-arithmetic-explainer),
   and is hosted at
   [ruslankhafizov.github.io/genetic-code-arithmetic-explainer](https://ruslankhafizov.github.io/genetic-code-arithmetic-explainer/).
   It is not required for reproducing any numerical result
   reported in the preprint.

8. Metadata files (`LICENSE`, `LICENSE-CODE`,
   `CITATION.cff`) supporting citation and reuse of the
   repository.

9. **Russian-language companion materials** under
   `russian/`: the Russian manuscript source (`main_ru.tex`),
   its compiled PDF (`main_ru.pdf`), and a
   Russian-language repository guide (`README_ru.md`).

## Citation

A machine-readable citation record is provided in `CITATION.cff`.

Separate records at Zenodo:

- **preprint** —
  [DOI:10.5281/zenodo.20751290](https://doi.org/10.5281/zenodo.20751290);
- **data and code** — the complete package supporting this work:
  [DOI:10.5281/zenodo.20360037](https://doi.org/10.5281/zenodo.20360037).

Online:

- **development repository** on GitHub —
  [github.com/RuslanKhafizov/genetic-code-arithmetic](https://github.com/RuslanKhafizov/genetic-code-arithmetic);
- **interactive visualizer** —
  [ruslankhafizov.github.io/genetic-code-arithmetic](https://ruslankhafizov.github.io/genetic-code-arithmetic);
- **step-by-step explainer of the preprint** —
  [ruslankhafizov.github.io/genetic-code-arithmetic-explainer](https://ruslankhafizov.github.io/genetic-code-arithmetic-explainer/).

## Repository contents

### Preprint source files

- `main.tex` — LaTeX source of the preprint.
- `references.bib` — BibTeX bibliography.
- `main.pdf` — compiled preprint.
- `russian/` — Russian-language companion materials:
  - `russian/main_ru.tex` — source of the Russian manuscript;
  - `russian/main_ru.pdf` — compiled Russian version of the
    manuscript;
  - `russian/README_ru.md` — Russian-language repository
    guide.
- `figures/` — figures embedded in the preprint:
  - `codon_table_key0.pdf` — the standard genetic code
    table with nucleon parameters of the encoded amino
    acids under Key 0. Octet I codons (eight four-fold
    degenerate families) are shaded purple; Octet II
    codons are shaded yellow. The codon table is displayed in the C, G, T, A ordering
    introduced by Rumer (1968) on chemical grounds — pyrimidines
    and purines alternate (C, T vs G, A), and within each pair
    the stronger hydrogen-bond partner precedes the weaker (C
    before T, G before A). As shown by Panov and Filatov (2024),
    this same ordering is one of four (out of 24 possible
    permutations of the four bases) in which Octet I and Octet II
    form connected regions on the codon matrix.
  - `pool60_structure.pdf` — nucleon sums (T, P, N, the
    difference Delta) over the 60-codon service-codon-excluded
    pool (POOL60). The three stop codons and the initiator ATG
    are excluded from the sums, so every quantity shown is
    parametrization-independent. On the Keto/Amino and
    Strong/Weak axes the neutron sums are multiples of 37,
    while the proton sums and the hydrogen counts Delta are
    multiples of 37 or one unit below a multiple; on the
    Purine/Pyrimidine axis neither P nor N is a multiple of
    37, but Delta takes the same two values, 295 = 8·37 − 1
    and 296 = 8·37.
  - `groups_key0.pdf` — graphical overview of nucleon
    parameters (T, P, N, Δ) for all codon groups under
    Key 0. Divisibility relations by 37, 111 and 999 are
    highlighted in color. Each marked value shows its divisor and quotient.
  - `groups_key1.pdf` — the same overview under the
    analytically derived parametrization (Key 1). Under
    this parametrization the nucleon parameters of the
    four chemical-axis 32-codon groups (Keto, Strong,
    Amino, Weak) coincide in T, P, N, and Δ.

Each figure reproduces an on-screen panel of `visualization.html` with
its default settings (the standard code, the order C, G, T, A, the Pos 3
tab): Figure 1 is the codon table under Key 0, and Figures 2–4 are the
group panel under POOL60, Key 0 and Key 1. Figure 4 and the
corresponding on-screen panel use the color of the digits to highlight
cases where two of the quantities T, P and N have the same value.
Figures 2 and 3 contain no such equalities. The legend below the group
panel appears only on screen.

### Input datasets

The five input datasets are curated by hand and constitute the
complete set of assumptions on which all computed results depend.

- `amino_acids_nucleons.csv` — integer nucleon composition
  (protons, neutrons, total nucleons, proton–neutron difference)
  of the twenty canonical amino acids.
- `genetic_code_codons.csv` — codon assignments of the standard
  genetic code (NCBI translation table 1).
- `ncbi_genetic_code_registry.csv` — codon assignments of all 27
  translation tables maintained by NCBI (numbered 1–33, with gaps),
  used for the comparative analysis across natural genetic code
  variants.
- `codon_groups.csv` — definitions of all 33 codon groups used
  in the study (the full code, the two octets, ten groups
  defined by the third-position nucleotide, and their twenty
  intersections with Octet I and Octet II), together with
  twin-group assignments.
- `key_parameters.csv` — parametric keys assigning nucleon values
  `(P, N)` to each of the four service codons. Keys 0 and 1 are
  the two keys analyzed in the preprint; Keys 2–9 are reference
  assignments from the exploratory stage and are not used to
  obtain the preprint's results.

### Computed datasets

All eighteen computed datasets are generated by `reproduce.py` from
the five input datasets above.

Datasets for the 60-codon service-codon-excluded pool (generated once
for the standard code):

- `pool60_nucleon-data.csv` — the four fundamental nucleon quantities
  for each of the 33 groups after removing ATG, TAA, TAG, and TGA.
- `pool60_divisibility-37.csv` — the same values expressed in the form
  `q*37+r`.
- `pool60_equalities.csv` — complete enumeration of the numerical
  equalities between group quantities at this level.
- `pool60_ratios.csv` — exact and decimal pairwise ratios of the four
  nucleon quantities.

In these files the four service codons are removed from every group,
not retained as zero-valued codons. Consequently, `Group_Size` records
the size of each group after exclusion.

Per-key datasets (generated for each of Key 0 and Key 1):

- `key{N}_nucleon-data.csv` — the four fundamental nucleon
  quantities for each of the 33 codon groups under key `{N}`.
- `key{N}_divisibility-37.csv` — the same values expressed in
  the form `q*37+r` to make divisibility by 37 immediately visible.
- `key{N}_equalities.csv` — complete enumeration of all numerical
  equalities between nucleon quantities across codon groups under
  key `{N}`, classified by `Match_Type` into `DIFF_PARAM`,
  `CROSS_PARAM` and `SAME_PARAM`.
- `key{N}_ratios.csv` — pairwise ratios of the four nucleon
  quantities for each codon group under key `{N}`, given in
  both exact fractional form and decimal approximation.

Key-independent datasets (generated once):

- `amino_acids_proton_differences.csv`
- `amino_acids_neutron_differences.csv`
- `amino_acids_nucleon_differences.csv`

These three files enumerate, for every pair of the twenty
canonical amino acids, the absolute difference of proton, neutron
and total nucleon counts respectively, grouped by the value of
the difference.

Comparative dataset across NCBI codes:

- `deficit_models_analysis.csv` — applies the same nucleon
  bookkeeping to all 27 NCBI translation tables (numbered
  1–33, with gaps) to support the comparative analysis
  between the standard code and its natural variants.
- `keto_amino_balance_models.csv` — reports the Keto/Amino
  partition of the service-excluded pool (third-position G/T
  vs A/C) in both neutron and proton sums, across all 27 NCBI
  translation tables (numbered 1–33, with gaps) and under
  both pool models.
- `service_codon_balance_comparison.csv` — for every NCBI
  translation table and both service-excluded pool models,
  the minimal Keto/Amino compensation carried by the service
  codons, computed twice: with the balance condition alone and
  with the additional requirement that the full P and N sums each be
  divisible by 37. Reports the resulting assignments, the totals
  they produce, and the difference between the two procedures.

### Reproducibility script

- `reproduce.py` — the Python script that generates all
  eighteen computed datasets from the five input datasets. See the
  dedicated section below for usage and details.

### Visualization

`visualization.html` is a single-page HTML application that provides an
interactive working environment for inspecting the genetic code
table and the arithmetic structure of its codon groups. It was
used during the exploratory phase of this study and is included
in the repository as a supplementary tool for readers who wish
to inspect the structure of the code interactively. It is not
required for reproducing any numerical result reported in the
preprint, and its CSV export functionality is independent of the
reproducibility pipeline (see "CSV export" below).

A hosted version of the visualizer is available at
[https://ruslankhafizov.github.io/genetic-code-arithmetic/](https://ruslankhafizov.github.io/genetic-code-arithmetic/)

The page requires no installation and performs all calculations
and CSV generation locally in the browser. Its interface libraries
(React and ReactDOM 18.2.0, Babel standalone 7.23.5, and Tailwind
CSS 3.4.17) are included in the file itself, so it also opens
without a network connection. Every control of the page can also
be used from the keyboard. The application does not upload
selected codons or calculated results.

#### Main features

- **Translation table selector.** Switching between all 27 NCBI
  translation tables (numbered 1–33, with gaps) and two variants of
  the standard code. The variants differ only in how the nucleons of
  proline, and in one of them glycine, are divided between the
  backbone and the side chain; the quantities $T$, $P$ and $N$ are the
  same in all three representations of the standard code. The
  selector opens on the standard code by default.

- **Codon pool toggle.** A switch between the full 64-codon
  table ("ALL CODE") and the service-excluded pool. For the
  standard code, the button is labelled "POOL60": ATG, TAA,
  TAG, and TGA are excluded. For alternative tables, the
  "SERVICE-EXCLUDED POOL" button shows the number of remaining
  positions; ATG and the selected table's stop codons are excluded
  according to the pool model. Excluded positions are visually
  muted and removed from calculations, predefined groups, and
  CSV exports. These pool sums do not depend on service-codon
  key parameters.

  Tables with context-dependent stop codons offer two models:
  Model 1 excludes all declared stop codons; Model 2 restores
  contextual positions with their amino acid assignments and
  excludes only unconditional stop codons alongside ATG. This
  choice applies only to the pool; it changes neither the
  assignments under "ALL CODE" nor the STOP list in the key
  editor. Under "ALL CODE", all 64 positions are counted, with
  ATG and actual STOP contributions set by the active key.
  The excluded positions are listed below the toggle.

  The export filename identifies the pool mode: `pool60_*` for
  the standard pool, `sepool_*` for alternative-code pools; under
  "ALL CODE", the prefix follows the active key (for example,
  `key0_*` or `key1_*`). `Code_Section` identifies the group section.

- **Parametric keys.** Quick switching between the naive
  reading (Key 0), the symmetrization (Key 1), and
  additional reference keys defined in `key_parameters.csv`.
  Custom keys can be constructed by manually editing the
  nucleon contributions assigned to ATG and the actual STOPs
  of the active table. Stop codons can receive one shared
  assignment or individual values; the individual list depends
  on the selected table.

- **Amino acid editor.** A modal editor that allows the nucleon
  composition (protons, neutrons, side-chain mass, backbone
  mass) of any of the twenty canonical amino acids to be
  modified, for sensitivity analysis or hypothetical
  configurations.

- **Interactive codon matrix.** The 64 codons are displayed as
  a 4×4 matrix of 16 codon families of four codons each, with per-codon nucleon
  values rendered live. Arbitrary subsets of codons can be
  selected by clicking, allowing custom codon groups to be
  constructed and analyzed without writing any code.

- **Live calculator and advanced analysis.** For any selected
  group of codons, the calculator computes the four nucleon
  quantities $P$, $N$, $T$ and $\Delta$, checks divisibility by
  37, 111 and 999, displays all pairwise ratios of these
  quantities in both exact-fraction and decimal form, and
  presents the values in the form $q \cdot 37 + r$ for direct
  visual inspection of divisibility. An expandable "Advanced
  Analysis" section breaks the $\Delta$ down per 8-codon block
  and reports the structural deltas between adjacent codon
  subsets.

- **Cross-set equality finder.** As the selection changes, the
  calculator scans all predefined codon groups in the
  demonstration panel (see below) and reports, in real time,
  equalities between the quantities of the user-selected group
  and those of the predefined groups. Different quantities among
  $T$, $P$, $N$ and $\Delta$ are compared, for example $T$ of the
  selection and $P$ of a group; the same quantity of different
  groups is not compared. A set of codons that stands on several
  tabs (for example, Octet I on Pos 1, Pos 2 and Pos 3) is listed
  once, with its group number and tabs. A
  scope toggle restricts the search either to the active
  demonstration tab or to the full set of predefined groups.

- **Demonstration panel.** A collection of preset codon groups
  organized into positional tabs (Pos 3, Pos 2, Pos 1), each
  representing the structural partition based on the chemical
  type of the nucleotide at the corresponding codon position.
  The Pos 3 tab corresponds to the codon-group partitioning
  used in this study, including the groups defined by the
  third nucleotide and the Octet I / Octet II partition.
  Additional experimental groupings (Quartets, Combinatorial)
  are reached through a dropdown; some of these were introduced
  in earlier work on genetic code symmetries (Shcherbak and
  Makukov 2013, Panov and Filatov 2024) and others examined
  during the preparation of the present work, and the Quartets
  finer subdivisions are not discussed in the preprint. Each
  preset button displays the nucleon quantities of the
  corresponding group and updates as the parametric keys, amino
  acid values, or codon pool toggle are changed. When a group has
  literature references, they appear under the calculation once
  the group is selected and link to the original publications
  via DOI.

- **Symmetry highlighting.** Three predefined nucleotide
  permutations can be applied to highlight related codons on
  the matrix: the Rumer transformation $R = (T \leftrightarrow
  G, C \leftrightarrow A)$, the transition $(T \leftrightarrow
  C, A \leftrightarrow G)$, and the transversion
  $(T \leftrightarrow A, G \leftrightarrow C)$. The Rumer
  transformation discussed in the preprint can be visually
  verified through this feature. Independently of the selected preset, hovering over any codon
  block in the matrix outlines that block together with its image
  under the currently active transformation, allowing the action
  of each permutation to be inspected interactively.

- **Alternative representations of the code table.** The order
  of nucleotides on the matrix axes can be reordered, generating
  alternative visual representations of the genetic code table.
  All 24 orderings are accessible through this feature.

- **Numeral system toggle.** Numerical values can be displayed
  in standard decimal notation or in base 37, where the digits
  10–35 are written as A–Z and the digit 36 as @. In base 37, a
  number is divisible by 37 if and only if its representation
  ends in zero, allowing divisibility by 37 to be checked
  visually for any displayed value without arithmetic. Higher
  divisibilities (such as multiples of 111 or 999) are not
  distinguished by additional trailing zeros and remain
  indicated by the divisibility badges shown next to each value.

- **Decomposition into the Shcherbak–Makukov form.** For
  nucleon sums that are multiples of 37, the calculator shows,
  in the row "SM", the notation proposed by Shcherbak and
  Makukov (2013): the value is written as $999n + a$, where $a$
  is the remainder after division by 999, next to the quotient
  $a/37$ and the digit sum of $a$.

#### CSV export

For the active demonstration tab the page offers four independent
CSV exports: **Nucleons** (the quantities P, N, T and Δ for each
group), **Divisibility** (the same quantities with their
divisibility-by-37 analysis), **Ratios** (the pairwise ratios of
the four quantities), and **Equalities** (equalities between the
predefined groups within the TAB or ALL search scope; a manual codon
selection does not affect this export). A separate **export
scope** toggle controls the column set: "STRICT" exports only the
invariant quantities (T, P, N, Δ), while "FULL" additionally
exports the side-chain and backbone mass components.

In the canonical configuration — the standard code, the Pos 3
tab, STRICT scope, decimal notation, no manual codon selection,
unmodified amino-acid values, and TAB equality scope — the page
uses the same short filenames as the reproducibility pipeline:
`pool60_*`, `key0_*`, or `key1_*`. The four canonical POOL60
exports have been verified to be bit-for-bit identical to the
corresponding files generated by `reproduce.py`.

Alternative-code pool exports use the `sepool` prefix followed by
the code name. Context-dependent tables additionally include
`model1` or `model2`. For example:
`sepool_vertebrate-mitochondrial_nucleon-data.csv`.
Further qualifiers reflect the other export settings.

Any noncanonical state receives a qualified, self-describing
filename indicating the relevant code, tab, equality scope,
column scope, numeral system, manual selection, or amino-acid
modification. The exported content always reflects the active
tab, codon-pool toggle, export scope, and any manual edits of
values; under ALL CODE it also reflects the active key. A manual
codon selection adds a first row "Custom" to the Nucleons,
Divisibility and Ratios exports and does not affect Equalities.
`Code_Section` records the group section (for example,
"All code", "Octet I", or "Octet II") or the experimental tab;
the filename records the pool mode. An Equalities export with the
ALL search scope additionally includes `Source_Tab` and
`Target_Tab` so that group IDs reused across tabs remain
unambiguous.

For archival reproduction of the complete set of eighteen
computed datasets, `reproduce.py` remains the normative pipeline:
it reads the five published input datasets, validates their
structure, and writes all outputs deterministically in one run.
The visualization export additionally supports exploratory and
custom configurations that are intentionally outside that core
pipeline.

### Explainer page

The step-by-step explainer of the preprint for readers is a
separate page that is not part of the article and is updated
independently of its releases. Up to release 2.2.8 it was
distributed in this repository as `explainer.html`; from
release 2.2.9 it lives in a separate repository,
[genetic-code-arithmetic-explainer](https://github.com/RuslanKhafizov/genetic-code-arithmetic-explainer),
which also describes how it works.

The page is hosted at
[https://ruslankhafizov.github.io/genetic-code-arithmetic-explainer/](https://ruslankhafizov.github.io/genetic-code-arithmetic-explainer/);
`?lang=ru` in the address opens the Russian version.

The page is not part of the reproducibility pipeline and is
not a source of published numbers: the scripts and CSV files
of this repository remain the authoritative definitions of
the results.

### Supplementary controls

The script `controls.py` writes four files: results of three specificity
controls — codon position, choice of modulus, and molecular representation —
and a cross-table comparison of Keto/Amino differences. The latter describes
a post hoc observation. The script uses the Python standard library and
exact arithmetic without randomization. It reads the same five input files
as `reproduce.py` but is separate from its 18-output pipeline.
Details and run commands are given below.

- `controls.py` — the three controls and cross-table comparison.
- `position_axis_analysis.csv` — the three chemical axes at each codon
  position for the service-excluded pool, Key 0, and Key 1. The machine value
  `sense` specifically excludes ATG and the three stop codons. In this pool,
  eleven group quantities are divisible by 37 at the third position,
  two dependent Keto/Amino neutron sums at the first, and none at the second.
- `prime_divisibility_scan.csv` — divisibility counts for primes up to 97,
  over all quantity instances, distinct nonzero values, and odd cores.
  The ratio of the divisible distinct-value share to the 1/p benchmark is
  descriptive; it is not a p-value. By this metric, 37 ranks first in all
  three sets, including before the Key 1 assignments.
- `position_asymmetry_ncbi.csv` — Keto-minus-Amino differences in T, P, N,
  and Δ at three positions for 27 NCBI tables under two pool models.
  The N/T/N divisibility pattern recurs in Tables 1/11/28 under Model 1
  and 1/11 under Model 2; their analyzed pools match the standard pool.
  This is a post hoc comparison, not a probability estimate.
- `representation_sensitivity.csv` — 13 quantities under the neutral free
  amino acid, peptide residue, and zwitterion representations. Uniform
  shifts preserve molecular differences and differences between equal-size
  groups; absolute values change in the peptide representation. The
  zwitterion retains the original nucleon counts because its atoms do not
  change.

A further script, `mc_significance.py`, assesses the *statistical significance*
of the structure under a random-code null (a random reassignment of the twenty
amino acids to the synonymous blocks). Unlike `controls.py` it is randomized,
though seeded for reproducibility. See its dedicated section below.

- `mc_significance.py` — the Monte Carlo significance test.
- `mc_significance.csv` — its summary table: six statistical summaries,
  their observed values, null means, tail counts, p estimates, and Monte
  Carlo uncertainty intervals.
- `verify_mc.py` — an independent re-implementation of the Monte Carlo (a
  different construction of the codon groups, a direct derivation of Key 1,
  and a different fixed random seed, sharing no code with
  `mc_significance.py`) that reproduces the results within the expected
  Monte Carlo error, as a guard against coding error.


- `mc_sensitivity.py`, `mc_sensitivity.csv`, `group_weight_sensitivity.csv`
  and `modulus_scan_sensitivity.csv` — additional checks of positive
  distances, of the model with methionine fixed, of the summaries with
  repeated groups counted once, and the correction for the choice of
  modulus.
- `verify_mc_sensitivity.py` — an independent check of this supplement.
- `equal_size_permutations.py` and `equal_size_permutations.csv` — an
  exact check of the model in which methionine is fixed at ATG and the
  other amino acids are permuted only among blocks of equal size.
- `verify_equal_size_permutations.py` — an independent check of this table.


### Metadata and auxiliary files

- `README.md` — this file.
- `russian/README_ru.md` — Russian-language repository guide.
- `.gitattributes` — rules that store text files with LF line
  endings and protect binary files from line-ending
  conversion; it does not affect the scientific data or
  computations.
- `.gitignore` — local caches, LaTeX build artifacts, and
  editor- and operating-system files that Git should not add
  to the repository.
- `LICENSE` — Creative Commons Attribution 4.0 International
  (CC BY 4.0), copyright © 2025–2026 Ruslan Khafizov. Covers the
  preprint, figures, datasets, and documentation. Attribution is
  required for reuse.
- `LICENSE-CODE` — MIT License, copyright © 2025–2026 Ruslan
  Khafizov. Covers the source code (`reproduce.py`, `controls.py`,
  `mc_significance.py`, `verify_mc.py`, `mc_sensitivity.py`,
  `verify_mc_sensitivity.py`, `equal_size_permutations.py`,
  `verify_equal_size_permutations.py`, `visualization.html`). The
  libraries included in `visualization.html`
  (React, ReactDOM, Babel, Tailwind CSS) keep their own MIT
  licenses; their notices are at the top of the file.
- `index.html` — a redirect stub so that GitHub Pages serves
  `visualization.html` at the site root; it is not used by the analysis.
- `CITATION.cff` — machine-readable citation metadata in Citation
  File Format, used by GitHub, Zenodo and reference managers to
  generate citations for this repository.
  
## File format conventions

All CSV files in this repository follow the same conventions:

- Encoding: UTF-8.
- Field delimiter: comma (`,`).
- Quoting: all string fields are quoted with double quotes,
  all numeric fields are unquoted (equivalent to Python's
  `csv.QUOTE_NONNUMERIC`). The exceptions are
  `mc_significance.csv`, `mc_sensitivity.csv`,
  `group_weight_sensitivity.csv`, `modulus_scan_sensitivity.csv` and
  `equal_size_permutations.csv`.
  They use minimal quoting
  (`csv.QUOTE_MINIMAL`): only fields containing a comma, a quote or a
  line break are quoted, and the current versions of these tables have
  no such fields.
- In `Codons`, `Codon_List` and `Amino_Acid_Pairs`, list items are
  separated by semicolons (`;`). In the `Stop_Codons` field of
  `ncbi_genetic_code_registry.csv`, codons are separated by commas (`,`).
- Line ending: LF (`\n`).
- Trailing newline: every file ends with a single LF character.
- Row ordering: deterministic within each file; see the
  `reproduce.py` section for the sorting rule applied to each
  computed dataset.

Codons are represented in DNA notation using the alphabet
`{A, T, G, C}`. Amino acids are denoted by full names, standard
three-letter codes, or single-letter IUPAC codes as appropriate.
Stop codons are denoted by an asterisk (`*`) in single-letter
notation.

The 64 codons of the genetic code are partitioned into two
structural halves of 32 codons each:

- **Octet I** — the 32 codons belonging to the eight fully
  four-fold degenerate codon families (GCN, CGN, GGN, CCN, ACN,
  GTN, CTN, TCN), in which the third nucleotide does not affect
  the encoded amino acid.
- **Octet II** — the remaining 32 codons, belonging to codon
  families with mixed or lower degeneracy. All four service
  codons of the standard code (the three stop signals TAA, TAG,
  TGA and the start signal ATG) belong to Octet II.

Unless otherwise noted, datasets describe the standard genetic
code (NCBI translation table 1). The files
`ncbi_genetic_code_registry.csv`, `deficit_models_analysis.csv`,
`keto_amino_balance_models.csv` and
`service_codon_balance_comparison.csv` cover all genetic code
variants recognized by NCBI (27 translation tables, numbered
1–33, with gaps).

## The reproducibility script `reproduce.py`

All eighteen computed datasets in this repository are generated from
the five input datasets by a single Python script, `reproduce.py`.
The script is the authoritative definition of how the computed
datasets are derived; the computed datasets themselves are provided
for convenience but can be regenerated at any time.

### Requirements

- Python 3.8 or later.
- Standard library only. No external packages are required or
  used. In particular, the script does not depend on `numpy`,
  `pandas`, or any other third-party library, and does not require
  a virtual environment.

### Usage

Run the script from the repository directory:

    python3 reproduce.py

The script reads the five input CSV files from its own directory and writes
the eighteen computed CSV files there, overwriting any existing files of the same name.
No command-line arguments, configuration files, environment
variables, or interactive prompts are used. On successful
completion the script prints a single summary line and exits with
status 0.

### Determinism

The script is fully deterministic. Running it twice on the same
input files produces eighteen output files that are identical
byte-for-byte, and identical across operating systems and Python
versions within the supported range. This determinism is achieved
by three properties:

1. All arithmetic is performed in exact integer arithmetic, with
   the single exception of the decimal approximations in the
   `*_ratios.csv` files, which are computed from exact rational
   values and rounded to a fixed number of decimal places.
2. Every output row is produced by an explicit deterministic
   sorting rule (described below), without any reliance on
   dictionary iteration order, set ordering, or filesystem
   ordering.
3. All output files are written with a fixed CSV dialect
   (`csv.QUOTE_NONNUMERIC`, LF line endings, trailing newline),
   independent of the host platform.

### Sorting rules

Each computed dataset uses a single, explicit sorting rule applied
uniformly to all rows of the file, without special cases:

- `pool60_nucleon-data.csv`, `pool60_divisibility-37.csv`,
  `pool60_ratios.csv`, and the corresponding `key{N}_*` files — rows
  are sorted by `Group_ID` in ascending
  order (1 through 33), matching the group numbering defined in
  `codon_groups.csv`.
- `pool60_equalities.csv` and `key{N}_equalities.csv` — rows are
  sorted primarily by
  `Nucleon_Value` in ascending order, then by `Match_Type` in the
  order `DIFF_PARAM`, `CROSS_PARAM`, `SAME_PARAM`, then by
  `Source_ID` in ascending order, then by `Target_ID` in ascending
  order. This places smaller-magnitude equalities first and, within
  each equality value, reports the structurally stronger equality
  types before the weaker ones.
- `amino_acids_proton_differences.csv`,
  `amino_acids_neutron_differences.csv`,
  `amino_acids_nucleon_differences.csv` — rows are sorted by the
  value of the difference in ascending order. Within each row, the
  list of amino acid pairs (stored in the `Amino_Acid_Pairs` column
  as a semicolon-separated string) is itself sorted alphabetically.
- `deficit_models_analysis.csv`,
  `keto_amino_balance_models.csv` — rows are sorted by NCBI
  translation table identifier in ascending order (1 through 33).
- `service_codon_balance_comparison.csv` — rows are sorted by NCBI
  translation table identifier in ascending order, then by `Model`
  (1 before 2). Every table contributes exactly two rows.

### Input and output

The script reads the following input files:

- `amino_acids_nucleons.csv`
- `genetic_code_codons.csv`
- `ncbi_genetic_code_registry.csv`
- `codon_groups.csv`
- `key_parameters.csv`

The script writes the following output files:

- `pool60_nucleon-data.csv`
- `pool60_divisibility-37.csv`
- `pool60_equalities.csv`
- `pool60_ratios.csv`
- `key0_nucleon-data.csv`, `key1_nucleon-data.csv`
- `key0_divisibility-37.csv`, `key1_divisibility-37.csv`
- `key0_equalities.csv`, `key1_equalities.csv`
- `key0_ratios.csv`, `key1_ratios.csv`
- `amino_acids_proton_differences.csv`
- `amino_acids_neutron_differences.csv`
- `amino_acids_nucleon_differences.csv`
- `deficit_models_analysis.csv`
- `keto_amino_balance_models.csv`
- `service_codon_balance_comparison.csv`

The script always generates the parametrization-independent `pool60`
dataset. Among the parametric keys it processes only Key 0 and Key 1
by default; these are the two keys analyzed in the accompanying
preprint. Additional keys (Key 2 through Key 9) are defined in
`key_parameters.csv` and can be activated by adjusting a single
variable at the top of the script; they are not enabled by default.

### Verification

After running the script, readers who wish to verify that the
computed datasets in the repository match what the script produces
can compare the newly written files against any reference copies
using a standard file-comparison tool. Because the script is
deterministic and uses a fixed CSV dialect, any difference between
a freshly generated file and a reference copy would indicate
either a modification to the script, a modification to one of the
input datasets, or a bug, and should be investigated.

## The supplementary control script `controls.py`

The script reproduces the numerical results of the three controls and
cross-table comparison in Section 4.2. Its four output files supplement the
18 datasets from `reproduce.py`; it is not required to generate those 18.

### Requirements

Python 3, standard library only. No network or third-party packages are needed.

### Usage

```text
python3 controls.py
```

The script reads `amino_acids_nucleons.csv`, `genetic_code_codons.csv`,
`codon_groups.csv`, `key_parameters.csv`, and `ncbi_genetic_code_registry.csv`
from its own directory and writes the four output CSVs there.

### Determinism

There is no randomization; counts and residues are integers, and output is
byte-for-byte reproducible. `Expected_Distinct` stores the benchmark
`Total_Distinct / Prime` as an exact reduced fraction. This is a uniform-residue
benchmark, not an expectation under a random-genetic-code null model.

### Three controls and a cross-table comparison

1. **Codon position** (`position_axis_analysis.csv`). The chemical axes are
   applied at each position under three counting modes. The comparison in
   Section 4.2 concerns the service-excluded pool (`Pool=sense`). At the third
   position, all four quantities of Amino and Weak are divisible, as are N
   of Keto and Strong and Δ of Pyrimidine. Keto and Strong P and T are one
   below a multiple of 37. At the first position, only Keto and Amino N are
   divisible; given divisibility of the full N sum, either implies the other.
   At the second position, none of the four quantities of the six groups is
   divisible. Excluding service codons can give unequal half sizes:
   Keto/Amino contain 29/31 codons at the first position and 30/30 at the third.
   Key 0 and Key 1 values are also retained in the CSV.

2. **Choice of modulus** (`prime_divisibility_scan.csv`). Primes up to 97 are
   scanned for three T/P/N/Δ sets: the 17 groups with no service codon
   (`param_independent`), all 33 groups under Key 0, and all 33 under Key 1.
   The first set consists of complete groups with no service codon, not all
   33 groups after service codons have been removed. If p divides k of m
   distinct nonzero values, the ratio of k/m to the 1/p benchmark is pk/m.
   For 37, the divisible shares are 5/28, 13/70, and 10/47, with ratios of
   about 6.61, 6.87, and 7.87 — the highest in all three sets. For 2 and 5,
   the ratios are below three. The statistic is bounded by p and changes in
   steps of p/m; both depend on the modulus. The scan specifies no code null
   model and yields no p-value. Prime powers impose additional divisibility
   conditions and are outside the scan; no value in these sets is divisible
   by 37². Removing duplicate values does not remove algebraic dependencies.
   Odd cores collapse copies v, 2v, 4v but do not establish independence.
   Under Key 0, multiples of 37 yield ten cores; multiples of 73 and 61
   yield one each (73 and 549, respectively).

3. **Molecular representation** (`representation_sensitivity.csv`).
   Thirteen quantities are checked under uniform shifts $(s_P, s_N)$: (0,0)
   for the neutral free amino acid, (−10,−8) for the peptide residue, and
   (0,0) for the zwitterion. The peptide model subtracts one H2O from each
   molecular formula; the zwitterion retains the original atoms. Shifts
   cancel in molecular differences and differences between equal-size groups,
   preserving the tryptophan–isoleucine and third-position Keto/Amino and
   Strong/Weak differences. This does not imply robustness to arbitrary
   changes of molecular representation. Divisibility of the full pool N
   survives if and only if $60\cdot s_N \equiv 0 \pmod{37}$, hence $s_N \equiv 0 \pmod{37}$.
   The peptide model gives N=3109 and P=3580, and Keto/Amino neutron sums
   of 1573/1536: the difference 37 survives, while divisibility of the sums
   is lost. The deficit is computed within one representation:
   3124−3109=15, instead of the original 111. The zwitterion reproduces
   all original values.

4. **Cross-table Keto/Amino comparison** (`position_asymmetry_ncbi.csv`).
   This is an additional post hoc observation. Keto-minus-Amino T/P/N/Δ
   differences are computed at three positions for 27 NCBI tables.
   Model 1 excludes ATG and everything listed in `Stop_Codons`; Model 2
   returns context-dependent stop codons with their amino-acid assignments.
   In the standard code, the divisible differences by position are N/T/N:
   −333/185/37. At the third position, the difference reduces to the
   tryptophan–isoleucine pair. The N/T/N pattern recurs only in 1/11/28
   under Model 1 and 1/11 under Model 2; their analyzed pools match the
   standard pool. In the other tables it persists at no more than one
   position. The CSV contains all four differences, not only the selected
   sequence. The sequence was selected after inspecting the data; counting
   matches among evolutionarily related tables does not estimate a probability.

### Consistency check

The script checks third-position groups against `codon_groups.csv`; the first
two positions are built directly from the 64 codons. It also checks the
baseline representation values and the tables having at least one divisible
difference at each of the three positions. Machine names `sense`,
`param_independent`, and `N_sense` are retained for compatibility; their
definitions are given in the column descriptions below.

## The Monte Carlo significance test `mc_significance.py`

`mc_significance.py` evaluates six specified arithmetic summaries under an
explicit null, complementing the deterministic specificity controls above.
Unlike the deterministic `reproduce.py` and `controls.py`, it is randomized
(though seeded).

### Requirements

Python 3, standard library only. No third-party packages are required.

### Usage

```
python3 mc_significance.py
```

The script reads `amino_acids_nucleons.csv`, `genetic_code_codons.csv`
and `codon_groups.csv` and writes a summary
table `mc_significance.csv`.

### Null model

The model is a "random code" of the kind used in studies of genetic-code
optimality. The architecture of the standard code is held fixed: the 64 codons,
the synonymous blocks with their sizes, the three stop codons, the Rumer
Octet I/II partition, and the third-position chemical axes. A trial uniformly
permutes the twenty real paired proton and neutron profiles over the twenty
blocks; the P and N components of an amino acid always move together. The
modulus 37 is taken from prior literature. The statistical
summaries were formally defined before the final run, but the analysis was not
preregistered before inspection of the observed structure and is therefore
interpreted as exploratory.

### Reproducibility

The script is randomized but seeded (default seed 0, 1,000,000 trials), so the
reported figures are reproducible run to run.
For each statistic it reports the number `b` of random codes at least as
extreme as the standard code, the estimate
`p_MC = (b + 1) / (M + 1)`, and a 95% Monte Carlo uncertainty interval.

### Six statistical summaries

1. **S1 — joint divisibility of two anchors.**
   In the standard code, the service-excluded pool neutron sum is
   3589 = 97·37 and the Octet I nucleon sum is 3700 = 100·37. Both sums
   were jointly divisible by 37 in 799 of 1,000,000 permutations; the joint
   event is counted directly, without assuming independence of the two
   divisibilities. The estimate is $p_{\mathrm{MC}} = (b+1)/(M+1) \approx 0.000800$
   (95% Wilson interval 0.000746–0.000856).
2. **S2 — count of multiples of 37 across nine groups of the service-excluded pool.**
   Across T/P/N/Δ for these groups (the full pool, the six groups of the
   three chemical axes, and the two octets), the standard code has 13
   divisible quantities out of 36, against a null mean of 1.0299. A value of 13 or
   greater occurs in 39 of 1,000,000 trials:
   `p_MC = 4.0×10⁻⁵`, interval 2.9×10⁻⁵–5.3×10⁻⁵.
3. **S3 — the same count for 17 groups containing no service codons.**
   The standard code has 14 divisible quantities out of 68 against a null
   mean of 2.1311, `p_MC = 0.025135`
   (interval 0.024829–0.025443). Eleven divisibilities are structural copies
   of `T(Octet I) = 100·37`, and three form the pyrimidine Δ-cascade, so S3
   is treated as a secondary summary.
4. **S4sense — mean proximity of the service-excluded pool to the 37-lattice.**
   For 33 groups, the distances of T/P/N/Δ to the nearest multiple of 37 are
   averaged, including zero distances; 132 quantities are included. The
   observed mean is 4.8182 against a null mean of 9.1495,
   `p_MC = 0.000274` (interval 0.000242–0.000307).
   No values are assigned to service codons.
5. **S4a — the same distance under Key 0.**
   In each random code the ATG contribution is the amino acid actually
   assigned to the ATG block, while stop codons contribute zero. The observed
   mean is 5.5606 against a null mean of 9.0157,
   `p_MC = 0.002807` (interval 0.002704–0.002912).
6. **S4b — a symmetric test of the Key 1 procedure.**
   Each random code receives its own minimal non-negative Key 1, re-derived by
   the same balance and divisibility conditions. The observed mean is 4.6364
   against a null mean of 7.7397,
   `p_MC = 0.021106` (interval 0.020825–0.021389).

The central statistical results are S2 and S4sense, both free of service-codon
assignments. They describe the same overall concentration in different ways,
are dependent, and are not combined by multiplying their p-values. The weaker
S3 shows that restricting the analysis to nested groups without service codons
leaves mainly two structural cascades. S4a and S4b are secondary tests of the
extension to the complete table.

These nominal p-values describe the specified summaries under this null, which fixes
the degeneracy architecture and the real amino-acid nucleon counts. This is a
different question from specificity among the 27 natural codes and does not
identify a biological mechanism.

### Independent cross-check

The main analysis has an independent re-implementation, `verify_mc.py`, that shares no code with
`mc_significance.py`. It reads the input CSVs directly, builds all 33 groups
from the third-position and four-fold-degeneracy rules instead of
`codon_groups.csv`, derives Key 1 by direct search, and uses a different seed
(12345 by default):

```
python3 verify_mc.py
```

Two full runs of 1,000,000 trials give identical observed statistics, and all
six tail probabilities agree within the expected Monte Carlo error. The script
exits with an error if the observed values differ or if the tail estimates
disagree beyond its tolerance.


The six summaries in `mc_significance.py` have nominal p-values
with no adjustment for multiple testing. For S2 and S4sense,
`mc_sensitivity.py` separately corrects for the
[choice of modulus](#correction-for-the-choice-of-modulus). Equal weights for table entries
do not imply independent groups or equal weights for structural properties:
repeated quantities retain their full multiplicities. The check with
repeated groups counted once is described in the next section.

## Additional checks in `mc_sensitivity.py`

This separate exploratory analysis leaves the six main summaries in
`mc_significance.py` unchanged. It compares S2, S4sense and S4pos in two models:

- `relabel20`: the same uniform permutation of 20 paired P/N profiles as
  in the main analysis;
- `fixed_atg_met19`: methionine remains at ATG and the other 19 profiles
  are uniformly permuted among the remaining blocks. The amino-acid
  composition of the service-excluded pool is thereby held fixed.

ATG, TAA, TAG and TGA are excluded from every group in both models.
In the main model this removes whichever amino acid was assigned to ATG;
the conditional model examines the role of that choice. Block sizes are
fixed, but the number of codons assigned to a particular permuted amino
acid can change. Neither model describes an evolutionary process.

S2 and S4sense retain their original definitions and weights. In
`mc_sensitivity.csv`, repeated groups retain their full multiplicities;
the version with repeated groups counted once is described below. **S4pos** is the mean of only
the positive distances within the same set of 132 distances; their number
is recalculated for every code. The standard code has 104 positive distances
with a sum of 636. If all distances are zero, the statistic is defined as 0;
such trials are included in the tail and counted separately. This is a
special-case convention, not the mean of an empty set. No such cases occurred
in any of the saved main or independent supplementary runs.

### Running and independently checking the analysis

Python 3.8 or newer, standard library only; NumPy is not required.
From the repository root:

```text
python3 mc_sensitivity.py
python3 verify_mc_sensitivity.py
```

The main supplementary run uses 1,000,000 trials per model and seed 0.
Each model has a separate generator initialised with that seed.
The script reads `amino_acids_nucleons.csv`, `genetic_code_codons.csv` and
`codon_groups.csv` and writes `mc_sensitivity.csv`,
`group_weight_sensitivity.csv` and `modulus_scan_sensitivity.csv`. The
options `--data-dir`, `--output`, `--weights-output`, `--modulus-output`,
`--trials` and `--seed` specify the input/output locations and run
parameters. If any of the three tables is named, only the tables named
there are computed and written. A run with its own `--data-dir`,
`--trials` or `--seed` must name its tables or is refused before the run;
give a trial run its own file names. One path for two tables is refused
as well. The first two tables take a few minutes; the modulus scan reads
the random codes twice and takes about an hour per model.

The independent `verify_mc_sensitivity.py` uses seed 12345 and 1,000,000
trials per model. It rebuilds groups from codon rules, does not read
`codon_groups.csv`, does not import the main script, and compares observed
values, null means and tail probabilities. Means and probabilities are
checked against a tolerance of five combined Monte Carlo standard errors;
zero variance requires exact agreement. Before sampling, it checks the
tables themselves exactly: one seed and one trial count in all rows,
Wilson bounds recomputed from the tail counts, admissible counter values
and equal repeated fields. It derives the classes of repeated groups
itself from the number of codons of each amino acid in a group. It checks
the modulus scan with a separate implementation (section "Correction for
the choice of modulus" below); `--without-scan` skips this part, which
takes about an hour per model. All six rows of `mc_sensitivity.csv`, all
fourteen rows of `group_weight_sensitivity.csv` and all twelve rows of
`modulus_scan_sensitivity.csv` passed verification. The `--reference`,
`--weights-reference` and `--modulus-reference` options select the CSVs
to check; the optional `--output`, `--weights-output` and
`--modulus-output` arguments save detailed verification tables. A report
path may not coincide with another report or with a table being checked;
such a run is refused before sampling.

### Results

All p-values are nominal. S2 uses the upper tail; distances use the lower
tail, including equality. p=(b+1)/(M+1); Wilson intervals for b/M are saved
in the CSV. The S4pos tail is determined by exact fraction comparisons
before rounding.

| Model | Statistic | Observed | Null mean | Tail hits | p_MC |
|---|---|---:|---:|---:|---:|
| relabel20 | S2 | 13.0000 | 1.0299 | 39 | 0.000040 |
| relabel20 | S4sense | 4.8182 | 9.1495 | 273 | 0.000274 |
| relabel20 | S4pos | 6.1154 | 9.4195 | 1601 | 0.001602 |
| fixed_atg_met19 | S2 | 13.0000 | 1.0463 | 25 | 0.000026 |
| fixed_atg_met19 | S4sense | 4.8182 | 9.1381 | 267 | 0.000268 |
| fixed_atg_met19 | S4pos | 6.1154 | 9.4110 | 1530 | 0.001531 |

The `relabel20` S2 and S4sense rows exactly reproduce the main million-trial
run and are not new independent tests. The deviation from random codes
persists after removing zero distances and after fixing methionine.
These analyses are post hoc; no multiplicity correction was applied.
The p-values do not account for the full preceding search for regularities
and are not combined. Results refer to these models, the selected groups,
and their weights.

### Repeated groups counted once

Some groups in S2, S4sense and S4pos repeat one another in composition,
that is, in the number of codons of each amino acid, service codons
excluded. These repeats are set by the block structure of the code and are
the same in every code of both models:

- the twin groups (Keto and Strong, Amino and Weak, and their intersections
  with the octets) and the groups {C} and {T} in the whole code and in
  Octet II have pairwise identical compositions;
- the six 16-codon groups of Octet I are identical and make up exactly half
  of the octet, and its four 8-codon groups exactly a quarter;
- the Pyrimidine group and its intersection with Octet II each combine the
  corresponding groups {C} and {T} and are therefore exactly twice either
  of them.

`mc_sensitivity.py` recomputes the three statistics on the same random
codes under two rules and writes the result to
`group_weight_sensitivity.csv`; `mc_sensitivity.csv` is unchanged.

- `identical_once` — groups of identical composition are counted once:
  19 of the 33 groups remain, and seven of the nine S2 groups (Strong
  coincides with Keto, Weak with Amino).
- `proportional_once` — groups of proportional composition are also
  counted once: 15 groups remain. A class of proportional groups is
  represented either by its largest group (`largest`: Octet I, Pyrimidine)
  or by its smallest (`smallest`); both rows are reported. For S2 this
  rule changes nothing: the seven groups contain no proportional pairs,
  so S2 is reported once.

The rules depend only on group composition, not on observed values. The
analysis is post hoc: the rules were written down after an exploratory
run of 100,000 trials, so the table includes every variant rather than a
selected one.

| Model | Statistic | Rule | Representative | Groups | Observed | Null mean | Tail hits | p_MC |
|---|---|---|---|---:|---:|---:|---:|---:|
| relabel20 | S2 | identical_once | any | 7 | 8.0000 | 0.7881 | 97 | 0.000098 |
| relabel20 | S4sense | identical_once | any | 19 | 5.6184 | 9.2722 | 242 | 0.000243 |
| relabel20 | S4pos | identical_once | any | 19 | 6.7778 | 9.5336 | 998 | 0.000999 |
| relabel20 | S4sense | proportional_once | largest | 15 | 5.3667 | 9.3811 | 76 | 0.000077 |
| relabel20 | S4pos | proportional_once | largest | 15 | 6.4400 | 9.6370 | 303 | 0.000304 |
| relabel20 | S4sense | proportional_once | smallest | 15 | 5.6500 | 9.2662 | 413 | 0.000414 |
| relabel20 | S4pos | proportional_once | smallest | 15 | 6.7800 | 9.5187 | 1774 | 0.001775 |
| fixed_atg_met19 | S2 | identical_once | any | 7 | 8.0000 | 0.8004 | 96 | 0.000097 |
| fixed_atg_met19 | S4sense | identical_once | any | 19 | 5.6184 | 9.2765 | 235 | 0.000236 |
| fixed_atg_met19 | S4pos | identical_once | any | 19 | 6.7778 | 9.5400 | 998 | 0.000999 |
| fixed_atg_met19 | S4sense | proportional_once | largest | 15 | 5.3667 | 9.4111 | 63 | 0.000064 |
| fixed_atg_met19 | S4pos | proportional_once | largest | 15 | 6.4400 | 9.6680 | 294 | 0.000295 |
| fixed_atg_met19 | S4sense | proportional_once | smallest | 15 | 5.6500 | 9.2752 | 374 | 0.000375 |
| fixed_atg_met19 | S4pos | proportional_once | smallest | 15 | 6.7800 | 9.5283 | 1590 | 0.001591 |

For comparison, with full multiplicities (`mc_sensitivity.csv`), p_MC in
the main model is 0.000040 for S2, 0.000274 for S4sense and 0.001602 for
S4pos. Counting repeats once raises p for S2 to 0.000098 and moves p for
S4sense and S4pos in either direction, depending on the rule and the
representative. The deviation from random codes persists in every row.
All p-values are nominal; no multiplicity correction was applied. Results
refer to these two rules; other weighting schemes were not examined.

### Correction for the choice of modulus

The modulus 37 comes from earlier studies that noticed it in the standard
code itself, so the nominal p-values above do not account for its choice.
`mc_sensitivity.py` corrects S2 and S4sense for it: 37 is replaced by
every modulus m of a preset family, and every code, standard or random, is
credited with its best modulus.

- Families of moduli: `all_2_200` — all integers from 2 to 200;
  `all_2_100` — from 2 to 100; `prime_2_97` — the primes up to 97, as in
  the prime scan of `controls.py`.
- S2(m) is the number of the 36 quantities of the nine large pool groups
  divisible by m; S4sense(m) is the mean distance of the 132 quantities of
  the 33 pool groups to the nearest multiple of m. The groups and
  quantities are those used with 37.
- For each m, the standard code and the M = 1,000,000 random codes form
  one sample of M+1 codes. A code's tail at m is the share of codes in the
  sample that are at least as extreme. A code's best modulus has the
  smallest tail; ties go to the smaller modulus.
- The corrected probability is (b+1)/(M+1), where b random codes have a
  best tail in the family no larger than the best tail of the standard
  code.
- The script reads the same random codes twice: the first pass builds the
  distributions for all moduli, the second compares the best tails.

The protocol was written before the full run; the table contains all 12
rows. The last column is the corrected probability of the independent run
of `verify_mc_sensitivity.py` with another seed.

| Model | Statistic | Moduli | Best modulus | Value there | p there | p at 37 | Hits | Corrected p | Independent run |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| relabel20 | S2 | all_2_200 | 37 | 13 | 0.000040 | 0.000040 | 3073 | 0.0031 | 0.0027 |
| relabel20 | S4sense | all_2_200 | 25 | 2.8939 | 0.000017 | 0.000274 | 2919 | 0.0029 | 0.0031 |
| relabel20 | S2 | all_2_100 | 37 | 13 | 0.000040 | 0.000040 | 1707 | 0.0017 | 0.0015 |
| relabel20 | S4sense | all_2_100 | 25 | 2.8939 | 0.000017 | 0.000274 | 1547 | 0.0015 | 0.0016 |
| relabel20 | S2 | prime_2_97 | 37 | 13 | 0.000040 | 0.000040 | 500 | 0.00050 | 0.00043 |
| relabel20 | S4sense | prime_2_97 | 37 | 4.8182 | 0.000274 | 0.000274 | 6273 | 0.0063 | 0.0064 |
| fixed_atg_met19 | S2 | all_2_200 | 37 | 13 | 0.000026 | 0.000026 | 2115 | 0.0021 | 0.0023 |
| fixed_atg_met19 | S4sense | all_2_200 | 25 | 2.8939 | 0.000017 | 0.000268 | 2940 | 0.0029 | 0.0030 |
| fixed_atg_met19 | S2 | all_2_100 | 37 | 13 | 0.000026 | 0.000026 | 1148 | 0.0011 | 0.0013 |
| fixed_atg_met19 | S4sense | all_2_100 | 25 | 2.8939 | 0.000017 | 0.000268 | 1574 | 0.0016 | 0.0016 |
| fixed_atg_met19 | S2 | prime_2_97 | 37 | 13 | 0.000026 | 0.000026 | 345 | 0.00035 | 0.00042 |
| fixed_atg_met19 | S4sense | prime_2_97 | 37 | 4.8182 | 0.000268 | 0.000268 | 6196 | 0.0062 | 0.0057 |

For the divisibility count (S2), the best modulus of the standard code is
37 in every family. For the mean distance (S4sense), the best modulus in
`all_2_200` and `all_2_100` is 25: all four quantities of the eleven
groups of the Octet I hierarchy are multiples of 25. The corrected
probability of these rows refers to the best search result at 25, not to
37.

Over the moduli from 2 to 200 the corrected probabilities are about 0.3%
in both models: about three random codes in a thousand find a modulus at
which they are at least as unusual as the standard code at its best. For
S2 the corrected probability grows as the family widens: from 0.03–0.05%
on the primes up to 97 to 0.11–0.17% on the moduli from 2 to 100 and
0.21–0.31% on the moduli from 2 to 200. For S4sense the best modulus is
37 on the primes (about 0.6%), but 25 once composite moduli are included,
and the threshold of the comparison changes: about 0.16% on the moduli
from 2 to 100 and 0.29% on the moduli from 2 to 200.

The Wilson interval in the CSV is only approximate: the threshold, the
best tail of the standard code, is estimated from the same sample, and
its uncertainty is not included. The independent run identified the same
best modulus as the main run in all 12 rows. The corrected probabilities
differed by at most 22% of the main estimate for the corresponding row.
The correction covers only the choice of
modulus within a family; the choice of the grouping system, the pool, the
molecular representation and the statistics themselves is not included.

The independent check recomputes the 132 quantities of every code from
codon rules, merges equal values, computes distances through the balanced
residue and the primes with a sieve; its seed is 12345. Before sampling it
checks the table exactly: seed and trial count shared with
`mc_sensitivity.csv`, probabilities (count+1)/(M+1), the Wilson interval,
the best modulus belonging to its family, the count and value at 37
equal to those in `mc_sensitivity.csv`, and, when the best modulus is 37,
its count and value equal to those at 37. After sampling, the values at
37 and at the best modulus must agree exactly and the best moduli must
coincide; the tails at 37 and at the best modulus must agree within five
standard errors, and the corrected probabilities within five errors on a
log scale, where the error includes both the count itself and the
uncertainty of the threshold.

## Exact check `equal_size_permutations.py`

This separate post hoc calculation leaves the results of
`mc_significance.py` and `mc_sensitivity.py` unchanged. As in the
`fixed_atg_met19` model, methionine remains at ATG, but the other amino
acids are permuted only among standard blocks of equal size: two-codon
with two-codon, four-codon with four-codon, and six-codon with six-codon
amino acids. Isoleucine (three codons) and tryptophan (one codon) stay in
place. The number of codons of every amino acid therefore equals the
standard one; only its place among blocks of the same size changes. The
model does not describe an evolutionary process.

Blocks of one size whose codons fall into the same groups are
interchangeable. The script identifies such blocks from `codon_groups.csv`.
All 261,273,600 permutations of the model therefore fall into 252
equiprobable classes of 1,036,800 permutations, and within a class the
sums of all 33 groups are identical. The classes differ in which six of the
nine two-codon amino acids occupy the blocks ending in C and T and in which
six-codon amino acid occupies the serine block. Each class is evaluated
once for seven statistics: the six main summaries of `mc_significance.py`
and S4pos from `mc_sensitivity.py`. Tail fractions are computed exactly,
without random numbers; the denominator is the number of equiprobable
classes. The classes give 200 distinct numerical profiles of the 33 groups,
but fractions are counted over classes, not profiles.

### Running and independently checking the analysis

Python 3.8 or newer, standard library only. From the repository root:

```text
python3 equal_size_permutations.py
python3 verify_equal_size_permutations.py
```

The script reads `amino_acids_nucleons.csv`, `genetic_code_codons.csv` and
`codon_groups.csv`, writes `equal_size_permutations.csv`, and runs in under
a second. The options `--data-dir` and `--output` specify the input and
output locations. If the standard-code values differ from those published
in `mc_significance.csv` and `mc_sensitivity.csv` (recorded in the script
itself), the script stops with an error and writes nothing.

The independent `verify_equal_size_permutations.py` does not read
`codon_groups.csv` and does not import the main script. It rebuilds groups
from codon rules, enumerates every permutation of the amino acids of each
block size (9!, 5! and 3!), combines the resulting distributions of group
sums, and derives Key 1 by direct search. It derives the number of classes
and of permutations per class itself, in two ways: from the distinct
assignments of amino acids to kinds of blocks and from the factorials of
the numbers of identical blocks. It then checks all three integer columns,
the observed values, means and fractions against
`equal_size_permutations.csv` and stops with an error on any mismatch. The
`--reference` option selects the CSV to check. The check takes about two
seconds.

### Results

Tails: an event for S1, `>=` for S2 and S3, `<=` for the mean distances;
equality is included.

| Statistic | Observed | Class mean | Tail classes | Fraction |
|---|---:|---:|---:|---:|
| S1 | 1 | 1.0000 | 252 of 252 | 1.000 |
| S2 | 13 | 12.2024 | 45 of 252 | 0.179 |
| S3 | 14 | 11.5238 | 40 of 252 | 0.159 |
| S4sense | 4.8182 | 5.1012 | 59 of 252 | 0.234 |
| S4pos | 6.1154 | 6.2981 | 76 of 252 | 0.302 |
| S4a | 5.5606 | 5.5123 | 108 of 252 | 0.429 |
| S4b | 4.6364 | 4.9531 | 58 of 252 | 0.230 |

The proton and neutron sums of the entire service-excluded pool, the
Keto/Amino differences, the Key 1 assignment and the nucleon sum of
Octet I are the same in all classes; the sums of some groups differ
between classes. S1 therefore holds everywhere, and in every class the neutron sum
of the complete table under Key 1 equals the nucleon sum of Octet I (3700).
Of the 36 S2 quantities, 28 are constant, including 12 of the 13
divisibilities of the standard code; S2 takes the values 12, 13 and 14.
Under these permutations the standard code does not fall in the rare tail
for any statistic. This model and `fixed_atg_met19` differ only in whether
permutations among blocks of different sizes are allowed. The analysis is
post hoc; results refer to this model, the selected groups, and their
weights.

## Detailed dataset descriptions

The per-file descriptions below document every column and computation rule.

- [amino_acids_nucleons.csv](#amino_acids_nucleonscsv)
- [genetic_code_codons.csv](#genetic_code_codonscsv)
- [amino_acids_neutron_differences.csv](#amino_acids_neutron_differencescsv)
- [amino_acids_proton_differences.csv](#amino_acids_proton_differencescsv)
- [amino_acids_nucleon_differences.csv](#amino_acids_nucleon_differencescsv)
- [codon_groups.csv](#codon_groupscsv)
- [key_parameters.csv](#key_parameterscsv)
- [ncbi_genetic_code_registry.csv](#ncbi_genetic_code_registrycsv)
- [deficit_models_analysis.csv](#deficit_models_analysiscsv)
- [keto_amino_balance_models.csv](#keto_amino_balance_modelscsv)
- [service_codon_balance_comparison.csv](#service_codon_balance_comparisoncsv)
- [Pool60 group datasets](#pool60-group-datasets)
- [key0_nucleon-data.csv and key1_nucleon-data.csv](#key0_nucleon-datacsv-and-key1_nucleon-datacsv)
- [key0_divisibility-37.csv and key1_divisibility-37.csv](#key0_divisibility-37csv-and-key1_divisibility-37csv)
- [key0_equalities.csv and key1_equalities.csv](#key0_equalitiescsv-and-key1_equalitiescsv)
- [key0_ratios.csv and key1_ratios.csv](#key0_ratioscsv-and-key1_ratioscsv)
- [position_axis_analysis.csv](#position_axis_analysiscsv)
- [prime_divisibility_scan.csv](#prime_divisibility_scancsv)
- [position_asymmetry_ncbi.csv](#position_asymmetry_ncbicsv)
- [representation_sensitivity.csv](#representation_sensitivitycsv)
- [mc_significance.csv](#mc_significancecsv)
- [mc_sensitivity.csv](#mc_sensitivitycsv)
- [group_weight_sensitivity.csv](#group_weight_sensitivitycsv)
- [modulus_scan_sensitivity.csv](#modulus_scan_sensitivitycsv)
- [equal_size_permutations.csv](#equal_size_permutationscsv)

### amino_acids_nucleons.csv

This dataset reports the integer nucleon composition of the 20 canonical amino acids.

The values are not measured molecular masses.
They are derived integer quantities computed from atomic composition using standard physical principles.

#### Molecular representation

Each amino acid is represented as a neutral free amino acid molecule
(not as a residue in a peptide chain).

The molecular formula for each amino acid follows standard biochemical references.

#### Proton count

The number of protons is computed as the sum of atomic numbers of all atoms
in the molecular formula:

P = Σ Zᵢ

where Zᵢ is the atomic number of element i.

Atomic numbers used:
- Hydrogen (H): Z = 1
- Carbon (C): Z = 6
- Nitrogen (N): Z = 7
- Oxygen (O): Z = 8
- Sulfur (S): Z = 16

#### Neutron count

The number of neutrons is computed assuming the most abundant stable isotope
of each element.

For each atom, the neutron count is:

Nᵢ = Aᵢ − Zᵢ

where:
- Aᵢ is the mass number of the most abundant stable isotope,
- Zᵢ is the atomic number of element i.

The total neutron count is obtained by summation over all atoms:

N = Σ (Aᵢ − Zᵢ)

Isotopes used:
- H-1
- C-12
- N-14
- O-16
- S-32

#### Total nucleon count

The total nucleon count is defined as:

T = P + N

This quantity is an integer by construction and reflects the total number of
nucleons in the molecular composition.

#### Proton–neutron imbalance

The column `Delta_P_N` is defined as:

Δ(P−N) = P − N

This value characterizes proton–neutron asymmetry in the amino acid molecule.

Under the isotope assumptions used here, proton–neutron imbalance arises exclusively from hydrogen atoms, which contribute one proton and zero neutrons:

Delta_P_N = number_of_hydrogen_atoms

#### Columns

- `Amino_Acid` — amino acid name
- `Total_Nucleons` — total nucleon count (P + N)
- `Protons` — total number of protons
- `Neutrons` — total number of neutrons
- `Delta_P_N` — proton–neutron difference

### genetic_code_codons.csv

This dataset represents the standard genetic code as a mapping from codons, given in DNA notation (A, T, G, C), to translation products.
- ATG (Methionine) serves as the canonical start codon for translation initiation
- Three stop codons terminate translation: TAA, TAG, TGA.

The codon-to-amino acid mapping follows the Standard Genetic Code as
defined by NCBI (transl_table 1):
https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi

#### Columns

- `Product` — amino acid name or STOP
- `Three_Letter` — standard three-letter amino acid code or `Stop`
- `One_Letter` — single-letter IUPAC code; asterisk (*) for stop codons
- `Degeneracy` — number of codons encoding this amino acid (1-6)
- `Codons` — semicolon-separated list of DNA codons encoding the product

### amino_acids_neutron_differences.csv

This dataset reports the distribution of absolute differences in neutron count
between all unordered pairs of the 20 canonical amino acids.

The neutron counts used for each amino acid are taken directly from
`amino_acids_nucleons.csv` and are computed under the same isotope assumptions.

#### Pair construction

The dataset includes all possible unordered pairwise comparisons of distinct
amino acids.

Self-pairs (A–A) are excluded.
Pair order is irrelevant: a pair A–B is considered identical to B–A and is
counted once.

For a set of 20 amino acids, the total number of unique unordered pairs is:

C(20, 2) = 20 × 19 / 2 = 190

All pair counts reported in this table sum to 190.

#### Neutron difference

For each unordered pair of amino acids (i, j), the neutron difference is defined as:

$\lvert\delta N(i,j)\rvert = \lvert N(i)-N(j)\rvert$

where $N(i)$ and $N(j)$ are the total neutron counts of the two amino acids.

Only non-negative integer differences are possible by construction.

#### Parity constraint

The parity of the neutron count of an amino acid is determined by the parity
of its hydrogen and nitrogen atom counts, which always coincide
(see `amino_acids_proton_differences.csv`). This yields a natural partition
of the 20 amino acids into two groups:

- Group 1 (15 amino acids): odd H and N atom counts — neutron count is odd,
  total nucleon count is odd.
  Members: Gly, Ala, Ser, Pro, Val, Thr, Cys, Ile, Leu, Asp, Glu, Met,
  His, Phe, Tyr.

- Group 2 (5 amino acids): even H and N atom counts — neutron count is even,
  total nucleon count is even.
  Members: Asn, Gln, Lys, Arg, Trp.

A consequence of this partition is that neutron differences between two amino
acids from the same group are always even, while neutron differences between
amino acids from different groups are always odd.

#### Coverage

The table includes all integer values of $\lvert\delta N(i,j)\rvert$ from 0 to the observed maximum of 61.
Integer values for which no amino acid pair exists are explicitly listed with
Number_Of_Pairs = 0 and Amino_Acid_Pairs = "No pairs found".

Of the 62 possible integer values in this range, 47 correspond to at least one
amino acid pair, and 15 are not realized by any pair: 7 odd and 8 even. The
parity partition fixes the parity of each difference but excludes neither
parity: both within-group (even) and cross-group (odd) differences occur.

#### Degenerate cases

A zero difference means that two distinct amino acids have the same total neutron count.

Such degeneracies arise naturally within the canonical amino acid set and are
explicitly included in the dataset as a separate table entry.

#### Columns

- `Neutron_Difference` — absolute difference in total neutron count ($\lvert\delta N(i,j)\rvert$)
- `Number_Of_Pairs` — number of unordered amino acid pairs exhibiting this difference
- `Amino_Acid_Pairs` — semicolon-separated list of amino acid name pairs
  corresponding to the given neutron difference, or "No pairs found" if no pair exists

Each amino acid pair appears exactly once in the entire table.

### amino_acids_proton_differences.csv

This dataset reports the distribution of absolute differences in proton count
between all unordered pairs of the 20 canonical amino acids.

The proton counts used for each amino acid are taken directly from
`amino_acids_nucleons.csv` and are computed under the same isotope assumptions.

#### Pair construction

The dataset includes all possible unordered pairwise comparisons of distinct
amino acids.

Self-pairs (A–A) are excluded.
Pair order is irrelevant: a pair A–B is considered identical to B–A and is
counted once.

For a set of 20 amino acids, the total number of unique unordered pairs is:

C(20, 2) = 20 × 19 / 2 = 190

All pair counts reported in this table sum to 190.

#### Proton difference

For each unordered pair of amino acids (i, j), the proton difference is defined as:

$\lvert\delta P(i,j)\rvert = \lvert P(i)-P(j)\rvert$

where $P(i)$ and $P(j)$ are the total proton counts of the two amino acids.

Only non-negative integer differences are possible by construction.

#### Parity constraint

All observed proton differences are even; no unordered amino acid pair exhibits
an odd proton difference.

This follows from the fact that all 20 canonical amino acids have an even total
proton count. In their electronic ground states, their neutral molecules are
closed-shell systems in which electrons occupy orbitals in pairs; the number of
electrons is therefore even, and in a neutral molecule it equals the number of
protons.

A direct consequence is that $\lvert\delta P(i,j)\rvert = 37$ is structurally forbidden for any pair
of canonical amino acids, since 37 is odd. 

#### Coverage

The table includes all integer values of $\lvert\delta P(i,j)\rvert$ from 0 to the observed maximum of 68.
Integer values for which no amino acid pair exists are explicitly listed with
Number_Of_Pairs = 0 and Amino_Acid_Pairs = "No pairs found".

Of the 69 possible integer values in this range, 30 correspond to at least one
amino acid pair, and 39 are not realized by any pair. Of these, 34 are all the
odd values in the range, excluded by parity, and 5 are even (50, 58, 62, 64,
and 66). All 30 realized values are even.

#### Degenerate cases

A zero difference means that two distinct amino acids have the same total proton count.

Such degeneracies arise naturally within the canonical amino acid set and are
explicitly included in the dataset as a separate table entry.

#### Columns

- `Proton_Difference` — absolute difference in total proton count ($\lvert\delta P(i,j)\rvert$)
- `Number_Of_Pairs` — number of unordered amino acid pairs exhibiting this difference
- `Amino_Acid_Pairs` — semicolon-separated list of amino acid name pairs
  corresponding to the given proton difference, or "No pairs found" if no pair exists

Each amino acid pair appears exactly once in the entire table.

### amino_acids_nucleon_differences.csv

This dataset reports the distribution of absolute differences in total nucleon count
between all unordered pairs of the 20 canonical amino acids.

The total nucleon counts used for each amino acid are taken directly from
`amino_acids_nucleons.csv` and are computed under the same isotope assumptions.

#### Pair construction

The dataset includes all possible unordered pairwise comparisons of distinct
amino acids.

Self-pairs (A–A) are excluded.
Pair order is irrelevant: a pair A–B is considered identical to B–A and is
counted once.

For a set of 20 amino acids, the total number of unique unordered pairs is:

C(20, 2) = 20 × 19 / 2 = 190

All pair counts reported in this table sum to 190.

#### Nucleon difference

For each unordered pair of amino acids (i, j), the nucleon difference is defined as:

$\lvert\delta T(i,j)\rvert = \lvert T(i)-T(j)\rvert$

where $T(i)$ and $T(j)$ are the total nucleon counts of the two amino acids, and T = P + N.

Only non-negative integer differences are possible by construction.

#### Coverage

The table includes all integer values of $\lvert\delta T(i,j)\rvert$ from 0 to the observed maximum of 129.
Integer values for which no amino acid pair exists are explicitly listed with
Number_Of_Pairs = 0 and Amino_Acid_Pairs = "No pairs found".

Of the 130 possible integer values in this range, 72 correspond to at least one
amino acid pair, and 58 are not realized by any pair.

#### Degenerate cases

A zero difference means that two distinct amino acids have the same total nucleon count.

Such degeneracies arise naturally within the canonical amino acid set and are
explicitly included in the dataset as a separate table entry.

#### Columns

- `Nucleon_Difference` — absolute difference in total nucleon count ($\lvert\delta T(i,j)\rvert$)
- `Number_Of_Pairs` — number of unordered amino acid pairs exhibiting this difference
- `Amino_Acid_Pairs` — semicolon-separated list of amino acid name pairs
  corresponding to the given nucleon difference, or "No pairs found" if no pair exists

Each amino acid pair appears exactly once in the entire table.

### codon_groups.csv

This dataset contains 33 codon groups used in the analysis of genetic code symmetries.

Each group represents a subset of the 64 codons of the standard genetic code,
selected according to specific structural criteria.

#### Group name notation

Group names use set notation to specify the nucleotides present in the third
(wobble) position of codons within the group.

Format: `GroupType: {nucleotides}`

Examples:
- `ALL: {C, G, A, T}` — codons with any nucleotide in third position (all 64 codons)
- `Keto: {G, T}` — codons ending in G or T (keto bases)
- `{C}` — codons ending only in C

The set notation {·} indicates that order is not significant: 
{G, T} is equivalent to {T, G}.

Third position groups:
- Keto {G, T} vs Amino {A, C} — chemical properties (keto vs amino groups)
- Strong {C, G} vs Weak {A, T} — hydrogen bonding strength (3 vs 2 bonds)
- Purine {A, G} vs Pyrimidine {C, T} — base structure (double vs single ring)

#### Twin groups

Certain codon groups share identical amino acid composition but are represented
by different codon sets. Such groups are termed "twin groups" and are cross-referenced
via the `Twin_Group_ID` field.

Twin groups arise from pyrimidine synonymy: in every codon
family of the standard genetic code, the codons NNC and NNT
encode the same amino acid. As a result, codon groups that
differ only in whether their third-position nucleotide set
contains C or T encode the same multiset of amino acids.
For example, Keto {G,T} and Strong {C,G} are twins: the
substitution T → C transforms one set into the other while
preserving the encoded amino acid composition.

Twin group pairs in this dataset:
- Groups 2 ↔ 3: Keto {G,T} ↔ Strong {C,G}
- Groups 4 ↔ 5: Amino {A,C} ↔ Weak {A,T}
- Groups 13 ↔ 14: {G,T} ↔ {C,G} (Octet I)
- Groups 15 ↔ 16: {A,C} ↔ {A,T} (Octet I)
- Groups 24 ↔ 25: {G,T} ↔ {C,G} (Octet II)
- Groups 26 ↔ 27: {A,C} ↔ {A,T} (Octet II)

#### Single-nucleotide groups {C} and {T}

The single-nucleotide groups {C} (Group_ID 8, 19, 30) and
{T} (Group_ID 10, 21, 32) encode identical amino acid
multisets and have identical nucleon quantities under any
parametric key. This identity is a direct consequence of
pyrimidine synonymy: a codon ending in C and the same codon
ending in T encode the same amino acid by definition.

These pairs are not recorded in `Twin_Group_ID`, which is
reserved for pairs whose identical amino acid composition
arises from pyrimidine synonymy across a two-nucleotide
chemical axis (Keto/Strong or Amino/Weak). The Purine/Pyrimidine
axis is excluded from this column because Purine contains all
four service codons while Pyrimidine contains none, so the
two groups have substantially different amino acid composition
outside Octet I. The {C}/{T} pair is also not such a pair: it
arises from a single one-nucleotide selection rather than from
a chemical opposition between two-nucleotide subsets.
The identity of {C} and {T} is documented here for
completeness.

#### Octet I degeneracy property

Octet I (groups 12–22) consists entirely of 4-fold degenerate codon families,
where the third (wobble) position does not affect amino acid identity. 
As a consequence, all groups within Octet I that share the same pattern of 
third-position nucleotides encode identical amino acid multisets.

Specifically:

Groups 13–18 (size 16 each): All six groups encode the same multiset 
of amino acids. These groups differ only in which 
two of the four nucleotides appear in the third position.

Groups 19–22 (size 8 each): All four groups encode the same multiset 
of amino acids. These groups each contain codons 
ending in a single nucleotide.

This property is distinct from "twin groups" (§ Twin groups),
which arise from pyrimidine synonymy and the chemical structure
of the partitioning, not from degeneracy of the codon families
themselves.

In Octet II (groups 23–33), this property does not hold, as Octet II contains 
codon families with varying degeneracy.

Note: Octet groups follow the same partitioning patterns as 
the All code section, restricted to codons within their respective octets.

#### Columns

- `Group_Name` — descriptive name of the group
- `Group_ID` — unique integer identifier for the codon group
- `Twin_Group_ID` — identifier of the twin group sharing identical amino acid composition, or empty string if no twin exists
- `Code_Section` — partition of the genetic code to which the group belongs:
"All code" (Group_ID 1–11), "Octet I" (Group_ID 12–22), or "Octet II" (Group_ID 23–33).
- `Group_Size` — number of codons in the group
- `Codon_List` — semicolon-separated list of DNA codons in the group
- `Amino_Acid_List` — amino acid sequence encoded by the codon group, using single-letter IUPAC notation; asterisks (*) denote stop codons.

### key_parameters.csv

This dataset defines ten parametric keys (key0–key9), each of
which specifies nucleon values assigned to the four service
codons of the standard genetic code (the start codon ATG and the
three stop codons TAA, TAG, TGA). Two of these keys, key0 and
key1, are analyzed in the accompanying preprint as the two
principal parametrizations; key0 is the naive reading, in
which stop codons contribute zero and ATG is treated as ordinary
methionine, and key1 is the symmetrization, in which stop codons
and ATG are assigned values derived analytically from the joint
conditions of Keto/Amino balance and divisibility by 37. The
remaining keys key2–key9 are reference assignments from the
exploratory stage and are not used to obtain the preprint's
results.

#### Purpose

Each parameter set represents a different configuration of nucleon counts assigned to:
- The start codon (ATG, encoding Methionine)
- The stop codons (TAA, TAG, TGA)

The keys affect only sums over groups that contain service codons; sums over
the service-excluded pool do not depend on them. Only key0 and key1 are used to
obtain the preprint's results.

#### Key sets

key0 — **naive reading**. Start codon ATG is assigned the
standard methionine nucleon values; the three stop codons are
assigned zero nucleon values in all parameters. Key 0 is not
identical to the service-excluded pool: all 64 positions are
retained, and ATG contributes the values of methionine.

key1 — **symmetrization**. Start codon ATG is assigned
`(P, N) = (1, 0)`; each of the three stop codons is assigned
`(P, N) = (37, 37)`. These values are derived analytically in
the preprint from the joint conditions of Keto/Amino balance of
the complete table and divisibility of the total P and N sums
by 37. Under the assumption that the three stop codons share a
common parameter pair, Key 1 is the unique minimal non-negative
integer solution of this system; minimality means the smallest
total contribution of the service codons, determined separately
for protons and for neutrons.

key2–key9 — additional parametric keys not analyzed in the main
text of the preprint. Included in the dataset for reference and
for readers who wish to explore alternative configurations.

#### Standard nucleon values

Methionine (product of start codon ATG):
- Side-chain: 75 nucleons
- Backbone: 74 nucleons
- Protons: 80
- Neutrons: 69

#### Column structure

Modification columns (Mod_*):

Integer offsets applied to standard values.

For start codon (ATG):

Final_Value = Standard_Methionine + Mod_Value

For stop codons (TAA, TAG, TGA):

Final_Value = 0 + Mod_Value = Mod_Value

(Note: In key0, stop codons have Mod_Value = 0, hence Final_Value = 0)

Final columns (Final_*):

Resultant nucleon counts used in symmetry calculations.

#### Data structure

Each parameter set (key0–key9) contains 4 rows:
- 1 row for start codon (ATG)
- 3 rows for stop codons (TAA, TAG, TGA)

Total: 40 data rows (10 keys × 4 codons)

#### Columns

- `Key_ID` — unique identifier (key0–key9)
- `Codon` — DNA codon (ATG, TAA, TAG, or TGA)
- `Mod_Side_Chain` — offset for side-chain nucleons
- `Mod_Backbone` — offset for backbone nucleons
- `Mod_Protons` — offset for proton count
- `Mod_Neutrons` — offset for neutron count
- `Final_Side_Chain` — resultant side-chain nucleon count
- `Final_Backbone` — resultant backbone nucleon count
- `Final_Protons` — resultant proton count
- `Final_Neutrons` — resultant neutron count

### ncbi_genetic_code_registry.csv

This dataset lists all genetic code variants currently recognized by the
National Center for Biotechnology Information (NCBI), including the
standard code and all known alternative codes.

The data were retrieved from the NCBI Taxonomy genetic codes page:
https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi

Each genetic code is identified by its translation table number
(transl_table), as used in GenBank feature annotations and
bioinformatics tools.

#### Translation table numbering

Translation table numbers are assigned by NCBI and are not contiguous.
Numbers 7, 8, 17, 18, 19, and 20 are absent from the current registry:
these entries were either never assigned or were subsequently withdrawn
and merged with other codes.

#### Amino acid string format

The column `Amino_Acids` contains the ncbieaa string as defined by NCBI.
This is a 64-character string in which each character represents the
translation product of one codon. The order of codons follows the
standard NCBI enumeration: TTT, TTC, TTA, TTG, TCT, TCC, ... (all 64
codons in T→C→A→G order at each position). An asterisk (*) denotes a
stop codon, except in context-dependent codes (transl_table 27, 28, 31)
where amino acid letters are used instead (see below).

#### The Bacterial, Archaeal and Plant Plastid Code (transl_table=11)

This code is identical to the Standard Code (transl_table=1) in its
amino acid assignments and stop codons. It is listed as a separate entry
because bacteria, archaea, and plant plastids use an extended set of
start codons: in addition to ATG, the codons TTG, CTG, ATT, ATC, ATA, and
GTG can initiate translation in these organisms.

#### Context-dependent stop codons (transl_table=27, 28, 31)

Three codes in this dataset — Karyorelict Nuclear (27), Condylostoma
Nuclear (28), and Blastocrithidia Nuclear (31) — contain no asterisk (*)
in their `Amino_Acids` string and have `Stop_Context_Dependent` set to
True. This is not an error.

These codes use context-dependent decoding: certain codons are read as
an amino acid in the middle of a protein-coding sequence, and as a stop
signal at the end of a gene. NCBI records an amino acid letter (Q, W,
or E) rather than * in the ncbieaa string to prevent translation tools
from incorrectly truncating proteins at these positions.

The actual stop codons for these organisms are listed in the
`Stop_Codons` column of this dataset. On the NCBI source page,
positions corresponding to these codons are marked with an asterisk (*)
in the Starts line.

#### Columns

- `Transl_Table` — NCBI translation table number
- `Code_Name` — full name of the genetic code as given by NCBI
- `Amino_Acids` — 64-character ncbieaa string representing the
  translation product of each codon in standard NCBI order; asterisk
  (*) denotes a stop codon, except in context-dependent codes
  (transl_table 27, 28, 31) where amino acid letters are used instead
  (see Context-dependent stop codons section above)
- `Stop_Codons` — comma-separated list of codons that function as
  stop signals in this code
- `Stop_Context_Dependent` — boolean flag indicating whether the code
  uses context-dependent stop codon decoding; True for transl_table
  27, 28, and 31, False for all other codes
  
### deficit_models_analysis.csv

This dataset provides a comparative arithmetic analysis of
the service-excluded pool across all genetic
code variants recognized by NCBI (27 translation tables,
numbered 1–33, with gaps). Two structurally distinct tests
are tabulated:

(1) the neutron deficit of the service-excluded pool relative to
three reference anchors derived from Octet I (the constant
3700, the structural T(Octet I), and the functional
T(Octet I)). For the standard code all three deficits
equal 111 = 3·37.

(2) the residue of the pool's proton sum modulo 37,
without reference to any Octet I-based anchor. For the
standard code this residue is 36 ≡ −1 (mod 37): the sum
4180 = 113·37 − 1 lies one unit below a multiple of 37.
Proton parity excludes the odd multiple 113·37, as it
excludes |δP| = 37 for any pair of canonical amino acids,
but it determines neither the direction nor the size of the
deviation.

The two tests reflect different aspects of how the
standard code's service-excluded pool aligns with the 37-lattice: the
neutron test through dimensional matching against the
Octet I scale, the proton test through residue analysis
alone.

This dataset is generated by `reproduce.py` from
`amino_acids_nucleons.csv` and `ncbi_genetic_code_registry.csv`
together with the other seventeen computed datasets in this
repository. See the "The reproducibility script `reproduce.py`"
section above for details on how to regenerate it.

#### Sense codons excluding the ATG initiator

The columns `N_Pure` and `Pure_Codons_Count` describe the Model 1 pool.
Both models exclude ATG in its initiator role (a convention of this work);
at internal positions it encodes methionine. Other potential start codons,
such as GTG and TTG, contribute their elongation amino acid values
when included in the pool for the selected model.

Stop codons are taken from the `Stop_Codons` column of
`ncbi_genetic_code_registry.csv` rather than inferred from the
`Amino_Acids` string.

The excluded codons are therefore:
- all codons listed in the `Stop_Codons` column for each translation table
- one ATG initiator codon

The codon count is thus defined as:

Pure_Codons_Count = 64 − Stop_Count − 1

where Stop_Count is the number of codons listed in the `Stop_Codons`
column of `ncbi_genetic_code_registry.csv` for the given translation
table.

In the preprint, this 60-codon set of the standard code is called
the service-excluded pool $\mathcal{C}_{\mathrm{SE}}$ (identifier
`pool60`), and its sums are written $N(\mathcal{C}_{\mathrm{SE}})$
and $P(\mathcal{C}_{\mathrm{SE}})$; the dataset columns with the
`_Pure` suffix (`N_Pure`, `P_Pure`, `N_Keto_Pure`, `P_Amino_Pure`,
and so on) hold the same sums over the pool of each table. In this
README, *sense codons* has its usual meaning of non-stop codons,
ATG included; the preprint does not use the term for the pool.

The codon order used for the `Amino_Acids` string follows the standard
NCBI enumeration described in the `ncbi_genetic_code_registry.csv`
section of this README.

Neutron counts for each amino acid are taken from
`amino_acids_nucleons.csv`.

#### Identical N_Pure values in codes 1, 11, and 28

Three translation tables yield the same N_Pure value (3589) and the same
deficit (111). This follows directly from the methodology above.

Code 11 (Bacterial, Archaeal and Plant Plastid) has an amino acid
mapping identical to the Standard Code. Since alternative start codons
are not excluded, its service-excluded pool matches that of Code 1.

Code 28 (Condylostoma Nuclear) has three context-dependent stop codons
(TAA, TAG, TGA). Once these are excluded alongside ATG, the resulting
set of included codons becomes identical to the set used in the Standard
Code analysis.

#### Treatment of context-dependent stop codons (transl_table 27, 28, 31)

Three genetic codes use context-dependent decoding, where certain codons
function as amino acids in mid-sequence and as stop signals at the end
of a gene. Two models are evaluated for these codes.

Model 1 (`N_Pure`): codons listed in the `Stop_Codons` column are
excluded from the pool even if they encode an amino acid in
the `Amino_Acids` string. This is the primary model used throughout the
analysis.

Model 2 (`N_Pure_Alt`): context-dependent codons are treated as sense
codons and included, consistent with their elongation capacity. For all
other codes, `N_Pure_Alt` is identical to `N_Pure`.

The same convention applies to the proton-side columns `P_Pure` and `P_Pure_Alt`.

#### Octet I models

In the Standard Code, Octet I consists of 8 fully 4-fold degenerate
codon families (32 codons) with a total nucleon count (protons + neutrons)
of 3700. Since alternative codes may reassign codon meanings, two models
of Octet I are evaluated.

`Octet1_Struct_T` — the total nucleon count (protons + neutrons) of the
32 codons occupying the 8 fixed structural positions of Octet I (codon
families GC, CG, GG, CC, AC, GT, CT, TC), regardless of their amino acid
assignment in the specific code.

`Octet1_Func_T` — the total nucleon count (protons + neutrons) of all
fully 4-fold degenerate codon families present in the specific code,
regardless of their position in the codon table. A codon family is
defined by its first two nucleotides (e.g. GCN); each family consists
of the four codons obtained by varying the third nucleotide (e.g. GCT,
GCC, GCA, GCG). A family is considered 4-fold degenerate if all four of
its codons encode the same amino acid and none is a stop codon.

#### Deficit calculations

Three deficit values are computed to evaluate the stability of the
relationship Octet_T − N_Pure = X across all codes, where Octet_T is
the total nucleon count (protons + neutrons) of Octet I and N_Pure is
the total neutron count of the sense codons excluding the ATG initiator.

`Deficit_vs_3700` — deficit against the theoretical constant 3700,
equal to the Octet I total nucleon count in the Standard Code
(3700 − N_Pure).

`Deficit_vs_Struct` — deficit relative to the structural Octet I total
nucleon count of the specific code (Octet1_Struct_T − N_Pure).

`Deficit_vs_Func` — deficit relative to the functional Octet I total
nucleon count of the specific code (Octet1_Func_T − N_Pure).

The same three deficits are also provided for Model 2 as
`Deficit_vs_3700_Alt`, `Deficit_vs_Struct_Alt`, and
`Deficit_vs_Func_Alt`.

#### Proton residue calculations

Unlike the neutron deficit test described above, the proton
residue test makes no reference to Octet I. It records the
residue of the pool's proton sum modulo 37, computed
directly from `P_Pure` (Model 1) or `P_Pure_Alt` (Model 2):

`P_Pure_mod37` = `P_Pure` mod 37
`P_Pure_Alt_mod37` = `P_Pure_Alt` mod 37

For the standard code, `P_Pure_mod37` equals 36, which
corresponds to −1 modulo 37 (the dataset records the
non-negative representative). The preprint discusses this
one-unit deviation together with proton parity: because every
canonical amino acid has an even proton count, the pool sum
cannot equal the odd multiple 113·37, and |δP(Trp, Ile)|
cannot equal 37. Parity imposes only this constraint: that the
global sum and the local difference both lie one unit below a
multiple of 37 follows from the specific nucleon counts, and
neither fact follows from the other.

The distribution of `P_Pure_mod37` across NCBI tables
identifies which alternative codes preserve this −1 mod 37
alignment and which do not. As with the neutron deficit test,
results under Model 2 are recorded in `P_Pure_Alt_mod37`.

#### Columns

- `Transl_Table` — NCBI translation table number
- `Code_Name` — full name of the genetic code as given by NCBI
- `Pure_Codons_Count` — number of sense codons excluding the ATG
  initiator, under Model 1 (64 − Stop_Count − 1, where Stop_Count
  includes context-dependent stop codons for transl_table 27, 28,
  and 31)
- `Pure_Codons_Count_Alt` — number of sense codons excluding the ATG
  initiator, under Model 2; identical to `Pure_Codons_Count` for all
  codes except transl_table 27, 28, and 31, where it equals 63
- `N_All` — total neutron count for all 64 codons using the `Amino_Acids`
  string (ncbieaa) from `ncbi_genetic_code_registry.csv`; codons
  explicitly marked as asterisk (*) contribute zero; all other codons
  contribute the neutron count of their corresponding amino acid as
  defined in `amino_acids_nucleons.csv`; for context-dependent codes
  (transl_table 27, 28, 31), codons that function as context-dependent
  stops are represented by their amino acid letter (e.g. 'Q' or 'W')
  and contribute their full neutron count
- `N_Pure` — total neutron count of sense codons excluding the ATG
  initiator (Model 1: context-dependent stop codons excluded)
- `N_Pure_Alt` — total neutron count of sense codons excluding the ATG
  initiator (Model 2: context-dependent stop codons included as sense
  codons); identical to `N_Pure` for all codes except transl_table 27,
  28, and 31
- `Octet1_Struct_T` — total nucleon count (protons + neutrons) of the
  8 fixed structural Octet I families
- `Octet1_Func_T` — total nucleon count (protons + neutrons) of all
  4-fold degenerate families in the specific code
- `Deficit_vs_3700` — deficit evaluated against the constant 3700
  (Model 1)
- `Deficit_vs_Struct` — deficit evaluated against the structural Octet I
  total nucleon count (Model 1)
- `Deficit_vs_Func` — deficit evaluated against the functional Octet I
  total nucleon count (Model 1)
- `Deficit_vs_3700_Alt` — deficit evaluated against the constant 3700
  (Model 2)
- `Deficit_vs_Struct_Alt` — deficit evaluated against the structural
  Octet I total nucleon count (Model 2)
- `Deficit_vs_Func_Alt` — deficit evaluated against the functional Octet
  I total nucleon count (Model 2)
- `P_All` — total proton count for all 64 codons, computed analogously
  to `N_All` (codons marked as asterisk contribute zero; all others
  contribute the proton count of their amino acid)
- `P_Pure` — total proton count of sense codons excluding the ATG
  initiator (Model 1)
- `P_Pure_Alt` — total proton count of sense codons excluding the ATG
  initiator (Model 2); identical to `P_Pure` for all codes except
  transl_table 27, 28, and 31
- `P_Pure_mod37` — residue of `P_Pure` modulo 37; for the standard code
  this is 36 ≡ −1 (mod 37): the sum lies one unit below a multiple of
  37. Proton parity excludes the odd multiple 113·37 but determines
  neither the direction nor the size of the deviation (see "Proton
  residue calculations" above). The distribution of this residue across
  NCBI tables shows which alternative codes preserve this −1 mod-37
  alignment and which do not.
- `P_Pure_Alt_mod37` — residue of `P_Pure_Alt` modulo 37 (Model 2);
  identical to `P_Pure_mod37` for all codes except transl_table 27, 28,
  and 31

### keto_amino_balance_models.csv

This dataset reports the Keto/Amino partition of the service-excluded pool across all genetic code variants recognized by NCBI (27 translation tables, numbered 1–33, with gaps), in both neutron and proton quantities, under the same two pool models as `deficit_models_analysis.csv`.

The third codon position partitions all 64 codons into two halves of
32 codons each: the `Keto` half (third position is G or T) and the
`Amino` half (third position is A or C). For each NCBI table, the
neutron and proton sums of each half are computed over the
service-excluded pool only: service codons are excluded from both sums. Under
Model 1, the excluded service codons are all codons listed in the
`Stop_Codons` column plus the ATG initiator; under Model 2, only
unconditional stop codons — those marked `*` in the `Amino_Acids`
string — are excluded alongside the ATG initiator, so that
context-dependent codons return to the pool. The two models coincide
for every table that declares no context-dependent stop. This is the
same exclusion convention used in `deficit_models_analysis.csv`. In
the present registry all three context-dependent tables (27, 28, 31)
declare no unconditional stop at all, so Model 2 excludes only ATG for
them; deriving the set from the `*` markers rather than from a
per-table flag keeps the convention well defined should a future table
declare both kinds at once.

For the standard code, the Keto/Amino differences in the service-excluded pool are
N_Keto − N_Amino = 37 and P_Keto − P_Amino = 36. Across the NCBI tables, this signature partitions the codes into those that preserve
the (37, 36) signature and those that perturb it.

#### Columns

- `Transl_Table` — NCBI translation table identifier (1..33, with gaps)
- `Code_Name` — full name of the genetic code variant
- `N_Keto_Pure` — neutron sum of the Keto half (third position G or T)
  of the service-excluded pool under Model 1
- `N_Amino_Pure` — neutron sum of the Amino half (third position A or C)
  of the same pool under Model 1
- `N_Diff_Pure` — `N_Keto_Pure − N_Amino_Pure` (Model 1)
- `P_Keto_Pure` — proton sum of the Keto half of the same pool under
  Model 1
- `P_Amino_Pure` — proton sum of the Amino half of the same pool under
  Model 1
- `P_Diff_Pure` — `P_Keto_Pure − P_Amino_Pure` (Model 1)
- `N_Keto_Pure_Alt`, `N_Amino_Pure_Alt`, `N_Diff_Pure_Alt`,
  `P_Keto_Pure_Alt`, `P_Amino_Pure_Alt`, `P_Diff_Pure_Alt` — the
  corresponding quantities under Model 2; identical to the Model 1
  versions for all codes except transl_table 27, 28, and 31

### service_codon_balance_comparison.csv

This dataset determines minimal formal assignments to the service
codons of each table and pool model. For each of P and N separately,
it compensates the difference between the third-position Keto/Amino
halves. Assignments are computed under balance alone and with the
additional requirement that the global sums be divisible by 37.
The 27 tables and two models produce 54 rows, one per table–model
combination. The number of service positions is the selected model's
stop-position count plus the ATG position.

#### The two procedures

For each quantity `Q` in {P, N} independently, write `Q_pool` for the
service-excluded pool total of the table under the model in question,
`d_Q` for `Q_pool(Keto) − Q_pool(Amino)`, and `s_K`, `s_A` for the
numbers of stop positions falling in the Keto and Amino branches, with
`S = s_K + s_A`. Let `y` be the shared value of `Q` carried by every
stop codon and `x` the separate value carried by ATG, which lies in the
Keto branch. Balancing the two halves requires

    d_Q + s_K*y + x − s_A*y = 0,     hence   x = (s_A − s_K)*y − d_Q

and the quantity minimised is the total added contribution

    C_Q = S*y + x = 2*s_A*y − d_Q.

The `Bal_` columns report the minimal solution under balance,
non-negativity and integrality alone. The `Mod_` columns report the
minimal solution when `(Q_pool + C_Q) % 37 == 0` is imposed as well.
Proton and neutron components are solved independently. Equality
between proton and neutron stop parameters and specific ATG parameter
values are not prescribed.

#### Statuses

Solvability differs between the two quantities, so each is given its
own status:

- `unique` — a single minimal assignment of the existing parameters;
- `total_only` — several minimal assignments sharing one total
  contribution and one resulting sum. Assignment cells are left empty
  so that no arbitrary representative is presented as the solution;
- `none` — no admissible solution exists.

An empty numeric cell always means "not defined"; zero is never used to
denote absence. If the selected model has no stop positions, the stop
parameter does not exist and its field remains empty. The ATG parameter
is filled only when the status of the corresponding component and
procedure is `unique`. Boolean columns are left empty rather than set to
`False` when the underlying result is undefined.

#### Reading the standard code

Under Model 1 the standard code gives, for the balance alone,
`(P, N) = (36, 37)` to each stop codon and `(0, 0)` to ATG, producing
`P = 4288` and `N = 3700`. The neutron total is already divisible by 37
and already equal to the nucleon sum of the code's own structural
Octet I, although neither was required. Imposing divisibility raises the
assignment to `(37, 37)` and `(1, 0)`, producing `P = 4292`: four
protons and no neutrons, that is one proton added to each of the four
service codons. The `Cost_P` and `Cost_N` columns record exactly this
difference.

#### Columns

- `Transl_Table` — NCBI translation table identifier (1..33, with gaps)
- `Code_Name` — full name of the genetic code variant
- `Model` — service-excluded pool model, 1 or 2
- `Stop_Count` — number of stop positions treated as service codons
  under this model
- `Stops_Keto`, `Stops_Amino` — how those positions divide between the
  branches (third position G or T, versus A or C)
- `Octet1_Struct_T` — nucleon sum of the eight structural Octet I
  families under this table's amino acid assignments

For each procedure, with the prefix `Bal_` (balance only) or `Mod_`
(balance and divisibility):

- `Stop_P`, `Stop_N` — value carried by each stop codon
- `Start_P`, `Start_N` — value carried by ATG
- `Added_P`, `Added_N` — total added contribution `C_Q`
- `P_All`, `N_All` — resulting totals for the full 64-codon table
- `Status_P`, `Status_N` — `unique`, `total_only` or `none`
- `N_Diff_Octet1_Struct` — `N_All − Octet1_Struct_T`
- `N_All_eq_Octet1_Struct` — whether that difference is zero

Remaining columns:

- `Bal_P_Divisible37`, `Bal_N_Divisible37` — whether the total reached
  under the balance alone is divisible by 37, that is, whether
  divisibility arises without being imposed
- `Cost_P`, `Cost_N` — `Mod_Added_Q − Bal_Added_Q`, filled only where
  both procedures are solvable
- `Mod_Stop_Params_Equal` — whether the proton and neutron stop parameters
  coincide under the divisibility procedure; computed only where stop positions
  exist and both components are uniquely determined

The pool halves themselves are not duplicated here. They are the
columns of `keto_amino_balance_models.csv`: `N_Keto_Pure`,
`N_Amino_Pure`, `P_Keto_Pure`, `P_Amino_Pure` for Model 1 and the
`_Alt` variants for Model 2. The two datasets are intended to be read
together.

The prefix `Mod` names the procedure that imposes divisibility; it does
not imply that any solution it returns is the Key 1 assignment of the
standard code.

### Pool60 group datasets

The four `pool60_*` files describe the same 33 groups as the Key 0/Key 1
files after removing ATG, TAA, TAG, and TGA from every group:

- `pool60_nucleon-data.csv` contains `T`, `P`, `N`, and `Delta_P_N`;
- `pool60_divisibility-37.csv` contains their `q*37+r` expressions;
- `pool60_equalities.csv` enumerates equalities between group quantities;
- `pool60_ratios.csv` contains six exact reduced ratios and their decimal
  approximations.

Their column schemas and sorting rules match the corresponding Key 0/Key 1
files documented below. The essential difference is `Group_Size`, which is
recomputed after the four service codons are excluded. These files do not use
`key_parameters.csv` when calculating group totals and are therefore
independent of the selected key.

### key0_nucleon-data.csv and key1_nucleon-data.csv

This description applies to both files. Both files share an identical
column structure; nucleon values differ across files due to different
start and stop codon assignments specified by each key.

This dataset reports the fundamental nucleon composition of the 33 codon
groups defined in `codon_groups.csv`, computed under the parameter
configuration of the corresponding key.

#### Computation

Each row corresponds to one codon group. Nucleon values are computed by
iterating over all codons in the group, retrieving the strictly defined
parameters of the encoded amino acid's empirical formula for each codon,
and summing the results across the group.

The contribution of the start codon (ATG) and stop codons (TAA, TAG, TGA)
is determined by the active key. In the reference configuration (key0),
stop codons contribute zero to all nucleon quantities. Alternative keys
(e.g., key1) assign specific non-zero parameter values to start and/or
stop codons; these configurations are explicitly defined in the study.

#### Nucleon quantities

Four nucleon quantities are reported for each group; only two of
them are independent, since T = P + N and Δ = P − N:

`Total_Nucleons` — total nucleon count, defined as:

T = P + N

where P is the total proton count (sum of atomic numbers of all atoms)
and N is the total neutron count (computed for the most abundant stable
isotopes of each element).

`Delta_P_N` — proton–neutron difference:

Δ = P − N

For sums of amino-acid contributions this value equals the number of
hydrogen atoms, because ¹H is the only isotope used whose proton and
neutron counts differ. No such interpretation is claimed for the formal
Key 1 contributions of service codons.

#### Columns

- `Group_Name` — descriptive name of the codon group
- `Group_ID` — unique integer identifier of the codon group
- `Twin_Group_ID` — identifier of the twin group sharing identical amino
  acid composition, or empty string if no twin exists
- `Code_Section` — partition of the genetic code to which the group
  belongs: "All code" (Group_ID 1–11), "Octet I" (Group_ID 12–22),
  or "Octet II" (Group_ID 23–33)
- `Group_Size` — number of codons in the group
- `Total_Nucleons` — total nucleon count (P + N)
- `Protons` — total proton count (P)
- `Neutrons` — total neutron count (N)
- `Delta_P_N` — proton–neutron difference (P − N)

### key0_divisibility-37.csv and key1_divisibility-37.csv

This description applies to both files. Both files share an identical
column structure; values differ across files due to different start and
stop codon assignments specified by each key.

This dataset reports the divisibility by 37 of the four fundamental
nucleon quantities for each of the 33 codon groups. The source values
are taken directly from the corresponding `_nucleon-data.csv` file for
the same key.

#### Purpose

The dataset makes the divisibility structure of nucleon quantities
immediately visible without requiring additional arithmetic. Rather than
storing raw integer values (which are already present in the
`_nucleon-data.csv` files), each cell encodes the result of Euclidean
division by 37, allowing the reader to identify exact divisibility and
remainder at a glance.

#### Expression format

Each cell contains a string expression of one of the following forms:

- `q*37` — if the value is exactly divisible by 37, where q is the
  integer quotient
- `q*37+r` — if the value is positive and not exactly divisible by 37,
  where q is the integer quotient and r is the remainder (1 ≤ r ≤ 36)

Exceptions to this format:

- Positive values less than 37 are recorded as plain integers.
- All negative values are recorded as plain integers to avoid the
  ambiguity of modulo operations on negative numbers across different
  programming languages.

The original nucleon value can be recovered from any expression by
evaluating it arithmetically.

#### Columns

- `Group_Name` — descriptive name of the codon group
- `Group_ID` — unique integer identifier of the codon group
- `Twin_Group_ID` — identifier of the twin group sharing identical amino
  acid composition, or empty string if no twin exists
- `Code_Section` — partition of the genetic code to which the group
  belongs: "All code" (Group_ID 1–11), "Octet I" (Group_ID 12–22),
  or "Octet II" (Group_ID 23–33)
- `Group_Size` — number of codons in the group
- `Total_mod37` — divisibility expression for total nucleon count
- `Protons_mod37` — divisibility expression for proton count
- `Neutrons_mod37` — divisibility expression for neutron count
- `Delta_mod37` — divisibility expression for proton–neutron difference

### key0_equalities.csv and key1_equalities.csv

This description applies to both files. Both files share an identical
column structure; the set of recorded equalities differs across files
due to different start and stop codon assignments specified by each key.

This dataset records all observed numerical equalities between nucleon
quantities across codon groups, under the parameter configuration of the
corresponding key. Each row represents one equality: a single numerical
value shared by a source quantity and a target quantity belonging to two
(possibly distinct) codon groups. A group may appear as both source and
target in the same row when a quantity of a group equals a different
quantity of the same group.

#### Match types

The column `Match_Type` classifies each equality by the relationship
between the compared parameters:

- DIFF_PARAM — the source and target groups are of different
  sizes (different levels), regardless of whether the two
  nucleon quantities involved are of the same type or of
  different types (e.g., Neutrons of a size-32 group equals
  Total_Nucleons of a size-16 group).
- CROSS_PARAM — the source and target groups are of the same
  size, and the two sides involve different nucleon quantities
  (e.g., Protons of group A equals Neutrons of group B, where
  A and B have the same Group_Size).
- SAME_PARAM — the source and target groups are of the same
  size, and both sides involve the same nucleon quantity
  (e.g., Protons of group A equals Protons of group B).

#### Directionality

The script traverses groups in increasing `Group_ID` order, so
`Source_ID ≤ Target_ID`. The IDs coincide when two quantities of the
same group are compared. The order has only a computational meaning.

#### Columns

- `Nucleon_Value` — the shared numerical value of the equality
- `Match_Type` — classification of the equality: `SAME_PARAM`,
  `CROSS_PARAM`, or `DIFF_PARAM`
- `Source_Section` — code section of the source group
- `Source_ID` — integer identifier of the source group
- `Source_Name` — descriptive name of the source group
- `Source_Parameter` — nucleon quantity of the source
- `Target_Parameter` — nucleon quantity of the target
- `Target_Name` — descriptive name of the target group
- `Target_ID` — integer identifier of the target group
- `Target_Section` — code section of the target group

### key0_ratios.csv and key1_ratios.csv

This description applies to both files. Both files share an identical
column structure; values differ across files due to different start and
stop codon assignments specified by each key.

This dataset reports pairwise ratios of the four fundamental nucleon
quantities for each of the 33 codon groups. The source values are taken
directly from the corresponding `_nucleon-data.csv` file for the same key.

#### Quantities and notation

The four nucleon quantities are abbreviated as follows throughout the
column names:

- T — Total_Nucleons
- P — Protons
- N — Neutrons
- Delta — Delta_P_N

The dataset reports 6 ratios, covering every unordered pair of the four
quantities exactly once. For each pair, the direction of division is
fixed by the definitions above (e.g., P/T is reported, not T/P).

#### Dual representation

The six exact fractions appear first, followed by the six decimal
approximations in the same ratio order.

`_Rational` columns contain the exact value as a fully reduced fraction
string of the form `"p/q"`, where p and q are coprime integers. This
representation is exact and lossless.

`_Ratio` columns contain the decimal approximation of the corresponding
fraction, rounded to four decimal places.

#### Columns

- `Group_Name` — descriptive name of the codon group
- `Group_ID` — unique integer identifier of the codon group
- `Twin_Group_ID` — identifier of the twin group sharing identical amino
  acid composition, or empty string if no twin exists
- `Code_Section` — partition of the genetic code to which the group
  belongs: "All code" (Group_ID 1–11), "Octet I" (Group_ID 12–22),
  or "Octet II" (Group_ID 23–33)
- `Group_Size` — number of codons in the group
- `P_T_Rational`, `P_T_Ratio` — Protons / Total_Nucleons
- `N_T_Rational`, `N_T_Ratio` — Neutrons / Total_Nucleons
- `Delta_T_Rational`, `Delta_T_Ratio` — Delta_P_N / Total_Nucleons
- `P_N_Rational`, `P_N_Ratio` — Protons / Neutrons
- `Delta_P_Rational`, `Delta_P_Ratio` — Delta_P_N / Protons
- `Delta_N_Rational`, `Delta_N_Ratio` — Delta_P_N / Neutrons


### position_axis_analysis.csv

Output of `controls.py` (not part of the `reproduce.py` pipeline). The three
chemical axes (Keto/Amino, Strong/Weak, Purine/Pyrimidine) are applied to the
first, second, and third codon position in turn, under the service-excluded
pool, Key 0, and Key 1, giving 3 positions × 6 axis groups × 3 counting modes
= 54 rows. The four `*_mod37` columns give each nucleon quantity reduced
modulo 37, so that a value of 0 marks divisibility by 37.

#### Columns

- `Position` — codon position at which the axis is applied (1, 2, or 3)
- `Axis` — name of the axis group: Keto, Amino, Strong, Weak, Purine, or
  Pyrimidine
- `Members` — the two nucleotides defining the group at that position
  (e.g. `{G, T}`)
- `Pool` — counting mode: `sense` (legacy machine name: ATG, TAA, TAG, and
  TGA excluded), `key0` (service codons at their Key 0 values: stop codons
  (0,0), ATG with methionine counts), or `key1` (service codons at their
  Key 1 values)
- `Group_Size` — number of codons counted in the group under that mode
- `Total_Nucleons`, `Protons`, `Neutrons`, `Delta_P_N` — the four nucleon
  quantities summed over the group
- `Total_mod37`, `Protons_mod37`, `Neutrons_mod37`, `Delta_mod37` — the same
  quantities reduced modulo 37 (0 means divisible by 37)

### prime_divisibility_scan.csv

Output of `controls.py`: 25 primes up to 97 × 3 sets = 75 rows.
Each set is counted over all T/P/N/Δ instances and distinct nonzero values.
`param_independent` contains the 17 complete groups with no service codon;
`key0` and `key1` contain all 33 groups under the respective key.
The ratio `Divisible_Distinct / Expected_Distinct` is pk/m, where
m=`Total_Distinct` and k=`Divisible_Distinct`. This descriptive comparison
with the 1/p benchmark is not a p-value: its range is bounded by p and its
step is p/m. Duplicates and algebraic dependencies need separate treatment.
Prime powers impose additional divisibility conditions and are outside the
scan. Absence of multiples of 37² in these sets was checked separately.

#### Columns

- `Value_Set` — `param_independent`, `key0`, or `key1`
- `Prime` — the prime tested
- `Divisible_All` — number of group quantities (counting every group instance)
  divisible by the prime
- `Total_All` — total number of group quantities in the value set
- `Divisible_Distinct` — number of distinct nonzero quantity values divisible by
  the prime
- `Total_Distinct` — total number of distinct nonzero quantity values
- `Expected_Distinct` — `Total_Distinct / Prime`, an exact reduced fraction
  for the uniform-residue benchmark, not an expectation over random codes
- `Divisible_Distinct_OddCores` — number of distinct odd cores among
  divisible values after all factors of 2 are removed. Copies v, 2v, 4v
  collapse; independence of the remaining quantities is not established.
  Under Key 0, 37 has ten cores; 73 and 61 have one each: 73 and 549.

### position_asymmetry_ncbi.csv

Output of `controls.py` (not part of the `reproduce.py` pipeline). For each of
the 27 NCBI translation tables, the Keto/Amino functional-group axis
(`{G, T}` versus `{A, C}`) asymmetry in the service-excluded pool — the value
on the Keto side minus the value on the Amino side — is computed for all four
nucleon quantities at each of the three codon positions under two parallel
pool models. Model 1
excludes ATG and every codon listed in the table's `Stop_Codons` field,
including context-dependent stops. Model 2 excludes ATG and only positions
marked `*` in `Amino_Acids`, thereby returning context-dependent stop codons to
the pool with their amino-acid assignments. The models differ only for Tables
27, 28, and 31 in the fixed registry snapshot. Thus 27 tables × 2 models ×
3 positions = 162 rows.

Under Model 1, the full three-position signature occurs for Tables 1, 11, and
28; under Model 2 it occurs for Tables 1 and 11. Table 28 is not an independent
replication under Model 1, because exclusion of its three context-dependent
stops makes its analyzed pool identical to that of the standard code. No table
with a non-equivalent analyzed pool reaches all three positions in either
model. Since the NCBI tables are evolutionarily related rather than independent
samples, this documents specificity among natural codes rather than
improbability under a null model.

The N/T/N pattern across positions was selected post hoc.
`Position_Has_Div37` and `Positions_With_Div37` have a broader definition:
they count divisibility of at least one of the four differences. They do
not encode the specific N/T/N sequence. In this registry, the two conditions
give the same list of tables passing all three positions.

#### Columns

- `Transl_Table` — NCBI translation table number
- `Code_Name` — NCBI name of the translation table
- `Pool_Model` — service-excluded-pool convention (`Model_1` or `Model_2`)
- `Position` — codon position (1, 2, or 3)
- `Keto_minus_Amino_T`, `Keto_minus_Amino_P`, `Keto_minus_Amino_N`,
  `Keto_minus_Amino_Delta` — the Keto-minus-Amino asymmetry for the total
  nucleon, proton, neutron, and proton–neutron-difference quantities
- `T_mod37`, `P_mod37`, `N_mod37`, `Delta_mod37` — the same asymmetries reduced
  modulo 37 (0 means divisible by 37)
- `Position_Has_Div37` — 1 if at least one of the four asymmetries at this
  position is divisible by 37, else 0
- `Positions_With_Div37` — for this table and pool model, the number of codon
  positions (0–3) at which at least one asymmetry is divisible by 37; filtering
  on the value 3 selects Tables 1, 11, and 28 under Model 1 and Tables 1 and 11
  under Model 2

### representation_sensitivity.csv

Output of `controls.py`: 13 quantities × 3 representations = 39 rows.
The neutral free amino acid is the baseline; the peptide model subtracts
one water (10 protons, 8 neutrons) from each molecular formula; the zwitterion
has the same atoms as the baseline. These are uniform shifts $(s_P, s_N)$.
They preserve the molecular tryptophan–isoleucine differences and the
third-position Keto/Amino and Strong/Weak differences, whose groups each
contain 30 codons. The conclusion concerns the tested shifts, not arbitrary
molecular representations.

Absolute values change in the peptide model: pool N is 3109 ≡ 1 and P is
3580 ≡ 28 (mod 37). The Octet I nucleon sum minus the pool neutron sum in
that same representation is 3124−3109=15. In all three representations,
tryptophan–isoleucine differences remain 37 in N and 36 in P. The zwitterion
also preserves all absolute values; these are therefore not preserved only
by the neutral free form. For the full neutron sum, divisibility survives
when $60\cdot s_N \equiv 0 \pmod{37}$, equivalent to $s_N \equiv 0 \pmod{37}$.
The original proton sum 4180 is itself not divisible by 37.
Before writing the file, the script checks baseline N=3589, P=4180,
deficit=111, and the molecular differences 37/36.

The machine names `N_sense`, `P_sense`, and
`deficit_T_OctetI_minus_N_sense` refer to the service-excluded 60-codon pool.
They are retained for compatibility.

#### Columns

- `Representation` — the molecular representation (`free`, `peptide_residue`, `zwitterion`)
- `Delta_P`, `Delta_N` — the per-residue proton and neutron shift $(s_P, s_N)$ from the free amino acid
- `Anchor` — the quantity computed (e.g. `N_sense`, `dN_Trp_Ile`, `KetoAmino_dN`)
- `Class` — `absolute` (a sum or deficit that changes under a shift) or `relational` (a tested molecular or equal-size-group difference preserved under uniform shifts)
- `Value` — the integer value of the anchor under this representation
- `Value_mod37` — the value reduced modulo 37 (0 means divisible by 37)
- `Matches_Free` — whether this equals the free-amino-acid value; True for every relational anchor and every zwitterion anchor, False for the absolute peptide-residue anchors

### mc_significance.csv

Output of `mc_significance.py` (a seeded Monte Carlo, not part of the
`reproduce.py` pipeline). One row for each of the six statistical summaries
S1, S2, S3, S4sense, S4a, and S4b, recording the standard code's observed
value, the null mean, the tail count, the p estimate, and its Monte Carlo
uncertainty interval. 6 rows.

#### Columns

- `Statistic` — `S1`, `S2`, `S3`, `S4sense`, `S4a`, or `S4b`
- `Description` — what the statistic counts
- `Tail` — tail direction: an event for S1, `>=` for S2/S3, or `<=` for
  the three mean-distance statistics
- `Observed` — the standard code's numerical value
- `Null_Mean` — mean of the statistic over the random codes (for S1, the
  divisible fraction)
- `Tail_Count` — number of random codes at least as extreme as the standard code
- `P_MC` — tail-probability estimate
  `(Tail_Count + 1) / (N_Trials + 1)`
- `CI_Low`, `CI_High` — lower and upper bounds of the 95% Monte Carlo
  uncertainty interval
- `N_Trials` — number of random codes drawn
- `Seed` — random seed used (fixed, for reproducibility)

### mc_sensitivity.csv

Output of `mc_sensitivity.py`: six rows, three statistics in two models.
This is a supplementary exploratory analysis, separate from
`mc_significance.csv` and the deterministic pipeline.

#### Columns

- `Null_Model` — `relabel20` or `fixed_atg_met19`.
- `Statistic` — `S2`, `S4sense` or `S4pos`.
- `Tail` — `>=` for S2, `<=` for both mean-distance statistics.
- `Observed` — the standard code's value.
- `Null_Mean` — the mean statistic across random codes, weighting each code equally.
- `Null_SD` — the sample standard deviation across random codes (divisor M−1).
- `Tail_Count` — the number of tail hits.
- `P_MC` — `(Tail_Count+1)/(N_Trials+1)`.
- `CI_Low`, `CI_High` — the 95% Wilson interval for `Tail_Count/N_Trials`.
- `N_Trials`, `Seed` — the number of trials and the random seed.
- `Observed_Positive_Count` — the number of positive distances in the standard set of 132 (104); a diagnostic for the whole set, repeated for all three statistics.
- `All_Zero_Trials` — the number of random codes with all 132 distances zero; also repeated within a model.

### group_weight_sensitivity.csv

Output of `mc_sensitivity.py`: fourteen rows, seven per model. The same
statistics S2, S4sense and S4pos as in `mc_sensitivity.csv`, on the same
random codes, but with repeated groups counted once. This is a
supplementary post hoc analysis, separate from `mc_significance.csv` and
the deterministic pipeline.

#### Columns

- `Null_Model` — `relabel20` or `fixed_atg_met19`.
- `Statistic` — `S2`, `S4sense` or `S4pos`.
- `Group_Rule` — `identical_once` (groups of identical composition counted once) or `proportional_once` (groups of proportional composition also counted once).
- `Representative` — the group that represents a class: `any` for identical groups (their values are equal), `largest` or `smallest` for proportional ones.
- `N_Groups` — the number of groups counted: 7 for S2, 19 or 15 for the mean distances.
- `N_Values` — the number of quantities, `4 × N_Groups`.
- `Tail` — `>=` for S2, `<=` for both mean-distance statistics.
- `Observed` — the standard code's value.
- `Null_Mean` — the mean statistic across random codes, weighting each code equally.
- `Null_SD` — the sample standard deviation across random codes (divisor M−1).
- `Tail_Count` — the number of tail hits.
- `P_MC` — `(Tail_Count+1)/(N_Trials+1)`.
- `CI_Low`, `CI_High` — the 95% Wilson interval for `Tail_Count/N_Trials`.
- `N_Trials`, `Seed` — the number of trials and the random seed.
- `Observed_Positive_Count` — the number of positive distances among the standard code's `N_Values` quantities.
- `All_Zero_Trials` — the number of random codes with all `N_Values` distances zero.

### modulus_scan_sensitivity.csv

Output of `mc_sensitivity.py`: twelve rows — two models × two statistics
× three families of moduli. The correction of S2 and S4sense for the
choice of modulus; a supplementary post hoc analysis, separate from
`mc_significance.csv` and the deterministic pipeline. The method is
described in the section "Correction for the choice of modulus".

#### Columns

- `Null_Model` — `relabel20` or `fixed_atg_met19`.
- `Statistic` — `S2` or `S4sense`.
- `Moduli` — the family of moduli: `all_2_200`, `all_2_100` or `prime_2_97`.
- `N_Moduli` — the number of moduli in the family: 199, 99 or 25.
- `Tail` — `>=` for S2, `<=` for S4sense.
- `Observed_37` — the standard code's value at the modulus 37.
- `Tail_Count_37` — the number of random codes at least as extreme at 37; equal to `Tail_Count` of the same model and statistic in `mc_sensitivity.csv`.
- `P_Nominal_37` — `(Tail_Count_37+1)/(N_Trials+1)`.
- `Best_Modulus` — the standard code's best modulus in the family: the smallest tail, ties to the smaller modulus.
- `Observed_Best` — the standard code's value at the best modulus.
- `Best_Tail_Count` — the number of random codes at least as extreme at the best modulus.
- `P_Nominal_Best` — `(Best_Tail_Count+1)/(N_Trials+1)`.
- `Tail_Count` — the number b of random codes whose best tail in the family is no larger than the best tail of the standard code.
- `P_Corrected` — `(Tail_Count+1)/(N_Trials+1)`, the corrected probability.
- `CI_Low`, `CI_High` — the 95% Wilson interval for `Tail_Count/N_Trials`; approximate, since the threshold is estimated from the same sample.
- `N_Trials`, `Seed` — the number of trials and the random seed; the same as in `mc_sensitivity.csv`.

### equal_size_permutations.csv

Output of `equal_size_permutations.py`: seven rows, one per statistic. This
is an exact enumeration, not a Monte Carlo run; a supplementary post hoc
analysis, separate from `mc_significance.csv`, `mc_sensitivity.csv` and the
deterministic pipeline.

#### Columns

- `Null_Model` — `equal_size_fixed_atg_met`.
- `Statistic` — `S1`, `S2`, `S3`, `S4sense`, `S4pos`, `S4a` or `S4b`.
- `Tail` — `event` for S1, `>=` for S2 and S3, `<=` for the mean distances.
- `Observed` — the standard code's value.
- `Null_Mean` — the mean statistic over the equiprobable classes; for S1, the fraction of classes in which the event holds.
- `Tail_Classes` — the number of classes in the tail, including equality.
- `N_Classes` — the number of equiprobable classes (252).
- `Tail_Fraction` — the exact fraction `Tail_Classes / N_Classes`.
- `Permutations_Per_Class` — the number of permutations of the model in each class (1,036,800).
