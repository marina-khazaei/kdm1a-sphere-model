#!/usr/bin/env python3
"""Test whether ProtGPS compartment similarity discriminates known associations.

A similarity metric used to judge a protein set should score known positives
highly. This checks that against members of the LSD1-CoREST-HDAC complex, which
have co-crystal and reconstituted-complex evidence, and against the seed
proteins as a group.

It also tests whether the score tracks experimental evidence strength at all.

    python3 validate_proximity_metric.py KDM1A_compartment_master_table.csv \
                                         KDM1A_132proteins_with_sphere_tier.csv
"""
import csv, itertools, math, statistics, sys
from collections import Counter

csv.field_size_limit(10**9)

# Members of the LSD1-CoREST-HDAC complex with structural evidence.
POSITIVE_CONTROL = ["RCOR1", "HDAC1", "HDAC2", "HMG20B", "PHF21A"]


def cosine(a, b):
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(x * x for x in b))
    return sum(x * y for x, y in zip(a, b)) / (na * nb) if na and nb else None


def load(master_path):
    rows = {}
    with open(master_path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh):
            rows[r["gene_symbol"]] = r
    cols = [c for c in next(iter(rows.values())) if c.endswith("_Score")]
    return rows, cols


def main(master_path, tier_path):
    M, COMP = load(master_path)

    def vec(g):
        try:
            return [float(M[g][c]) for c in COMP]
        except (KeyError, ValueError):
            return None

    print(f"compartments: {len(COMP)}   proteins scored: {len(M)}")

    print("\n=== POSITIVE CONTROL: LSD1-CoREST-HDAC complex members ===")
    got = {g: vec(g) for g in POSITIVE_CONTROL if vec(g)}
    pairs = []
    for a, b in itertools.combinations(sorted(got), 2):
        c = cosine(got[a], got[b])
        pairs.append(c)
        print(f"  {a:8s} vs {b:8s}  cosine {c:.4f}")
    if pairs:
        print(f"\n  median {statistics.median(pairs):.4f} | "
              f"below 0.5: {sum(c < 0.5 for c in pairs)}/{len(pairs)} | "
              f"below 0.1: {sum(c < 0.1 for c in pairs)}/{len(pairs)}")
        if statistics.median(pairs) < 0.5:
            print("\n  FAIL: members of one physical complex score below 0.5 against\n"
                  "  each other. The metric cannot be used to judge whether other\n"
                  "  proteins belong in the set.")

    print("\n=== seed proteins against each other ===")
    seeds = [g for g, r in M.items()
             if r.get("is_kdm1a_seed", "").strip().lower() == "true"]
    sv = {g: vec(g) for g in seeds if vec(g)}
    sp = [cosine(sv[a], sv[b]) for a, b in itertools.combinations(sorted(sv), 2)]
    sp = [c for c in sp if c is not None]
    if sp:
        print(f"  {len(sv)} seeds, {len(sp)} pairs | median {statistics.median(sp):.4f} | "
              f"below 0.5: {sum(c < 0.5 for c in sp)}/{len(sp)}")
    print("  top compartment per seed:")
    for g in sorted(sv):
        print(f"    {g:8s} {M[g]['top_compartment']:22s} "
              f"(UniProt: {M[g].get('orig_Raw_UniProt_Location','')})")

    print("\n=== does the score track evidence strength? ===")
    with open(tier_path, newline="", encoding="utf-8", errors="replace") as fh:
        tiers = [r["Protein_gene"] for r in csv.DictReader(fh)]
    rows = []
    for g in tiers:
        m = M.get(g)
        if not m:
            continue
        try:
            cos = float(m["kdm1a_cosine_similarity"])
        except (ValueError, KeyError):
            continue
        rows.append((cos, m["orig_Evidence_Confidence"].strip(),
                     m["orig_Has_Direct_Complex_Evidence"].strip().lower() == "true"))
    for label, sel in (("cosine < 0.5", [r for r in rows if r[0] < 0.5]),
                       ("cosine >= 0.5", [r for r in rows if r[0] >= 0.5])):
        if not sel:
            continue
        print(f"  {label} (n={len(sel)}): {dict(Counter(r[1] for r in sel))}, "
              f"direct evidence {sum(r[2] for r in sel)}/{len(sel)}")
    print("\n  If the low-similarity group is not weaker on evidence, the score is\n"
          "  independent of evidence strength and must not be used as a filter.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
