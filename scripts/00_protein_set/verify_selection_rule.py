#!/usr/bin/env python3
"""Verify the rule that produced the 132-protein set.

Claim under test: the final set is exactly the proteins in the v4 ligand
matrix that have at least one measured binder.

This is an independent check. It does not call the original selection code;
it re-derives the set from the summary file and compares it to the shipped
tier file by set equality, then re-checks every per-protein count.

    python3 verify_selection_rule.py kdm1a_v4_full_binder_summary.csv \
                                     KDM1A_132proteins_with_sphere_tier.csv

Exit status 0 if the rule reproduces the set exactly, 1 otherwise.
"""
import csv, sys

csv.field_size_limit(10**9)


def load(path, gene_col):
    out = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh):
            out[r[gene_col]] = (int(r["N_binders"]), int(r["N_nonbinders"]))
    return out


def main(v4_path, tier_path):
    v4 = load(v4_path, "Protein_gene")
    tier = load(tier_path, "Protein_gene")
    print(f"v4 ligand summary : {len(v4)} proteins")
    print(f"shipped tier file : {len(tier)} proteins")

    derived = {g for g, (b, _) in v4.items() if b >= 1}
    print(f"\nrule: N_binders >= 1  ->  {len(derived)} proteins")

    ok = derived == set(tier)
    print(f"set equality with the tier file: {ok}")
    if not ok:
        print(f"  only in derived: {sorted(derived - set(tier))}")
        print(f"  only in tier   : {sorted(set(tier) - derived)}")

    mismatch = [g for g in set(tier) & set(v4) if tier[g] != v4[g]]
    print(f"per-protein counts identical: {len(set(tier) & set(v4)) - len(mismatch)}"
          f" of {len(set(tier) & set(v4))}")
    for g in mismatch[:10]:
        print(f"  {g}: tier {tier[g]} vs v4 {v4[g]}")

    missing = sorted(set(tier) - set(v4))
    if missing:
        print(f"in the tier file but absent from the v4 summary: {missing}")

    print("\nalternative thresholds on the same data:")
    for mb, mn, label in [(1, 0, "N_binders >= 1  (adopted)"),
                          (2, 0, "N_binders >= 2"), (3, 0, "N_binders >= 3"),
                          (5, 0, "N_binders >= 5"), (10, 0, "N_binders >= 10"),
                          (10, 10, "N_binders >= 10 and N_nonbinders >= 10")]:
        n = sum(1 for b, nn in v4.values() if b >= mb and nn >= mn)
        print(f"  {label:42s} {n:4d}")

    good = ok and not mismatch and not missing
    print(f"\nVERDICT: {'rule reproduces the set exactly' if good else 'MISMATCH'}")
    return 0 if good else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
