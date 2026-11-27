#!/usr/bin/env python3
"""Compute the PR-AUC no-skill baseline for each scored task.

PR-AUC's no-skill baseline equals the positive-class prevalence, unlike
AUROC's fixed 0.5. Without it a PR-AUC cannot be read as better-than-chance:
0.95 on a 94%-positive task is almost nothing, while the same number on a
balanced task is strong.

Reads the locked test set and the test results, and reports per-task
prevalence, PR-AUC and lift.

    python3 compute_prevalence_baseline.py \
        results/kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv \
        results/sphere_12580224_FINAL_TEST_RESULTS.json
"""
import csv, json, statistics, sys

csv.field_size_limit(10**9)


def main(test_csv, results_json):
    with open(test_csv, newline="", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        rows = list(reader)

    results = json.load(open(results_json))
    scored = {k: v for k, v in results["per_task"].items() if not v.get("skipped")}

    counts = {}
    for i, task in enumerate(header[1:], start=1):
        vals = [r[i].strip() for r in rows]
        counts[task] = (sum(v in ("1", "1.0") for v in vals),
                        sum(v in ("0", "0.0") for v in vals))

    recs = []
    for task, res in scored.items():
        pos, neg = counts[task]
        n = pos + neg
        if n != res["n_test"]:
            print(f"WARNING {task}: csv n={n} but results n_test={res['n_test']} "
                  f"- wrong test file?", file=sys.stderr)
        prev = pos / n
        recs.append(dict(task=task, pos=pos, neg=neg, n=n, prev=prev,
                         pr=res["pr_auc"], auroc=res["auroc"],
                         lift=res["pr_auc"] / prev))

    recs.sort(key=lambda r: -r["lift"])
    print(f"{'task':12s} {'pos':>6s} {'neg':>6s} {'n':>6s} {'prev':>7s} "
          f"{'PR-AUC':>8s} {'lift':>7s} {'AUROC':>7s}")
    for r in recs:
        print(f"{r['task']:12s} {r['pos']:6d} {r['neg']:6d} {r['n']:6d} "
              f"{r['prev']:7.3f} {r['pr']:8.4f} {r['lift']:6.2f}x {r['auroc']:7.4f}")

    macro_prev = statistics.mean(r["prev"] for r in recs)
    macro_pr = statistics.mean(r["pr"] for r in recs)
    pooled_pos = sum(r["pos"] for r in recs)
    pooled_n = sum(r["n"] for r in recs)
    below = [r for r in recs if r["pr"] < r["prev"]]

    print(f"\ntasks                      {len(recs)}")
    print(f"macro prevalence           {macro_prev:.4f}")
    print(f"macro PR-AUC               {macro_pr:.4f}")
    print(f"macro lift                 {macro_pr / macro_prev:.2f}x")
    print(f"pooled prevalence          {pooled_pos / pooled_n:.4f} "
          f"({pooled_pos:,}/{pooled_n:,})")
    print(f"tasks below their own floor {len(below)}")

    # Lift on a task with one or two compounds in a class is noise, so rank
    # only tasks with enough of both. Sorting the full list by lift puts
    # degenerate tasks on top and is actively misleading.
    MIN_PER_CLASS = 10
    solid = [r for r in recs if r["pos"] >= MIN_PER_CLASS and r["neg"] >= MIN_PER_CLASS]
    tiny = [r for r in recs if r["pos"] <= 2 or r["neg"] <= 2]
    at_floor = [r for r in recs if abs(r["lift"] - 1.0) < 1e-9]

    print(f"\ntasks with <=2 in one class (metric meaningless) {len(tiny)}")
    print(f"tasks exactly at their floor (no skill)          {len(at_floor)}")
    print(f"tasks strictly above their floor                 "
          f"{len(recs) - len(at_floor) - len(below)}")

    if solid:
        print(f"\n=== the {len(solid)} interpretable tasks "
              f"(>={MIN_PER_CLASS} in both classes) ===")
        for r in solid:
            print(f"  {r['task']:12s} {r['pos']:5d}/{r['neg']:<5d} "
                  f"floor {r['prev']:.3f}  PR-AUC {r['pr']:.4f}  "
                  f"lift {r['lift']:.2f}x")
        print(f"\n  macro floor   {statistics.mean(r['prev'] for r in solid):.4f}")
        print(f"  macro PR-AUC  {statistics.mean(r['pr'] for r in solid):.4f}")
        print(f"  macro lift    {statistics.mean(r['lift'] for r in solid):.2f}x")
        print("\n  Quote these. A high PR-AUC on a 99%-positive task says nothing.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
