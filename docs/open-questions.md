# Open questions and known limitations

Kept deliberately, so that nothing here looks more settled than it is. Anyone
validating this work should read this before the README's numbers.

---

## Blocking the central claim

### The outside-sphere model has never been run on these hits

The hypothesis is that compounds binding many proteins resident in the KDM1A
protein set also bind proteins outside it. The measurement that would settle this is
**binding inside the 132 relative to binding outside them** — a compound that
binds everything partitions nowhere.

The 1,164-protein outside-sphere model exists (job 12604420, three ensemble
checkpoints) and the scripts to apply it exist
(combine_hits_with_outside_sphere.py *(companion repo)*, sockeye_outside_check_hits.slurm *(companion repo)*), but
it has **never been run** — not on the 5,229 hits from the 161M pilot, and not
on the 52,588 from the full screen.

Until it is, the hit list demonstrates broad binding across the sphere but not
preferential binding to it. These are different claims and only the second
supports the hypothesis.

### The 132 per-protein columns have never been analysed

`ALL_hits_808_chunks.csv` carries a probability for each of the 132 proteins for
all 52,588 hits. Every analysis so far has used two columns out of 137:
`KDM1A_probability` and `mean_probability_all`.

Unanswered, and answerable without new computation: where KDM1A ranks among each
compound's own 132 predictions; how many of the 132 each compound engages; and
whether a compound hits the Primary complex partners while sparing the distant
Secondary ones.

---

## Choices that were made, not derived

### Conservation thresholds

In rank_conserved_proteins.py *(companion repo)*, "Strong" is a weakest-ortholog identity of 0.35
or above and "Moderate" is 0.20 or above. **These numbers were chosen, not taken
from any literature.** The recommendation grid, and therefore the count of 18
High-priority proteins, follows directly from them. They are exposed as
command-line flags so any reader can substitute their own.

### Paralog tolerance

The reciprocal-best-hit check accepts a human protein scoring within **5%** of
the winner as a co-ortholog. The argument that this is a correction rather than
a loosened filter rests on the distribution of rescues (none in mouse, 1 frog, 5
zebrafish, 23 fly, 9 yeast — clustering in the distant species, as the
hypothesis predicts) and on every rescued protein having a documented paralog.

That argument is circumstantial. **No sensitivity analysis was run.** Whether
2% or 10% would give the same recommendations is unknown.

### The 0.5 hit threshold

Roughly 24% of the commercial library clears KDM1A 0.5. The threshold admits a
quarter of random chemistry and should be read as a floor, not a prediction.

---

## Gaps in the record

### Intermediate stage counts

**Resolved 27 November 2026.** The final step is verified: the 132 are exactly
the proteins in the v4 ligand matrix with at least one measured binder
(`kdm1a_v4_full_binder_summary.csv`, 238 proteins; set equality holds and all
per-protein counts match).

What remains unrecorded is the protein count at the intermediate
evidence-filtering stage, between the 691 ProtGPS-matched candidates and the
238 carried into ligand-data collection. That is a bookkeeping gap and does
not affect the derivation.

### Decoy construction

**Resolved.** The method is DUD-E style property matching, documented in full
in `03-ligand-data.md` from the script's own parameters: 10 decoys per binder
requested, Tanimoto below 0.40, tolerances MW ±30, cLogP ±1.0, HBD ±1, HBA ±2,
rotatable bonds ±2, aromatic rings ±1, fixed seed. Delivered: 1,708 decoys
over 59 of the 67 target proteins; 8 received none.

Because the decoys are property-matched, they can serve as a benchmark set
provided results against them are reported separately from real-data results.

### Empty SMILES rows

14 of 29,512 rows in the training matrix have an empty `Canonical_SMILES`. They
are unusable and should be dropped explicitly rather than silently.

---

## Things the models cannot tell you

**The fluorescence model gives no wavelength and no brightness.** Its label is
pooled and UV/blue-dominated. A compound scored as fluorescent may emit where
nothing can read it, or too dimly to use. Separately, the 2,940 flagged
compounds contain almost no classic fluorophore cores — no acridine, carbazole,
anthracene or stilbene, one coumarin — and 38% have a single aromatic ring.
Treat high scores as a flag for inspection, not as evidence of a usable probe.

**Boltz-2's affinity module does not model cofactors**, by the authors' own
statement. For an FAD-dependent flavoenzyme that is a first-order caveat.
Including FAD fixes the pocket geometry; it does not make the affinity number
cofactor-aware.

**Boltz-2 has no covalent chemistry.** The tranylcypromine-derived clinical LSD1
inhibitors form a covalent adduct with FAD and will be systematically
mis-ranked. They must be excluded from any benchmark active set. CC-90011 and
SP-2509 are the appropriate reversible references.

---

## Where a reviewer should push

1. Ask for the outside-sphere comparison. Without it the central claim is
   unsupported.
2. Ask how the 120 became 132.
3. Ask how the decoys were built before accepting any enrichment metric.
4. Ask whether the conservation thresholds change the conclusions. Nobody has
   checked.


---

> **Scope note.** This repository covers model development only.
> Scripts named above that belong to screening, analysis or conservation
> live in the companion repository `kdm1a-condensate-project`; they are
> intentionally absent here.
