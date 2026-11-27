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

### 120 → 132 proteins

Twelve proteins appear between the high-confidence filtered set and the final
sphere. The step that added them is not documented. This is the last
undocumented link in Stage 0.

### Decoy construction

`kdm1a132_decoy_provenance.csv` and `kdm1a132_protein_tier.csv` exist, and tier
values include `decoy_augmented`, but the construction method is not written
down here. It matters: decoys that are not property-matched inflate any
enrichment metric computed against them, so they cannot serve as a benchmark set
until the method is known.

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
