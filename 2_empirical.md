
## 2. Empirical analyses

<!-- TODO: fill in as stage-2 scripts are added (2a_, 2b_, ...).
Suggested structure:
### 2a. Run each sex-linkage detection method on simulated and null VCFs
### 2b. Score against the truth BED files (power, false-positive rate, boundary accuracy) by divergence time
### 2c. Apply the methods to empirical datasets
### 2d. Figures
-->

---

## Notes and caveats

- **Draft scripts.** The stage-1 scripts are untested drafts; test them at small `N`, `SDR_AGE` and `max(T2S)` before scaling up.
- **Neutral background.** The only selection is on the inversion. There is no Y degeneration and no dosage effect.
- **The inversion stays on the Y.** It contains the SDR and only ever occurs in males, so there are never inversion homozygotes.
- **Correlated divergence times.** The divergence times written by one 1a run share a forward history. Replicates are independent across runs, but not across time points within a run.
- **Model reference.** See the project notes on SLiM 5.2 (`slim-5.2-sex-linkage-notes.md`) for why the chromosome is modeled as an autosome with scripted inheritance rather than with SLiM's built-in X/Y types.
