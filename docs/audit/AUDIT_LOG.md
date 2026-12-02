# Running Cross-Model Adversarial Audit Log — `WEFT-Audit`

*Maintained by External Auditor (Claude Fable) across Checkpoints `CP0`–`CP4`. Each steer is tagged `[BLOCKING]` or `[WORDING]` by the auditor; the tag stands unless O.J.R. overrides it or marks the steer `[WAIVED — O.J.R.]`.*

---

## Pass 1 — `Pre-CP0` Scope & Direction Review (2026-12-02)

- **Audited commit:** `7d10848` (HEAD of `main`, clean tree). No `HANDOFF_PRE_CP0.md` exists, so the commit was taken from `git log`.
- **Nature of this pass:** the repo holds plans only (no code, no data, no results). This pass audits whether the plan is internally consistent, whether its gates can be evaluated and can fail, and whether its splits are still clean. There are no prior steers to verify.
- **Verdict:** **scope is not cleared for `CP0` null coding or data staging as written.** Steers 1 and 3–9 are `[BLOCKING]`; Steer 2 was waived by O.J.R. on 2026-12-02. All eight are fixed by documents and a small provenance table, not by reruns, and that work is itself the first half of `CP0` (see Steer 9).

### Files read (in full)
`AGENTS.md`, `AUDIT_STATE.md`, `CLAUDE.md`, `README.md`, `ROADMAP.md`, `.gitignore`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `splits/SPLIT_PROTOCOL.md`. `pilot/` and `results/` contain only `.gitkeep`.

### Read outside this repo (read-only, to check claims this repo makes)
- `~/code/WEFT/docs/ROADMAP.md`: only the rows matching `chr9|chr18|chr20|chr22|Roulette|Baymer|Wong|hard5chrom` (rows A3, B1, B2, C2, D2 and the state block).
- `~/code/WEFT/docs/interim_audit.md`: three lines mentioning Steer 9.
- `~/code/WEFT/adventures/PORTFOLIO_STATUS.md` (full); `~/code/WEFT/adventures/08_weft_tss_core_promoters.md` (first 80 lines).
- `~/code/weft-phase/AUDIT_STATE.md`, `~/code/weft-phase/splits/SPLIT_PROTOCOL.md` (full).
- `~/code/weft-{rna,ribo,forensics}/PARKED.md`, `~/code/weft-{microbe,epidemiology,chimera}/KILL_REPORT.md` (full).
- Directory listings of `~/data/weft_shared/` and `~/code/WEFT/data/`; `weft_v1_bin --help` and `continuous --help`.

### Not read
- Everything else in `~/code/WEFT` (code, `paper/`, `benchmarks/`, `adversarial_audit_account.md`, the other audit-response docs, `adventures/01–07, 09`, `adventures/META_PLAN.md`).
- All sibling-repo files other than those listed above (their `ROADMAP.md`, `BLUEPRINT.md`, audit logs, pilots, results).
- No dataset, model weight or result file was opened. No download URL was tested. No literature was looked up.

### Facts recalled from memory (inference, not verified in this pass)
Marked *(inference)* where used below: the training/test partitions of `Puffin`, `ProCapNet`, `Pangolin`, `Enformer`, `Borzoi`, `ChromBPNet`; what `NuPoP v2`/`nuCpos` and `DNAcycP2` were trained on; that the Ishigami/Kinney MPSA paper already models the drug effect; that gnomAD contains the 1000G samples; rough genome-wide K562 PRO-cap peak counts. Each is cheap to confirm from the model's paper or repo, and Steer 4 requires that.

### What checked out
- Shared cache: every entry `ROADMAP.md` lists under `/home/oliver/data/weft_shared/` exists (as symlinks into `~/code/WEFT/data/` and `~/data/chip/_downloads/`).
- Frozen binary: `weft_v1_bin` resolves to `~/code/WEFT/rust/target/release/weft`, runs, and has `continuous --score-input` with a weight column. The two paths in `AGENTS.md` §2.2 and `ROADMAP.md` are the same file.
- The kill-report numbers quoted in `META_PLAN.md` §3.7 and `PORTFOLIO_STATUS.md` (`+0.443 → 0.457 / 0.373`, `N_dev = 201`, `2,016/2,016`, `ΔR² = -0.015`, `p_adj = 0.086`) match the three `KILL_REPORT.md` files.
- `weft-rna`, `weft-ribo` and `weft-forensics` ran no code before being folded in, so they burned no data.
- Nothing in this repo has touched any data, so `VAULT_FINAL` is untouched *by this repo*. Steers 2–3 concern exposure elsewhere.

---

### Steer 1 `[BLOCKING]` — The plan assigns the same chromosomes to both `DEV` and `VAULT_FINAL`
- `splits/SPLIT_PROTOCOL.md:13` seals `chr9, chr18, chr20, chr22` as `VAULT_FINAL` for all genomic-coordinate habitats, explicitly including Habitat #2.
- `ROADMAP.md:41` schedules Habitat #2 `CP1` "on `chr22`/`chr18` dev". `README.md:20` gives Habitat #2's data as "even chroms `chr18`, `20`, `22`". `docs/BLUEPRINT.md:106` says "`chr22`/`chr18` dev".
- `ROADMAP.md:28` puts `chr18,20,22` in the vault two paragraphs above the line that uses them as dev.
- Executed as written, `CP1` opens the vault. **Required:** one per-habitat split table, in `SPLIT_PROTOCOL.md` only, with every other document pointing to it instead of restating chromosomes.

### Steer 2 `[WAIVED — O.J.R.]` *(logged by the auditor as `[BLOCKING]`; waived by O.J.R. on 2026-12-02)* — The proposed vault was already analysed in `WEFT v1` for Habitats #1 and #2, with the same models and data
> **O.J.R. waiver (2026-12-02):** `weft-audit` starts afresh as its own rediscovery track. Prior exposure of data in `WEFT v1` is not a split concern here, and `v1` results are not to be used to infer what this track will or will not find. Not to be re-litigated on later passes. The waiver also removes the `v1`-exclusion clause of Steer 5 and the `v1` reference in Steer 10. The original text is kept below for the record only.

Evidence, `~/code/WEFT/docs/ROADMAP.md`:
- Row A3: `Baymer` and `Roulette v5.2` residual audit on `chr22`, then "pre-frozen confirmation on untouched `chr20` & `chr18`", against 1000G 30× rare SNVs. The annotated VCFs for exactly `chr18/20/22` are in `~/code/WEFT/data/germline/`. Result already reported: `Roulette` closes `Baymer`'s CpG residuals; `chr18 A>C` residuals localise to GC-poor domains.
- Row B2: `SpliceAI-10k` vs `MaxEntScan` hard decoys, "`chr1` cal → `chr3+5+7+9` audit", plus Wong 2018 MPSA zero-shot (`R² = 0.774`). `spliceai_bench/hard5chrom_*` and `chr7_chr9_*` are in the shared cache. Result already reported: `0/38, 0/703` hits at `W ≈ 255 / 202`, underpowered below `β = 0.8`.

Consequences:
1. For Habitat #2, all three even vault chromosomes are burnt. For Habitat #1, `chr9` (and the proposed `DEV` and `VAL_DEV` chromosomes) are burnt for the `SpliceAI`/`MaxEntScan` pair. A `CP4` "single-shot untouched confirmation" on them would be neither.
2. Two of the four Tier-1 habitats are largely `v1` workstreams A3 and B2 with one model added (`MuRaL`, `Pangolin`). The Tier-1 gate can be met by re-finding `v1` results (see Steer 5).
3. `v1` measured `W ≈ 200–255` on the splice hard decoys. The plan gives no reason the same arm will now be powered.

**Required:** a prior-exposure ledger in `SPLIT_PROTOCOL.md` listing, per (dataset, model, chromosome/unit), every earlier analysis in `WEFT v1` and sibling tracks; a vault per habitat drawn only from units with no entry; and Habitats #1/#2 either re-scoped around what is new or labelled as replication/positive controls.

### Steer 3 `[BLOCKING]` — Habitat #5 shares datasets with `weft-phase` under an incompatible split
- `~/code/weft-phase/splits/SPLIT_PROTOCOL.md` plans odd chromosomes as `DEV` and even as `VAL_DEV`/`VAULT_FINAL`, and its `CP1` uses `GSE36063`/`GSE82127`/`GSE296340`.
- This repo plans `chr9` (odd) as `VAULT_FINAL` and `chr3,5` as `DEV` on the same three datasets.
- `weft-phase` `DEV` work on `chr9` therefore opens this repo's vault on those datasets, and `ROADMAP.md:72` then imports `weft-phase` results into the same manuscript.

**Required:** one split per shared dataset, owned by one repo and referenced by the other, fixed before either track stages the data.

### Steer 4 `[BLOCKING]` — "Held-out residuals" is asserted, but a single chromosome split cannot be held out for all compared models
The product is defined on held-out residuals (`README.md:10`). `SPLIT_PROTOCOL.md:13` says the split is "strictly matched to model official test sets". Checked against what is on disk:
- `Baymer` (published weights used in `v1`) is trained on **odd** chromosomes and held out on even ones. The planned `DEV` (`chr3,5`), `VAL_DEV` (`chr7`) and `chr9` are all in its training set.
- `Roulette v5.2` is "trained genome-wide on gnomAD" (`WEFT/docs/ROADMAP.md` row A3). It has no held-out chromosome. *(inference: gnomAD includes the 1000G samples, so 1000G rare variants are not external to it either.)*
- `SpliceAI`'s test chromosomes are `chr1,3,5,7,9` (same row B2). `chr18/20/22` in the vault are training chromosomes for it.

From memory *(inference)*: `Puffin` holds out only `chr8`/`chr9` (`chr10` validation), so `chr3,5,7` are in-sample for it and all of `DEV`+`VAL_DEV`+`VAULT_FINAL` for Habitat #3 would have to come from two chromosomes, likely a few thousand K562 PRO-cap peaks, near the `N_dev < 2,000` floor of §3.7 Rule 1. `ProCapNet` uses 7-fold chromosome CV, so each chromosome needs the matching fold model. `Enformer`/`Borzoi` hold out sequence regions, not chromosomes. `NuPoP v2`/`nuCpos` chemical models were fitted to the Brogaard/Voong maps that Habitat #5 audits them on.

**Required at `CP0`, before any `N`/`MDE` figure:** a committed provenance table with one row per (model, dataset) giving the training data, the official held-out partition and a citation; the per-habitat intersection of held-out units across the compared models; `N_dev`, `W` and `MDE_80%` computed on that intersection; and any audit that is not held-out labelled in-sample on its card and excluded from every gate.

### Steer 5 `[BLOCKING]` — The Tier-1 Go Gate cannot fail, and the hard kill criteria can no longer be evaluated
- `ROADMAP.md:44`: "interpretable, tight-`MDE_80%` Floor 1–3 diagnoses AND/OR clear head-to-head `dd-audit` separation". "Interpretable", "tight" and "clear" have no thresholds, and "AND/OR" lets any one clause pass a habitat.
- A Floor-1 diagnosis (the residual is GC or regional composition) counts as a pass. `BLUEPRINT.md:113` kills the framing when `> 90%` of signal collapses into regional GC. The same outcome is a success in one document and a kill in the other.
- `ROADMAP.md` is titled a kill-gate registry but contains no kill criteria. The only ones are in `BLUEPRINT.md` §5, written for the old 4-domain panel: Kill 2 names `Borzoi`, `ChromBPNet`, `Evo 2` on MPRA, all now Tier-2, and Kill 3 says "all 4 Tier-1 domains" for a different four.
- Calibration passes at FWER `≤ 0.05` (`ROADMAP.md:30`) and kills at `> 0.08` (`BLUEPRINT.md:112`). Nothing covers `0.05–0.08`, and no replicate count is given. `weft-microbe`'s `5/50` null was inconclusive for exactly this reason.
- No habitat has a pre-registered primary contrast. With 2–3 models, 2–4 datasets, signed/absolute/`dd-loss`/`dd-resid` modes and optional comparators ("plus `MuRaL` if lightweight") per habitat, "3 of 4 habitats show something" is close to certain under the null.
- ~~Nothing excludes results `v1` already reported (Steer 2).~~ *(removed by O.J.R. waiver, 2026-12-02)*
- There is no prediction registry and no one-page win/lose mechanism per habitat (`DEV_INSIGHTS.md` §3.3, §3.9; `META_PLAN.md` §5 assigns the registry to `ROADMAP.md`).

**Required in `ROADMAP.md` before `CP0` code:** per habitat, one primary (model pair, dataset, mode, likelihood) with the predicted outcome and mechanism; numeric pass and kill bars for the consolidated design, including what a Floor-1-only result counts as; a calibration rule stated as replicate count plus an upper confidence bound; and a fixed comparator list. *(The former requirement that only findings absent from `v1` count toward the gate was removed by O.J.R. waiver, 2026-12-02.)*

### Steer 6 `[BLOCKING]` — The null suite as specified has checks that cannot fail and drops the refit-variance null
- Suites 1 (miscalibrated link) and 5 (correlated models) have no oracle-fail check. Suites 2–4 do.
- Suites 1, 4 and 5 read as simulated ("monotonic `exp(G-count)` additive data", "`rho = 0.85`"), under the heading "real-genome hostile null suites" and against `AGENTS.md` §2.5. Planted responses on real sequences are a legitimate trap test, but each suite must be labelled real, semi-synthetic or synthetic, and no calibration claim may rest on a null generated from the family being tested (an NB null drawn from an NB with known `α` tests arithmetic only).
- Suite 2 does not say what makes real ATAC/CAGE counts null. Against a real model the residuals are not null. The construction (replicate-vs-replicate, exchangeable site splits, or other) has to be written down.
- The refit-variance null (`BLUEPRINT.md:101`, `1 + n_test/n_train`) was replaced by the Floor-1 trap. The 4-floor design adds three fitted stages before the test statistic, so estimation error enters the test statistic three times over.
- Nothing validates the `MDE_80%` certificate. It needs a planted-effect check on real data: an effect at the certified size is detected in about 80% of replicates and one at half that size clearly less often.
- Suite 5 tests one correlation. *(inference)* Real pairs such as `SpliceAI`/`Pangolin` will sit well above `0.85`. It needs a range up to the observed value and an oracle (unsynchronised permutations must fail).
- No suite targets within-stratum heteroscedasticity, the case in which permuting weighted score residuals is not exchangeable (`META_PLAN.md` §3.7 Rule 8; `weft-epidemiology` FWER `0.538`).

**Required:** a one-page null specification per suite (data source, construction, class label, replicate count, pass bound, and the named oracle that must fail) before any null code is written; restore the refit-variance null; add the `MDE` planted-effect check.

### Steer 7 `[BLOCKING]` — The 4-floor decomposition is not yet specified well enough to test
- No document says which split Floors 1 and 2 are fitted on. Fitting on `DEV` and testing Floor 3 on `DEV` changes the null distribution; fitting on `CAL` brings in refit variance (Steer 6).
- "Strictly nested" (`README.md:10`) is not accurate. A cubic in G-count is a sum of pairwise and three-way products of position indicators, so Floor 1 lives inside the order-2/3 space Floor 3 tests, not below Floor 2. That is the intended trap, but then the percentages each floor "explains" depend on the order of projection, and that order must be defined and justified.
- Floor 1 combines within-window composition with regional covariates (replication timing, 1-Mb GC, mappability). A sequence-only model cannot see the latter. One floor cannot distinguish "model ignores local composition" from "target depends on context outside the model's input".
- Floor 3 lists `WC+GU` stems as a fixed-offset interaction target. `META_PLAN.md` §3.7 Rule 9 forbids fixed-offset discovery on jittered features, and that readout failed on a textbook positive control in `weft-microbe` Gate 3A.
- Suite 4 tests this decomposition, so it cannot be coded until the decomposition is defined.

**Required:** a one-page formal definition (fit split, link, projection order, what is permuted, how `MDE` is computed after residualisation), with Floor 1 split into sequence-intrinsic and regional parts, and a jitter-invariant statistic named for any structure or periodicity claim.

### Steer 8 `[BLOCKING]` — Several arms are not head-to-head audits of one estimand
- Habitat #5: *(inference)* `DNAcycP2` predicts loop-seq cyclizability and `NuPoP`/`nuCpos` predict nucleosome occupancy. They do not predict the same `y`, so `dd-loss` between them reduces to whatever Floor 0 does to a cyclizability score. Dyad calls also need negatives, which makes this a vs-background arm under §3.7 Rule 2, and none are defined.
- Habitat #1 drug arm: none of `MaxEntScan`, `SpliceAI`, `Pangolin` takes a drug as input. Their residual on risdiplam/branaplam data is the drug effect, which *(inference)* the source paper already models. This is a positive control, not a blind spot.
- Wong, MFASS, the MPSA and HARPE are synthetic or minigene contexts, not the genomic setting the models were trained in. Each needs a stated rule for how the model's input window is built.
- Residual structure in `y − f̂` can be assay bias in `y` (Tn5, chemical cleavage, PRO-cap ligation), and some models remove such bias by design. Without a per-habitat statement of which output head is scored against which `y`, a Floor-3 hit cannot be attributed to the model.

**Required:** an estimand sheet per habitat (the `y`, each model's output and its mapping to `y`, likelihood, anchor, negatives, input-window construction). Arms that fail it are dropped or relabelled as controls, and excluded from the gate.

### Steer 9 `[BLOCKING]` — Two governance gaps: no audit halt before AWS spend, and `CP0` as scoped trips the debt caps before it ends
- `ROADMAP.md:44–47` lets the builder judge the Tier-1 gate and start Tier-2 GPU work with no halt between. The only halt is after both tiers. `META_PLAN.md` §4.2 allows only "small, bounded" paid jobs before `CP1` clears; `Evo 2 7B`, `Borzoi` and `Enformer` over lentiMPRA are not that.
- `CP0` requires five GLM families, cluster-aware permutations, `dd-loss`, `dd-resid`, the floors and a booster, all in a new Python prototype. The frozen binary supplies none of them (`--help` shows no block-permutation flag; `BLUEPRINT.md:30` gives `L ≤ 64`, below Habitat #5's `L = 147`). That exceeds `≥ 2` estimators and `> 500` LOC (`AGENTS.md` §3) long before the checkpoint.

**Required:** split `CP0` into `CP0a` (splits and exposure ledger, provenance table, estimand sheets, registry and gates, live access, `N`/ACF/`MDE`; no estimator code) and `CP0b` (prototype and null suites), each with a handoff. Add an audited halt at the Tier-1 gate before any Tier-2 spend, and lock Tier-2 splits before Tier-2 data is touched.

### Steer 10 `[WORDING]` — Breadth is out of proportion to a 48-hour smoke
Tier-1 alone is 4 habitats, about 11 models and 9 datasets under a `12T × 1h` ceiling. After Steers 4 and 8, the arms that are cleanly held out and like-for-like are few. `ROADMAP.md` should name which habitats are primary (decide the gate) and which are secondary (reported, not gating). "6-Habitat Flagship" should not appear as an achieved property.

### Steer 11 `[WORDING]` — Claim language ahead of evidence
- Floor 3 is named "True Specific Epistasis". A Floor-3 residual is unexplained pairwise structure; it may be assay artefact (Steer 8).
- "Exact cluster-aware Westfall–Young FWER" (`BLUEPRINT.md:19`): permutation max-T is exact only under exchangeability, which weighted GLM residuals do not guarantee. Calibration is what `CP0` is meant to measure.
- "True white space", "zero direct competitor", "8.7/10 — STRONG GO", "~65–75%" odds: no artifact supports these. Keep them out of `README.md`/`ROADMAP.md` or label them as the planner's prior.
- `ROADMAP.md:4` says the manuscript is "backed by" `weft-phase`'s positive controls and Steer-9 closure. `weft-phase` is at `Pre-CP0` with no code. State it as conditional.
- "Leaderboard" implies a ranking. Models with different training data and estimands (Steers 4, 8) cannot be ranked on one scale.
- The track title says "Protein" (`AGENTS.md:7`, `CLAUDE.md`, `BLUEPRINT.md`); no habitat contains a protein model.

### Steer 12 `[WORDING]` — Document consistency
- `META_PLAN.md` §3.1 names the log `docs/AUDIT_LOG.md`; everything else uses `docs/audit/AUDIT_LOG.md`.
- Habitat numbering differs between `BLUEPRINT.md` §3 (five domains, cis-regulation is #2) and `README.md` (six, cis-regulation is #4). §§1–6 of the blueprint describe the superseded design and should be marked so.
- `SPLIT_PROTOCOL.md:11` allows "odd dev chroms as needed for power". `DEV` must be fixed at `CP0`, not grown later.
- The planned genomic split covers about 12% / 5% / 11% of the genome for `DEV` / `VAL_DEV` / `VAULT_FINAL`, against the 40–50 / 25–30 / 25–30 of `META_PLAN.md` §3.3. Say what the remainder is.
- `AGENTS.md` §2.2 and `ROADMAP.md:7` give different paths for the frozen binary (same file; pick one).

---

### Summary table

| # | Tag | One line |
|---:|---|---|
| 1 | `[BLOCKING]` | `chr18/20/22` are both `VAULT_FINAL` and Habitat #2's dev chromosomes |
| 2 | `[WAIVED — O.J.R.]` | Vault and dev chromosomes for Habitats #1/#2 were already analysed in `WEFT v1` with the same models (waived 2026-12-02: fresh rediscovery track) |
| 3 | `[BLOCKING]` | Habitat #5 and `weft-phase` split the same datasets incompatibly |
| 4 | `[BLOCKING]` | No single chromosome split is held out for all models; training provenance table required |
| 5 | `[BLOCKING]` | Tier-1 gate cannot fail; kill criteria refer to the old panel; no primary contrasts or registry |
| 6 | `[BLOCKING]` | Null suites: missing oracles, undefined real-vs-synthetic status, refit-variance null dropped, `MDE` unvalidated |
| 7 | `[BLOCKING]` | 4-floor decomposition lacks a formal definition (fit split, order, jitter) |
| 8 | `[BLOCKING]` | Several arms compare models of different quantities or are positive controls |
| 9 | `[BLOCKING]` | No audit halt before Tier-2 AWS; `CP0` scope exceeds the debt caps; split into `CP0a`/`CP0b` |
| 10 | `[WORDING]` | Name primary vs secondary habitats; breadth vs 48-hour smoke |
| 11 | `[WORDING]` | Claim language ahead of evidence |
| 12 | `[WORDING]` | Document inconsistencies |
