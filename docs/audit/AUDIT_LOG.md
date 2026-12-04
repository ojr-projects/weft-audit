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

---

## Pass 2 — `Pre-CP0` Verification (2026-12-02)

- **Audited commit:** `d8c32a3` (remediation), read at HEAD `c88438f`, which adds only `docs/audit/HANDOFF_PRE_CP0.md`. Working tree clean.
- **Verdict:** **`Pre-CP0` clears to enter `CP0a`, with two restrictions.** (1) No `GSE296340` / Arm 5A manifest or staging until Steer 3 is closed. (2) Steers 6 and 13 must be fixed in the specs and shown in `HANDOFF_CP0A.md`; they block `CP0b`, not `CP0a`. `CP0a` contains no estimator or null code, and its outputs (block counts, replicate availability, `N`) are needed to fix Steer 6 properly.
- **Note for O.J.R.:** `AGENTS.md` §3 trigger 4 keeps `AUDIT_DEBT = RED` while any steer is open. Letting `CP0a` proceed with Steers 3, 6 and 13 open, scoped as above, is my recommendation; it needs your decision recorded in `AUDIT_STATE.md` to take effect.
- **Steer 2:** waived by O.J.R.; not re-examined.

### Zero code / data / vault check
- `git diff --stat 7d10848 HEAD`: 13 files, all Markdown. `git ls-files` lists no code and no data. `git status --short --ignored` is empty, so there are no untracked or ignored files.
- `pilot/` and `results/` hold only `.gitkeep`. No `data/`, `scratch/` or `tmp/` directory exists.
- `VAULT_FINAL`: no manifest and no data exist in this repo, so nothing has been opened. **Sealed.**

### Files read in full this pass
`docs/audit/HANDOFF_PRE_CP0.md`, `splits/SPLIT_PROTOCOL.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/NULL_SUITES_SPEC.md`, `ROADMAP.md`, `README.md`, `AUDIT_STATE.md`.

### Read as diff against `7d10848` only
`AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md` (plus a keyword search of all four for leftover claim language and chromosome lists).

### Read outside this repo
`~/code/weft-phase/splits/SPLIT_PROTOCOL.md` (first 40 lines: the split table and unit rules), its `git log -4`, and keyword hits for `GSE296340` in its `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`. Directory listing of `~/code/WEFT/data/germline/AdamsEA_Bayer_model_data/`.

### Not read
`docs/DEV_INSIGHTS.md` and `.gitignore` (unchanged since Pass 1, confirmed by diff stat). The rest of `weft-phase`. The Baymer `README.txt` and every other data or model file. No paper, GEO page or URL was opened; no literature fact in the provenance table was checked against its source.

### Inference (from memory, unverified)
Used below and marked: `Puffin`'s output tracks; the `nuCpos` citation; whether Jaganathan 2019 evaluated on MFASS; the share of MFASS variants with large `ΔPSI`. The statistical arguments in Steers 6 and 13 are reasoning, not measurements; the binomial figures in Steer 6 were computed exactly.

---

### Verification of Pass 1 steers

| # | Pass 1 tag | Pass 2 status | Basis |
|---:|---|---|---|
| 1 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `SPLIT_PROTOCOL.md` §1 gives Habitat #2 `CAL=chr16 / DEV=chr22 / VAL_DEV=chr18 / VAULT_FINAL=chr20`, all even, disjoint. `ROADMAP.md` and `README.md` no longer state split chromosomes. |
| 2 | waived | **`WAIVED (O.J.R.)`** | Not re-examined. |
| 3 | `[BLOCKING]` | **`OPEN`** | The adopted partition is not `weft-phase`'s. See below. |
| 4 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Provenance table exists; in-sample pairs are stamped and non-gating; per-habitat intersections are stated. Evidence trail carried as Steer 14. |
| 5 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | One primary contrast per habitat, fixed comparators, mechanism page, numeric bars, 2/1/0-of-3 verdicts, Floor-1-only is a non-pass, calibration rule has counts. Remaining gate defects carried as Steer 13. |
| 6 | `[BLOCKING]` | **`OPEN`** | Labels, oracles, refit null, heteroscedasticity null, `ρ` sweep and `MDE` check were added, but several constructions do not do what they claim. See below. |
| 7 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Fit split, fixed order, 1A/1B, "strictly nested" withdrawn, post-residualisation `MDE`, jitter rule all present. One undefined operation carried into Steer 6(g). |
| 8 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Estimand sheets exist; `DNAcycP2` vs `NuPoP` dropped; drug MPSA relabelled a non-gating control; input-window and assay-bias rules stated. |
| 9 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `CP0a`/`CP0b` split, audited halt `HANDOFF_CP1_T1.md` before any Tier-2 spend, Tier-2 lock in `CP0a-T2`, trigger list updated in `AGENTS.md` §3. |
| 10 | `[WORDING]` | **`VERIFIED_CLOSED`** | Three primary, one secondary, two locked habitats named consistently in `ROADMAP.md`, `README.md`, `AUDIT_STATE.md`. |
| 11 | `[WORDING]` | **`VERIFIED_CLOSED`** | Floor 3 renamed; "exact" withdrawn (`FOUR_FLOOR_SPEC.md` §4); blueprint marked historical; `weft-phase` linkage conditional; "Leaderboard" and "Protein" removed. |
| 12 | `[WORDING]` | **`VERIFIED_CLOSED`** | Log path, binary path, split accounting, elastic `DEV` and blueprint numbering all fixed. Small leftovers in Steer 15. |

### Steer 3 `[BLOCKING]` — still `OPEN`: the "verbatim" `weft-phase` partition does not match `weft-phase`
`SPLIT_PROTOCOL.md:24,33` gives `GSE296340` as `CAL=chr1`, `DEV=odd 3..21`, `VAL_DEV=chr2,4,6,8,10,12`, `VAULT_FINAL=chr14,16,18,20,22`, and calls it "100% identical to `weft-phase`'s odd-dev / even-vault partition".

`~/code/weft-phase/splits/SPLIT_PROTOCOL.md` at its commit `781a0b7` (committed two minutes before `d8c32a3`) says:
- `DEV`: `chr1,3,5,7,9,11,13,15,17,19,22`
- `VAL_DEV`: `chr4,6,12,14,18,21`
- `VAULT_FINAL`: `chr2,8,10,16,20`

Differences that matter:
- `chr2, chr8, chr10` are this repo's `VAL_DEV` and `weft-phase`'s `VAULT_FINAL`. Follow-up work here would open the owner's vault.
- `chr22` is this repo's `VAULT_FINAL` and `weft-phase`'s `DEV`. `chr14, chr18` are vault here and `VAL_DEV` there.
- `chr21` is `DEV` here and `VAL_DEV` there.
- `weft-phase` has no `CAL` split, and its mouse and yeast splits are not odd/even either.
- `weft-phase` now lists "Habitat #5 chromatin-model audits" as deferred to its Stage 2, while this repo schedules Arm 5A in `CP1-T1`.

The handoff states `~/code/weft-phase/` was untouched, which is true, but the split was copied from a description of it rather than from the file. **Required:** copy the owner's table exactly, define `CAL` as a named subset of the owner's `DEV` and get that recorded in the owner's file, and reconcile when Arm 5A runs. Until then, no `GSE296340` manifest.

### Steer 6 `[BLOCKING]` — still `OPEN`: several null constructions are not null, not real, or have oracles that will not fail
Delivered and accepted: class labels, a named oracle per suite, replicate counts and a decision rule, a refit-variance suite, a heteroscedasticity suite, the `ρ` sweep with a real model-swap null, and Check 8. What remains:

- **(a) Suite 2 is not a null.** It uses replicate A as the predictor and replicate B's counts as `y`. Replicate A is a noisy measurement of the true signal, so sequence still predicts replicate B after conditioning on A. A correctly calibrated auditor should reject here, most strongly at low counts. Label-swap symmetry makes the *difference* between replicates symmetric; it does not make `y_B − φ(y_A)` free of sequence. The null statistic has to be built on the orientation-flipped replicate difference (or an equivalent symmetric contrast).
- **(b) Suite 3 is labelled `REAL` but its outcome is a planted block shift `b_c`.** That is semi-synthetic. It also draws `b_c` from "real exon/block-mean residuals" without saying residuals of what.
- **(c) Suite 4's core step is undefined.** "Draw an exchangeable null partition from real data with zero true signal beyond a shared baseline" does not say how real MFASS or HARPE outcomes become signal-free. Re-partitioning real data does not remove signal.
- **Consequence of (a)–(c):** by the spec's own rule 1, only `REAL` suites may support a calibration claim, and no suite currently provides a valid real null for a single-model audit. The model-swap null in Suite 7 is valid, but only for `dd`.
- **(d) Suite 6's oracle is unlikely to fail.** Variance depends on window GC. One base at one position moves GC by `1/21`, a variance ratio of about `1.11` between the groups being compared, and the four base groups are near-balanced. A permutation test of group means is robust in that setting, so the unstudentised oracle will sit near nominal and the suite will be "invalid" by rule 3. The variance needs to attach to a specific, unbalanced tested cell (for example one rare dinucleotide at one position pair).
- **(e) Suite 1's oracle may not fail either.** The true predictor is driven by "local GC", which Floor 1A's GC cubic absorbs with Floor 0 switched off, as does within-stratum centering. Use a driver that composition cannot express, and have the oracle disable stratum centering too.
- **(f)** Rule 3 demands `p̂_oracle ≥ 0.50` for every oracle; Suite 7 allows `|λ̂ − 1| > 0.30` instead. One of the two has to change. (Suite 7's alternative is the sensible one: unsynchronised permutations are expected to be conservative, not inflated.)
- **(g) The test procedure is chosen by the nulls.** `FOUR_FLOOR_SPEC.md` §4 freezes "whichever variant passes all 7 null suites" and allows two repair cycles. Selection on the nulls needs one confirmation run of all suites on the frozen configuration with fresh seeds (tuple seeds, `DEV_INSIGHTS.md` §8.2). Also, "permute whole blocks" is not defined when blocks have unequal sizes, which exons and 1-Mb blocks do.
- **(h) The decision rule will often condemn a correct method.** With true FWER exactly `0.05`, `P(k ≥ 14 of 200) = 0.130` and `P(k ≥ 17) = 0.024`. Across roughly 25 suite-by-configuration cells, the chance of at least one cell in the kill zone is about `0.45`, and of at least one in the repair zone about `0.97`. The expansion rule (`≤ 24/400`) fails a correct method `0.151` of the time. State the rule at the family level, or widen the per-cell bound to match the number of cells.

### Steer 13 `[BLOCKING]` (new; blocks `CP0b`) — Habitat #3's gate can be passed by the models failing to transfer, and Gate B contradicts its own registry row
- The primary data are synthetic promoters on a plasmid; both models were trained on endogenous K562 signal. If their predictions barely vary across DPR variants, then after Floor 0 the residual is essentially the assay signal. Floor 1B is `N/A` on plasmids. A Floor-2 hit plus a Booster gain above Floors 0–1B then follows from the DPR having any additive effect on HARPE, which is what the assay was built to show. That is an audit of the assay, not of the models.
- `ROADMAP.md:39` says Habitat #3 fails if residuals "collapse `>= 90%` into Floor 1A composition or Floor 2 additive main effects". Gate B condition 2 (`ROADMAP.md:58`) passes a habitat on a Floor-2 finding. The two disagree on the most likely outcome.
- Gate B's 90% rule divides by "variance/deviance captured across Floors 1–3", but Floor 3 is a set of tests, not a fitted stage. The denominator is undefined.

**Required before any HARPE outcome is compared with a model prediction:** a pre-registered minimum transfer bar on `CAL` (the recalibrated model must explain a stated share of variance, number fixed now), below which the habitat is "out of domain, not auditable" and does not pass; one rule for whether Floor 2 alone passes, applied identically in the registry and Gate B; and a definition of the 90% denominator.

### Steer 14 `[WORDING]` (new) — The provenance table claims verification it does not show
`PROVENANCE_AND_ESTIMANDS.md:3` says every entry is "verified against primary publications … not guessed from memory". No DOI, quoted sentence, page or file path supports any row, and the handoff confirms no file was opened. Entries I doubt *(inference)*:
- `Puffin` "K562 PRO-cap head": I recall `Puffin` predicting technique-level tracks aggregated over samples, not cell-type-specific heads. The Habitat #3 estimand depends on this.
- `nuCpos` cited as "Awazu (2017)": I believe `nuCpos` is by Kato and colleagues.
- "standard MFASS evaluation in Jaganathan 2019": I do not recall that paper using MFASS.
- Arm 5A compares `NuPoP v2` (mouse model) with `nuCpos` (yeast model), which confounds tool with training species.

**Required in `CP0a`:** a source ledger with one line per row (DOI or path plus the quoted sentence or field), committed with the handoff, and the header reworded until then.

### Steer 15 `[WORDING]` (new) — Small items
- `CP0a` needs a stated guard: on `DEV`, compute only counts, block structure and model predictions. Outcome variance, ACF and ICC come from `CAL`. `FOUR_FLOOR_SPEC.md` §5.1 currently computes the design effect from `DEV` residuals.
- Tier-1 uses Gaussian and Bernoulli (NB only in a non-gating arm). Suite 1 "across all 5 GLM families" tests two families nothing in Tier-1 uses; `CP0b` will hit the estimator cap sooner for it.
- `NULL_SUITES_SPEC.md` and `PROVENANCE_AND_ESTIMANDS.md` restate split chromosomes, contrary to `SPLIT_PROTOCOL.md:4` and the handoff. Values agree today; point to the table instead.
- `ROADMAP.md:4` still opens with "Universal". `META_PLAN.md:13` still describes the pre-remediation scope.
- *(inference)* Most MFASS variants have `ΔPSI` near zero, so a Gaussian `ΔR²` bar on that arm may be dominated by a small minority of variants. Worth reporting the outcome distribution on `CAL` in `CP0a`.

### Pass 2 summary

| # | Tag | Status after Pass 2 | Blocks |
|---:|---|---|---|
| 1 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 3 | `[BLOCKING]` | `OPEN` | any `GSE296340` / Arm 5A manifest or staging |
| 4 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 5 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 6 | `[BLOCKING]` | `OPEN` | `CP0b` |
| 7 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 8 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 9 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 10–12 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 13 | `[BLOCKING]` | `OPEN` (new) | `CP0b`, and any HARPE outcome-vs-prediction comparison |
| 14 | `[WORDING]` | `OPEN` (new) | due in `HANDOFF_CP0A.md` |
| 15 | `[WORDING]` | `OPEN` (new) | due in `HANDOFF_CP0A.md` |

---

## Pass 3 — `CP0a` Audit (2026-12-02)

- **Audited commit:** `e2e102c`, read at HEAD `6b809b9`, which adds only `docs/audit/HANDOFF_CP0A.md`. Tracked tree clean; the only untracked content is the gitignored `data/` and `splits/manifests/`.
- **Verdict:** **`CP0a` does not yet clear to enter `CP0b`.** The execution constraints O.J.R. set for `CP0a` were all met, and Pass 2 Steers 3, 6, 13, 14 and 15 are closed. Four new `[BLOCKING]` steers (16–19) stand in the way. All four are fixable without new data: spec edits, two manifest regenerations with re-hashing, and two recomputed power figures. A short Pass 4 on that remediation is enough.
- **Decision for O.J.R.:** Steer 18. Habitat #1 missed its pre-registered power bar and the gate was rewritten to fit. My default is stated in the steer; it stands unless you override it.
- **Steer 2:** waived by O.J.R.; not re-examined. No v1 result was used in this pass.

### `CP0a` execution checks

| Check | Result | Basis |
|---|---|---|
| Zero estimator / null code | **Pass** | All nine `pilot/cp0a_*.py` read in full. No test statistic, permutation, bootstrap, floor fit or booster. One `np.linalg.lstsq` call (`cp0a_habitat2_germline.py:316`) fits a quadratic in 1-Mb GC to `CAL` residuals as a diagnostic. |
| Zero `GSE296340` files | **Pass** | `data/` holds 13 files, 902 MB, none from `GSE296340`. The string occurs only in guard assertions. No URL for it in `cp0a_download_stage.py`. |
| `VAULT_FINAL` guard first in parser loops | **Pass, one ordering defect** | The guard precedes any outcome parse in the MFASS, germline, Basu and PRO-cap readers. In `cp0a_habitat3_harpe.py` `read_cal_scores_only`, the score field is parsed to a float one line before the `CAL`-only guard. The value is discarded for non-`CAL` rows and enters no statistic. Carried in Steer 19. |
| Zero `DEV` / `VAULT_FINAL` outcome reads | **Pass** | `DEV`, `VAL_DEV` and vault manifests carry identifiers, coordinates, block labels and region labels only. Outcome columns are read for `CAL` rows only. Only the chr16 VCF was downloaded or opened by any script. |
| 20/20 manifest SHA256 | **Pass** | `sha256sum -c splits/SHA256SUMS.txt`: 20 of 20 `OK`; 20 files on disk. |
| `CAL`-only ACF / ICC / power | **Pass on provenance, not on content** | Every variance, ACF, ICC and `ΔLL` in `results/cp0a_*.json` comes from `CAL`. `DEV` contributes counts, block structure and prediction-only Fisher weights. Two of the resulting power figures do not support the conclusions drawn from them (Steers 17, 18). |
| `VAULT_FINAL` sealed | **Sealed** | No vault outcome exists in any manifest or result file. One unattributed observation is listed under Steer 20. |

The `dev_outcomes_inspected: false`, `vault_outcomes_inspected: false` and `steer3_gse296340_touched: false` fields in every result file are literals written by the scripts, not measurements. The table above rests on reading the code, not on those fields.

### Files read in full this pass
`docs/audit/HANDOFF_CP0A.md`, `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `ROADMAP.md`, `docs/PROVENANCE_SOURCE_LEDGER.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `AUDIT_STATE.md`, all nine `pilot/cp0a_*.py`, and `results/cp0a_habitat1_mfass.json`, `cp0a_habitat2_germline.json`, `cp0a_habitat3_harpe.json`, `cp0a_habitat5b_basu.json`, `cp0a_secondary_procap_and_decoys.json`, `cp0a_summary.json`.

### Read in part or as diff
`README.md` and `docs/META_PLAN.md` (diff against `d8c32a3`, plus §3.7 Rules 1 and 8). `results/cp0a_procapnet_folds.json` (fold 0 and fold 3 entries). `results/cp0a_live_access_probe.json` (first 60 lines). `.gitignore` (diff). `~/code/weft-phase/splits/SPLIT_PROTOCOL.md` (split table, now at its commit `8a678ec`).

### Not read
`AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/HANDOFF_PRE_CP0.md` (unchanged since Pass 2 by diff stat). The contents of every manifest and every raw data file (hashed and listed, not opened). The `ProCapNet` tarball. No paper, DOI, GEO or ENCODE page was opened, so no ledger row was checked against its source. No script was re-run; every number below is from the committed JSON or from arithmetic on it.

### Inference (from memory or reasoning, unverified)
- That `SpliceAI`'s published test set removed genes with paralogs, and that this would remove a large share of MFASS exons (Steer 19).
- The estimate that the HARPE seed scheme misses about 12% of pairs at Hamming distance 3 is my own calculation, not a measurement on the library.
- The arguments in Steers 16 and 17 are statistical reasoning. The binomial figures in Steer 20 were computed exactly.

---

### Verification of Pass 2 open steers

| # | Tag | Pass 3 status | Basis |
|---:|---|---|---|
| 3 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `SPLIT_PROTOCOL.md:24,33` now gives `DEV` `chr1,3,5,7,9,11,13,15,17,19,22`, `VAL_DEV` `chr4,6,12,14,18,21`, `VAULT_FINAL` `chr2,8,10,16,20`, identical to the owner's table (re-read today; unchanged between `781a0b7` and `8a678ec`). Arm 5A is deferred to Stage 2 and nothing was staged. Carried condition: the proposed `CAL = chr1` is not yet in the owner's file and must be before any Stage-2 Arm 5A work. |
| 6 | `[BLOCKING]` | **`VERIFIED_CLOSED`** (a–h as written) | (b) no planted block shift; (c) signal-free data defined by circular shift and block re-pairing; (d) variance spike on the CpG cell at positions 10–11; (e) positional driver, oracle disables Floor 0 and centering; (f) one oracle rule with a conservative branch; (g) one procedure, fresh-seed confirmation, unequal blocks handled by one sign per block; (h) kill threshold `k ≥ 21/200`, which a correct method hits in 1.6% of 14-cell runs. Item (a) was fixed as I asked, and the fix exposes a different defect, opened as Steer 16. |
| 13 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Transfer bar `R²_CAL ≥ 0.15` / `ΔLL_CAL ≥ 0.002` bits per site is Gate B condition 1 and in the Habitat #3 sheet. Registry row #3 and Gate B condition 3 now agree that Floor 2 alone does not pass Habitat #3. `Floor1_share` has a fitted denominator. No HARPE outcome was compared with any model output. Other edits made to Gate B in the same commit are Steer 18. |
| 14 | `[WORDING]` | **`VERIFIED_CLOSED`** | The ledger exists with a DOI, accession or path per row. `Puffin` is corrected to cell-type-aggregated tracks, `nuCpos` to Kato, Shimizu and Urano 2021, Arm 5A to mouse versus mouse, and the Jaganathan–MFASS sentence is gone. Only the `Baymer` and `ProCapNet` rows quote a field; the rest paraphrase. I have not checked any row against its source. Leftover in Steer 20. |
| 15 | `[WORDING]` | **`VERIFIED_CLOSED`** | `FOUR_FLOOR_SPEC.md` §5 states the `DEV`-outcome guard and the scripts follow it. Suite 1 covers three families. `NULL_SUITES_SPEC.md` no longer restates split chromosomes. `ROADMAP.md:4` and `META_PLAN.md:13` are reworded. The MFASS `CAL` distribution is reported: 52% of variants have `|ΔPSI| < 0.05`, 6.2% have `|ΔPSI| ≥ 0.20`, and the first percentile is −0.89. Leftovers in Steer 20. |

`ProCapNet` fold: `Pre-CP0` registered "Fold 0" for HARPE without the fold table. The table from the ENCODE tarball shows fold 0 tests `chr1, chr4` and fold 3 tests `chr7, chr8, chr9`. Switching to fold 3 lets one model serve HARPE and the `chr8` / `chr9` PRO-cap arm. The change was made before any model was run and I accept it.

---

### Steer 16 `[BLOCKING]` (new; blocks `CP0b`) — Two "real" null suites cannot fail the procedure they are meant to test
The pre-registered test (`FOUR_FLOOR_SPEC.md` §4) draws one random sign per block and compares the observed statistic with the sign-flipped ones.

- **Suite 2** generates each null replicate by drawing one random replicate swap per 1-Mb block, which flips the sign of that block's residuals. That is the same operation the test uses for its reference distribution, on the same blocks. The rejection rate is therefore exactly nominal by construction, whatever the weights, the dispersion estimate or the real dependence between blocks. The spec calls this the "primary NB calibration suite"; it can detect a coding error and nothing else.
- **Suite 7a, `dd-loss` half:** swapping model labels per block flips the sign of that block's loss difference. Same identity, same consequence. The `dd-resid` half is not affected.

This is the "check that cannot fail" failure mode. The oracles do not rescue it: they show a different procedure fails, not that the registered one could.

**Required before either suite is coded:** impose the null symmetry on a unit strictly coarser than the test's block (for example chromosome arm or 10-Mb super-block swaps against 1-Mb test blocks), so the suite tests whether treating blocks as independent holds on real data. State the number of coarse units per split. If too few exist for a usable null, relabel the suite as an implementation check and remove it from the `REAL` calibration evidence.

Two smaller gaps in the same file, to fix in the same edit:
- Suite 3's circular shift is defined for a site-level track. The Habitat #2 outcome is per site and alternate allele, and shifted positions fall on different reference bases and partly outside the accessibility mask. The spec must say what is shifted and what happens at masked positions.
- `FOUR_FLOOR_SPEC.md` §3 says the new within-block centering is "validated directly inside Suites 3 & 4". Neither suite mentions it.

### Steer 17 `[BLOCKING]` (new; blocks `CP0b` Check 8 and any Habitat #2 gate use) — Habitat #2's power certificate is not the power of any defined test
Under the registered design (1-Mb blocks), `results/cp0a_habitat2_germline.json` gives effective Fisher weight `W_eff = 617` on `DEV`, against a bar of 2,000 and the new floor of 1,000. The handoff reports `W_eff = 23,866` instead. That figure is built as follows (`cp0a_habitat2_germline.py:284–332`): subtract each 1-Mb block's mean residual, then measure the design effect across **100-kb** sub-blocks (26.5), then divide the raw weight by it.

- The test's independence unit is still stated as the 1-Mb block (`ROADMAP.md:38`, `FOUR_FLOOR_SPEC.md` §3). `DEV` has 39 of them. The 23,866 figure assumes about ten times as many independent units as the stated test has. With 39 clusters, a 9-df cluster-sandwich statistic across 190 pairs is close to rank-deficient, and the formula does not see that.
- If 100-kb sub-blocks are meant to be the unit, their independence within a megabase is unmeasured. Centering forces negative correlation between sub-blocks of the same block; real 100-kb-to-1-Mb structure adds positive correlation.
- Block means on `DEV` are a nuisance fit on `DEV` outcomes. `FOUR_FLOOR_SPEC.md` §2 says every nuisance term is fitted on `CAL` only. The step may be acceptable, like stratum centering, but the spec has to say so.
- The projection treats each site as one observation with the three alternate-allele probabilities summed. The estimand sheet defines the unit as site × alternate allele.
- ACF across 40–5,000 bp is flat at about 0.002 before centering and 0.0004–0.001 after. The dependence is at megabase scale, which is what the 1-Mb design effect of 1,023 says.

**Required:** name the one clustering unit the Habitat #2 test will use; report the number of such units on `DEV`; recompute the design effect on `CAL` at that unit, after the exact centering the test will apply, on the registered site × allele unit; amend §2 for the `DEV`-side centering; include the step in Suites 3 and 4. If the recomputed `W_eff` is below 1,000, Habitat #2 fails Gate B condition 2 as now written, and that goes to O.J.R. rather than to another redesign.

### Steer 18 `[BLOCKING]` (new; decision for O.J.R.) — Habitat #1 missed its registered power bar, the gate was rewritten around the measured value, and the measured value is too high
- At `d8c32a3`, Gate B required `N_eff ≥ 2,000` for continuous arms, and the Habitat #1 row listed "`N_dev < 2,000` or `W_eff` fails power bar" as a falsifier. `CP0a` measured `N_eff = 1,059`.
- At `e2e102c`, Gate B condition 2 has a new band, `N_eff ∈ [1,000, 2,000)`, that passes with restricted tests, citing the 1,059 figure in the gate text. The falsifier is gone from the row. `ROADMAP.md`'s changelog has no entry for the change.
- The 1,059 counts every `DEV` row, including variants with no measured outcome. On `CAL`, 192 of 2,544 rows (7.5%) have none. At that rate `DEV` has about 2,780 usable variants and `N_eff ≈ 980`, below the new floor.
- The exon ICC of 0.121 is from raw `CAL` outcomes, before any model. It could move either way after Floor 0.
- At `N_eff = 1,059` the smallest single-position effect detectable at 80% power explains about 2.0% of variance, four times the 0.005 Booster bar. With 52% of variants near zero effect, a null on this arm would say little.

In mitigation: no `DEV` outcome had been seen, dropping the 820-pair scan is what `META_PLAN.md` §3.7 Rule 1 prescribes, and the change narrows the tested family.

**My default, binding unless O.J.R. overrides:** the restriction to order-1, targeted contrasts and `dd-loss` is accepted as a dated post-measurement amendment, recorded as such in the changelog and the registry row. The 1,000 floor is not accepted as written, because it was set after the number it screens. The builder must (1) recount `N_eff` on rows with a recorded outcome, by a committed script that outputs the count only, after the Steer 19 manifest fix; (2) restore a power falsifier to the Habitat #1 row; (3) state on the card that a Habitat #1 null is uninformative below its `MDE_80%`. If the recount is below 1,000, Habitat #1 fails condition 2 by the builder's own rule, and whether it stays gating is O.J.R.'s call, not the builder's.

### Steer 19 `[BLOCKING]` (new; blocks `CP0b`) — Two locked manifests do not implement the protocol they are locked under
- **MFASS, no paralog exclusion.** `SPLIT_PROTOCOL.md:19` and `PROVENANCE_AND_ESTIMANDS.md:11–12,28,42` say genes paralogous to training-chromosome genes are excluded. `cp0a_habitat1_mfass.py` filters on chromosome, category and coordinate only. The gating habitat's held-out claim rests on that exclusion. Applying it will cut `N` further *(inference: possibly by a large share)*, which feeds Steer 18.
- **HARPE, clusters are not "edit distance ≤ 3".** The script links sequences that share any of five exact seed windows of the 19-nt region. That guarantees linkage at Hamming distance ≤ 2 only, takes no account of insertions or deletions, and its docstring claims more than 98% of distance-3 pairs are caught without measuring it *(my estimate: about 88%)*. Near-duplicates can therefore sit on both sides of the `CAL` / `DEV` / vault boundary.
- **HARPE reader ordering.** Move the `CAL`-only guard above the score parse, so the guard is the first statement as the charter requires.

**Required:** either implement both rules as written, or rewrite the protocol to describe what was built and stamp the consequence. Then regenerate the affected manifests and `SHA256SUMS.txt`. The manifests are described as permanently locked; this is the last cheap moment to change them, since no `DEV` outcome has been read. The Habitat #2, Basu, PRO-cap and decoy manifests are unaffected.

### Steer 20 `[WORDING]` (new) — Small items
- `results/cp0a_downloads.json` is written by `cp0a_download_stage.py` but is not committed and not on disk. The handoff's transfer speed and footprint figures come from it. Disk shows 902 MB against the handoff's 913 MB.
- The three `*_inspected` / `*_touched` flags are hard-coded. Either derive them or label them as declarations.
- Gate B condition 1 is headed "Pre-Registered Before Viewing Outcomes". For Habitat #2 the same commit reports `ΔLL_CAL = 0.0096`, so that bar was set with its answer known.
- `NULL_SUITES_SPEC.md` §1.4: `P(k ≥ 34 of 500) = 0.045`, not 0.044. The false-kill rate is 1.6% for 14 cells and 1.7% for 15, not "< 1.5%". A run whose pooled rate falls in (0.058, 0.065] has no defined outcome; with four cells a correct method lands there about 15% of the time. `λ̂` is never defined.
- Leftovers: `PROVENANCE_AND_ESTIMANDS.md:33` still says "`nuCpos` yeast chem"; `ROADMAP.md:92` still says "5 GLM families"; `ROADMAP.md:97` still schedules Arm 5A in `CP1-T1`; `ROADMAP.md:5` says "`CP0a` Active" and `README.md` says "GREEN FOR CP0a ONLY" while `AUDIT_STATE.md` is `RED`.
- The clustering docstring in `cp0a_habitat3_harpe.py` is working notes, including abandoned alternatives. Replace it with a description of what the code does.
- **Unattributed file access, for the builder to explain.** The v1 copies of the chr22, chr18 and chr20 VCFs under `~/code/WEFT/data/germline/` (the `DEV`, `VAL_DEV` and vault chromosomes of Habitat #2) carry access times of 22:49:59 and 22:54:39–40 tonight, inside the `CP0a` run window. Every file under `~/code/WEFT/data/` was touched in the same two seconds at 22:54, which looks like a directory sweep and is too fast to have parsed them. No committed script opens these files and none of their content appears in any result. Please state what ran at those two times.

### Pass 3 summary

| # | Tag | Status after Pass 3 | Blocks |
|---:|---|---|---|
| 1, 4, 5, 7–12 | — | `VERIFIED_CLOSED` (Pass 2) | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 3 | `[BLOCKING]` | `VERIFIED_CLOSED` | — (owner-side `CAL` record due before Stage 2) |
| 6 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 13 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 14 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 15 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 16 | `[BLOCKING]` | `OPEN` (new) | `CP0b` |
| 17 | `[BLOCKING]` | `OPEN` (new) | `CP0b` Check 8; any Habitat #2 gate use |
| 18 | `[BLOCKING]` | `OPEN` (new) | `CP0b`; O.J.R. decision if recount `N_eff < 1,000` |
| 19 | `[BLOCKING]` | `OPEN` (new) | `CP0b` |
| 20 | `[WORDING]` | `OPEN` (new) | due with the Steer 16–19 remediation |

---

## Pass 4 — `CP0a` Remediation + Habitat #1 Replacement (2026-12-03)

- **Audited commits:** `64f3ad5` (Steers 16–20) and `9db2bff` (Habitat #1 replacement), read at HEAD `34aacf7`, which changes only `docs/audit/HANDOFF_CP0A_R2.md`. Tracked tree clean; untracked content is the gitignored `data/`, `splits/manifests/` and `pilot/__pycache__/`.
- **Verdict:** **`CP0a` clears to enter `CP0b`, on two scoped conditions (Steer 21).** Steers 16–20 are closed. The conditions concern the new Habitat #1 dataset: its real-null construction is not yet written, and its power figure rests on a proxy. Neither stops estimator code being written; each must be met before the named `CP0b` step. `AGENTS.md` §3 keeps `AUDIT_DEBT = RED` while any steer is open, so this entry needs O.J.R.'s scoped decision recorded in `AUDIT_STATE.md`, as after Pass 2.
- **Habitat #1 replacement:** recorded in `AUDIT_STATE.md` as O.J.R.'s decision of 2026-12-03 (Option 2A). I audited its execution, not the choice.
- **Steer 2:** waived by O.J.R.; not re-examined.
- **Correction to Pass 3:** I estimated that MFASS `DEV` would lose about 7.5% of rows to missing outcomes. It loses none; all 192 missing rows are on `CAL`. The MFASS collapse to `N_eff = 161` comes from the paralog filter alone.

### Execution checks

| Check | Result | Basis |
|---|---|---|
| Zero estimator / null code | **Pass** | No fit, permutation or bootstrap call in any `pilot/*.py`. `scipy` is imported for χ² quantiles only. The Pass 3 `lstsq` call is gone. |
| Zero `GSE296340` files | **Pass** | 23 files, 1,015 MB under `data/`; none match. |
| 24/24 manifest SHA256 | **Pass** | `sha256sum -c splits/SHA256SUMS.txt`: 24 of 24 `OK`; 24 files on disk. The four Habitat #2 hashes are unchanged from Pass 3. |
| Zero `DEV` / `VAULT_FINAL` outcome values read | **Pass** | SpliceMap: `ref_psi` is parsed only after `if chrom != "chr1": continue`; the manifest pass reads gene, structure, coverage (`median_n`) and sequence only. Germline: only the chr16 VCF is opened. HARPE: guard now precedes the score parse. MFASS reads whether `v2_dpsi` is present on every split, including the vault, and never its value. |
| `VAULT_FINAL` sealed | **Sealed** | No vault outcome value in any manifest or result. |

### Files read in full this pass
`docs/audit/HANDOFF_CP0A_R2.md`, `AUDIT_STATE.md`, `pilot/cp0a_habitat1_gtex_splicemap.py`, `pilot/cp0a_fetch_gtex_splicemap_paralogs.py`, `pilot/cp0a_download_splicemap.py`, `results/cp0a_habitat1_gtex_splicemap.json`, `results/cp0a_splicemap_paralog_audit.json`, `results/cp0a_mfass_paralog_audit.json`.

### Read in part or as diff against `6b809b9`
`docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `ROADMAP.md`, `splits/SPLIT_PROTOCOL.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `docs/PROVENANCE_SOURCE_LEDGER.md`, `README.md` (diffs). `pilot/cp0a_habitat2_germline.py` (lines 95–440). `pilot/cp0a_habitat3_harpe.py` and `pilot/cp0a_write_sha256sums.py` (diffs). `pilot/cp0a_habitat1_mfass.py` and `pilot/cp0a_inventory_downloads.py` (keyword lines). `results/cp0a_habitat1_mfass.json`, `cp0a_habitat2_germline.json`, `cp0a_summary.json`, `cp0a_downloads.json` (selected fields).

### Read-only inspection I ran
- Header and one `chr1` (`CAL`) row of `Liver_splicemap_psi5.csv.gz`, to confirm column meanings.
- A count on the SpliceMap `CAL` and `DEV` manifests (which hold no outcomes) of distinct competing events and of sites within 20 bp of another.

### Not read
`pilot/cp0a_fetch_mfass_paralogs.py`, `cp0a_habitat5b_basu.py`, `cp0a_secondary_procap_and_decoys.py`, `cp0a_verify_*.py`, `cp0a_download_stage.py` (the last three unchanged). `results/cp0a_habitat3_harpe.json`, `cp0a_habitat5b_basu.json`, `cp0a_secondary_procap_and_decoys.json`, `cp0a_splicemap_downloads.json`. `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/META_PLAN.md` (unchanged). Manifest contents beyond the counts above. No paper, Zenodo, Ensembl or GEO page was opened. No script was re-run, so the paralog table, the manifests and every figure are taken as committed.

### Inference (from memory or reasoning, unverified)
- That `Pangolin` was trained on tissue splice-site usage from a dataset other than GTEx, and that `SpliceAI`'s test set excluded genes with paralogs. The held-out status of the new arm rests on both.
- That in SpliceMap `psi5` fixes the donor and varies the acceptor, and `psi3` the reverse. The script assumes this; the one row I read is consistent with it.
- The reasoning in Steer 21 about compositional outcomes.

---

### Verification of Pass 3 steers

| # | Tag | Pass 4 status | Basis |
|---:|---|---|---|
| 16 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Suite 2 swaps replicates per 10-Mb super-block (14 `CAL` + 15 `DEV` = 29) against 1-Mb test blocks. Suite 7a `dd-loss` swaps models per 10-Mb super-block (24 on SpliceMap `CAL`) against gene-level test blocks. Both counts are computed from the manifests by `cp0a_write_sha256sums.py` and match `cp0a_summary.json`. The null symmetry is now coarser than the test's, so either suite can fail if blocks are dependent. Suite 3's shift is defined on the compressed accessible array in fixed allele-slot order, and Suites 3 and 4 name the block-local centering step. |
| 17 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | One unit is named everywhere: 100-kb blocks, 353 on `DEV`, 785 on `CAL`. Centering uses the same block, so no block borrows from a neighbour. The unit of observation is site × allele (75.7 M on `DEV`). `FOUR_FLOOR_SPEC.md` §2 is amended for the `DEV`-side centering. The design effect is now measured on the score the test uses: median 1.14, 90th percentile 1.43, maximum 1.94 across 24 flank features on `CAL`, giving `W_eff = 458,176`. See the note below on what that figure omits. |
| 18 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | The 1,000–2,000 band is withdrawn and `N_eff ≥ 2,000` restored. The power falsifier is back in the Habitat #1 row. The changelog records the sequence. MFASS under the strict paralog filter has 638 `DEV` variants in 50 exons, `N_eff = 161`, and is demoted to non-gating. The replacement is O.J.R.'s decision; its power figure is Steer 21. |
| 19 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | MFASS and SpliceMap manifests exclude every gene with an Ensembl paralog on a training chromosome (1,792 of 5,756 protein-coding genes kept; 141 of 705 MFASS exons kept). HARPE clustering is exact: four disjoint blocks of 5, 5, 5 and 4 bases guarantee that any pair within Hamming distance 3 shares a block, and the packed-XOR distance is computed correctly. The HARPE guard precedes the score parse. All 24 manifests are re-hashed. |
| 20 | `[WORDING]` | **`VERIFIED_CLOSED`** | `cp0a_downloads.json` is committed and derived from disk. Flags are renamed `declared_*`. Gate B condition 1 states that the Habitat #2 bar was not set blind. Binomial figures are corrected, the pooled pass bound is now 0.065 with no gap, and `λ̂` is defined. The four stale lines are fixed and the HARPE docstring is rewritten. The access-time explanation is recorded; see below. |

**Habitat #2 power figure.** The 458,176 covers clustering within a 100-kb block. It does not cover dependence between blocks: adjacent-block score correlation on `CAL` has median 0.07 and reaches 0.58 for one feature. The builder attributes the maximum to real signal and block-size variation, which is plausible and untested. Suite 3's circular shift is the right test of it. Even the most pessimistic figure in the file (12,667) clears the bar, so the steer closes.

**Access times.** The builder reports that an uncommitted helper opened the v1 chr22 VCF to read header lines, and that a recursive `grep` over `~/code/WEFT/` produced the 22:54 sweep. Both are consistent with what I saw; neither can be verified, since the helper was deleted. chr22 is `DEV`, not vault, and nothing from it appears in any result. Rule going forward, carried in Steer 22: no uncommitted script opens a held-out file.

---

### Audit of the Habitat #1 replacement (GTEx v8 SpliceMap, four tissues)

What holds:
- **Split and guards.** `CAL` chr1, `DEV` chr3 and chr5, `VAL_DEV` chr7, vault chr9, as for MFASS. The vault guard is the first statement in the manifest loop, and the outcome pass is `CAL`-only.
- **Outcome-blind selection.** Sites are kept on gene membership, event structure, coverage (`median_n ≥ 10`) and a valid 41-bp window. `ref_psi` and `k` are never used to select.
- **Counts.** `DEV` has 17,103 sites (8,511 donor, 8,592 acceptor) in 502 genes. On `CAL`, 99.95% of donor windows carry `GT`/`GC` and 99.94% of acceptor windows carry `AG` at the expected offset, so the anchoring is right.
- **Paralog filter.** Applied before any split, from one table.

What the handoff does not say:
- **The outcome is close to binary.** On `CAL`, 81% of sites have mean usage below 0.05 or above 0.95; the median is 0.016. The arm mostly asks which of several competing sites is the dominant one.
- **Outcomes within an event are tied.** Usage across the junctions of one event sums to one. `DEV` has 2,760 donor events and 2,949 acceptor events.
- **Windows overlap.** 907 of 8,511 donor sites and 1,970 of 8,592 acceptor sites on `DEV` lie within 20 bp of another site of the same type.
- **The paralog table is not versioned.** It comes from a live Ensembl query with no release recorded. Its file hash is in `cp0a_downloads.json`.

### Steer 21 `[BLOCKING]` (new; scoped — does not block `CP0b` entry) — Habitat #1's real null and power certificate were not carried over to the new dataset
- **(a) Blocks the SpliceMap arm of Suites 3 and 4.** Suite 3 now names SpliceMap as its data, but the construction, the oracle and Suite 4 still describe MFASS (`NULL_SUITES_SPEC.md:49,50,54`). The stated method pairs each block's outcomes with another block "of matched size", allowing a difference of one. SpliceMap genes hold from one to over a hundred sites, so that rule cannot be applied as written. The spec must define the gene-level null for this dataset before that arm is coded, and say how it treats the within-event tie.
- **(b) Blocks any Habitat #1 `DEV` outcome read (`CP1-T1`).** `N_eff = 6,403 / 7,716` comes from a one-way ICC of raw usage by gene (0.012 and 0.004). With outcomes that sum to one within an event, negative within-event correlation offsets positive within-gene correlation, so a near-zero ICC does not show that sites are near-independent for the test's score. At an assumed ICC of 0.10 the margin over 2,000 is 7–16%. Habitat #2 already has the right measurement: the design effect of the actual feature score on `CAL`. **Required in `CP0b`:** compute that score-level design effect for Habitat #1 on `CAL`, after Floor 0, at gene clusters, and restate `N_eff`. If it is below 2,000, the habitat fails Gate B condition 2 and goes to O.J.R.

### Steer 22 `[WORDING]` (new) — Small items, due in `HANDOFF_CP0B.md`
- Record the Ensembl release behind both paralog tables.
- `FOUR_FLOOR_SPEC.md:52,65` still cite `exon_id`, 1-Mb blocks and MFASS as the working examples.
- State in the estimand sheet that the Habitat #1 outcome is near-binary on `CAL`, and that 11% of donor and 23% of acceptor windows on `DEV` overlap another.
- Label `W_eff = 458,176` as within-block only wherever it is quoted.
- Suite 3's germline shift makes the outcome independent of sequence context, so it does not exercise the link between a site's predicted rate and its variance. Say so; Suites 1 and 6 carry that.
- The MFASS reader checks outcome presence on vault rows. Say so in the script header, which currently reads as if the vault outcome column is never touched.
- The handoff calls the deleted helper's behaviour verified. Reword as reported.
- No uncommitted script may open a held-out file, including v1 copies.

### Pass 4 summary

| # | Tag | Status after Pass 4 | Blocks |
|---:|---|---|---|
| 1, 3–15 | — | `VERIFIED_CLOSED` (Passes 2–3) | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 16 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 17 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 18 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 19 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 20 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 21 | `[BLOCKING]` | `OPEN` (new, scoped) | (a) SpliceMap arm of Suites 3–4; (b) any Habitat #1 `DEV` outcome read |
| 22 | `[WORDING]` | `OPEN` (new) | due in `HANDOFF_CP0B.md` |

---

## Pass 5 — `CP0b` Audit (2026-12-03)

- **Audited commits:** `df5ad33` (Steer 21(a) spec, Steer 22) and `6564426` (Stage-1 code, null suites, Steer 21(b)), read at HEAD `6eb6457`, which adds only `docs/audit/HANDOFF_CP0B.md`. Tracked tree clean.
- **Verdict:** **`CP0b` does not clear to `CP1-T1`.** The estimator code is sound as far as I read it, and my own checks on `CAL` suggest the test is calibrated on Habitat #1 at the new 2-Mb unit. What does not hold is the Gate A record. A registered kill threshold was crossed and handled as a repair. The committed confirmation run records `GATE_A_PASS: false`. Four real-data oracles are marked as failed by a hard-coded branch. None of the failing runs is in git. Steers 23–25 block; the first needs O.J.R.'s decision. The route to clearance is short and is listed in the summary.
- **Steer 2:** waived by O.J.R.; not re-examined.

### Execution checks

| Check | Result | Basis |
|---|---|---|
| Zero positive `DEV` outcome reads | **Pass, with one precision** | SpliceMap readers skip every row not on `chr1` before any outcome parse. Germline opens only the `chr16` VCF; the `chr22` file read is the accessibility BED (sequence only). HARPE readers test `CAL` membership before the score parse. Suite 2 reads PRO-cap replicate counts on `DEV` `chr8`, as `NULL_SUITES_SPEC.md` Suite 2 has specified since Pass 3; no model prediction is joined to them. The handoff's "zero `DEV` outcomes" should say this. |
| `VAULT_FINAL` sealed | **Sealed** | Every reader loop has its exclusion test first. No vault file is opened. |
| 24/24 manifest SHA256 | **Pass** | `sha256sum -c splits/SHA256SUMS.txt`: 24 of 24 `OK`. |
| Zero `GSE296340` files, zero Rust | **Pass** | None under `data/`; no `.rs` or Cargo file tracked. |
| Gate A as recorded | **Fail** | `results/cp0b_null_suites_final.json`: `"check8_pass": false, "GATE_A_PASS": false`. See Steer 24. |

### Files read in full this pass
`docs/audit/HANDOFF_CP0B.md`, `AUDIT_STATE.md`, `src/weft_audit/__init__.py`, `glm_floors.py`, `cluster_test.py`, `booster_and_power.py`, `pilot/cp0b_run_nulls.py`, `pilot/cp0b_score_splicemap_cal.py`, `pilot/cp0b_score_splicemap_cal_reps.py`, `docs/NULL_SUITES_SPEC.md`, `results/cp0b_null_suites_final.json`, `results/cp0b_check8_r250_confirm.json`, `results/cp0b_steer21b_habitat1_cal_deff.json`, `results/cp0b_staged_assets.json`.

### Read in part or as diff
`docs/FOUR_FLOOR_SPEC.md` (§2 end to §5). Diff `34aacf7..df5ad33` for `docs/NULL_SUITES_SPEC.md`, `AGENTS.md`, `docs/audit/HANDOFF_CP0A_R2.md`. Keyword lines of `docs/PROVENANCE_AND_ESTIMANDS.md`, `docs/PROVENANCE_SOURCE_LEDGER.md`, `splits/SPLIT_PROTOCOL.md`, `ROADMAP.md`, `pilot/cp0b_stage_assets.py`. Header of `pilot/cp0a_habitat1_mfass.py`.

### Read-only inspection I ran (`CAL` `chr1` only; scripts kept outside the repo; nothing written to it)
- **Design effect by block size.** Same formula as the builder's, on the Pangolin Floor-0 residual from `cal_chr1_predictions.tsv.gz`.
- **Circular-shift null.** `CAL` outcomes kept in genomic order and shifted by a random offset against fixed sequences, so real spatial dependence is preserved. 200 replicates, tested with the repo's own functions unclustered, at gene clusters and at 2-Mb blocks.
- **Suite 7a reproduction.** The committed construction on `cal_chr1_spliceai_rep1_vs_rep2.tsv.gz`, at gene clusters and at 2-Mb blocks, with and without the pre-flip linear adjustment. 200 replicates, my seeds.

### Not read
`README.md`; `ROADMAP.md`, `PROVENANCE_*`, `SPLIT_PROTOCOL.md` beyond keyword lines; `FOUR_FLOOR_SPEC.md` §§1–2; the other `df5ad33` edits to `pilot/cp0a_*`; `docs/BLUEPRINT.md`, `DEV_INSIGHTS.md`, `META_PLAN.md`, `AGENTS.md` beyond the diff; manifests; the Pangolin model code. I did not re-run any builder script. Every Gate A figure is taken from the committed JSON. No run before `confirm-v6` exists to read.

### Inference (from reasoning, unverified)
- That the 22/200 the handoff reports at gene clusters was obtained before the pre-flip adjustment was added. My reproduction gives exactly 22/200 without it and 16/200 with it, but on different seeds.
- That `spliceai1.h5` and `spliceai2.h5` are two training replicates of one architecture.
- The size of the Floor-0 refit effect discussed in Steer 26.

---

### Verification of Pass 4 steers

| # | Tag | Pass 5 status | Basis |
|---:|---|---|---|
| 21(a) | `[BLOCKING]` | **`VERIFIED_CLOSED` as written; new issue carried in Steer 25** | `df5ad33` defined a gene-level null before the arm was coded and handled the within-event tie, which is what the steer asked. `6564426` then replaced that construction and withdrew its oracle requirement after results were seen. That is Steer 25. |
| 21(b) | `[BLOCKING]` | **`VERIFIED_CLOSED`** | Score-level design effect computed on `CAL` after Floor 0, at gene clusters and at 2-Mb blocks, for both models. I reproduce it: 90th percentile 1.75 (donor) and 1.85 (acceptor) at 2 Mb. `N_eff` clears 2,000 on every reading, including the least favourable ones the handoff omits (table below). |
| 22 | `[WORDING]` | **`VERIFIED_CLOSED`** | All eight items are present: Ensembl release 116 in the ledger and script headers (recorded after the fetch; taken as reported); `FOUR_FLOOR_SPEC.md` examples updated; near-binary outcome and window overlap in the estimand sheet; `W_eff` labelled within-block; Suite 3 scope note; MFASS header; "as reported" wording; standing rule in `AGENTS.md` §2.4. |

**Habitat #1 design effect, donor / acceptor, my computation on `CAL`:**

| Block unit | Blocks | Median | 90th pct | Max | `DEV N_eff` at 90th pct | at max |
|---|---:|---:|---:|---:|---:|---:|
| gene | 485 / 492 | 1.10 / 1.06 | 1.36 / 1.31 | 1.90 / 1.70 | 6,242 / 6,581 | 4,471 / 5,064 |
| 2 Mb | 101 / 100 | 1.19 / 1.17 | 1.75 / 1.85 | 2.81 / 3.14 | 4,866 / 4,644 | 3,025 / 2,736 |
| 5 Mb | 47 / 47 | 1.25 / 1.22 | 2.09 / 2.30 | 3.65 / 3.64 | 4,080 / 3,736 | 2,330 / 2,364 |
| 10 Mb | 24 / 24 | 1.25 / 1.22 | 2.10 / 2.52 | 3.82 / 4.12 | 4,046 / 3,414 | 2,228 / 2,083 |

The median keeps rising to 5 Mb and then flattens, so 2-Mb blocks leave roughly 5% of the variance unaccounted for at the median. Upper quantiles at 24 blocks are mostly estimation noise.

---

### What the code gets right
- `glm_floors.py`: residuals and Fisher weights are correct for the three families. Floors are fitted with frozen offsets on `CAL` only. Ridge is capped by effective degrees of freedom.
- `cluster_test.py`: the block outer-product matrix is invariant to sign flips, so one inverse serves all replicates. The statistic is a monotone map of the one in `FOUR_FLOOR_SPEC.md` §4, so adjusted p-values agree with the spec. Paired mode applies one sign vector to both models.
- Seeds are SHA256 tuples. The two cells that landed at 17 and 18 of 200 were expanded on a fresh seed exactly as §1.4 prescribes (30/500 and 29/500).
- The germline arm is a strong null: 172.8 M units, real dependence kept, and its unclustered oracle fails at 0.90.

### Steer 23 `[BLOCKING]` (new; decision for O.J.R.) — A registered kill threshold was crossed and treated as a repair, and the failing runs are not in git
- **The rule.** `NULL_SUITES_SPEC.md` §1.4: any cell at 21/200 or more, or any expanded cell above 33/500, means stop and write `KILL_REPORT.md`. §1.3 allows at most two bounded repair cycles.
- **What happened.** The handoff reports Suite 7a `dd-resid` at 22/200 with gene clusters. The builder changed Habitat #1's clustering unit to 2-Mb blocks, edited the spec to match, and continued. The runner's own comment says expansion is "never for k >= 21". No kill report exists.
- **Repair count.** The handoff lists two repair cycles (three changes) and five further "null-harness cleanups". Four of those five changed a null suite or its oracle after results were seen: Suite 2's composition adjustment, Suite 7a's linear adjustment, the Suite 6 spike size and oracle, and the replacement of the Suite 3a construction "caught by `R=500` expansion". The fifth changed `compute_mde_80` in `src/`. The final seed tag is `confirm-v6`.
- **No record.** Runs before v6 are not committed. Neither are the scripts behind the quoted diagnostics (`Tr(S_5Mb)/Tr(S_gene) = 1.0845`, the −0.2785 slope, `λ̂ = 1.46`, the +0.0226 bias, 20/200, 19/200). Earlier versions of the runner read `DEV` `chr8` PRO-cap counts while uncommitted, against the standing rule adopted in `df5ad33`.
- **My reading of the substance.** The unit change is supported. On my seeds, Suite 7a `dd-resid` gives 22/200 at gene clusters and 10/200 at 2-Mb blocks without any adjustment. A null built to catch a wrong unit caught one, and changing the unit is the right response. The rule as written does not give the builder that call.
- **Required.** (i) O.J.R. decides: ratify the continuation and the 2-Mb unit, or invoke the kill. (ii) The builder commits a run ledger: every null run, its seed tag, the code change that preceded it, and per-cell counts. If outputs are lost, say so. (iii) §1.4 is amended only by O.J.R.'s recorded decision, to say what a kill-level result on a real null permits.

### Steer 24 `[BLOCKING]` (new) — The confirmation run failed Gate A as recorded, and Check 8 does not test what the spec describes
- **Recorded result.** `cp0b_null_suites_final.json` ends `"check8_pass": false, "GATE_A_PASS": false`: order-2 power at zero effect was 0.09 against a bound of 0.08. The handoff and the commit message say "Gate A pass". The pass comes from a second file: Check 8 alone, new seed, `R = 250`. The spec fixes `R = 100` and has no expansion rule for Check 8.
- **Substance.** 9/100 then 12/250 is 21/350 = 0.060, consistent with a 5% test. A bound of 0.08 at `R = 100` fails a correct procedure about 6% of the time. The check is badly sized, not the estimator.
- **Scope.** The spec says Check 8 uses signal-free residuals "matching Habitats #1, #2, and #3 (`DEV` sample size and block structure)". The code permutes one HARPE replicate's values independently onto 10,000 germline windows in 100 arbitrary equal blocks. It validates the formula for independent data only. Clustering, unequal blocks and the habitats' real sizes are untested.
- **Required.** Register a Check 8 decision rule with an expansion step, as §1.4 has, before running it again. Run Check 8 on each Primary habitat's `CAL` block structure with shifted or permuted-by-block residuals. Then run one complete fresh-seed confirmation on frozen code. The committed file must itself read `GATE_A_PASS: true`.

### Steer 25 `[BLOCKING]` (new) — Four real-data oracles are passed by a hard-coded branch, and the spec was rewritten to fit the results
- **Hard-coded branch.** `cp0b_run_nulls.py:124–126`: for `oracle_type="low_icc_suite3_companion"` the code sets `oracle_failed = True`. This covers both SpliceMap Suite 3 cells, HARPE Suite 3 and Suite 7a `dd-loss`. Their unclustered oracles rejected at 0.040, 0.020, 0.085 and 0.025. None failed. The JSON reports `all_required_oracles_failed: true` and the handoff says "100% required oracles failed".
- **Spec changed after results.** At `df5ad33` Suite 3 required the unclustered oracle to fail at 0.50 or more on SpliceMap gene blocks. At `6564426` that became a reference figure. Suite 7 still requires the unclustered `dd-loss` oracle to reach 0.50; it reached 0.025 and is marked as failed.
- **The SpliceMap single-model null cannot detect a wrong clustering unit.** The gene-level construction of `df5ad33` kept each gene's outcomes together. The replacement permutes competing events at random around a ring, so outcomes of different events are exchangeable and any unit, including none, is valid. The suite label still claims "100% real intra-block & inter-block spatial correlation". Suite 4a inherits the same construction.
- **My check.** A circular shift that keeps real dependence gives, per 200: donor 11 / 9 / 9 and acceptor 14 / 16 / 11 (unclustered / gene / 2 Mb) on raw usage, and 13 / 8 / 13 and 8 / 13 / 14 on the Floor-0 residual. The order-1 single-model test holds at every unit. The low dependence is real; the committed suite does not show it.
- **The 7a adjustment is not needed.** Removing the linear difference between the two models before flipping removes 1.1% of the variance of their difference. At 2-Mb blocks I get 10/200 without it and 7/200 with it.
- **Suite 4's oracle is not the one specified.** The spec names a Floor-3 test without re-projection at ratio 4.0. The code runs an order-1 unclustered test. On SpliceMap it rejects at 0.645, which passes the 0.50 bar but does not show that the order-1 re-projection is needed.
- **Required.** Remove the hard-coded branch and report each oracle as measured. For arms where no oracle can fail, say so in the spec and name the suite that carries the requirement. Commit a dependence-preserving SpliceMap arm (the circular shift above, or the `df5ad33` gene-level construction). Drop the 7a adjustment or report both. Report Suite 2 with and without its adjustment. Give Suite 4 the oracle the spec names, or amend the spec with reasons.

### Steer 26 `[BLOCKING]` (new; scoped — blocks the named `CP1-T1` uses, not the Gate A rerun) — Paths `CP1-T1` will use that no suite exercises
- **Booster leaks selection (blocks any Booster figure).** `nested_cv_sparse_booster` receives features already flagged and cross-validates only the ridge fit. If features are flagged on all of `DEV` and scored on `DEV` folds, the gain is biased upward. It is not nested. The NB branch returns a Pearson statistic, not the `ΔLL` Gate B names. No null runs the booster. **Required:** flag inside each training fold; return the gated metric; add a null cell showing the gain centres on zero or below.
- **Block-local centering in `src/` is untested (blocks Habitat #2 `DEV` reads).** Suite 3b builds its scores with its own sparse code and calls only `_hotelling_wild_bootstrap`. `block_local_center=True` in `_block_scores_order1/2` never runs in any suite. **Required:** a parity test on a `CAL` subsample between the two paths.
- **Floor 0 on a continuous informative score is untested (blocks Habitat #1 and #3 single-model reads).** Suite 1's score takes nine distinct values, so strata are exact levels and centering removes all Floor-0 error. Suite 4 uses pure noise as the model score. Real scores are continuous, and isotonic levels fitted on `CAL` carry error shared by many `DEV` sites. **Required:** one refit null with real `CAL` model scores, for example fitted mean plus circularly shifted Floor-0 residual, split by block, all floors refitted.
- **Floor 1B never runs.** No suite passes regional covariates. Say so, or add a cell before a habitat uses it.

### Steer 27 `[WORDING]` (new) — Small items, due with the remediation handoff
- No script writes `cp0b_null_suites_final.json` or `cp0b_check8_r250_confirm.json`; the runner writes to `results/cp0b_nulls/`, which is absent. Record the command lines or make the script write the committed names.
- Report the maximum design effect (2.82 / 3.14 at 2 Mb) beside the 90th percentile, and that the median still rises to 5 Mb.
- `blk2mb` is defined from all of a gene's sites in the scoring script and per view in the null runner, giving 101 against 100 acceptor blocks. Use one definition.
- The 128 `DEV` blocks have no committed script behind them.
- `staged_assets.json` records no commit hash for the Pangolin clone.
- Suite 2's library ratio is 0.060. Say what the two bigWigs measure and why they differ 17-fold.
- Stale spec text: Suite 3 data source and Suite 4 still say `gene_id` blocks and "size-stratum-deranged"; the Suite 3 oracle line cites MFASS exons; Suite 4 describes a germline arm that was not run; Suite 5's formula is additive Gaussian noise but the code uses multiplicative log-normal noise and tests on the log scale.
- Suite 4's `REAL` label covers a synthetic noise predictor. Say so.
- `FOUR_FLOOR_SPEC.md` §4 gives a different statistic from the code and describes re-centering inside each replicate, which the code does once. Align them. §1.4 defines pooled `λ̂` as a pooled median; the code averages per-cell values.
- Ridge selection uses three folds that ignore blocks.

### Pass 5 summary

| # | Tag | Status after Pass 5 | Blocks |
|---:|---|---|---|
| 1, 3–20 | — | `VERIFIED_CLOSED` (Passes 2–4) | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 21 | `[BLOCKING]` | `VERIFIED_CLOSED` ((a) carried in Steer 25) | — |
| 22 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 23 | `[BLOCKING]` | `OPEN` (new; O.J.R. decision) | `CP1-T1` |
| 24 | `[BLOCKING]` | `OPEN` (new) | `CP1-T1` |
| 25 | `[BLOCKING]` | `OPEN` (new) | `CP1-T1` |
| 26 | `[BLOCKING]` | `OPEN` (new, scoped) | Booster figures; Habitat #2 `DEV` reads; Habitat #1/#3 single-model `DEV` reads |
| 27 | `[WORDING]` | `OPEN` (new) | due with the remediation handoff |

**Route to clearance.** (1) O.J.R. rules on Steer 23. (2) The builder commits the run ledger, removes the hard-coded oracle branch, adds the dependence-preserving SpliceMap arm and the Steer 26 cells, and registers a Check 8 rule. (3) One complete fresh-seed confirmation on frozen code, whose committed output reads `GATE_A_PASS: true`. Nothing in my own checks suggests that run will fail on Habitat #1.

### O.J.R. decision on Steer 23 (recorded by the auditor, 2026-12-03, after Pass 5)
- **Decision, in O.J.R.'s words:** "Steer 23 - I ratify the continuation & I'll hand the rest over."
- **Effect.** Item (i) of Steer 23 is settled: the kill is not invoked and `CP0b` continues. The option put to O.J.R. was "ratify the continuation and the 2-Mb unit", so I read the decision as covering the 2-Mb clustering unit for Habitat #1. If O.J.R. meant otherwise, O.J.R. corrects it here.
- **Still open under Steer 23.** Item (ii), the committed run ledger. Item (iii), the wording of §1.4 on what a kill-level result on a real null permits; the builder drafts it from this decision and O.J.R. confirms it.
- **Unchanged.** Steers 24, 25, 26 and 27 stand as tagged. `CP0b` does not clear to `CP1-T1` until they are verified in the next pass. This is a ratification, not a waiver; no steer is tagged `[WAIVED — O.J.R.]`.

---

## Pass 6 — `CP0b` Pass-5 Remediation (2026-12-03)

- **Audited commits:** `be1bb6d` (remediation code and specs), `822b02f` (halted run `r2-confirm-v1`), `4ea8151` (Option A), `1c7053d` (run `r2-confirm-v2` and governance), read at HEAD `fc963d4`, which adds only `docs/audit/HANDOFF_CP0B_R2.md`. Tracked tree clean before and after my inspection.
- **Verdict:** **`CP0b` clears to `CP1-T1` (local, `DEV` only, no AWS) once O.J.R. records one line (Steer 28).** Gate A passes as recorded, and I reproduced five of its cells exactly from the committed seed. Steers 24, 25 and 27 are closed. Steer 23 is closed except for O.J.R.'s own record. Steer 26 is closed except for the Booster null check, which cannot fail; that is Steer 29, and it blocks Booster figures only. Steer 30 lists small items.
- **Steer 2:** waived by O.J.R.; not re-examined.

### Execution checks

| Check | Result | Basis |
|---|---|---|
| Zero positive `DEV` outcome reads | **Pass** | Every outcome reader in `cp0b_run_nulls.py` skips non-`CAL` rows before parsing. `DEV` reads are: PRO-cap replicate counts on `chr8` (Suite 2, as specified, no predictions joined); sequence-only windows from the `chr22` accessibility BED (Suites 1, 5, 6, 7b); manifest coordinates on `chr3`/`chr5` in `cp0b_stage_assets.py` (block counts, no outcome column exists in that file). |
| `VAULT_FINAL` sealed | **Sealed** | Exclusion test is the first statement in every parser loop of both changed scripts. No vault file is opened. |
| 24/24 manifest SHA256 | **Pass** | `sha256sum -c splits/SHA256SUMS.txt` in WSL: 24 of 24 `OK`. No manifest changed since Pass 5. |
| Zero Rust, AWS, `GSE296340` | **Pass** | No `.rs` or Cargo file; no AWS client code; the only `GSE296340` strings are statements that none is staged. |
| Gate A as recorded | **Pass** | `results/cp0b_null_suites_final.json`: seed tag `weft-audit-cp0b-r2-confirm-v2`, 23 of 23 cells at `R=200`, no expansions, `"GATE_A_PASS": true`. One file, written by the runner; the command line is in it. |
| Run on frozen code | **Consistent** | `4ea8151` committed 18:27:14; result file written 18:34; `1c7053d` committed 18:36:49. Stage times in the file sum to about six minutes. `1c7053d` and `822b02f` change no code. |

### Files read in full this pass
`docs/audit/HANDOFF_CP0B_R2.md`, `docs/audit/CP0B_RUN_LEDGER.md`, `AUDIT_STATE.md`, `pilot/cp0b_run_nulls.py`, `src/weft_audit/cluster_test.py`, `results/cp0b_staged_assets.json`.

### Read in part or as diff
Diff `6eb6457..fc963d4` for `docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `src/weft_audit/booster_and_power.py`, `glm_floors.py`, `__init__.py`, `pilot/cp0b_stage_assets.py`, `splits/SPLIT_PROTOCOL.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `README.md`, `ROADMAP.md` (long lines truncated). Diff `822b02f..4ea8151` for the runner. `results/cp0b_null_suites_final.json` at HEAD and at `822b02f`, through a script that prints every cell, the Check 8 arms, the Steer 26 block and the gate summary. `AGENTS.md` §2. Booster lines of `ROADMAP.md`. `_raw_composition_4` and `composition_basis_12df` in `glm_floors.py`.

### Read-only inspection I ran (scripts kept outside the repo; nothing written to it)
- **Reproduction from the committed seed.** I imported the committed runner and re-ran Suite 1 (three cells) and Suite 7a (two cells) on `weft-audit-cp0b-r2-confirm-v2`.
- **Halted seed under the fixed code.** Suite 1 on `weft-audit-cp0b-r2-confirm-v1` with `4ea8151` code.
- **Larger runs on my seeds.** Suite 1 at `R=1000` on two seed tags. Suite 7a at `R=1000` on one.
- **Booster null check.** Synthetic nulls of the committed shape (4,000 sites, 36 features, 5 folds, screen at 0.10), 12 trials of 40 replicates each, for the committed in-fold selector and for two leaky selectors that screen on all the data.
- **Rank of the composition basis** and the effect of the unchecked QR in the Floor-2 projection, on synthetic sequences.

### Not read
`docs/NULL_SUITES_SPEC.md` and `docs/FOUR_FLOOR_SPEC.md` outside the diff; `glm_floors.py` outside the diff and the two functions named; `pilot/cp0b_score_splicemap_cal*.py` (unchanged since Pass 5); `be1bb6d`'s version of the runner as a separate file (it differs from HEAD only by the Check 8 hunk in `4ea8151`); `docs/BLUEPRINT.md`, `DEV_INSIGHTS.md`, `META_PLAN.md`; manifests; model code. I did not re-run Suites 2, 3, 4, 5, 6, 7b, Check 8 or the Steer 26 block; those figures are taken from the committed file. No run before `confirm-v6` exists to read.

### Inference (from reasoning, unverified)
- That O.J.R. approved Option A and confirmed the §1.4 wording. Only the builder's documents say so. See Steer 28.
- Orderings drawn from file modification times and commit times.
- Binomial tail figures marked "about" are normal approximations.
- That the gap between the adjusted and unadjusted Suite 7a cells comes from the null construction and not from residual megabase dependence. The mechanism is in Steer 30; I did not test it separately.

---

### Verification of Pass 5 steers

| # | Tag | Pass 6 status | Basis |
|---:|---|---|---|
| 23(i) | `[BLOCKING]` | **`VERIFIED_CLOSED`** | O.J.R.'s decision is in this log. |
| 23(ii) | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `CP0B_RUN_LEDGER.md` lists nine runs with seed tags, the change before each, and per-cell results. It states plainly that runs 1–6 were deleted and are reported from session logs, so they cannot be checked. Runs 7–9 are in git. |
| 23(iii) | `[BLOCKING]` | **Text present; O.J.R.'s confirmation not on record — carried in Steer 28** | §1.4 now has an escalation rule for real nulls that detect an under-sized clustering unit. |
| 24 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | §3 registers `R8=200` with the same expansion step as §1.4. Check 8 now runs six arms. The Habitat #1 arm is what the steer asked for: real 2-Mb blocks, circular-shifted Pangolin residuals. The other two arms are weaker than described (Steer 30). One committed file reads `GATE_A_PASS: true`; the separate `R=250` file is deleted. |
| 25 | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `summarize_cell` has no fixed outcome; every oracle is computed. Four low-dependence arms are labelled `reference_only` and measured at 6, 13, 13 and 4 of 200. SpliceMap Suites 3a and 4a use the circular shift. Suite 7a's primary cell is unadjusted, with the adjusted figure alongside. Suite 2 reports both versions (6 and 9 of 200). Suite 4's oracle in the spec is now the one in the code, and it fails (0.61, 1.00, 0.685). |
| 26 | `[BLOCKING]` | **`VERIFIED_CLOSED` except the Booster null check — carried in Steer 29** | Selection and ridge tuning run inside each training fold; NB returns log-likelihood in bits. The `src/` block-local path matches the Suite 3b code to `1.7e-14` on 150,000 rows, and the two paths are independent code, so this check can fail. Suite 4c refits Floors 0, 1A, 1B and 2 on a continuous Pangolin score with real 1-Mb GC: 9/200 at Floor 2, 6/200 at Floor 3. |
| 27 | `[WORDING]` | **`VERIFIED_CLOSED`** | All ten items are addressed. Residue is in Steer 30. |

### My reproduction and larger runs

| Cell | Committed (`v2` seed) | My re-run, same seed | Other runs under `4ea8151` code |
|---|---|---|---|
| Suite 1 Gaussian | 6/200, `λ̂` 1.013 | 6/200, 1.0132 | halted seed 6/200; my seeds 46 and 44 of 1,000 |
| Suite 1 Bernoulli | 10/200, 1.005 | 10/200, 1.0046 | halted seed 17/200; my seeds 65 and 53 of 1,000 |
| Suite 1 NB | 6/200, 1.012 | 6/200, 1.0119 | halted seed 9/200; my seeds 60 and 40 of 1,000 |
| Suite 7a `dd-loss` | 7/200, 0.875 | 7/200, 0.8754 | my seed 27/1,000 |
| Suite 7a `dd-resid`, unadjusted | 12/200, 1.092 | 12/200, 1.0918 | my seed 69/1,000, `λ̂` 1.077 |
| Suite 7a `dd-resid`, adjusted | 9/200 | 9/200 | my seed 54/1,000, `λ̂` 0.985 |

- **The committed numbers are real.** Five cells and the adjusted diagnostic reproduce to the last digit.
- **Option A does what the ledger says.** On the halted seed, Suite 1 went from 13, 21 and 14 of 200 to 6, 17 and 9 with only the projection changed. Pooled over my two seeds the rates are 0.045, 0.059 and 0.050.
- **Suite 1 Bernoulli is still slightly high.** All runs under the fixed code give 145 of 2,400, or 0.060. That is inside the gate's tolerance and I do not treat it as a failure.

### What the code gets right
- **Option A is principled.** The projection removes exactly the column space Floor 1A fits, because the composition basis is a per-feature cubic and re-standardising on `DEV` does not change its span. It mirrors what Floor 3 already did. It uses no `DEV` outcome.
- **The halt was handled properly.** The builder committed the failing file unchanged at `822b02f` before touching code, and the fix is a separate commit.
- **Seeds and expansion logic** are unchanged from Pass 5 and correct. The pooled `λ̂` is now the pooled median the spec defines.

### Steer 28 `[BLOCKING]` (new; O.J.R.'s record) — The second kill-level result was cleared on an approval that exists only in the builder's words
- **What happened.** `r2-confirm-v1` put `suite1_bernoulli` at 21/200. §1.4 as amended that same day sends a kill-level cell to O.J.R. only when a real null detects an under-sized clustering unit "rather than an estimator failure". This cell is semi-synthetic and the cause was an estimator failure. By the text, it is a kill. It is also the third change to the estimator, where §1.3 allows two.
- **What the documents claim.** The ledger, handoff, `AUDIT_STATE.md` and `ROADMAP.md` say O.J.R. approved Option A and confirmed the §1.4 wording. Nothing in O.J.R.'s words records either. O.J.R. relayed the Pass 6 prompt, which names Option A, without objection. I take that as consistent with approval and not as the record.
- **Required.** (i) O.J.R. records, here or through me, that Option A and the §1.4 wording were approved. Clearance takes effect on that line. (ii) The builder rewrites §1.3 and §1.4 to state the rule as it now operates: any kill-level cell means halt, commit the failing run, and O.J.R. decides. The repair count should read three. Item (ii) is due with the next handoff.

### Steer 29 `[BLOCKING]` (new; scoped — blocks Booster gain figures, not `CP1-T1` entry) — The Booster null check passes a leaky selector
- **The check.** Mean out-of-fold gain over 40 null replicates must be at most 0.001 `ΔR²` (0.0005 bits for NB). No broken version is run against it.
- **What I measured.** On synthetic nulls of the same shape, the committed in-fold selector gives a mean gain of −0.0003 and passes 12 trials of 12. A selector that screens on all the data gives +0.00016, a consistent optimistic bias, and also passes 12 of 12. A cruder one that takes the top five features unpenalised gives +0.0009 and still passes 7 of 12.
- **Why it matters.** The check exists to prove there is no selection leak, and it cannot see one. The implementation itself is in-fold as I read it, so this is a gap in the evidence, not a known bug.
- **Required, before any Booster gain is reported from `DEV`.** Run a full-data-screen oracle on the same replicates and register a criterion that it fails and the in-fold selector passes. The sign of the mean separates them cleanly in my runs. Use the replicate count the spec states (§4 says 50; the code runs 40). Assign folds to contiguous runs of blocks instead of alternating neighbours, since Habitat #1 dependence reaches past one 2-Mb block.

### Steer 30 `[WORDING]` (new) — Small items, due with `HANDOFF_CP1_T1.md` unless marked
- **Suite 7a's primary cell is not a clean null, and my Pass 5 view was wrong.** I said the pre-flip adjustment was unnecessary on 200 replicates. On 1,000 the unadjusted cell rejects at 0.069 and the adjusted one at 0.054. Across every run in git plus mine: 130 of 1,900 unadjusted (0.068), 92 of 1,700 adjusted (0.054). The two SpliceAI replicates differ slightly in their sequence-linear component. Flipping that fixed difference per 10-Mb super-block gives 2-Mb blocks in one super-block a shared sign, which the test rightly reads as dependence. The adjusted cell is the cleaner test of the 2-Mb unit, and it is calibrated. Record this in the spec. O.J.R. or the builder may make the adjusted cell primary; both must stay reported. Left as is, a future 200-replicate run has about a one-in-five chance of landing in the expansion band on this cell.
- **Floor-2 projection has no rank check.** The composition basis has rank 9, not 12, because AT% is one minus GC%. The unchecked QR returns three extra directions, each concentrated on a single site (74–98% of its mass in my test), so three sites are largely removed from every Floor-2 score. Size is unaffected. Floor 3 already filters by rank; use the same filter. Do this at the next change to the test code, which needs a fresh-seed confirmation anyway, and not as a lone edit before `CP1-T1`.
- **Check 8, Habitat #3 arm** groups clusters into 200 macro-blocks (`cl_inv % 200`). The spec and handoff call these real `seq_cluster` blocks. Correct the wording or run the real unit.
- **Check 8, Habitat #2 arm** is 19,848 strided sites, about 28 per block, with an any-allele indicator treated as Gaussian and a measured design effect of 1.0. It does not exercise the habitat's dependence. Its null rates were 15 and 16 of 200, at the edge of the rule. Label it a subsample check. Any power figure quoted for Habitat #2 carries that limit.
- **The power recipe lives in the runner.** Projection of the target, empirical design effect and empirical critical value are computed in `_eval_check8_arm`, not in `src/`. A power certificate printed at `CP1-T1` must come from the same recipe in committed code.
- **Suite 1 Bernoulli** runs at about 0.06 after the fix. Record it and re-check at `CP2`.
- **Run-to-run spread.** `r2-confirm-v1` had five of 23 cells at 17 or more; `r2-confirm-v2` has none. Two of the five are order-2 cells that Option A does not touch, and both cleared on expansion. I found no cause beyond chance; note it in the ledger.
- **Ledger.** The Option A diagnosis quotes a synthetic check (`λ` 1.039 against 1.010) with no committed script. My halted-seed re-run above supports the diagnosis; cite a script or drop the figure.
- **`DEV` file opened by uncommitted code.** `cp0b_staged_assets.json` was written at 17:11 and `cp0b_stage_assets.py`'s new `DEV`-manifest reader was first committed at 17:31. Coordinates only, no outcomes. The handoff's statement that every script touching a `DEV` file was committed before it ran is not true for this one; correct it.
- **Mismatches.** Booster null: 40 replicates in code, 50 in §4. Parity check: 764 blocks in the file, "all 785" in the handoff. `AUDIT_STATE.md` counts one new estimator and names four.
- **Suite 2 depth.** The files now show Rep 2 is 7.6 times deeper genome-wide, while the fitted scaling implies 16.7 times at peaks. The spec restates the gap without explaining it. Both versions of Suite 2 pass, so this is a note.
- **Runner tidiness.** Line 804 contains a dead conditional. Suite 4c tests Floor 3 on a 15-bp sub-window while the nuisance floors were fitted on 21 bp.

### Pass 6 summary

| # | Tag | Status after Pass 6 | Blocks |
|---:|---|---|---|
| 1, 3–22 | — | `VERIFIED_CLOSED` (Passes 2–5) | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 23 | `[BLOCKING]` | `VERIFIED_CLOSED` ((iii) record carried in Steer 28) | — |
| 24 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 25 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 26 | `[BLOCKING]` | `VERIFIED_CLOSED` (Booster null check carried in Steer 29) | — |
| 27 | `[WORDING]` | `VERIFIED_CLOSED` | — |
| 28 | `[BLOCKING]` | `OPEN` (new; O.J.R.'s record) | `CP1-T1` entry, until item (i) is recorded |
| 29 | `[BLOCKING]` | `OPEN` (new, scoped) | Booster gain figures from `DEV` |
| 30 | `[WORDING]` | `OPEN` (new) | due with `HANDOFF_CP1_T1.md` |

**Ruling.** `CP0b` clears to `CP1-T1` when Steer 28(i) is recorded. `CP1-T1` stays local and `DEV`-only, with no AWS, `VAL_DEV` or `VAULT_FINAL` access, and ends at the audited halt in `HANDOFF_CP1_T1.md`. Booster gains wait for Steer 29. The test code in `src/weft_audit/cluster_test.py` stays frozen at `4ea8151` through `CP1-T1`; any change to it needs a fresh-seed confirmation first.

### O.J.R. decision on Steer 28 (recorded by the auditor, 2026-12-03, after Pass 6)
- **Question put to O.J.R.:** whether O.J.R. approved Option A (the Floor-2 projection orthogonal to the Floor-1A composition basis, commit `4ea8151`) after the halted run `r2-confirm-v1`, and confirmed the amended §1.4 kill-rule wording.
- **Decision, in O.J.R.'s words:** "Yes I did approve both".
- **Effect.** Item (i) of Steer 28 is settled, and with it the record owed under Steer 23(iii). **`CP0b` clears to `CP1-T1`** on the terms of the Pass 6 ruling: local, `DEV` only, no AWS, no `VAL_DEV` or `VAULT_FINAL` access, ending at the audited halt in `HANDOFF_CP1_T1.md`, with `src/weft_audit/cluster_test.py` frozen at `4ea8151`.
- **Still open.** Steer 28(ii): the builder rewrites §1.3 and §1.4 to the rule as it now operates, due with the next handoff. Steer 29 `[BLOCKING]`, scoped: no Booster gain figure from `DEV` until the null check has an oracle that fails. Steer 30 `[WORDING]`: due with `HANDOFF_CP1_T1.md`.
- **Unchanged.** This is a confirmation of an approval, not a waiver; no steer is tagged `[WAIVED — O.J.R.]` by it.

---

## Pass 7 — `AUDIT 1`: `CP1-T1` Tier-1 `DEV` Smoke (2026-12-03)

- **Audited commit:** `0c933a3` (frozen candidate), read at HEAD `e678c60`, which adds only `docs/audit/HANDOFF_CP1_T1.md`. Tracked tree clean before and after. The builder committed my Pass 6 text and the Steer 28 note unchanged in `4c5122e`.
- **Governance:** read `d3dabd9` (two-speed `SANDBOX` / `CONFIRMATORY`) in `AGENTS.md`, `CLAUDE.md` rule 7 and `docs/META_PLAN.md` §3 before auditing. Notes on it are in Steer 36.
- **Verdict:**
  - **The Gate B count is right: 1 of 3 Primary habitats passes, so the registered outcome is `NARROW / PIVOT` with no Tier-2 AWS spend.** Habitats #1 and #2 fail Condition 4 as reported.
  - **Habitat #3 passes Gate B as registered, and the pass is numerically robust.** I reproduced the committed Booster gain exactly and it survives two alternative baselines I fitted (below). The description of it as "genuine pairwise epistasis discovery" is not supported: the registered Assay-Bias Attribution Guard was not applied to it (Steer 31).
  - Steers 28(ii) and 29 are closed. Steer 30 is closed with one trivial leftover.
  - **Recommendation on the options: not B. A narrowed form of A or C, built on Habitat #3, after Steer 31.** Reasoning is under "Recommendation" below. The decision is O.J.R.'s.
- **Steer 2:** waived by O.J.R.; not re-examined. I drew no inference from v1 results. Two `CP1-T1` scripts read data files stored under the v1 repository (`1000g_30x_chr22.annotated.vcf.gz`, `roulette_chr22.tsv.gz`); I treat that as file location only.

### Execution checks

| Check | Result |
|---|---|
| `src/weft_audit/cluster_test.py` and `glm_floors.py` vs `4ea8151` | No diff. |
| `splits/SHA256SUMS.txt` | 24/24 OK (run inside WSL). `splits/SPLIT_PROTOCOL.md` changed two table rows (DEFF annotations only); manifests untouched. |
| `VAL_DEV` / `VAULT_FINAL` | No `cp1_*` script names a held-out manifest or held-out chromosome file. Every parser I read has the split guard as its first statement. Held-out manifests for all six habitats are still the `CP0a` files. |
| AWS, Rust, `GSE296340` | None tracked. The only network use is `pilot/cp1_stage_t1_models.py` (model repositories and one ENCODE tarball). |
| Commit before run on `DEV` scripts | Holds for every final result file by commit time vs file time (tightest: the ±100-bp diagnostic, committed one second before it started). `results/cp1_steer29_booster_null_oracle.json` was written 18 seconds before its script was committed; it reads `CAL` only. |
| Gate B aggregator | `pilot/cp1_gate_b_summary.py` reads the three habitat verdicts from their JSON files and counts them; no fixed outcome. Verdict string follows `ROADMAP.md` §3. |

### Verification of Pass 6 steers

| Steer | Tag | Status | Evidence |
|---|---|---|---|
| 28(ii) | `[BLOCKING]` | **`VERIFIED_CLOSED`** | `NULL_SUITES_SPEC.md` §1.3 now says at most three repair cycles. §1.4 replaces the kill and the real-null escalation clause with one rule: any kill-level cell means halt, commit the failing run unchanged, O.J.R. decides. |
| 29 | `[BLOCKING]` scoped | **`VERIFIED_CLOSED`** | Folds are contiguous runs of sorted blocks. `R = 50`. The criterion is now "in-fold mean gain ≤ 0", and the full-data-screen selector on the same replicates fails it (mean +0.000104 and +0.000493; paired t 4.1 and 4.2). The check can fail. Limit: under the null the screen selects about 0.1 features per fold, so the check says little about the regime the real runs are in (100+ features per fold). In-fold selection is unbiased by construction there, and I found no leak in the three places it is used or re-implemented. |
| 30 | `[WORDING]` | **`VERIFIED_CLOSED`** (one leftover) | Suite 7a note, Floor-2 rank note with the fix deferred to the next test-code change, both Check 8 arm labels, `compute_power_certificate` in `src/`, Suite 1 Bernoulli note, ledger notes on spread, the unscripted figure and commit order, 764 blocks, `R = 50`, Suite 2 depth and Suite 4c window notes are all present. The dead conditional at runner line 804 remains; it is harmless and can go at the next runner change. |

### What I re-ran (read-only, `CAL` and `DEV` only, nothing written to the repo)

Habitat #3, from the committed prediction file `data/raw/harpe/cp1_harpe_cal_dev_preds.npz` and the frozen `src/` code:

| Baseline under the pair Booster (pairs ≤ 4 apart) | Puffin base R² | Pair Booster gain | ProCapNet base R² | Pair Booster gain |
|---|---:|---:|---:|---:|
| Committed: Floors 0 + 1A + 2 | 0.2656 | **+0.03425** (matches the JSON) | 0.2539 | **+0.03873** (matches) |
| Cubic link of the additive score, fitted on `CAL` | 0.2684 | +0.0354 | 0.2574 | +0.0373 |
| Single-index model (additive score inside a cubic link, fitted on `CAL`) | 0.2752 | +0.0313 | 0.2637 | +0.0357 |
| Order-1 plus 15 position-independent dinucleotide counts, fitted on `CAL` | 0.2840 | +0.0274 | 0.2703 | +0.0332 |
| The same inside a cubic link | 0.2890 | +0.0273 | 0.2807 | +0.0327 |

- The gain does not collapse into a link-transformed additive model (the Post-Microbe failure mode). A link adds at most +0.010 to the baseline and leaves the pair gain above +0.031.
- Fifteen dinucleotide counts that ignore position add +0.018 (Puffin) and +0.016 (ProCapNet) on `DEV`. Floor 1A does not contain them. The pair gain above that baseline is still +0.027, five times the bar.
- Adjacent pairs carry most of it: +0.025 for adjacent pairs alone against +0.007 for pairs two to four apart (Puffin, above the single-index baseline).
- The Floor-3 scan above the dinucleotide baseline still flags 83 (Puffin) and 92 (ProCapNet) of 171 pairs. For both models the largest statistic by a factor of four to five is the pair `[+17, +18]` (T ≈ 2,300–2,500), the first two bases of the randomised region; `[+34, +35]`, the last two, is third (Puffin) or fifth (ProCapNet).

Other checks: Gate B arithmetic from the three JSON files; handoff table against the JSON files (discrepancies in Steers 34 and 35).

### Files read in this pass
- **In full:** `docs/audit/HANDOFF_CP1_T1.md`, `LAB_NOTEBOOK.md`, `AUDIT_STATE.md`, `CLAUDE.md`, `pilot/cp1_gate_b_summary.py`, `pilot/cp1_habitat1_audit_dev.py`, `pilot/cp1_habitat2_germline_dev_v2_muttype.py`, `pilot/cp1_habitat3_audit_dev.py`, `pilot/cp1_verify_steer29_booster.py`, `results/cp1_t1_gate_b_summary.json`, `results/cp1_steer29_booster_null_oracle.json`, `results/cp1_habitat3_scoring_meta.json`, `results/cp1_habitat1_sandbox_extended_diag.json`.
- **As diff since `fc963d4`:** `AGENTS.md`, `docs/META_PLAN.md` §3, `ROADMAP.md`, `docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/audit/CP0B_RUN_LEDGER.md`, `splits/SPLIT_PROTOCOL.md`, `src/weft_audit/booster_and_power.py`, `src/weft_audit/__init__.py`.
- **In part:** `pilot/cp1_control5b_basu_dev.py` (lines 60–334), `pilot/cp1_habitat2_germline_dev.py` (loaders, guards, lines 440–530), `pilot/cp1_habitat3_score_dev.py` and `pilot/cp1_habitat1_score_dev.py` (loaders and guards), the four habitat and control result JSON files (all summary fields; not every entry of the flagged lists), `ROADMAP.md` §3, `docs/PROVENANCE_AND_ESTIMANDS.md` (Habitat #2, #3 and #5B entries).

### Files NOT read in this pass
- `pilot/cp1_habitat1_sandbox_extended_diag.py`, `pilot/cp1_habitat3_models.py`, `pilot/cp1_stage_t1_models.py` (searched for network use only), `results/cp1_staged_t1_models.json`, `results/cp1_habitat1_dev_scoring_meta.json`.
- The model-scoring halves of the two scorers, and the rest of `pilot/cp1_habitat2_germline_dev.py`. I did not check that Pangolin, SpliceAI, Puffin, ProCapNet or DNAcycP were scored with the right heads, windows or strand handling; the builder's internal review says it did.
- The internal review itself (conversation `487c6fb7`). I saw only its summary in `LAB_NOTEBOOK.md` Entry 6.
- Raw data, model weights, and every `VAL_DEV` / `VAULT_FINAL` file.
- Documents unchanged since Pass 6, and `README.md`.

### Inferences (not verified against a primary source)
- That the HARPE randomised region `+17..+35` lies inside the transcript, so RNA-level effects of its sequence would enter the measured score. From my recollection of the assay design.
- That an earlier `v2` Habitat #2 run started near 20:58 and was replaced. From the commit message "fix Hab2 v2 import"; only one `v2` result was ever committed.
- The white-noise probability for the Control #5B spectral peak (Steer 34) is my Fisher-g approximation from the committed power fraction, not a rerun.
- Chromosome hold-outs of the audited models are as recorded at `CP0a`; not rechecked.

### Steer 31 `[BLOCKING]` (new) — The Habitat #3 signal is not attributed, and the registered guard for attributing it was not applied
- **What is established.** Both models leave the same pairwise structure in the HARPE outcome: Floor 3 flags 78 and 86 of 171 pairs, the top pair and its statistic are nearly identical for the two models (2,324 and 2,299), and all 18 adjacent pairs are flagged for both. A held-out Booster on pair terms gains at least +0.027 under every baseline I tried. That meets Gate B Conditions 3 and 4 as written.
- **What is claimed.** "Genuine order-2 pairwise epistasis discovery" (handoff §1), "pure epistasis" (result key names, `LAB_NOTEBOOK.md`, `ROADMAP.md`).
- **Why the claim does not follow.**
  - `PROVENANCE_AND_ESTIMANDS.md` registers the guard for exactly this case: a residual present identically in both models is to be cross-checked against the endogenous PRO-cap arm to separate assay bias from promoter grammar. The endogenous arm was run at order 1 only, on 1,078 peaks, and flagged nothing for either model. So the cross-check that exists does not support an endogenous reading, and no order-2 cross-check exists.
  - About 40% of the structure above order 1 is position-independent dinucleotide composition, which a composition floor one order higher would absorb.
  - The dominant hit sits at the junction between the fixed backbone and the randomised region, and the other junction is among the top five. That is where a motif spanning the fixed flank, or a library-construction effect, would appear.
  - A signal in the measured outcome that neither model captures is a statement about the assay and both models together. It does not show interaction between promoter elements.
- **Smaller points in the same script.** The outcome is the mean of `log2(score + 1)` over two replicates, where the registered target is `log2(RNA/DNA)`. The "dd-Booster above the better single model" pool contains all order-1 and pair features as well as the other model's prediction, so its +0.092 is mostly the single-model Booster again and is not a paired-contrast gain.
- **Required before Habitat #3 is carried past `AUDIT 1` as a finding, and before any `VAL_DEV` run on it.** (a) Commit the attribution analysis on `DEV`: the dinucleotide-composition baseline, the junction pairs reported separately from interior pairs, and the model-specific part (the paired `dd-resid` order-2 scan already exists) separated from the shared part. (b) State which of these the frozen candidate will count as its Habitat #3 result on `VAL_DEV`, before touching `VAL_DEV`. (c) Replace "epistasis discovery" and "pure epistasis" with wording that matches what is shown, in the handoff, notebook, roadmap and JSON keys. (d) Reconcile the outcome definition with the registered one or record the deviation. The Gate B verdict does not wait on this steer.

### Steer 32 `[BLOCKING]` (new, scoped) — Habitat #2's Floor-2 and Floor-3 tests are new code outside the calibrated engine, with no null run and no parity check
- **Scope.** Blocks quoting Habitat #2 Floor-2 / Floor-3 hit counts as findings, and any `VAL_DEV` run of them. It does not change the Habitat #2 verdict, which fails on Condition 4 regardless.
- **Finding.** Both scripts build per-block score tensors by hand in streaming loops and pass them to `_hotelling_wild_bootstrap`. Only the bootstrap is the frozen engine. The Floor-2 construction in `cp1_habitat2_germline_dev.py` is a third implementation of block-local centring, after the `src/` path and the Suite 3b path that Gate A compared. The Floor-3 construction in the `v2` script (centred indicator products, then a Gram projection against the two positions' order-1 scores) was written after the first `DEV` result, replaces a version the internal review found wrong, and has never been run on a null. Gate A calibrated no order-2 test for this habitat.
- **Two properties of the Floor-3 design that the write-up reads as findings.**
  - The windows are not strand-folded and the residual is summed over the three alternative alleles. Any signal at a pair then appears again at its mirror pair by construction, because every site is also present in the opposite orientation elsewhere in the genome. The "near-perfect palindromic strand symmetry" is a property of the design.
  - The pair terms are orthogonal to the two flank positions' main effects, but not to their interaction with the central base. Floor 2 is one pooled order-1 model across all central bases, while the builder's own `v2` Booster rests on effects being mutation-class-specific. A hit at `[-5, -3]` can therefore be a class-specific order-1 effect at `-5`. The list also includes `[-1, +1]`, which is inside the 9-mer, so "strictly at or outside the 9-mer boundary" is wrong as stated.
- **Required.** A parity check of the streaming Floor-2 scores against `_block_scores_order1(..., block_local_center=True)` on a subsample; a null run of the Floor-3 construction (the Suite 3b shift on `CAL` is enough) with an oracle that fails; and the two design properties stated wherever the hits are described. Condition 2 for this habitat is computed as total Fisher weight with no DEFF adjustment (635,322); it passes by a wide margin either way, but the figure should carry the registered adjustment.

### Steer 33 `[WORDING]` (new) — The Roulette comparison does not establish a ceiling, and it was not calibrated as registered
- **Registered:** Roulette "calibrated identically on `CAL`". **Run:** Baymer is recalibrated on `CAL` chr16; Roulette is recalibrated by 5-fold isotonic fits on `DEV` chr22 itself, because only its chr22 file is staged. The two sides are not treated alike, and the asymmetry favours Roulette.
- **What the figure is.** One other model, scored on an outcome it was not trained to predict (1000G `AC = 1..2` presence), gains +0.00124 bits/site over Baymer on common sites. That is a second data point about the scale of gains in this habitat. It bounds nothing: a model can exceed Roulette.
- **What follows.** "The pre-registered bar sat 1.61× above the state-of-the-art in-sample ceiling" and "captures 56.7% of the Roulette − Baymer gap" should be removed or restated as a comparison with one reference model under unequal calibration. The 56.7% figure also counts the Floor-1 regional gain, which is not the Booster. The Booster's feature list (`KEY_PAIRS`) was drawn from the first `DEV` run's hits, so +0.000557 is a `DEV`-selected figure; it fails the bar, so this only matters if the number is quoted.

### Steer 34 `[WORDING]` (new) — Control #5B is reported as a pass on a criterion the result does not meet
- **Registered purpose:** scored against raw `C0`, DNAcycP2 must leave a 10-bp periodic residual that DNAcycP absorbs.
- **Result for that statement.** DNAcycP2's own Floor-2 scan against `C0` flags two positions (0 and 20), and the dominant period of its profile is 3.33 bp, with 12% of power at the 10-bp bin.
- **What the handoff cites instead.**
  - The paired `dd-resid` profile, whose largest bin is the 10-bp one at 16.6% of power. With 25 bins, a share that large in the top bin occurs about one time in three under white noise (my approximation). "Exact 10.0 bp" is the label of the fifth bin of a 50-point transform; its neighbours are 12.5 and 8.3 bp. Four of the ten flagged positions (0, 20, 30, 40) are ten apart, which is suggestive; the other six are not.
  - The raw `C26` arm, whose dominant period is 5.0 bp with 2.4% of power at 10 bp.
  - A correlation of +0.86 between the residual of `C26` and `C26 − C31`. `C26` is on both sides of that correlation, so it would be large for any model.
- **Also.** No script computes a control verdict; "PASS" is assigned in prose.
- **Required.** Report the control as "paired residual scan flags ten positions; periodicity suggestive, not tested", or commit a periodicity test with a null and a stated threshold and report its outcome. Remove the `C26` correlation as evidence.

### Steer 35 `[WORDING]` (new) — Habitat #1: handoff table errors and a negative result described more strongly than measured
- **Table errors.** The handoff shows Condition 3 as PASS; the result file has `cond3_floor1_share_lt_090: false` in both views (share undefined at 5'ss, 1.0 at 3'ss). "`N_eff = 8,511`" is the site count: the certificate's DEFF is the clipped value 1.0 for one chosen indicator, where Condition 2 calls for the `CAL` DEFF, under which `SPLIT_PROTOCOL.md` restates 4,877 and 4,644. Both clear 2,000. The quoted `MDE = 0.124σ` is the 5'ss order-1 figure at DEFF 1.0; 3'ss is 0.166σ, and both rise by about a third at the registered DEFF.
- **"Genuinely saturated", "high-powered negative certification".** What was measured: at about 8,500 sites, a Booster that only admits individually FWER-significant features selected none or one, and the `CAL`-fitted Floor 2 lowered `DEV` R² in both views. That shows no single large local term at this sample size. It does not rule out diffuse signal; the Floor-2 statistics run above null (λ̂ 1.26 at 5'ss).
- **Unmeasured statements.** That Pangolin's advantage "arises from deep 10-kb nonlinear SSU training", and that `dd-resid` positions are where Pangolin "outperforms": `dd-resid` shows the two models' residuals relate differently to those positions, not which is better there. Pangolin's training target is tissue splice-site usage and SpliceAI's is annotation, so part of the +0.046 / +0.057 is target match.
- **Design note.** Gate B for this habitat passes if either view passes. That is two attempts at the bar and should be stated in the rule, or the rule should name one.

### Steer 36 `[WORDING]` (new) — Handoff completeness, residual labels, and notes on the new governance
- **Handoff.** `AGENTS.md` §3 and `META_PLAN.md` §3.5 require an oracle-fail proof and a known-weaknesses section. The handoff has neither; it has a decision-options section that argues for an outcome. The file is `HANDOFF_CP1_T1.md` where the new rule names `HANDOFF_AUDIT_<N>.md`.
- **Secondary PRO-cap.** "Cross-assay double dissociation" is two accuracy differences in opposite directions. ProCapNet was trained on this PRO-cap experiment (other chromosomes) and Puffin was not; the HARPE readout for each model was chosen on HARPE `CAL`. State those next to the figures.
- **Language.** The handoff, notebook and roadmap use "crushes", "striking", "COMPLETE SUCCESS", "proof" and multiples of the bar. The standing rule against hype adjectives should apply to these files, because O.J.R. decides from them.
- **Governance observations for O.J.R. (not builder actions unless O.J.R. says so).**
  - The retired triggers included "any headline claim added or upgraded in `ROADMAP.md`". Nothing replaces it, and this checkpoint added several such claims in the same commits as the results.
  - `CLAUDE.md` rule 5 still says the vault stays sealed "until `CP3` clears"; `META_PLAN.md` now says until `AUDIT 2`. `ROADMAP.md` §4 still lists the `CP2 → CP3 → CP4` ladder.
  - Under `SANDBOX`, `DEV` figures are selected figures. `CP1-T1` went from first `DEV` read to freeze in about 70 minutes, with two test constructions and one Booster design changed after `DEV` results were seen. That is permitted now; it means `VAL_DEV` is the first clean reading of anything in this pass, and the candidate should be frozen in writing (which contrasts, which baselines, which bars) before `VAL_DEV` is opened.

### Recommendation on Options A / B / C
- **Not B.** `ROADMAP.md` §3 fixes the consequence of 1 of 3. Counting Habitat #2 would lower a registered bar after the `DEV` result, on the strength of a comparison that does not show what it is cited for (Steer 33), for a habitat whose Condition 3 rests on uncalibrated tests (Steer 32). If O.J.R. thinks 0.002 bits/site was mis-scaled, the clean route is to register a new bar now and test it on `VAL_DEV`, with Habitat #2 still recorded as a `DEV` fail.
- **A as written is not a narrowing.** It keeps all three habitats and the control and renames the two failures as roles. The registered outcome is "narrow to a focused domain tool or kill".
- **My recommendation: narrow to transcription initiation (Option C's first branch), conditional on Steer 31.** Habitat #3 is the one arm with a large, replicated, held-out effect, and what it currently lacks is attribution. If the attribution work shows a model-specific or interior, position-specific component that clears the bar, there is a focused tool to build and a `VAL_DEV` test worth running. If the signal turns out to be junction and composition effects of the plasmid assay, the honest outcome is the kill branch.
- **Habitats #1 and #2 and Control #5B** can be reported as what they are: two registered failures on Condition 4 and an inconclusive control. They are useful as negative results. They should not be carried as showcase roles.
- **Unchanged constraints.** No Tier-2 AWS spend, no `VAL_DEV` or `VAULT_FINAL` access, and `cluster_test.py` stays at `4ea8151` until its next change is confirmed on a fresh seed.

### Pass 7 summary

| # | Tag | Status after Pass 7 | Blocks |
|---:|---|---|---|
| 1, 3–27 | — | `VERIFIED_CLOSED` (Passes 2–6) | — |
| 2 | `[WAIVED — O.J.R.]` | `WAIVED (O.J.R.)` | — |
| 28 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 29 | `[BLOCKING]` | `VERIFIED_CLOSED` | — |
| 30 | `[WORDING]` | `VERIFIED_CLOSED` (dead conditional left) | — |
| 31 | `[BLOCKING]` | `OPEN` (new) | Carrying Habitat #3 forward as a finding; any `VAL_DEV` run on it |
| 32 | `[BLOCKING]` | `OPEN` (new, scoped) | Quoting Habitat #2 Floor-2/3 hits as findings; any `VAL_DEV` run of them |
| 33 | `[WORDING]` | `OPEN` (new) | due with the next handoff |
| 34 | `[WORDING]` | `OPEN` (new) | due with the next handoff |
| 35 | `[WORDING]` | `OPEN` (new) | due with the next handoff |
| 36 | `[WORDING]` | `OPEN` (new) | due with the next handoff; governance notes are for O.J.R. |

**Ruling.** The strict Gate B verdict is verified: 1 of 3, `NARROW / PIVOT`, Tier-2 AWS stays locked. `AUDIT 1` does not clear the candidate to `AUDIT 2`: Steer 31 must close first, and the scope decision between the options is O.J.R.'s.
