# Master Roadmap & Kill-Gate Registry — `WEFT-Audit`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** Initial repository scaffold complete (`CP0` not yet started).
> - **AUDIT_DEBT:** `GREEN` (see `AUDIT_STATE.md`).
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` & `/home/oliver/code/WEFT/data/` (check before downloading anything!).
> - **Standing Rule:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [ ] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL`) **before inspecting any positive discovery data**.
- [ ] Verify shared local references (`/home/oliver/data/weft_shared/`) and stage minimal Stage-1 datasets (`<= 15 GB` local scratch; escalate larger downloads to AWS).
- [ ] Build & run the **real-genome exchangeable null panel + oracle-fail tests**:
  - 5 real-genome hostile null suites: (1) miscalibrated-link null across all 5 GLM families, (2) overdispersed ENCODE NB count null (oracle-fail: naive Poisson MUST fail `> 50%`!), (3) LD/gene-clustered real-genome null (oracle-fail: naive i.i.d. perm MUST fail!), (4) refit-variance `1 + n_test/n_train` bootstrap null, (5) correlated-model (`rho = 0.85`) paired `dd-audit` null.
- [ ] Benchmark trivial baseline + comparator positive control (`docs/DEV_INSIGHTS.md` §3.5).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. triage before touching real positive data.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only)
- [ ] Execute Stage-1 smoke tests using **Frozen `WEFT v1.0.0` (`continuous --score-input`) + Python GLM/NB/cluster/dyad prototype (ZERO Rust forks in Stage 1)**:
4-domain dev smoke panel: (1) `SpliceAI` vs `Pangolin` (Wong + MFASS), (2) `Borzoi` vs `Enformer` (lentiMPRA + TraitGym), (3) `MuRaL`/`Evo 2 7B` vs `Roulette` (`chr22`/`chr18`), (4) `DNAcycP2` on Brogaard/Voong dyads.
**Pass Gate:** `>= 3/4` domains show tight-`MDE_80%` blind spots surviving covariate triage + meaningful held-out Sparse Booster gain (`ΔR² >= 0.005` or `ΔLL >= 0.002` bits/site).
- [ ] Evaluate every pre-registered Hard Kill Criterion in `docs/BLUEPRINT.md` honestly (zero moving goalposts!).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO:* Unlock Stage 2 below.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine: **Shared `~/code/weft-core` crate + PyO3/maturin (`pip install weft-audit`): GLM/NB/Beta-Binomial weights, cluster perms, variant `Δ`-auditing, 4-way triage, sparse residual booster, `dd-audit`**.
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; verify zero hard-coded branches and purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL`.
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_audit_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_audit_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md` (`CP0` ready).
