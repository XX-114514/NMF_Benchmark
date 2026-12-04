# Project Log

**English** | [中文](README_zh.md) · [← Back to main page](../README.md)

> The working log of the NMF benchmark, kept append-only since 2026-11-22. The full log is in Chinese: **[work_log_zh.md](work_log_zh.md)**. The timeline below is a short English summary.
>
> Before publishing, coordinator-only command lists and per-round "untested risk" lists were removed, and server paths were replaced with placeholders. "Coordinator" = the session that ran and verified code on the cluster; "Round N" = a Claude design/coding session.

---

## Timeline

| Date | Who | What |
|---|---|---|
| 2026-11-22 | Claude, round 1 | Initial framework: design docs, configs, `nmfbench` v0.1 package, tests, toy example (not run). |
| 2026-11-22 | Coordinator | v0.1: 12/12 tests pass; toy example runs (synthetic data only). |
| 2026-11-23 | Claude, round 2 | Program matching rules fixed (maximise number of valid pairs first); mutually exclusive truth categories; simulator A-0.2 with named random streams and hashing; experiment plans, run logs and denominators; cNMF adapter; method registry. |
| 2026-11-23 | Coordinator | Round 2 verified: 42 tests pass; 48-task smoke run; real cNMF 1.7.1 runs on simulated data and a PBMC subset. |
| 2026-11-23 | Claude, round 3 | Adapters for R methods (NMF brunet/nsNMF, RcppML, CoGAPS, log1pNMF, LIGER iNMF). |
| 2026-11-23 | Claude, round 4 | E3 negative controls: permuted data in the plan; threshold (τ) calibration and freezing by stratum. |
| 2026-11-23 → 11-30 | Coordinator | E3 demo run (q = 0.9). |
| 2026-11-30 → 12-01 | Claude, round 4b | Strict separation of E3 demo vs. formal runs; auditable checks and refusal rules (written, not yet run). |
| 2026-12-02 | Claude | Method-by-method walkthrough: 10 registered methods + fastTopics on one simulated dataset, all run. **Finding**: gene-level metrics on raw loadings are dominated by a shared baseline profile; a specificity-based score is proposed (decision pending). |
| 2026-12-02 | Claude | CanSig evaluated as a model for the real-data task layer; overall plan reframed around research questions and a five-level truth hierarchy. |
| 2026-12-03 | Claude | Detailed design v1; response to an external review (corrections on CanSig matching; positioning as assumption-aware / identifiability); master plan v2. |
| 2026-12-03 | Claude | Real-data run plan (PBMC Kang18, pan-cancer, scale). Shared R environments on scratch found damaged → rebuilt on project storage. User decisions: fibroblast TME compartment incl. supplementary sources; GeneNMF reported both ways; add scHPF and Spectra. Fibroblast count matrix exported (179,569 cells). |
| 2026-12-04 | Claude | [Engineering pilot](../pilots/2026-12-04_TNK_engineering_pilot.md): 12 methods × T/NK cells from 4 tumour samples, 154/154 runs finished. |
| 2026-12-04 | Claude | **NMF environment and new-method integration essentially complete**: nmf_py merged into the R image; GeneNMF (0.9.2, plus 0.4.0 for CanSig comparison), scHPF and Spectra installed and wired into `nmfbench`; full test suite including live R passes 141/141. Other environment problems are next. |
| 2026-12-04 | Claude | Exploratory experiment plan: run all methods on the CanSig data (malignant cells). Checked CanSig preprocessing; ground-truth signature files are not in their repo; data source awaiting decision. |

The log also contains the task table (status as of 2026-12-01) at the end.
