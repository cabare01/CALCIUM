# CALCIUM workflow: who did what, and how to reproduce it

This document traces the full CALCIUM pipeline: data preprocessing, spectral analysis, the red-noise test, template mapping, the cell-level and embryo-level calculations, and the figures made from them. Each step says **who did it**: what I decided or did myself, what an AI coding agent did at my direction, and what ran as a Slurm job on the W&M HPC cluster. It ends with what you need to reproduce the results, and how the AI agent fits into that.
The [README](README.md) covers *what* each stage computes and the exact commands. This file covers *how the work was done* and *who is responsible for each part*.
---

## 1. How the project was carried out

I did this project on the W&M HPC cluster (Bora) with help from an **AI coding agent**: an AI model of my choice, run as an extension inside the **Positron** IDE and connected to my cluster account. I worked with it by typing requests into the extension's chat panel. Within my account, the agent could:
- read and write files;
- run shell commands, including `sbatch` to submit Slurm jobs;
- read the documents I gave it.

The project was written to be semi-automated following the general protocol of my lab. All results were audited before moving to the next stage.

| Tag | Who | What they did |
|---|---|---|
| **Me** | Researcher | Designed the analysis and wrote the original local wavelet and mapping scripts that were scaled up to this pipeline. Sorted the raw embryo files and wrote the authoritative group table. Made every methodological and scientific decision (listed in [section 4](#4-decision-log)). Reviewed every audit before the next step. Set the figure content and style. |
| **Agent** | AI coding agent (Positron extension) | Translated my original MATLAB local methods into Python/PyWavelets scripts with Slurm wrappers (the v1 pipeline). Audited v1 and found five methodological problems. Wrote the red-noise test, analysis and figure scripts. Audited each output and submitted Slurm jobs. Wrote the notes in `logs/`, pinned the conda environment, and helped clean up the repo. |
| **Slurm** | Bora cluster scheduler | Ran every compute-heavy stage. Each job's log is `logs/<job-name>-<jobid>.{out,err}`. |

Two rules held throughout:
- **The Agent reported; I decided.** When an audit found a problem, I specified the fix, or chose to leave something unchanged, before it edited anything.
- **No result was used without an audit.** Every production output was checked by a separate audit.
---

## 2. Pipeline at a glance

Colour shows who did each step. Solid arrows are data flow.

```mermaid
flowchart TD
    classDef me fill:#d9ead3,stroke:#38761d,color:#000
    classDef agent fill:#cfe2f3,stroke:#0b5394,color:#000
    classDef slurm fill:#eeeeee,stroke:#434343,color:#000,stroke-dasharray: 4 2

    M0["Me · MATLAB wavelet + mapping scripts<br/>(local)<br/>'Calcium III Wavelet Methods' PDF"]:::me
    R0["Me · sorted raw traces into 4 groups<br/>wrote Embryo_Ref_Table.csv"]:::me
    P1["Agent · MATLAB → Python/PyWavelets port<br/>v1 wavelets, raw_prep, mapping scripts"]:::agent
    J1["Slurm (submitted by me)<br/>raw_prep 573553, 577774–6<br/>v1 wavelets, v1 mapping 5832xx"]:::slurm
    A1["Agent · full audit of v1<br/>5 problems found"]:::agent
    D1["Me · chose the fixes:<br/>band 0.005–0.08 Hz, |W|²/scale,<br/>paper gap rules, ref-table groups,<br/>2 embryos excluded from mapping"]:::me
    P2["Agent · rewrote pipeline v2 → v3<br/>synthetic-signal validation"]:::agent
    J2["Slurm (submitted by the Agent on my request)<br/>v3 wavelets 594314–7 · audit 594346"]:::slurm
    GT["Agent · group tables<br/>cell-level (CW) + embryo-level (EW)"]:::agent
    J2b["Slurm · template mapping 596374–7<br/>combine 596378<br/>cell- and embryo-level region stats"]:::slurm
    RN["Agent · wrote AR(1) red-noise test<br/>(Torrence & Compo 1998)"]:::agent
    J3["Slurm · pilot 598279<br/>full run 598337–40 (16 CPUs each)"]:::slurm
    D2["Me · chose P_global as the<br/>'exceeds red noise' call;<br/>kept excluded embryos in tables"]:::me
    J4["Slurm · rhythmic maps 600250<br/>Agent · rhythmic-fraction maps"]:::slurm
    J5["Slurm · PDT ↔ wavelet panels<br/>608065 (failed) → 608104"]:::slurm
    F1["Me · figure content + wording<br/>Agent · wrote and ran figure scripts"]:::me

    M0 --> P1
    R0 --> J1
    P1 --> J1 --> A1 --> D1 --> P2 --> J2 --> GT --> J2b
    J2 --> RN --> J3 --> D2 --> J4
    J2b --> J4
    GT --> J5
    D2 --> J5
    J2b --> F1
    J4 --> F1
    J5 --> F1
```

---

## 3. Step by step

Job IDs are Slurm job numbers. "Login node" means the step ran interactively, not as a Slurm job, so it has **no Slurm log**.

### Phase A: Original analysis and data preparation

| Step | Me (decided / did) | Agent | Slurm | Evidence |
|---|---|---|---|---|
| A1. Original wavelet + mapping methods | Wrote the MATLAB scripts to run one embryo at a time through spectral and ran some as case studies on my local machine to determine if spectral analysis was a viable method to pursue. | — | — | `RunID` column in the old tables |
| A2. Group membership | Sorted the 179 raw `*Not_self_Merged.csv` files into 4 group folders. Wrote `data10/Embryo_Ref_Table.csv` and declared it the only authority on group, whatever a file name suggests. | — | — | `Embryo_Ref_Table.csv` |
| A3. Audit of the old MATLAB tables | Required the audit to be read-only. Supplied the population counts to keep separate. | Ran the audit and wrote the notes. | — | `logs/calcium_iii_spectral_tables_audit_*.md`, `…extreme_power_gap_audit_*.md` |
| A4. Raw-file column cleanup (Stage 0) | Chose which 17 tracking columns to drop. Chose to rewrite the files in place and to run it under Slurm. | Wrote `raw_prep/preprocess_stage_*.py` + `.sbatch`. | **573553** (S13 dev); **577774–577776** (other 3 groups), all submitted by me | `logs/*_preprocess-*.out` |

### Phase B: v1 Python pipeline

| Step | Me | Agent | Slurm | Evidence |
|---|---|---|---|---|
| B1. Port to Python | Chose PyWavelets over keeping MATLAB. Specified the structure: `pipeline.py` → `01_preprocess` → `02_spectral_features` → `03_build_results`, in my `wavelet-analysis` conda env. Gave the correct conda activation line. | Translated the MATLAB code from the methods PDF. | — | `logs/calcium_iii_pywavelets_port_*.md` |
| B2. Time-format bug | Found that only 22 of 46 files produced features. Adapted my MATLAB `convertTimeToSeconds` function as the model to accept multiple time formats. | v1 wavelet runs, submitted by me (logs later deleted as superseded) | `scripts/archive_v1_pre_*/` |
| B3. Group tables | Specified 8 tables: cell-level (CW) + embryo-level (EW) × 4 groups. | Wrote `create_hpc_group_master_tables.py`. | Login node | — |
| B4. Template mapping | Required the mapping to mirror Sudip Paudel's composite-neural-plate method (9×9-px CNPUs, ported from my MATLAB "Mapping to Template" scripts). Set the templates: stage 13 → Stage 14 Sox2, stage 14 → Stage 15. Allowed runs with fewer embryos than expected, never more. Raised the time limit to 10 h. | Wrote `spatial_spectral_mapping.py` + 4 sbatch files and debugged them from the errors I pasted. | **583202, 583206, 583207, 583210**, submitted by me | `logs/spatial_*-5832*.out` |

### Phase C: Audit and rebuild

| Step | Me | Agent | Slurm | Evidence |
|---|---|---|---|---|
| C1. Full pipeline audit | Asked for an audit of scripts, data and maps to decide next steps. | Found 5 problems: frequencies above Nyquist, scale-biased power, CWT across spliced segments, mis-grouped embryos, two wrong boundary files. | — | `logs/calcium_iii_pipeline_audit_*.md` |
| C2. Choose the fixes | See the [decision log](#4-decision-log) rows on gap rules, group membership, the frequency band and the mapping exclusions. | Archived v1 unchanged and wrote v2, then v3. | v2 runs **592060–1, 593414–5**, submitted by me | `logs/calcium_iii_v2_pipeline_changes_*.md` |
| C3. Validate before production | Reviewed the validation results. | Tested on synthetic sinusoids, equal-amplitude sinusoids, white noise and pilot embryos. | — | same note, "Validation" |
| C4. v3 production wavelet run | Asked the Agent to submit the 4 jobs. | Submitted them, with an audit job chained after them (`afterok`). | **594314–594317**, audit **594346** (0 issues) | `logs/st1*_wavelets-5943*.out`, `logs/audit_v3-594346.txt` |
| C5. Group tables v3 | Asked for CW + EW tables "as for previous versions". | Ran the table builder: per group, one cell-level table (`*_CW`, one row per cell, 300,023 cells in total) and one embryo-level summary (`*_EW`, one row per embryo). | Login node | `data/group_tables/` |
| C6. Mapping v3 | Decided: the smoother must not fill empty CNPUs; combined maps show only CNPUs with ≥2 embryos; ignore file-name stage conflicts. | Edited the scripts, submitted the jobs, and audited each run. | First run **594646–9** + combine **594707**; after the smoother fix **596374–7** + combine **596378** | `logs/spatial_*-5963*.out` |
| C7. Cell-level vs embryo-level statistics | Set the rule that the embryo is the unit of analysis. The paper's cell-level test (K-S + Cohen's d, Bonferroni) is kept, and embryo-level tests are added alongside it, never instead of it. | Built both into the mapping and combine steps. | Part of **596374–8** | `Region_Comparison_{Cell,Embryo}Level.csv` in `mapping_v3/combined/` |

### Phase D: Context, red-noise test, rhythmicity maps

| Step | Me | Agent | Slurm | Evidence |
|---|---|---|---|---|
| D1. Bring in the PDT study | Supplied the manuscript, supplement, Sudip's dissertation, his R scripts and the PDT outputs, and pointed to the key table (Flowchart 4.1). | Audited `PDT_data` read-only. Wrote a project context file for itself (`summaries/CLAUDE.md`), which it reads at the start of each session. | — | `logs/calcium_iii_pdt_data_audit_*.md` |
| D2. Plan the next steps | Asked for a step-by-step plan with scripts written but **not run**. | Wrote `summaries/PROJECT_PLAN_spectral_next_steps.md` and the scripts for steps 1–6. | — | plan doc |
| D3. Red-noise pilot | Said when to start the test. | Submitted a pilot on one embryo, 50 cells. | **598279** | `logs/rhythm_pilot-598279.out` |
| D4. Red-noise full run | Chose to run the standard Torrence & Compo AR(1) null as-is, knowing the pilot showed it is conservative. | Added a second statistic (P_maxT) and submitted the 4 group jobs. | **598337–598340** (16 CPUs, 120 GB each) | `logs/rhythm_S1*-5983*.out` |
| D5. Interpret | **Chose P_global** as the call and asked for a conceptual justification. Kept the two mapping-excluded embryos in the summary tables. | Audited the results without modifying them and built the tables (login node). | — | `logs/calcium_iii_rednoise_audit_*.md` |
| D6. Rhythmic-only maps | Asked for the mapping job. | Submitted it and audited it (too sparse for spatial claims). | **600250** | `logs/map_rhythmic-600250.out` |
| D7. Rhythmic-fraction maps | Asked for the "% of mapped cells exceeding red noise per CNPU" map that the Agent had suggested. | Wrote `rhythmic_fraction_maps.py`, ran it (login node), and included a self-check against `mapping_v3`. | — | red-noise note §6 |
| D8. Transient check | — | Checked the cells that exceed red noise. They show irregular, slow, large transients, not oscillations, so I stopped using "quasi-periodic" wording. | Login node | `step1_rhythmicity/transient_check.py` |

### Phase E: Figures from the pipeline outputs

| Step | Me | Agent | Slurm | Evidence |
|---|---|---|---|---|
| E1. Spectral, red-noise and map figures | Chose what each figure shows: one example cell (trace, wavelet power with the cone of influence, time-averaged spectrum); spectra vs red noise and % of cells exceeding it, per embryo and per CNPU; band-power z-maps; embryo medians of the power and structure features. Set the colours and the wording ("exceeds / within red noise", no periods in seconds). | Wrote and ran `rednoise_bandpower_figures.py`. Every number in the figures is recorded in `figure_facts.json`. | Login node | `analysis_v3/step6_figures/` |
| E2. PDT ↔ wavelet comparison | Brought a draft script (written outside this repo; "tested on mock data only") to the cluster and asked for a Slurm job. It correlates each cell's wavelet features with its event count under all 204 PDTs. | Wrote the sbatch file. The first job crashed on three corrupt bytes in Sudip's PDT files. The Agent made the reader robust (without editing the data) and restyled the panels at my request (`pdt_wavelet_panels_styled.py`). | **608065** (failed), **608104** | `logs/pdt_wavelet_panels-6081*.out` |

### Phase F: Reproducibility and repo housekeeping

| Step | Me | Agent | Evidence |
|---|---|---|---|
| F1. Environment | Asked for the env as a `.yml`, then for an audit of whether it is fully reproducible. Approved the fixes. | Found the PyWavelets version mislabel (1.9.0 reports itself as 1.8.0) and the missing build pins. Added a lock file and a hash-pinned pip file. | commit `3cb8e08` |
| F2. Cleanup | Chose which stale scripts, failed-job logs and v1 results to delete. Renamed the table folder. | Carried out the deletions and updated every path. | commit `7f07002` |
| F3. README | Asked for a README that follows the course rubric. Removed the sections that didn't apply. | Drafted it. | commit `06632ec` |
| F4. Git | Work on `main` only. Untrack `.pyc` files and `logs/`. | Merged and deleted a stray branch it had created, and untracked the caches. | commits `d1ced4e`, `c670e39` |
---

## 4. Decision log

These are the method and scientific choices **I** made. Each row is a place where a different choice would change the results.

| Decision | Alternatives considered | Why | Recorded in |
|---|---|---|---|
| Redo all spectral features in Python/PyWavelets | Keep MATLAB `cwt` | Runs under Slurm on the cluster; open-source | port note |
| Mirror Sudip Paudel's CNP mapping (9-px CNPUs, his templates) | A new spatial method | My results must slot into his manuscript | `summaries/CLAUDE.md` ground rules |
| **Wherever a method choice exists, match the PDT paper** (≥100 frames, bridge ≤3 missing frames, split at refocus pauses, lowest-10% baseline) | Generic gap rules (v1 split at any 10 s gap) | Integration with the paper | v2 changes note |
| `Embryo_Ref_Table.csv` is the only source of group membership | Infer the group from file names | I sorted the files and confirmed the table | same |
| Band **0.005–0.08 Hz**, 80 linear bins | Top at 0.15 or 0.20 Hz; floor at 0.01 or 0.02 Hz | 0.08 Hz keeps the wavelet below Nyquist. 0.005 Hz keeps slow-activity cells: ~93% vs ~97% of mappable cells retained, accepted | v2 changes note |
| Exclude **180405SP_E4** and **200114SP_E1** from mapping only | Drop them entirely; map them anyway | Their boundary files come from a different recording (R² 0.26, 0.09). Kept until I trace the right files | `scripts/mapping/mapping_exclusions.csv` |
| The embryo is the unit of analysis. Cell-level p-values (~50k cells per group) are descriptive. Embryo-level tests are added alongside the paper's cell-level rule | Cell-level tests only (as in the PDT paper) | With this many cells, almost any difference is "significant" at the cell level | `summaries/CLAUDE.md` ground rules |
| Smoother doesn't fill empty CNPUs; combined maps need ≥2 embryos per CNPU | Fill CNPUs; ≥1 or ≥3 embryos | Avoid inventing values; keep coverage | mapping audit |
| Run the standard AR(1) null as-is | AR(1)+white null; other nulls | Standard method; the pilot showed alternatives didn't fix the conservativeness. The caveat is always reported | red-noise note |
| **"Exceeds red noise" = Q_global < 0.05** (BH within embryo) | P_maxT; rank min-P | P_maxT's extra hits sit at the 0.08 Hz edge in long-frame-interval embryos (an artifact) | red-noise note §3 |
| Keep mapping-excluded embryos in the summary tables (flag `MappingExcluded`) | Drop them | They will be mapped once their files are traced | same |
| Describe these cells as "slow, large transients beyond red noise", never "quasi-periodic" | Keep the earlier wording | The transient check showed they are not periodic | red-noise note; figures |
| Pin the env with a lock file plus hashed pip requirements | `.yml` only | A fresh solve changed 7 builds, including BLAS | commit `3cb8e08` |
---

## 5. Reproducing this work

The environment, inputs, outputs and stage-by-stage commands are in the [README](README.md) (§4–7). This section adds only what the README doesn't cover.

### 5.1 What you need

**You don't need an AI agent.** Everything the Agent produced is a file you can read: the scripts and Slurm wrappers in `scripts/`, the environment files, and the notes in `logs/`. Rerunning the scripts with the same inputs, environment and seed gives the same numbers. The scientific choices are mine and are listed in [section 4](#4-decision-log). Each one is a script parameter or a file in the repo (e.g. `CALCIUM_FMIN`/`CALCIUM_FMAX`, `mapping_exclusions.csv`). To test a different choice, change it and write to a new output folder.

To reproduce the production (v3) results:
1. Get lab access to `/sciclone/data10/cabare01`, and rebuild the env from the lock file (README §6).
2. Check out the code. `git checkout ca3b232` gives the code of the v3 spectral and mapping run. `main` has everything since then, including the red-noise and figure scripts.
3. Run stages 1 → 6 (README §7.2) into **new** output folders (e.g. `HPC_spectral_v4`).
4. Compare with v3: the `run_manifest.json` parameters, the stage 2 audit (`Issues (0)`), and the cell counts (300,023 spectral / 191,527 mapped).
5. For the red-noise test, keep `--seed 20261102` and 1,000 surrogates. The surrogates are seeded with this value combined with a hash of the embryo name, so P values reproduce exactly. The full run matched the pilot's first 50 cells exactly.

Every production job ID in [section 3](#3-step-by-step) matches a log, `logs/<job>-<jobid>.out`, and `sacct -j <id>` gives its resources and run time. The red-noise test refuses to run if the current settings differ from the wavelet run's manifest.

### 5.2 Known gaps, and how to close them

| Gap | Effect | Fix |
|---|---|---|
| The v3 manifest records commit `fdd092c` "with uncommitted changes" | That hash was rewritten to `5c60784` when the repo history was filtered. Neither commit contains the v3 code. | The v3 wavelet code was first committed in **`ca3b232`**. Since then only `pipeline.py`'s version-recording lines changed. In future, **commit before submitting a production job.** |
| `summaries/` and the Slurm `.out`/`.err` logs are in `.gitignore` | The project context file, the plan and the job logs are on the cluster but not on GitHub | Copy `summaries/` into a tracked `docs/` folder. Keep the job logs on the cluster. |
| Some steps ran on the login node (group tables, FDR tables, rhythmic-fraction maps, figures) | No Slurm log or resource record | Rerun them through `scripts/analysis_common/run_step.sbatch` (README §7.2) so each one gets a job ID |
| The Agent's chat history is stored by the extension on my account, not in the repo | The exact prompts behind each change aren't public | Sections 3 and 4 summarise what I asked for and what I decided. The notes in `logs/` record what the Agent changed in each session. Read them in that order to follow the project. |

### 5.3 How the Agent was kept accountable (and how to do the same)

If you extend this project with an AI agent of your own, these practices made the AI-assisted work traceable:

1. **State the scope in the request.** "Read-only audit", "write the scripts but don't run them", and "don't overwrite anything" kept each step reviewable before anything changed.
2. **Give the agent the authority documents.** The manuscript, supplement, dissertation, previous scripts and the reference table are what stopped it guessing.
3. **Keep a project context file the agent reads every session** (here `summaries/CLAUDE.md`). It records the data map, the ground rules and the decisions already settled, so the agent doesn't re-open them.
4. **Have the agent write a dated note for every audit or change** (`logs/calcium_iii_<topic>_<date>.md`). Those notes are the audit trail for this project.
5. **Make the decision yourself and write it down.** The agent may present options and costs (e.g. 93% vs 97% cell retention). The choice and the reason go in the decision log.
6. **Validate agent-written code on known signals before production:** synthetic sinusoids, white noise, a pilot embryo.
7. **Audit every production run with a separate check** before the next stage uses it.
8. **Treat code written without access to the data as a draft.** The PDT ↔ wavelet script was "tested on mock data only" and failed on the real files (job 608065).
9. **Record who submitted each job.** In this project I submitted the v1 jobs and the Agent submitted the v3 jobs at my request. Either way, the job ID, its log and the manifest are the record.
