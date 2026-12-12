# The Human Mitochondrial Torus Atlas — Part II (`v2.0.3`)

### Pan-Pathogen Bioenergetics, Whole-Cell 16-Organelle Interactome, 5-Layer Cellular Torus Descent, Virocell Autonomy, and Virus-Free Causal Validation

[![Version](https://img.shields.io/badge/Release-v2.0.3-18447a.svg)](https://github.com/Dr-Logvinovich/mito-torus-atlas-part2)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-AST%20Verified-157347.svg)](#mathematical--engineering-invariants)
[![Zero-NMF](https://img.shields.io/badge/Zero--NMF-Exact%20Deterministic-157347.svg)](#mathematical--engineering-invariants)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-6a3d9a.svg)](#mathematical--engineering-invariants)
[![Self-Tests](https://img.shields.io/badge/Startup%20Self--Tests-218%2F218%20PASSED-157347.svg)](#track-h0-extension-mandatory-218218-startup-gate)
[![Runtime](https://img.shields.io/badge/End--to--End%20Runtime-328.21%20s-475569.svg)](#quickstart-independent-audit-checklist--cli-reference)
[![Figures](https://img.shields.io/badge/Publication%20Figures-22%20%C3%97%20300%20DPI%20%288%20New%29-0e7490.svg)](#track-by-track-empirical-atlas-h14h19)
[![Companion Part I](https://img.shields.io/badge/Companion%20Part%20I-v1.7.2%20(H0--H13)-475569.svg)](https://github.com/Dr-Logvinovich/mito-torus-atlas)

**Authors:**
* **Victor Logvinovich** — Master of Physical and Mathematical Sciences, Researcher in Pedagogical Sciences (Mathematics), Kobrin, Belarus. `lomakez@icloud.com` · [ORCID: 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)
* **Jean-Claude Perez** — PhD in Mathematics and Computer Science, Retired IBM AI European Research Centre, Montpellier; Luc Montagnier Foundation. `jeanclaudeperez2@gmail.com` · [ORCID: 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042)

**Quick Links:** [Preprint PDF (22 pp.)](human_mitochondrial_torus_atlas_part2_manuscript.pdf) · [LaTeX Source](human_mitochondrial_torus_atlas_part2_manuscript.tex) · [Full Automated Audit Report](results_human_mito_atlas/HUMAN_MITO_ATLAS_REPORT.md) · [Machine-Readable Results JSON](results_human_mito_atlas/human_mito_atlas_v1_results.json) · [Sealed SHA-256 Receipt](results_human_mito_atlas/human_mito_atlas_receipt.json) · [Verification Engine (`human_mito_atlas_v203.py`)](human_mito_atlas_v203.py) · [Companion Part I Repo](https://github.com/Dr-Logvinovich/mito-torus-atlas)

> [!IMPORTANT]
> **Five High-Impact Mechanistic & Causal Findings Across 23 Independent Human Wet-Lab RNA-Seq Cohorts (All Zero-RNG, $p = 0$):**
> 1. **Blood Neutrophil Confounder Firewall (Track H14):** Across 11 clinical whole-blood contrasts, apparent `chrM-13` collapse is heavily driven by neutrophil-to-lymphocyte granulopoiesis shift (**$\rho_S = -0.800$, $p = 3.11\times 10^{-3}$**). In pure-cell culture (`0%` neutrophil bias), lytic viruses collapse nuclear OXPHOS while sparing/elevating `chrM` transcripts and drive a unanimous **`7/7` relative `Warburg - OXPHOS` switch** ($p = 0.0156$) despite absolute glycolysis/PPP suppression.
> 2. **12-Stage Assembly-Line Chokepoint & Three Bioenergetic Modes (Tracks H15–H16):** Pure-cell viral suppression hits `13:0` unanimity strictly at nuclear-encoded **Mitoribosomes (`-0.393`), TOM/TIM Import (`-0.331`), and Nuclear OXPHOS (`-0.494`)**, while inside-`chrM` `ND6` ($p = 0.388$) and poly-A stop ($p = 0.774$) biases are null. Across 6 pathogen families, intracellular infection splits into **Mode A lytic power-strip** (`HSV-1` Mitonuclear Gap **`+2.273`**), **Mode B oncogenic mitochondrial overclock** (`EBV` Gap **`-2.284`**, lytic vs. persistent herpes $q_{\text{BH}} = 0.0336$), and **Mode C bacterial itaconate brake** (`ACOD1` **`+7.221`** vs. `+0.000` in 21 viral contrasts, $q_{\text{BH}} = 0.0395$).
> 3. **16-Organelle Interactome & Codon-Filter Falsification (Track H17):** Nuclear OXPHOS couples tightly to Mitoribosome+TOM/TIM (**`+0.972`**), Nucleus DNA/Pol II (**`+0.932`**), and 26S Proteasome (**`+0.798`**), while the **Host Organelle Codon-Filter Theory is cleanly falsified** across all pathogen classes ($p = 0.216$–$0.850$).
> 4. **8-Enzyme Heme Loop (`UROD` #1), Dual-Hit PARP Falsification & 5-Layer Torus Descent (Track H18):** Inducible-safe scanning of `15,624` protein-coding genes recovers **`ACOD1` at genome-wide rank #3** ($\Delta = +7.20, p = 6.67\times 10^{-3}$) and cytosolic **`UROD` at rank #1** among strict non-mitochondrial OXPHOS switches (**$\rho_S = +0.966, q_{\text{BH}} = 7.63\times 10^{-11}$**). Ruxolitinib obliterates `PARP9–14/CD38` (`-2.623`) yet fails to rescue Heme (`+0.179`) or `[Fe–S]` (`+0.197`), **falsifying PARP-only NAD⁺ shutdown**. Whole-cell collapse obeys the exact Kirchhoff loop law $\sum_{k=1}^5 D_{k\to k+1} \equiv 0$ ($< 10^{-14}$), paired with a 4-axis quantitative virocell autonomy bifurcation ($p = 4.00\times 10^{-4}$).
> 5. **Virus-Free Causal Phenocopy Validation (Track H19):** Across 4 uninfected human GEO perturbation cohorts (9 contrasts), blocking endogenous heme synthesis (**`GSTZ1-KO`/succinylacetone**, `RNA_Resp` IFN-free cosine **`+0.62`**) or mitochondrial protein import (**`MitoBloCK6`**, **`+0.56` to `+0.62`** across RNA/Flu/Bacteria) causally phenocopies lytic infection, whereas acute **`POLRMT` inhibition (`IMT1`, `-0.65` to `-0.90`)** and **`siCAD` (`-0.59`)** are cleanly falsified as standalone lytic mimics.

---

## Table of Contents

1. [From the Isolated `chrM` Ring (Part I) to the Intact Human Cell (Part II)](#from-the-isolated-chrm-ring-part-i-to-the-intact-human-cell-part-ii)
2. [System Architecture & 6-Track Part II Causal Map (`H14–H19`)](#system-architecture--6-track-part-ii-causal-map-h14h19)
3. [Mathematical & Engineering Invariants](#mathematical--engineering-invariants)
4. [Executive Summary of Part II Audit Tracks (`H0 & H14–H19`)](#executive-summary-of-part-ii-audit-tracks-h0--h14h19)
5. [Track-by-Track Empirical Atlas (`H14–H19`)](#track-by-track-empirical-atlas-h14h19)
   * [Track H0 Extension: Mandatory 218/218 Startup Gate](#track-h0-extension-mandatory-218218-startup-gate)
   * [Track H14: Viral vs. Bacterial Bioenergetic Cascade & Neutrophil Confounder Firewall](#track-h14-viral-vs-bacterial-bioenergetic-cascade--neutrophil-confounder-firewall)
   * [Track H15: 12-Stage Mitochondrial Assembly-Line Forensics & Codon-Wobble Collision](#track-h15-12-stage-mitochondrial-assembly-line-forensics--codon-wobble-collision)
   * [Track H16: 6-Way Pan-Pathogen Pure-Cell Showdown (Modes A, B & C)](#track-h16-6-way-pan-pathogen-pure-cell-showdown-modes-a-b--c)
   * [Track H17: Whole-Cell 16-Organelle Interactome, 12,375-Gene Discovery & Codon-Filter Falsification](#track-h17-whole-cell-16-organelle-interactome-12375-gene-discovery--codon-filter-falsification)
   * [Track H18: Power-Switches, Closed 5-Layer Cellular Torus (`Z/5Z`), Antivirals & 4-Axis Virocell Autonomy](#track-h18-power-switches-closed-5-layer-cellular-torus-z5z-antivirals--4-axis-virocell-autonomy)
   * [Track H19: Virus-Free Causal Perturbation & Phenocopy Validation](#track-h19-virus-free-causal-perturbation--phenocopy-validation)
6. [Master Anti-Overclaim & Causal Firewall Ledger (Part II)](#master-anti-overclaim--causal-firewall-ledger-part-ii)
7. [Repository Layout](#repository-layout)
8. [Quickstart, Independent Audit Checklist & CLI Reference](#quickstart-independent-audit-checklist--cli-reference)
9. [Cryptographic Provenance (All 25 SHA-256 Digests)](#cryptographic-provenance-all-25-sha-256-digests)
10. [Related Repositories in the Klein V4 Ecosystem](#related-repositories-in-the-klein-v4-ecosystem)
11. [Data Sources, License & Citation](#data-sources-license--citation)

---

## From the Isolated `chrM` Ring (Part I) to the Intact Human Cell (Part II)

[Part I of the Human Mitochondrial Torus Atlas (`v1.7.2`, Tracks `H0–H13`)](https://github.com/Dr-Logvinovich/mito-torus-atlas) established a zero-parameter Klein $V_4$ and biophysical framework for the circular 16,569 bp human mitochondrial chromosome (`chrM`) and showed that SARS-CoV-2 collapses nuclear-encoded OXPHOS (`22/23` subunits down) and mitoribosomes upstream of JAK–STAT signaling in `GSE147507`. However, that published count matrix excluded all 13 `chrM`-encoded mRNAs upstream and sampled only respiratory RNA viruses in a single collection.

**Part II (`human_mito_atlas_v203.py`, Tracks `H14–H19`)** preserves full backward verification of Part I (`H0–H13`, generating all 22 figures) while scaling from the isolated mitochondrial ring to the intact human cell across **23 independent NCBI GEO human wet-lab RNA-seq cohorts** (`19` infection cohorts + `4` virus-free perturbation cohorts; `194,157` official NCBI GRCh38.p13 genes) and **25 complete viral, endosymbiont, and bacterial genomes**—answering five open mechanistic questions:

1. **Do viruses directly suppress `chrM-13`, or does blood granulopoiesis confound clinical cohorts?** → Resolved by the **Blood Neutrophil Confounder Firewall (`M9`)** across 19 infection cohorts (`36` contrasts).
2. **Where along the 12-stage `DNA -> RNA -> tRNA -> Mitoribosome -> TOM/TIM -> OXPHOS` assembly line does viral damage strike?** → Pinpointed with `13:0` unanimity to Stages 10–12, while falsifying selective inside-`chrM` `ND6` and poly-A-stop depletion.
3. **How do respiratory RNA viruses, Influenza A, lytic HSV-1, persistent HCMV, oncogenic EBV, and live intracellular bacteria differ bioenergetically?** → Partitioned into **three orthogonal thermodynamic modes (A, B, C)**.
4. **How does mitochondrial collapse propagate across all 16 cellular organelles and 15,624 human protein-coding genes?** → Mapped via the $16\times 16$ interactome, inducible-safe genome-wide scans (`UROD` #1, `ACOD1` #3), the closed 5-layer cellular torus descent operator ($\mathbb{Z}/5\mathbb{Z}$), and direct wet-lab Ruxolitinib falsification of PARP-only NAD⁺ shutdown.
5. **Which virus-free mitochondrial lesions causally reproduce the viral state?** → Validated across 9 uninfected human drug/knockout contrasts confirming **heme blockade (succinylacetone)** and **import blockade (`MitoBloCK6`)** while falsifying standalone **`POLRMT` blockade (`IMT1`)** and **`siCAD`**.

---

## System Architecture & 6-Track Part II Causal Map (`H14–H19`)

```mermaid
flowchart TD
    H0["Track H0 Extension: Mandatory Gate<br/>AST Zero-RNG + 218/218 Self-Tests (76 New Part II Checks)"] --> P1["Part I Backward Verification<br/>Tracks H1-H13 · 14 Companion Figures"]
    H0 --> H14["Track H14: Bioenergetic Cascade & Neutrophil Firewall<br/>18 GSE147507 Contrasts + 19 GEO Cohorts (36 Contrasts)<br/>Blood M9 vs chrM-13 rho=-0.800 · Relative Warburg 7/7"]
    H14 --> H15["Track H15: 12-Stage Assembly-Line Forensics<br/>0% Neutrophil Pure Cells · 194,157 GRCh38.p13 Genes<br/>13:0 Chokepoint (Mitorib/TOM-TIM/NucOX) · Inside-chrM Null"]
    H15 --> H16["Track H16: 6-Way Pan-Pathogen Showdown<br/>Mode A Lytic (+2.273) · Mode B EBV Overclock (-2.284)<br/>Mode C Bacterial ACOD1 Itaconate Brake (+7.221)"]
    H16 --> H17["Track H17: Whole-Cell 16-Organelle Interactome<br/>16x16 Matrix + 4 Cell-Death Axes + 12,375-Gene Scans<br/>Organelle Codon-Filter Theory Falsified (p>=0.216)"]
    H17 --> H18["Track H18: Power-Switches, 5-Layer Torus & Autonomy<br/>15,624 Inducible-Safe Genes (UROD #1, ACOD1 #3)<br/>PARP-Only Falsified · Z/5Z Kirchhoff Closure · 4-Axis Virocell"]
    H18 --> H19["Track H19: Virus-Free Causal Perturbation Validation<br/>4 Uninfected Human GEO Cohorts (9 Drug/KO Contrasts)<br/>Succinylacetone (+0.62) & MitoBloCK6 (+0.56..+0.62) vs IMT1 Falsified"]
    P1 --> SEAL["Cryptographic Provenance Receipt<br/>22 × 300-DPI PNGs + JSON + MD + 25 Full SHA-256 Digests (328.21 s)"]
    H19 --> SEAL
```

---

## Mathematical & Engineering Invariants

Part II enforces the exact same Zero-RNG, Zero-NMF, $p = 0$ discipline as Part I while introducing four exact parameter-free operators:

1. **Mitonuclear Gap ($\Delta_{\mathrm{mt\text{-}nuc}}$) & Relative Warburg Switch ($\Delta_{\mathrm{W-OX}}$):** Benchmarking OXPHOS ($32\;\mathrm{ATP/Glc}$) against Warburg glycolysis ($2\;\mathrm{ATP/Glc}$, exact $16.0\times$ yield ratio):
   $$\Delta_{\mathrm{mt\text{-}nuc}} = \mathrm{med}\bigl[\log_2\mathrm{FC}(\texttt{chrM-13})\bigr] - \mathrm{med}\bigl[\log_2\mathrm{FC}(\texttt{NucOX-23})\bigr]$$
2. **Whole-Blood Neutrophil Confounder Proxy ($\mathrm{M9}$):**
   $$\mathrm{M9} = \mathrm{med}\bigl[\log_2\mathrm{FC}(\texttt{S100A8, S100A9, CSF3R, FCGR3B, CXCR2, MMP9})\bigr] - \mathrm{med}\bigl[\log_2\mathrm{FC}(\texttt{CD3D, CD3E, CD8A, MS4A1, CD79A, IL7R})\bigr]$$
3. **Closed 5-Layer Cellular Torus Descent Operator ($\mathbb{Z}/5\mathbb{Z}$ — Theorem 1):** Partitioning the cell into $L_1$ (Membrane/Entry/DMV), $L_2$ (Nucleus/Porin/Pol II), $L_3$ (Cytosol/80S/26S UPS), $L_4$ (Cofactor Bridge: 8-Enzyme Heme Loop & `[Fe–S]`), and $L_5$ (Mito OXPHOS Core & IMM Cables), the directed descent operator $D_{k\to k+1} = y_{(k\bmod 5)+1} - y_k$ obeys exact telescopic Kirchhoff closure verified to machine precision ($|\sum D| < 10^{-14}$ in Check 209):
   $$\sum_{k=1}^{5} D_{k\to k+1} = D_{1\to 2} + D_{2\to 3} + D_{3\to 4} + D_{4\to 5} + D_{5\to 1} \equiv 0$$
4. **IFN-Free 10-Axis Causal Phenocopy Cosine ($\cos_{\mathrm{10ax}}$):** Exact cosine similarity across all 10 non-interferon bioenergetic circuit-breaker axes (excluding JAK-driven `P09a` `PARP9–14/CD38`) to prevent circularity from antiviral ISG overlap:
   $$\cos_{\mathrm{10ax}}(\mathbf{u}, \mathbf{v}) = \frac{\langle \mathbf{u}, \mathbf{v} \rangle}{\|\mathbf{u}\|_2\,\|\mathbf{v}\|_2} \in [-1, +1]$$

---

## Executive Summary of Part II Audit Tracks (`H0 & H14–H19`)

| Track | Domain & Live Datasets Audited | Headline Quantitative Discovery & Firewall Outcome |
| :---: | :--- | :--- |
| **H0** | Algebraic & Algorithmic Gate | **218/218** startup self-tests passed (`76` new Part II checks); AST zero-RNG; Kirchhoff $\sum D = 0$ (`< 1e-14`); end-to-end runtime **`328.21 s`**. |
| **H14** | 8-Module Cascade (`GSE147507`) & 19-Cohort `chrM-13` | Relative `Warburg - OXPHOS` switch positive **`7/7`** ($p = 0.0156$). **Firewall:** Absolute Warburg/PPP/DMV are **suppressed vs. mock**; clinical blood `chrM-13` collapse is heavily confounded by neutrophil shift `M9` ($\rho_S = -0.800, p = 3.11\times 10^{-3}$). |
| **H15** | 12-Stage Assembly Line (`194,157` GRCh38.p13 genes) | Pure-cell (`0%` neutrophil) viral chokepoint reaches **`13:0`** unanimity at Mitoribosome (`-0.393`), TOM/TIM (`-0.331`), and NucOX (`-0.494`). **Firewall:** Inside-`chrM` `ND6-H12` ($p = 0.388$) and `PolyA6-Comp7` ($p = 0.774$) are **null**. |
| **H16** | 6-Way Pan-Pathogen Pure-Cell Showdown (`n = 23`) | Three orthogonal modes: **Mode A** lytic power-strip (`HSV-1` Gap `+2.273`), **Mode B** oncogenic overclock (`EBV` NucOX `+1.163`, Gap `-2.284`; lytic vs. persistent herpes $q_{\text{BH}} = 0.0336$), **Mode C** bacterial `ACOD1` brake (`+7.221` vs. `+0.000`, $q_{\text{BH}} = 0.0395$). |
| **H17** | 16-Organelle Interactome & 12,375-Gene Discovery | Nuclear OXPHOS tightly linked to Mitoribosome+TOM/TIM (`+0.972`), Nucleus Pol II (`+0.932`), 26S UPS (`+0.798`). **Firewall:** Host **Organelle Codon-Filter Theory falsified** ($p = 0.216$–$0.850$); baseline filter drops `ACOD1`. |
| **H18** | Power-Switches, 5-Layer Torus & 4-Axis Autonomy | `15,624` inducible-safe genes: 8-enzyme Heme loop ($\rho = +0.96$, **`UROD` #1 `+0.966`**); **`ACOD1` rank #3** ($p = 6.67\times 10^{-3}$); 4-axis autonomy bifurcation ($p = 4.00\times 10^{-4}$). **Firewall:** **PARP-only NAD⁺ shutdown falsified** by Ruxolitinib (`PARP -2.62` vs. Heme `+0.18`). |
| **H19** | Virus-Free Causal Perturbations (`4` GEO cohorts, `9` contrasts) | Endogenous heme blockade (**succinylacetone `+0.62`**) & import blockade (**`MitoBloCK6` `+0.56`–`+0.62`**) causally phenocopy lytic infection. **Firewall:** Acute **`POLRMT` block (`IMT1` `-0.65` to `-0.90`)** and **`siCAD` (`-0.59`)** are **falsified** as lytic mimics. |

---

## Track-by-Track Empirical Atlas (`H14–H19`)

### Track H0 Extension: Mandatory 218/218 Startup Gate
Before ingesting any biological dataset, `human_mito_atlas_v203.py` executes all 142 original Part I checks plus **76 new Part II checks (Checks 143–218)** verifying exact stoichiometric ATP ratios (`32/2 = 16`), universal GEO SOFT/Entrez/Ensembl parsers, official NCBI `Homo_sapiens.gene_info` synonym resolution, 12-stage and 16-organelle pseudogene-free gene sets, inducible-safe zero-baseline `ACOD1` recovery, strict non-mitochondrial filtering (`NDUFA8`/`HSD17B10`/`SLIRP` excluded, `UROD`/`RNF5`/`STOML2` retained), exact Kirchhoff closure ($|\sum D| = 2.8\times 10^{-17}$), 4-axis virocell autonomy scoring, IFN-free phenocopy cosine identities, and end-to-end figure rendering of `fig_H15`–`fig_H22`.

---

### Track H14: Viral vs. Bacterial Bioenergetic Cascade & Neutrophil Confounder Firewall
* **Absolute vs. Relative Warburg Switch (`GSE147507`, 18 auto-discovered contrasts, 7 active shutdowns):** Nuclear OXPHOS (`-0.542`, `0:7`), Mitoribosomes (`-0.437`, `0:7`, $\rho_S^{\text{ws}} = +0.916$), and $\beta$-Oxidation/TCA (`-0.367`, `0:7`) unanimously collapse, while absolute Warburg glycolysis (`-0.254`), PPP (`-0.574`), and Glutamine/Lipid DMVs (`-0.598`) are actually **co-suppressed vs. mock**. Because OXPHOS falls steeper than glycolysis in every active contrast, the **relative `Warburg - OXPHOS` switch is positive in `7/7` (`+0.354`, binomial $p = 0.0156$)**.
* **Blood Neutrophil Confounder Firewall (`19` GEO cohorts, `36` contrasts):** Across 11 clinical whole-blood contrasts, granulopoiesis shift `M9` correlates sharply with `chrM-13` (**$\rho_S = -0.800, p = 3.11\times 10^{-3}$**) but not Nuclear OXPHOS ($\rho_S = -0.100, p = 0.770$). Once restricted to monoculture cells (`|M9| ≈ 0`), lytic viruses suppress Nuclear OXPHOS while sparing/enriching `chrM-13` (`Calu3_SARS2` Gap `+0.93`, `A549_HPIV3` `+1.13`, `HSV-1` `+2.27` to `+2.31`).

![Track H14A — Viral and Bacterial Bioenergetic Cascade](results_human_mito_atlas/figures/fig_H15_viral_mito_hijack_cascade.png)
![Track H14B — Mitonuclear Split, Blood Neutrophil Firewall and Klein V4 Autonomy](results_human_mito_atlas/figures/fig_H16_virus_vs_bacteria_bioenergetics.png)

---

### Track H15: 12-Stage Mitochondrial Assembly-Line Forensics & Codon-Wobble Collision
* **Unanimous Downstream Nuclear Chokepoint (`13:0`):** Restricted strictly to `0%`-neutrophil pure human cultures (`194,157` official NCBI GRCh38.p13 genes across 20 GEO matrices), viral suppression deepens along the 12-stage assembly line and reaches **100% unanimity (`13:0` down)** at **Stage 10 Mitoribosome (`-0.393`)**, **Stage 11 TOM/TIM Import (`-0.331`)**, and **Stage 12 Nuclear OXPHOS (`-0.494`)**, unrescued by Ruxolitinib (`+0.081` to `+0.128`).
* **JAK-Independent vs. JAK-Dependent Gatekeepers:** Nuclear-to-mito gatekeepers collapse independently of JAK1/2 (`POLRMT` `-0.74`/`-1.33`, Rux `+0.03`; `GTPBP3` `-0.55`/`-1.39`, Rux `-0.17`; `TUFM` `-0.54`/`-0.60`, Rux `+0.14`; `ELAC2` `-0.45`/`-0.88`, Rux `+0.12`), whereas dsRNA/IFN sensors surge and collapse under Ruxolitinib (`PNPT1` `+1.95`, Rux `-2.12`; `EIF2AK2` `+1.62`, Rux `-1.64`; `SLFN5` `+1.59`, Rux `-0.97`).
* **Honest Inside-`chrM` Null Controls:** No selective steady-state depletion of L-strand-templated `ND6` (`-`) vs. 12 H-strand-templated (`+`) mRNAs (`+0.0867`, $p = 0.388$) nor of incomplete poly-A stop vs. complete-stop mRNAs (`-0.0236`, $p = 0.774$).

![Track H15 — Full 12-Stage Mitochondrial Assembly-Line Forensics](results_human_mito_atlas/figures/fig_H17_central_dogma_bottleneck_forensics.png)

---

### Track H16: 6-Way Pan-Pathogen Pure-Cell Showdown (Modes A, B & C)
Auditing all 6 major intracellular pathogen families in `0%`-neutrophil pure human cells (`n = 23` contrasts) resolves infection into **three orthogonal thermodynamic strategies**:

| Bioenergetic Mode | Representative Pure-Cell Pathogens | Nuclear OXPHOS | Mitoribosome | `chrM-13` H12 | Mitonuclear Gap | Defining Molecular Signature |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Mode A: Lytic Power-Strip** | `RNA_Resp` (`10`), `Flu_A` (`4`), **`HSV-1` (`3`)** | `-0.297` to **`-1.294`** | `-0.238` to **`-1.154`** | `+0.046` to **`+0.979`** | `+0.294` to **`+2.273`** | Nuclear supply-chain & import shutdown behind intact OMM |
| **Mode B: Oncogenic Overclock** | **`EBV` (`2`)** (with biphasic `HCMV` `2`) | **`+1.163`** | **`+1.533`** | **`-1.120`** | **`-2.284`** | B-cell blast hyper-biogenesis (`TEFM +1.833`, `TUFM +1.334`); lytic vs. persistent herpes $q_{\text{BH}} = 0.0336$ |
| **Mode C: Antibacterial Brake** | **`Bacteria_Pure` (`2`: *Listeria*/*Salmonella*)** | `-0.629` | `-0.607` | `-0.033` | `+0.596` | Exclusive host **`ACOD1` itaconate surge (`+7.221` vs. `+0.000` in 21 viral contrasts, $q_{\text{BH}} = 0.0395$)** |

![Track H16 — 6-Way Pan-Pathogen Pure-Cell Mitochondrial Showdown](results_human_mito_atlas/figures/fig_H18_pan_pathogen_showdown.png)

---

### Track H17: Whole-Cell 16-Organelle Interactome, 12,375-Gene Discovery & Codon-Filter Falsification
* **$16\times 16$ Organelle Interactome & 4 Cell-Death Axes (`9` pure cohorts, `25` contrasts):** Nuclear OXPHOS couples most tightly with **Mitoribosome+TOM/TIM (`+0.972`, $q = 1.0\times 10^{-14}$)**, **Nucleus DNA & Pol II (`+0.932`, $q = 1.0\times 10^{-10}$)**, **26S Proteasome (`+0.798`)**, **Cytoskeleton & Mito Rails (`+0.745`)**, and **Spliceosome (`+0.723`)**. Pyroptosis (`D2`, Rux `-0.316`) and Necroptosis (`D3`, Rux `-0.619`) are JAK-driven, while Ferroptosis (`D4`) tracks mitochondrial polarity.
* **Four Unbiased Genome-Wide Scans (`12,375` genes):** Scan A uncovers `4,307` co-collapsing genes led by **`UROD` (`+0.966`)** and (excluding canonical Complex I subunit `NDUFA8` `+0.964`, formally filtered in Track H18) `RNF181`, `RNF5`, `STOML2`, `PSMB6`, `CDK5`, and `PSMC5`; Scan B isolates complete lytic-vs-herpes antipode markers (`FOXM1`, `GNPDA1`, `FASN`, $r_{\text{rb}} = -1.000, q = 0.0219$); Scan C proves baseline-only filters silently drop zero-baseline inducible genes (`ACOD1` rank `None`); Scan D partitions `619` downregulated + `1,154` upregulated JAK-independent hijack genes from `154` JAK-reversed ISGs (`OASL`, `IFIT1`, `CMPK2`, `MX1`).
* **Proposition 1 (Organelle Codon-Filter Falsification):** Across 15 nuclear-encoded organelles, RefSeq CDS `W3%`, `Leu-UUA%`, and `CpG O/E` fail to predict viral collapse across all pathogen classes (`W3%` vs. `RNA_Resp` $\rho_S = +0.054, p = 0.850$; `CpG O/E` $p = 0.216$; `HSV-1` $p = 0.585$; `EBV` $p = 0.443$).

![Track H17 — Whole-Cell 16-Organelle Interactome and Unbiased Genome Discovery](results_human_mito_atlas/figures/fig_H19_whole_cell_16organelle_interactome.png)

---

### Track H18: Power-Switches, Closed 5-Layer Cellular Torus (`Z/5Z`), Antivirals & 4-Axis Virocell Autonomy
* **Direct Wet-Lab Falsification of PARP-Only NAD⁺ Shutdown:** In `Series16`, Ruxolitinib obliterates `P09a` (`PARP9–14/CD38`) by **`-2.623 log2FC`** (down from `+2.48`), yet fails to rescue `P01` Heme (`-0.88`, Rux `+0.179`), `P02` `[Fe–S]` (`-0.32`, Rux `+0.197`), `P03` IMM Power Cables (`-0.48`, Rux `+0.089`), or Nuclear OXPHOS (`+0.081`).
* **Unanimous 8-Enzyme Mito→Cytosol→Mito Heme Loop Collapse:** Every enzyme of human heme synthesis co-collapses with OXPHOS: **`UROD` (`+0.97`, $q = 7.45\times 10^{-14}$)**, `UROS` (`+0.84`), `ALAD` (`+0.69`), `FECH` (`+0.66`), `PPOX` (`+0.55`), `ALAS1` (`+0.54`), `CPOX` (`+0.53`), and `HMBS` (`+0.48`), alongside `STOML2` (`+0.96`), `RNF5` (`+0.96`), `FXN` (`+0.78`), `SLC25A1` (`+0.74`), and `MPC1/2` (`+0.55`/`+0.72`).
* **Inducible-Safe Genome-Wide Discovery (`15,624` genes):** Strictly excluding canonical OXPHOS/mitoribosome/mtRNA genes places **`UROD` at rank #1** (`+0.966`, $q = 7.63\times 10^{-11}$), while the inducible-safe virus-vs-bacteria scan recovers **`ACOD1` at true genome-wide rank #3** (`+0.02` vs. `+7.22`, $\Delta = +7.20, p = 6.67\times 10^{-3}$).
* **Closed 5-Layer Cellular Torus & 12 Host-Directed Chokepoints:** Exact Kirchhoff descent ($\sum D_{k\to k+1} \equiv 0$) maps each pathogen's maximal rupture edge (`RNA_Resp` & `HCMV` $D_{5\to 1}$ return; `Flu_A` & `HSV-1` $D_{2\to 3}$ nuclear-to-cytosol shutoff; `EBV` & `Bacteria` antipodal $D_{3\to 4}$ cofactor bridge) and maps 12 actionable targets across $L_1$–$L_5$ (`FASN`, `ATP6V1A`, `SLC25A1`, `XPO1`, `DHODH`, `IMPDH2`, `CMPK2`, `SLFN5`, `EIF2AK2`, `RNF5`, `UROD`, `HMOX1`).
* **4-Axis Quantitative Virocell Autonomy Spectrum (`25` genomes):** Even the 1.18 Mb giant dsDNA *Mimivirus* retains only **`1/5`** hardware autonomy pillars (below endosymbiont mtDNA **`3/5`** and bacteria **`5/5`**). On the Klein $V_4$ sequence plane, cytosolic RNA/small viruses (`n = 9`, CpG `0.452`, PR2 `58.1%`) bifurcate cleanly from both autonomous bacteria (`n = 6`, CpG `1.138`, PR2 `82.1%`) and nuclear dsDNA herpesviruses (`n = 6`, CpG `1.034`, PR2 `83.8%`; exact MW **$p = 4.00\times 10^{-4}$** PR2, **$7.99\times 10^{-4}$** CpG).

![Track H18A — Cellular Power-Switch Forensics and 4-Axis Biological Autonomy Spectrum](results_human_mito_atlas/figures/fig_H20_power_switch_and_autonomy.png)
![Track H18B — Closed 5-Layer Cellular Torus Descent and Host-Directed Antiviral Chokepoints](results_human_mito_atlas/figures/fig_H21_cellular_torus_and_antivirals.png)

---

### Track H19: Virus-Free Causal Perturbation & Phenocopy Validation
Auditing **4 independent uninfected human NCBI GRCh38.p13 GEO perturbation cohorts (`9` matched contrasts)** tests causal sufficiency across the 10 IFN-free bioenergetic axes without viral interferon confounding:

<details open>
<summary><strong>IFN-Free 10-Axis Causal Phenocopy Cosine Matrix (<code>cos_10ax</code>: 9 Virus-Free Perturbations vs. 6 Pure-Cell Pathogen Families)</strong></summary>

| Virus-Free Human Perturbation (NCBI GEO) | `RNA_Resp` | `Flu_A` | `HSV-1` | `HCMV` | `EBV` | `Bacteria` | Causal Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`GSE192760`: `GSTZ1-KO` / Succinylacetone (Heme Block)** | **`+0.62`** | **`+0.45`** | `+0.13` | `-0.53` | `-0.21` | **`+0.40`** | **Top `RNA_Resp` Causal Phenocopy** |
| **`GSE84631`: `MitoBloCK6` (TIM/Mia40 Import Block)** | **`+0.56`** | **`+0.61`** | **`+0.40`** | `-0.45` | `-0.44` | **`+0.62`** | **Broadest Lytic Causal Phenocopy** |
| **`GSE161733`: `ddC` (POLG mtDNA Depletion)** | **`+0.48`** | `+0.26` | `+0.16` | `-0.10` | `-0.46` | `+0.30` | Secondary Positive Phenocopy |
| `GSE161733`: `siCAD + ddC` Double Hit | `+0.38` | `+0.12` | `-0.07` | `-0.46` | `-0.31` | `+0.08` | Attenuated Secondary Phenocopy |
| `GSE84631`: Doxycycline (Mitoribosome, `1v2`) | `+0.07` | `-0.02` | `-0.58` | `-0.29` | `+0.48` | `-0.24` | Null / `ATF4` ISR-Dominated |
| `GSE84631`: Actinonin (mtRNA QC) | `+0.03` | `+0.01` | `-0.47` | `-0.18` | `+0.39` | `-0.19` | Null / `ATF4` ISR-Dominated |
| `GSE84631`: `FCCP` (Protonophore Uncoupler) | `-0.30` | `-0.33` | `-0.63` | `+0.15` | `+0.60` | `-0.51` | Falsified as Lytic Mimic |
| **`GSE161733`: `siCAD` (Pyrimidine KD Only)** | **`-0.59`** | **`-0.63`** | **`-0.66`** | `-0.31` | `+0.42` | **`-0.59`** | **Cleanly Falsified** |
| **`GSE213976`: `IMT1` (`POLRMT` Block Only, `3v1`)** | **`-0.65`** | **`-0.73`** | **`-0.90`** | `-0.19` | **`+0.83`** | **`-0.76`** | **Cleanly Falsified (Compensatory Biogenesis)** |

</details>

![Track H19 — Virus-Free Causal Perturbation and Phenocopy Validation](results_human_mito_atlas/figures/fig_H22_causal_perturbation_phenocopy.png)

---

## Master Anti-Overclaim & Causal Firewall Ledger (Part II)

Every primary finding of Part II is sealed alongside every explicitly falsified, confounded, or power-bounded control:

| Track / Audit Claim | Verdict | Exact Quantitative Basis & Explicit Boundary Condition |
| :--- | :---: | :--- |
| **H0.** Algebraic & Zero-RNG Gate | **PASS** | `218/218` self-tests passed (`76` new Part II checks); AST zero-RNG; Kirchhoff $\sum D = 0$ (`< 1e-14`). |
| **H14.** Warburg Switch & Blood `chrM` | **PASS / CONFOUNDED** | Relative `Warburg - OXPHOS` positive `7/7` ($p = 0.0156$). *Firewall:* Absolute Warburg/PPP/DMV are **suppressed vs. mock**; blood `chrM-13` collapse is heavily **confounded** by neutrophil shift `M9` ($\rho_S = -0.800, p = 3.1\times 10^{-3}$). |
| **H15.** 12-Stage Bottleneck Forensics | **PASS / NULL** | Pure-cell viral chokepoint is `13:0` down at Mitoribosome (`-0.393`), TOM/TIM (`-0.331`), and NucOX (`-0.494`). *Firewall:* Inside-`chrM` `ND6-H12` ($p = 0.388$) and `PolyA6-Comp7` ($p = 0.774$) are **null**. |
| **H16.** 6-Way Pan-Pathogen Modes | **PASS / SCOPED** | Tri-modal split confirmed: Lytic vs. Persistent Herpes Gap $q_{\text{BH}} = 0.0336$; Bacterial `ACOD1` `+7.221` vs. `0.000` ($q_{\text{BH}} = 0.0395$). *Firewall:* `HSV-1` vs. `HCMV/EBV` ($r_{\text{rb}} = \pm 1.0, p = 0.0571, q_{\text{BH}} = 0.143$) power-bounded by $n = 3$ vs. $4$. |
| **H17.** 16-Organelle & Codon-Filter | **PASS / FALSIFIED** | `Mitoribosome+TOM/TIM` (`+0.972`), `Nucleus Pol II` (`+0.932`), `26S UPS` (`+0.798`) tightly coupled to OXPHOS. *Firewall:* Host **Organelle Codon-Filter Theory falsified** ($p = 0.216$–$0.850$); baseline filter drops `ACOD1`. |
| **H18.** Power-Switch, Torus & Autonomy | **PASS / FALSIFIED** | 8-enzyme Heme loop ($\rho = +0.96$, `UROD` #1 `+0.966`); inducible-safe `ACOD1` rank #3 ($p = 6.67\times 10^{-3}$); 4-axis autonomy bifurcation ($p = 4.0\times 10^{-4}$). *Firewall:* **PARP-only NAD⁺ shutdown falsified** by Ruxolitinib (`PARP -2.62` vs. Heme `+0.18`); `RNF5` is zero-baseline in `Series16`. |
| **H19.** Virus-Free Causal Phenocopy | **PASS / FALSIFIED** | Heme block (Succinylacetone `+0.62`) & Import block (`MitoBloCK6` `+0.56`–`+0.62`) causally phenocopy lytic infection. *Firewall:* Acute **`POLRMT` block (`IMT1` `-0.65` to `-0.90`)** and **`siCAD` (`-0.59`)** are **falsified** as standalone lytic mimics; `IMT1` (`3v1`) and Doxycycline (`1v2`) include single-replicate deposited GEO arms. |

---

## Repository Layout

```text
mito-torus-atlas-part2/
├── README.md                                                     # This document
├── LICENSE                                                       # MIT License
├── human_mitochondrial_torus_atlas_part2_manuscript.pdf          # Publication-ready Part II preprint (22 pp., v2.0.3)
├── human_mitochondrial_torus_atlas_part2_manuscript.tex          # Full LaTeX source (Overleaf & local pdflatex ready)
├── human_mito_atlas_v203.py                                      # Standalone Zero-RNG, p=0 verification engine (218/218 self-tests)
├── data_human_mito/                                              # Frozen NCBI GEO (23 cohorts), RefSeq (25 genomes) & GRCh38.p13 caches
└── results_human_mito_atlas/
    ├── HUMAN_MITO_ATLAS_REPORT.md                                # Auto-generated full Markdown audit report (Tracks H0–H19)
    ├── HUMAN_MITO_ATLAS_RUN_LOG.txt                              # Complete deterministic execution log (328.21 s)
    ├── human_mito_atlas_receipt.json                             # Cryptographic SHA-256 provenance receipt (25 artifacts)
    ├── human_mito_atlas_v1_results.json                          # Complete structured JSON results across Tracks H0–H19
    └── figures/
        ├── fig_H1_chrM_25th_chromosome_ring.png                  # Companion Part I figures (fig_H1 .. fig_H14)
        ├── ...
        ├── fig_H14_central_dogma_dna_rna_trna_closure.png
        ├── fig_H15_viral_mito_hijack_cascade.png                 # Part II Track H14 (8-module cascade + chrM-13)
        ├── fig_H16_virus_vs_bacteria_bioenergetics.png           # Part II Track H14 (Neutrophil M9 firewall + autonomy)
        ├── fig_H17_central_dogma_bottleneck_forensics.png        # Part II Track H15 (12-stage assembly line forensics)
        ├── fig_H18_pan_pathogen_showdown.png                     # Part II Track H16 (6-way pan-pathogen showdown)
        ├── fig_H19_whole_cell_16organelle_interactome.png        # Part II Track H17 (16x16 organelle interactome)
        ├── fig_H20_power_switch_and_autonomy.png                 # Part II Track H18 (Heme/Fe-S/PARP + 4-axis autonomy)
        ├── fig_H21_cellular_torus_and_antivirals.png             # Part II Track H18 (5-layer Z/5Z torus + 12 antivirals)
        └── fig_H22_causal_perturbation_phenocopy.png             # Part II Track H19 (Virus-free causal phenocopy)
```

---

## Quickstart, Independent Audit Checklist & CLI Reference

**Minimal Dependencies:** Python 3.9+, `numpy`, and `matplotlib` (optional, only for 300-DPI figures). Zero SciPy, PyTorch, TensorFlow, or scikit-learn dependencies.

```bash
# Clone the repository (includes frozen caches for offline reproduction)
git clone https://github.com/Dr-Logvinovich/mito-torus-atlas-part2.git
cd mito-torus-atlas-part2
pip install numpy matplotlib

# 1. Verify the Zero-RNG AST firewall and all 218/218 startup self-tests (~4 s)
python3 human_mito_atlas_v203.py --self-test

# 2. Reproduce ALL 20 tracks (H0–H19) + all 22 300-DPI figures completely OFFLINE (~328 s)
python3 human_mito_atlas_v203.py --all --offline

# 3. Or run live against NCBI GEO, NCBI RefSeq/FTP, ClinVar, ClinGen VCEP & NCI GDC
python3 human_mito_atlas_v203.py --all
```

### Independent 3-Step Reviewer Audit Checklist
1. **Verify Zero-RNG & Algebra:** Run `--self-test` and confirm `ALL 218/218 SELF-TESTS PASSED! (Zero-RNG AST Verified)` with script SHA-256 `7d33cb98...`.
2. **Verify Frozen Offline Reproduction:** Run `--all --offline` to regenerate every JSON table, Markdown report, and 300-DPI figure strictly from `data_human_mito/` without network calls.
3. **Verify Cryptographic Integrity:** Run the one-line Python SHA-256 verifier below to confirm all 25 archived artifacts match `human_mito_atlas_receipt.json`.

### Additional CLI Options

| Flag | Purpose |
| :--- | :--- |
| `--self-test` | Runs Track H0 only (AST Zero-RNG guard + 218/218 mandatory startup tests). |
| `--preflight` | Tests live NCBI E-utilities / GEO / RefSeq connectivity before a fresh online harvest. |
| `--discover-ncbi` | Refreshes and freezes `human_mito_manifest.json` from live NCBI endpoints. |
| `--all --offline` | Executes all 20 tracks (`H0–H19`) strictly from archived local caches (`data_human_mito/`). |
| `--all` | Full live + cached end-to-end execution across all 20 tracks (`328.21 s`). |

---

## Cryptographic Provenance (All 25 SHA-256 Digests)

Sealed by `human_mito_atlas_v203.py` on **UTC `2026-12-12T00:03:43Z`** (`218/218` self-tests passed, runtime `328.21 s`, `zero_rng = true`, `zero_nmf = true`, `free_parameters = 0`).

### Part II Core Artifacts (11 Sealed Digests)

| Artifact Filename | SHA-256 Digest (Exact Full Hash) |
| :--- | :--- |
| `human_mito_atlas_v203.py` | `7d33cb9871800a3fd8a9562e6ca1a0bd7538797b32710dd652f5b4dea6d3db9b` |
| `results_human_mito_atlas/human_mito_atlas_v1_results.json` | `cd133ebcbeabfd30af94a3e673477b6c4863f42a8469c076f2ee6a8d1d8b1179` |
| `results_human_mito_atlas/HUMAN_MITO_ATLAS_REPORT.md` | `fe2cac4dfb88f76dbd7bc66e7230f7c1c354eae80047933aa1d222d77c3db9f3` |
| `results_human_mito_atlas/figures/fig_H15_viral_mito_hijack_cascade.png` | `f7da4ff49559cf9449f6dfa5313086198a987911b208693bb15901cce8113100` |
| `results_human_mito_atlas/figures/fig_H16_virus_vs_bacteria_bioenergetics.png` | `5b875fb68f8d108ee62629755e60cb804d0c84b4a90e7bd419df621c3e1c5007` |
| `results_human_mito_atlas/figures/fig_H17_central_dogma_bottleneck_forensics.png` | `b8a3e64443d983c6deb227c80594dfd5e51786b50fef0fc974b687d6b7e39046` |
| `results_human_mito_atlas/figures/fig_H18_pan_pathogen_showdown.png` | `9f140f138a499bba4afdfe9f0c3f2db9dd1a2651cbba86b57782ea53c0dc5cc8` |
| `results_human_mito_atlas/figures/fig_H19_whole_cell_16organelle_interactome.png` | `1c660ac084502c25376382827c561e2d2a312abbad3858c919e3c1376f2e6a81` |
| `results_human_mito_atlas/figures/fig_H20_power_switch_and_autonomy.png` | `c3cde429b23b866a35822c7b8d5b18c6a5f2f30440103d4d7129e33f21c02f7f` |
| `results_human_mito_atlas/figures/fig_H21_cellular_torus_and_antivirals.png` | `72988af359060bd31d1f276c575e8ad3e54a0492749254c7db6eb89b822b1e26` |
| `results_human_mito_atlas/figures/fig_H22_causal_perturbation_phenocopy.png` | `84955ed949b34d62c6aab92c3b33f094a430d5720fdbdcb98d8fbb02f9261cb8` |

<details>
<summary><strong>Companion Part I Figures Also Sealed in <code>human_mito_atlas_receipt.json</code> (14 Digests, <code>fig_H1–fig_H14</code>)</strong></summary>

| Artifact Filename | SHA-256 Digest (Exact Full Hash) |
| :--- | :--- |
| `results_human_mito_atlas/figures/fig_H1_chrM_25th_chromosome_ring.png` | `caf52d189f3ee2902f4b2e451c3551c9fe4c8b987b5b7298ff0eab647dad8177` |
| `results_human_mito_atlas/figures/fig_H2_global_haplogroup_atlas.png` | `ad7e484201ad9849c3683f23506b6716bcad3b6f64b2d7616f66d81fba57b55f` |
| `results_human_mito_atlas/figures/fig_H3_paleo_430kyr_chronology.png` | `de0b9d3de29781f6643900ec21dface531492f7d3d3256927b573154b2e103f5` |
| `results_human_mito_atlas/figures/fig_H4_numt_nuclear_fossils.png` | `141408826d7552585621787c048cb19e5fad07734175ddcea88083a07457dfad` |
| `results_human_mito_atlas/figures/fig_H5_clinvar_3bit_v4_and_nnls.png` | `c608e170e982bd80b668ce464dd61e89d917341af05e0cd1579067562e1b5a3e` |
| `results_human_mito_atlas/figures/fig_H6_taled_ddcbe_editing_safety_map.png` | `8917004b62b401e2cfedc8370acc7f7209a3dd9828d8e85a3e702c9c47f8108f` |
| `results_human_mito_atlas/figures/fig_H7_onco_mito_gatekeeper_audit.png` | `238c11f6bc39f1336334a65e61a025a3d8282035019ffc29d1c047f542a4107d` |
| `results_human_mito_atlas/figures/fig_H8_vus_triage_and_roc.png` | `ae78e4632904de82237d57f068686c835095e862d0e08cb73bb1511e6a3eec28` |
| `results_human_mito_atlas/figures/fig_H9_blast_blind_cryptic_mdps.png` | `bf0b6dcee9996342e27da8676f40ec9f86bba54c9bd66d8a42e683f2a3118639` |
| `results_human_mito_atlas/figures/fig_H10_viral_mito_shutdown_wetlab.png` | `011c6956c212bb9f695c40e2c5a6c10ba9a84bc58c0e7ee8277e5dc3c23fc6ed` |
| `results_human_mito_atlas/figures/fig_H11_dual_strand_mito_dna_feeder.png` | `098bc349169166e60e7b13c44e681312b30321b72e9977f98869ede0851d8ee5` |
| `results_human_mito_atlas/figures/fig_H12_thermal_stability_and_uncoupling.png` | `fc5ce4deb4cdffd9ae300062a43168461886b7aa6dd3c1e8f00f3bf607cae1fb` |
| `results_human_mito_atlas/figures/fig_H13_antipyretic_drug_mito_audit.png` | `da5f15471c97ec781494217e1566e0d7d980761b9ba91e2d690cf542d8fda8f4` |
| `results_human_mito_atlas/figures/fig_H14_central_dogma_dna_rna_trna_closure.png` | `f607533de4dcebbe5f6eea041897e81160ad934475d0b2baec2cd5dca298d7b5` |

</details>

Verify all 25 digests locally in one command (Python 3.9+ compatible):

```bash
python3 -c '
import hashlib, json, pathlib
rc = json.loads(pathlib.Path("results_human_mito_atlas/human_mito_atlas_receipt.json").read_text())
digests = rc["sha256"]
for fn, expected in digests.items():
    p = next(x for x in [pathlib.Path(fn), pathlib.Path("results_human_mito_atlas")/fn, pathlib.Path("results_human_mito_atlas/figures")/fn] if x.exists())
    got = hashlib.sha256(p.read_bytes()).hexdigest()
    assert got == expected, f"MISMATCH {fn}: {got} != {expected}"
n = len(digests)
print(f"ALL {n}/{n} SHA-256 DIGESTS VERIFIED OK")
'
```

---

## Related Repositories in the Klein V4 Ecosystem

* **[`Dr-Logvinovich/mito-torus-atlas`](https://github.com/Dr-Logvinovich/mito-torus-atlas)** — **Part I (`v1.7.2`, Tracks `H0–H13`):** Zero-parameter algebraic, evolutionary, clinical, TALED/DdCBE base-editing, onco-viral, pharmacological, and central dogma audit of the 25th human chromosome (`chrM`).
* **[`Dr-Logvinovich/keto-amino-codon-diode`](https://github.com/Dr-Logvinovich/keto-amino-codon-diode)** — The keto–amino structural diode of the genetic code across 173 human DNA-repair knockouts, 5,234 hereditary diseases in ClinVar, and chiral base-editing safety.
* **[`Dr-Logvinovich/longevity-codon-torus`](https://github.com/Dr-Logvinovich/longevity-codon-torus)** — Alignment-free $64\times 64$ dicodon Klein $V_4$ torus syntax, convergent endothermy, and the Atlas-100 metazoan longevity benchmark.

---

## Data Sources, License & Citation

All primary wet-lab and genomic datasets are publicly archived:
* **19 Human Infection RNA-Seq Cohorts (NCBI GEO, GRCh38.p13 Entrez/Ensembl):** `GSE147507`, `GSE157103`, `GSE152418`, `GSE171110`, `GSE152641`, `GSE156063`, `GSE161731`, `GSE149273`, `GSE152075`, `GSE81046`, `GSE154918`, `GSE185263`, `GSE107991`, `GSE89008`, `GSE124118`, `GSE100576`, `GSE120890`, `GSE99454`, `GSE125974`.
* **4 Virus-Free Human Perturbation Cohorts (NCBI GEO, GRCh38.p13):** `GSE192760` (`GSTZ1-KO`/succinylacetone heme blockade), `GSE213976` (`IMT1` `POLRMT` blockade), `GSE84631` (HeLa 4-drug mitochondrial stress panel: Doxycycline, Actinonin, `MitoBloCK6`, `FCCP`), `GSE161733` (`siCAD`, `ddC`, `siCAD+ddC`).
* **25 Complete Reference Genomes & Official Gene Annotations (NCBI RefSeq/FTP):** 15 canonical human viruses (including HSV-1/2, VZV, HCMV, EBV, KSHV, 8-segment Influenza A & B, SARS-CoV-2, HIV-1, HTLV-1, HPV-16/18, HBV, HCV), *Acanthamoeba polyphaga mimivirus*, 3 endosymbiont mtDNA rings, 6 autonomous/intracellular bacterial genomes, and official GRCh38.p13 `Homo_sapiens.gene_info` (`194,157` genes).

**License:** Released under the [MIT License](LICENSE).

### BibTeX Citation

```bibtex
@misc{LogvinovichPerez2026_MitoTorusAtlasPart2,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {The Human Mitochondrial Torus Atlas --- Part II: Pan-Pathogen Bioenergetics, Whole-Cell 16-Organelle Interactome, 5-Layer Cellular Torus Descent, Virocell Autonomy, and Virus-Free Causal Validation},
  year         = {2026},
  month        = dec,
  version      = {2.0.3},
  publisher    = {GitHub / Zenodo},
  url          = {https://github.com/Dr-Logvinovich/mito-torus-atlas-part2}
}
```
