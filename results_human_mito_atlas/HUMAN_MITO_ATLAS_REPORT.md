# HUMAN MITOCHONDRIAL TORUS ATLAS v2.0.4 — THE 25TH CHROMOSOME (`chrM`)

- **UTC Timestamp:** `2026-12-12T12:12:55Z`
- **Zero-RNG AST Firewall:** `PASSED` (`script_sha256 = abb3d4fbd4a320cf06037f3f...`)
- **Track H0 Startup Self-Tests:** `224/224 PASSED`

## Track H1 — `chrM` (NC_012920.1, 16,569 bp) vs Nuclear T2T-CHM13v2.0 (24 Chromosomes)
| Invariant | Human `chrM` (Circular Ring) | Nuclear T2T-24 Euchromatin | Physical Regime Difference |
|---|---:|---:|---|
| GC % | `44.36%` | `40.9%` | Higher GC in compact coding ring |
| CpG O/E | `0.641` | `0.240` | 2.67x higher CpG (no nuclear DNMT1 SBS1 decay) |
| PR2-ok (raw / unb) | `53.8%` / `76.7%` | `99.95%` | Asynchronous H/L replication shatters PR2 |
| 3600-D Non-Envelope Share | `14.2%` | `33.4%` | Dense 3-bp coding syntax |
| WW 10-bp Nucleosome SNR | `1.48` (3-bp beat `+0.010`) | High (10.3 nt, 175° antiphase) | TFAM nucleoids lack histone 10.3-bp wrap |

## Track H2 — Global Human Haplogroup Atlas (`n = 74` Complete Genomes, `555` Unique Neutral SNPs)
| Macro | Supergroup | Climate | n | Med SNPs vs rCRS | Med BM2 Dist (ppm) | Med W-- Dist (ppm) | Med GC-Skew | Med CpG O/E |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **L0** | Africa_Root | Tropical | 4 | 90 | 27950.9 | 28870.4 | -0.409 | 0.641 |
| **L1** | Africa_Root | Tropical | 3 | 78 | 23123.2 | 22982.9 | -0.409 | 0.644 |
| **L2** | Africa_Root | Tropical | 4 | 58 | 18177.4 | 17938.3 | -0.409 | 0.644 |
| **L3** | Africa_Root | Tropical | 4 | 32 | 10722.7 | 10924.3 | -0.408 | 0.642 |
| **H** | Eurasia_West | Temperate | 2 | 13 | 4359.2 | 4150.7 | -0.409 | 0.641 |
| **HV** | Eurasia_West | Temperate | 4 | 13 | 4555.1 | 4702.4 | -0.409 | 0.642 |
| **J** | Eurasia_West | Temperate | 4 | 26 | 9584.1 | 9830.4 | -0.409 | 0.640 |
| **T** | Eurasia_West | Temperate | 4 | 33 | 11267.3 | 11600.0 | -0.409 | 0.641 |
| **U** | Eurasia_West | Temperate | 4 | 26 | 9275.5 | 9093.1 | -0.408 | 0.643 |
| **K** | Eurasia_West | Temperate | 3 | 31 | 9729.2 | 10644.0 | -0.408 | 0.640 |
| **I** | Eurasia_West | Temperate | 4 | 38 | 13634.0 | 13486.7 | -0.410 | 0.645 |
| **N** | Eurasia_West | Temperate | 4 | 40 | 13104.6 | 13410.5 | -0.409 | 0.643 |
| **M** | Asia_Pacific | Subtrop | 2 | 36 | 11679.0 | 11278.2 | -0.409 | 0.636 |
| **B** | Asia_Pacific | Subtrop | 3 | 31 | 10178.8 | 10822.6 | -0.409 | 0.642 |
| **F** | Asia_Pacific | Subtrop | 4 | 30 | 11270.0 | 11720.1 | -0.410 | 0.641 |
| **R** | Asia_Pacific | Subtrop | 4 | 25 | 8585.5 | 8297.6 | -0.409 | 0.643 |
| **A** | Arctic_Americas | Arctic | 4 | 35 | 12156.6 | 12202.0 | -0.408 | 0.643 |
| **C** | Arctic_Americas | Arctic | 4 | 40 | 14790.3 | 14324.8 | -0.409 | 0.636 |
| **D** | Arctic_Americas | Arctic | 2 | 36 | 11769.6 | 11489.6 | -0.409 | 0.638 |
| **G** | Arctic_Americas | Arctic | 4 | 39 | 12380.4 | 12649.4 | -0.409 | 0.637 |
| **Z** | Arctic_Americas | Arctic | 3 | 40 | 12638.0 | 12753.4 | -0.409 | 0.637 |

- **Sequence Deduplication:** `74` unique genomes (`8` exact duplicate accessions removed); Deep Branches: `{'L_Africa': 15, 'M_Branch': 15, 'N_Branch': 44}`

### Anti-Overclaim Climatic & Deep-Lineage (`M vs N`) Tests (Top 12 by Exact DP p-value, BH-FDR)
| Contrast | Metric | Med A | Med B | r_rb | p | q_BH |
|---|---|---:|---:|---:|---:|---:|
| `DeepBranch_M_vs_N_OOA` | `CpG_OE` | 0.637 | 0.642 | -0.982 | `1.50e-12` | `7.22e-11` |
| `DeepBranch_M_vs_N_OOA` | `n_snps_vs_rCRS` | 40.000 | 31.000 | +0.776 | `8.09e-06` | `1.55e-04` |
| `Africa_Root_vs_Eurasia_West` | `dist_BM2_rCRS_ppm` | 21824.171 | 9908.348 | +0.766 | `9.71e-06` | `1.55e-04` |
| `Africa_Root_vs_Eurasia_West` | `n_snps_vs_rCRS` | 64.000 | 31.000 | +0.789 | `2.12e-05` | `2.54e-04` |
| `Arctic_Americas_vs_Eurasia_West` | `PR2_ok_raw_pct` | 53.416 | 53.792 | -0.700 | `3.49e-05` | `3.35e-04` |
| `Arctic_N_A_vs_EurasiaWest_N` | `chi_KM` | -0.243 | -0.243 | +0.983 | `9.78e-05` | `7.82e-04` |
| `Arctic_Americas_vs_Eurasia_West` | `n_snps_vs_rCRS` | 39.000 | 31.000 | +0.671 | `1.62e-04` | `1.11e-03` |
| `Arctic_Americas_vs_Africa_Root` | `PR2_ok_raw_pct` | 53.416 | 53.854 | -0.718 | `2.90e-04` | `1.74e-03` |
| `Arctic_Americas_vs_Eurasia_West` | `CpG_OE` | 0.638 | 0.642 | -0.619 | `3.25e-04` | `1.74e-03` |
| `DeepBranch_M_vs_N_OOA` | `dist_BM2_rCRS_ppm` | 12642.644 | 10667.436 | +0.588 | `4.81e-04` | `2.31e-03` |
| `Arctic_Americas_vs_Africa_Root` | `CpG_OE` | 0.638 | 0.642 | -0.678 | `6.88e-04` | `3.00e-03` |
| `Arctic_M_CDGZ_vs_Arctic_N_A` | `chi_KM` | -0.243 | -0.243 | -1.000 | `8.40e-04` | `3.10e-03` |

## Track H3 — 430,000-Year Paleo-mtDNA Chronology & TV-Shielded Firewall
- **All Specimens + Apes Clock:** `rho_S = +0.822` (`p = 9.42e-05`, `n = 16`)
- **Hominins (5.3k -> 430k BP) Clock:** `rho_S = +0.578` (`p = 4.90e-02`, `n = 12`)
- **Hominins TV-Shielded Clock:** `rho_S = +0.670` (`p = 1.71e-02`, `n = 12`)

| Specimen | Group | Age (BP) | Acc | BM2 Dist (ppm) | W-- Dist (ppm) | TV-Shield (ppm) | Anchor SNPs |
|---|---|---:|---|---:|---:|---:|---:|
| **Modern Human rCRS** | modern_sapiens | 0 | `NC_012920.1` | 0.0 | 0.0 | n/a | n/a |
| **Otzi Iceman (K1f)** | ancient_sapiens | 5,300 | `EU810403.1` | 10011.6 | 10599.7 | 0.0 | 30 |
| **Loschbour WHG (U5b1a)** | ancient_sapiens | 8,000 | `KC521455.1` | 7401.6 | 7397.7 | 0.0 | 24 |
| **Kostenki 14 (U2)** | ancient_sapiens | 37,000 | `FN600416.1` | 7743.0 | 6745.5 | 0.0 | 20 |
| **Tianyuan (B)** | ancient_sapiens | 40,000 | `KC417443.1` | 5914.0 | 5659.0 | 313.9 | 16 |
| **Vindija 33.16 Neand.** | neanderthal | 38,000 | `NC_011137.1` | 59524.9 | 62473.4 | 2695.3 | 197 |
| **Mezmaiskaya 1 Neand.** | neanderthal | 65,000 | `FM865411.1` | 62626.8 | 62084.4 | 2690.0 | 194 |
| **Chagyrskaya Neand.** | neanderthal | 80,000 | `MK388903.1` | 58562.1 | 60013.5 | 2565.6 | 184 |
| **Altai Neand. (Den 5)** | neanderthal | 122,000 | `KC879692.1` | 58060.9 | 60496.8 | 2149.0 | 179 |
| **Denisova 3** | denisovan | 72,000 | `NC_013993.1` | 133009.4 | 133347.8 | 7376.5 | 369 |
| **Denisova 4** | denisovan | 80,000 | `FR695060.1` | 132862.8 | 133414.9 | 7374.7 | 369 |
| **Denisova 8** | denisovan | 110,000 | `KT780370.1` | 118847.3 | 123488.8 | 8794.0 | 353 |
| **Sima de los Huesos** | sima_archaic | 430,000 | `NC_023100.1` | 113758.7 | 109476.7 | 3651.7 | 271 |
| **Chimpanzee (Pan trog.)** | great_ape | 6,000,000 | `NC_001643.1` | 373484.1 | 373802.0 | n/a | n/a |
| **Bonobo (Pan paniscus)** | great_ape | 6,000,000 | `NC_001644.1` | 375037.4 | 374007.2 | n/a | n/a |
| **Gorilla (G. gorilla)** | great_ape | 8,500,000 | `NC_001645.1` | 404373.3 | 444694.8 | n/a | n/a |
| **Orangutan (P. pygmaeus)** | great_ape | 14,000,000 | `NC_001646.1` | 555927.5 | 480917.8 | n/a | n/a |

## Track H4 — Human Nuclear Mitochondrial Fossils (`n = 23`: `16` Ancient Fixed, `7` Young Polymorphic)
| Observable (All NUMTs) | Med Fossil NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |
|---|---:|---:|---:|---:|---:|
| `CpG_OE` | 0.475 | 0.631 | -0.147 | 18:5 | `1.06e-02` |
| `abs_GC_skew` | 0.295 | 0.354 | -0.054 | 23:0 | `2.38e-07` |
| `PR2_raw_pct` | 51.351 | 51.295 | -0.470 | 16:7 | `9.31e-02` |
| `GC_pct` | 40.191 | 44.244 | -3.747 | 17:6 | `3.47e-02` |

### Ancient Fixed RefSeq NUMTs Only (`cos_BM2 < 0.80`)
| Observable | Med Ancient NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |
|---|---:|---:|---:|---:|---:|
| `CpG_OE` | 0.282 | 0.619 | -0.299 | 14:2 | `4.18e-03` |
| `abs_GC_skew` | 0.170 | 0.206 | -0.089 | 16:0 | `3.05e-05` |
| `PR2_raw_pct` | 50.876 | 51.225 | -0.726 | 13:3 | `2.13e-02` |
| `GC_pct` | 39.106 | 43.341 | -4.548 | 14:2 | `4.18e-03` |

### Nuclear Fossilization Clock (Toric Divergence `1 - cos_BM2` vs Shift)
- **`dCpG_OE`:** `rho_S = -0.865` (`p = 1.04e-07`, `n = 23`)
- **`d_abs_GC_skew`:** `rho_S = -0.954` (`p = 2.05e-12`, `n = 23`)
- **`dGC_pct`:** `rho_S = -0.688` (`p = 2.87e-04`, `n = 23`)
- **`d_PR2_raw_pp`:** `rho_S = -0.193` (`p = 3.78e-01`, `n = 23`)

## Track H5 — 3-Way Clinical Control & TALED/DdCBE Therapeutic Safety Atlas
| Cohort | n | Ti/Tv | mean dSW | mean dRY | mean dKM | Mis Grantham | NNLS G>A % | NNLS ROS G>T % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Pathogenic** | 32 | 9.67 | +0.125 | +0.031 | -0.281 | 63.0 | 26.6% | 0.0% |
| **Pathogenic_plus_LP** | 118 | 8.83 | -0.119 | +0.017 | -0.271 | 65.1 | 45.4% | 0.0% |
| **Benign** | 1001 | 17.20 | +0.184 | +0.013 | -0.027 | 58.7 | 23.0% | 0.0% |
| **H2_Neutral** | 555 | 14.42 | +0.074 | -0.007 | -0.045 | 55.7 | 13.7% | 3.1% |

- **TALED (`A>G`/`T>C`) Actionable:** `13/32` (`Clean = 2`, `RNA Bystander = 3`, `Missense Bystander = 7`, `Table-2 Lethal STOP Bystander = 1`)
- **DdCBE (`C>T`/`G>A`) Actionable:** `16/32` (`Canonical 5'-TC-3' = 0`, `Clean = 1`, `RNA Bystander = 6`, `Missense Bystander = 8`, `Table-2 Lethal STOP Bystander = 1`)
- **Non-Base-Editable Transversions:** `3/32`

- **Anti-Overclaim Ascertainment Note:** ClinVar Benign ascertainment diagnostic: ClinVar Benign CDS SNVs are 85.1% missense vs 30.6% missense in unbiased H2 global haplogroups (clinical labs disproportionately submit benign missense variants to ClinVar while filtering synonymous polymorphisms).

- **Clinical P+LP Actionability (`n = 118`):** TALED=`59` (`Clean=12`, `RNA=22`, `STOP=1`) | DdCBE=`47` (`5'-TC=12`, `Clean=7`, `RNA=22`, `STOP=1`) | Tv=`12`

### ClinVar Pathogenic + Likely Pathogenic Stratification by Mitochondrial Syndrome
| Syndrome | n | Ti/Tv | mean dSW | mean dKM | Mis Grantham | mean dKD |
|---|---:|---:|---:|---:|---:|---:|
| **LHON** | 2 | 2.00 | -1.000 | -1.000 | n/a | n/a |
| **MELAS** | 2 | 2.00 | +0.000 | -1.000 | n/a | n/a |
| **Leigh_NARP** | 2 | 2.00 | +0.000 | -1.000 | 62.1 | -1.80 |
| **MERRF** | 1 | 1.00 | -1.000 | -1.000 | n/a | n/a |
| **Hearing_Loss** | 2 | 2.00 | +0.000 | +1.000 | n/a | n/a |
| **Myopathy_Cardio** | 3 | 3.00 | -1.000 | +0.333 | n/a | n/a |
| **Mito_OXPHOS_Other** | 98 | 9.89 | -0.061 | -0.255 | 64.2 | -1.32 |
| **Other** | 8 | 1.67 | -0.250 | -0.375 | 83.6 | -1.95 |

## Track H6 — Onco-Mitochondrial Gatekeeper Disruption Audit (`n = 212` Unique Live Cancer Somatic SNVs)
- **Live Sources:** `{'NCBI_Tumor_Genomes_Private': 147, 'ClinVar_Neoplasm': 83, 'Tumor_Rings_Audited': 40}` | **Overlap with ClinVar Pathogenic:** `5` | **Table 2 Stop-Gained in Cancer:** `3` (`1.92%` of CDS SNVs)
- **Cancer NNLS Attribution:** `G>A = 18.3%`, `T>C = 22.3%`, `C>T = 25.2%`, `A>G = 34.2%`, **`ROS G>T = 0.0%`**

| OXPHOS Complex / Locus | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dKD | Mis Grantham |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Complex_I** | 66 | 66 | 2 | 3.03% | 27.0% | -0.091 | -0.28 | 73.6 |
| **Complex_III** | 62 | 62 | 0 | 0.00% | 35.5% | +0.065 | +0.04 | 58.8 |
| **Complex_IV** | 20 | 20 | 1 | 5.00% | 21.1% | -0.100 | -2.18 | 61.7 |
| **Complex_V** | 8 | 8 | 0 | 0.00% | 37.5% | -0.125 | -6.23 | 93.5 |
| **tRNA** | 16 | 0 | 0 | 0.00% | 0.0% | -0.188 | n/a | n/a |
| **rRNA** | 14 | 0 | 0 | 0.00% | 0.0% | +0.143 | n/a | n/a |
| **Dloop_IG** | 26 | 0 | 0 | 0.00% | 0.0% | +0.462 | n/a | n/a |

### Anti-Overclaim Onco-Mitochondrial Contrasts (BH-FDR)
| Contrast | Metric | Mean A | Mean B | r_rb | p | q_BH |
|---|---|---:|---:|---:|---:|---:|
| `Cancer_vs_Benign` | `Mis_vs_Syn_Fisher` | 30.263 | 85.075 | Fisher | `1.90e-40` | `3.23e-39` |
| `Cancer_vs_Pathogenic` | `Mis_vs_Syn_Fisher` | 30.263 | 94.444 | Fisher | `1.28e-07` | `1.09e-06` |
| `Cancer_vs_Benign` | `StopGained_CDS_Fisher` | 1.923 | 0.000 | Fisher | `5.19e-03` | `2.94e-02` |
| `Cancer_vs_H2_Neutral` | `StopGained_CDS_Fisher` | 1.923 | 0.000 | Fisher | `2.98e-02` | `1.27e-01` |
| `Cancer_vs_H2_Neutral` | `Grantham_mis` | 66.775 | 55.749 | +0.180 | `7.62e-02` | `2.44e-01` |
| `Cancer_vs_Pathogenic` | `dKM_ori` | 0.028 | -0.281 | +0.164 | `9.31e-02` | `2.44e-01` |
| `Cancer_vs_Benign` | `Grantham_mis` | 66.775 | 58.747 | +0.144 | `1.00e-01` | `2.44e-01` |
| `Cancer_vs_Benign` | `dKD_mis` | -0.680 | 0.004 | -0.111 | `2.07e-01` | `4.39e-01` |
| `Cancer_vs_Pathogenic` | `dKD_mis` | -0.680 | -1.712 | +0.197 | `2.32e-01` | `4.39e-01` |
| `Cancer_vs_H2_Neutral` | `dKD_mis` | -0.680 | -0.025 | -0.096 | `3.49e-01` | `5.26e-01` |

### Layer 2: Live NCI GDC Nuclear Mitochondrial Shield Gatekeepers (`n = 1659` Paired Somatic SNVs across 18 Genes)
- **Nuclear Shield Summary:** `Ti/Tv = 1.68`, `Missense = 74.5%`, `Stop-Gained = 70/1509 (4.64%)`, `mean dKM_ori = +0.002`
| Shield Module | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dSW |
|---|---:|---:|---:|---:|---:|---:|---:|
| **TCA_Oncometabolite** | 253 | 238 | 8 | 3.36% | 77.4% | -0.051 | -0.395 |
| **Complex_II_ETC** | 273 | 239 | 8 | 3.35% | 78.8% | +0.022 | -0.542 |
| **mtDNA_Maintenance** | 207 | 184 | 9 | 4.89% | 77.7% | +0.014 | -0.623 |
| **MOMP_Apoptosis** | 214 | 194 | 14 | 7.22% | 71.1% | +0.019 | -0.570 |
| **Antiviral_MAVS_cGAS** | 712 | 654 | 31 | 4.74% | 71.9% | +0.006 | -0.527 |

## Track H7 — Zero-Parameter (`p = 0`) Clinical Pathogenicity Validation & Live ClinVar VUS Triage (`n = 1234` Disjoint VUS)
| Benchmark | TPI_p0 (Combined) | Bio (T2+tRNA) | Evo 14Myr | V4 Diode | Pop Absence | Toric 3600D |
|---|---:|---:|---:|---:|---:|---:|
| **Pathogenic_vs_Benign** | **0.760** (`p=5.4e-07`) | 0.582 | 0.723 | 0.656 | 0.585 | 0.508 |
| **Pathogenic_vs_H2_Neutral** | **0.977** (`p=1.0e-19`) | 0.751 | 0.832 | 0.676 | 1.000 | 0.542 |
| **Holdout_LikelyPath_vs_LikelyBenign** | **0.820** (`p=8.3e-22`) | 0.785 | 0.721 | 0.668 | 0.539 | 0.535 |
| **WetLab_ClinGen_VCEP_Path_vs_Benign** | **0.821** (`p=4.1e-06`) | 0.726 | 0.824 | 0.595 | 0.714 | 0.557 |
| **WetLab_ClinGen_VCEP_Path_vs_H2_Neutral** | **0.975** (`p=9.0e-50`) | 0.828 | 0.853 | 0.616 | 1.000 | 0.537 |

- **Exact Nussinov tRNA Stem-Breaking Test:** Pathogenic `1/8 (12.5%)` vs Benign `68/228 (29.8%)` (`Fisher p = 4.43e-01`)
- **ClinVar VUS Triage:** `665` High-Risk (`TPI_p0 >= 0.75`, `Pop=0`), `23` Hidden Stop/Start-Loss, `23` Overlapping Cancer Somatic, `115` Cleanly Base-Editable (`TALED`/`DdCBE`)
- **Dual-Branch Table 1 (Nuclear) vs Table 2 (Mito) Stop-Trap Audit:** VUS/Benign Stops invisible to Table 1 = **`17/21` (`81.0%`: `13` `AGA/AGG` + `4` `TGA->TAA`)** vs Pathogenic Stops = `0/1` (`0.0%`, `Fisher p = 2.27e-01`)

### Top-15 Highest-Risk ClinVar VUS with Base-Editing Safety Classifications
| Pos | Sub | Gene | Consequence | TPI_p0 | Evo | dKM | dKD | Cancer? | Editor & Safety |
|---:|---|---|---|---:|---:|---:|---:|---|---|
| 6264 | `G>A` | **COX1** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | YES | `TALED` (Missense_Bystander) |
| 3249 | `G>A` | **TRNL1** | non_coding | **1.000** | 1.00 | -1.0 | n/a | YES | `TALED` (RNA_Bystander) |
| 4974 | `G>A` | **ND2** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Clean_Safe_Window) |
| 8782 | `G>A` | **ATP6** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Clean_Safe_Window) |
| 9379 | `G>A` | **COX3** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Clean_Safe_Window) |
| 15170 | `G>A` | **CYTB** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Clean_Safe_Window) |
| 9984 | `G>A` | **COX3** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Clean_Safe_Window) |
| 8529 | `G>A` | **ATP8** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Lethal_Stop_Bystander) |
| 9049 | `G>A` | **ATP6** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Missense_Bystander) |
| 8570 | `T>C` | **ATP8** | stop_loss | **1.000** | 1.00 | -1.0 | n/a | no | `DdCBE` (Missense_Bystander) |
| 15059 | `G>A` | **CYTB** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Missense_Bystander) |
| 9205 | `T>C` | **ATP6** | stop_loss | **1.000** | 1.00 | -1.0 | n/a | no | `DdCBE` (Missense_Bystander) |
| 15882 | `G>A` | **CYTB** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Lethal_Stop_Bystander) |
| 4788 | `G>A` | **ND2** | stop_gained | **1.000** | 1.00 | -1.0 | n/a | no | `TALED` (Lethal_Stop_Bystander) |
| 14748 | `T>C` | **CYTB** | start_loss | **1.000** | 1.00 | -1.0 | n/a | no | `DdCBE` (Missense_Bystander) |

## Track H8 — BLAST-Blind Horizon, Non-Canonical Mitochondrial-Derived Peptides (MDPs) & 1.5-Gyr Endosymbiont Bridge
### Known Anti-Apoptotic / Tumor-Modulating MDPs (`12S/16S rRNA`)
| MDP | Host | Role | Coords | aa | Evo Cons | chi_KM | Cancer Hits (/100bp) |
|---|---|---|---|---:|---:|---:|---:|
| **MOTS-c** | RNR1 (12S) | AMPK metabolic / nuclear-translocating | `1343..1393(+)` | 16 | 0.980 | -0.098 | 0 (0.0) |
| **SHLP2** | RNR2 (16S) | Cytoprotective / metabolic | `2088..2168(-)` | 26 | 0.984 | +0.160 | 1 (1.2) |
| **Humanin** | RNR2 (16S) | Anti-apoptotic BAX-binding peptide | `2633..2707(+)` | 24 | 0.988 | +0.040 | 1 (1.3) |
| **SHLP6** | RNR2 (16S) | Pro-apoptotic / tumor-suppressing | `2990..3052(+)` | 20 | 0.994 | +0.111 | 0 (0.0) |
| **SHMOOSE** | ND5_alt | Neuroprotective / bioenergetic | `12339..12512(+)` | 58 | 0.904 | -0.368 | 1 (0.6) |

### 1.5-Billion-Year Alignment-Free Endosymbiont Bridge vs Nuclear T2T-24
| Genome | Length | GC % | CpG O/E | PR2 unb % | WW 10bp SNR | BM2 cos vs chrM |
|---|---:|---:|---:|---:|---:|---:|
| **Human chrM (NC_012920.1)** | 16,569 | 44.4% | 0.641 | 76.7% | 1.48 | 1.000 |
| **Reclinomonas americana mtDNA** | 69,034 | 26.1% | 0.771 | 98.7% | 2.41 | -0.049 |
| **S. cerevisiae mtDNA** | 85,779 | 17.1% | 1.606 | 99.6% | 1.59 | 0.088 |
| **Rickettsia prowazekii (100kb)** | 100,000 | 28.4% | 0.727 | 96.0% | 1.82 | -0.014 |

## Track H9 — Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown (`GSE147507` + 10 Human Viruses)
### Part A: Wet-Lab Human RNA-Seq (`NCBI GEO GSE147507 (Blanco-Melo et al., Cell 2020, PMID 32416070)`, `78` samples, `21,797` genes)
| Wet-Lab Contrast | Nuc OXPHOS Core (Down:Up, p) | Nuc Complex I | Nuc TCA/ETC2 | POLG/TFAM | BAX/BAK1 | MAVS/cGAS | Warburg Glyc | APOBEC3A/B | IFN Resp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Calu3_SARS2** | **-0.64** (22:1, `p=5.7e-06`) | -0.68 | -0.62 | -0.08 | -0.49 | +0.02 | -0.12 | +0.21 | +3.41 |
| **A549ACE2_SARS2** | **-0.83** (22:1, `p=5.7e-06`) | -1.08 | -0.90 | +0.03 | -0.23 | -0.50 | +0.51 | +0.21 | +4.79 |
| **NHBE_SARS2** | **+0.06** (9:14, `p=4.0e-01`) | +0.08 | -0.06 | -0.05 | +0.05 | -0.02 | +0.14 | +0.10 | +1.10 |
| **COVID19_Lung** | **-1.73** (22:1, `p=5.7e-06`) | -1.78 | -1.69 | -2.15 | -0.19 | -2.57 | -0.48 | +1.15 | +5.30 |
| **A549_IAV** | **-0.04** (13:10, `p=6.8e-01`) | -0.13 | +0.05 | -0.21 | -1.03 | -0.70 | +0.10 | +0.08 | -0.43 |
| **A549_RSV** | **-0.54** (19:4, `p=2.6e-03`) | -0.75 | -0.23 | +0.28 | +0.44 | +0.21 | +1.12 | -0.31 | +5.14 |
| **A549_HPIV3** | **-0.43** (17:6, `p=3.5e-02`) | -0.97 | -0.12 | +0.35 | -0.15 | -0.24 | +0.31 | +0.16 | +6.16 |

### Part B: Live 10-Virus RefSeq GenBank Audit (`n = 10` Canonical Mitochondria-Hijacking Viruses)
| Virus | Class | Acc | Len | GC % | CpG O/E | PR2 raw % | chi_KM | Hijacker CDS (KD / chi_KM) | Mechanism |
|---|---|---|---:|---:|---:|---:|---:|---|---|
| **SARS-CoV-2** | RNA_Resp | `NC_045512.2` | 29,903 | 38.0% | 0.408 | 62.6% | +0.034 | ORF3a,M (`+0.35` / `+0.04`) | ORF9b->TOM70/MAVS shutdown; OXPHOS suppression |
| **EBV (HHV-4)** | DNA_Onco | `NC_007605.1` | 171,823 | 59.5% | 0.614 | 81.1% | +0.010 | BHRF1,BALF1 (`+0.03` / `+0.06`) | BHRF1 (vBcl-2) directly blocks BAX/BAK MOMP |
| **KSHV (HHV-8)** | DNA_Onco | `NC_009333.1` | 137,969 | 53.8% | 0.816 | 77.7% | -0.025 | K7,ORF16 (`+0.26` / `+0.07`) | ORF16 (vBcl-2) & K7 block mitochondrial apoptosis |
| **HCMV (HHV-5)** | DNA_Herpes | `NC_006273.2` | 235,646 | 57.5% | 1.193 | 87.7% | +0.001 | UL37,UL47 (`-0.23` / `-0.01`) | UL37x1 (vMIA) binds & neutralizes BAX on OMM |
| **HBV** | DNA_Onco | `NC_003977.2` | 3,182 | 48.5% | 0.535 | 50.7% | +0.006 | X (`+0.09` / `+0.02`) | HBx binds VDAC3/MAVS; induces mitophagy & HCC |
| **HCV** | RNA_Onco | `NC_004102.1` | 9,646 | 58.2% | 0.731 | 49.1% | +0.009 | n/a | NS3/4A protease cleaves MAVS off mitochondria |
| **HPV-16** | DNA_Onco | `NC_001526.4` | 7,906 | 36.5% | 0.425 | 59.1% | -0.006 | E2,E6 (`-0.55` / `-0.07`) | E6/E7 block p53/BAX & remodel cristae; APOBEC3+ |
| **HPV-18** | DNA_Onco | `NC_001357.1` | 7,857 | 40.4% | 0.525 | 60.2% | +0.017 | E6,E7 (`-0.59` / `-0.10`) | E6/E7 block p53/BAX & remodel mitochondrial ROS |
| **HIV-1** | Retro | `NC_001802.1` | 9,181 | 42.1% | 0.206 | 52.6% | -0.070 | vpr,tat (`-0.95` / `-0.08`) | Vpr binds ANT/VDAC permeability transition pore |
| **HTLV-1** | Retro_Onco | `NC_001436.1` | 8,507 | 53.5% | 0.580 | 54.0% | -0.167 | rex,tax (`-0.12` / `-0.18`) | p13II/Tax localize to IMM, altering delta-Psi & ROS |

## Track H10 — Dual-Strand Complementarity Architecture & Mito-to-Nucleus DNA Fueling Circuit
- **37/37 Zero-Exception Strand Bipartition:** `(+)` L-strand = **`28/28`** Amino (`chi_KM < 0`) vs `(-)` H-strand = **`9/9`** Keto (`chi_KM > 0`), Exact 2-sided Fisher **`p = 8.04e-09`**!
- **Perez (2017) Modular-Wrap & Control Firewall (`p = 0`):** Multi-turn circular identity $S_{qL+r}(x) = q N_{A+C} + S_r(x)$ verified with `max_err = 0` (`17711/28657/46368`); baseline 6765-bp joint-constraint hits (`n = 7`) decrease in `28.1%` of Pathogenic vs `32.2%` of Benign (`Fisher p = 7.04e-01`) and `47.0%` of H2 Neutral (`Fisher p = 4.43e-02`), isolating the true disease signal strictly to directional Klein $V_4$ shift $\Delta\chi_{\mathrm{KM}}$. 
- **22-tRNA Anticodon Pos-2 Master Hydropathy Inversion (Anticodon Inversion Law):** `(-)`-strand tRNAs carry Keto (`G/T`) at anticodon pos 2 in **`7/8`** (`mean chi_KM = +0.750`) vs `(+)`-strand tRNAs **`4/14`** (`mean chi_KM = -0.429`, Exact MW **`p = 0.0094`**, Fisher **`p = 0.0237`**); Hydrophobic `NUN`-codon tRNAs on `(+)` strand = **`6/6` (`100%`)**.
- **Asynchronous Replication Wave (`OriL->OriH` Major Arc, `n=101` 100-bp sectors):** `D_ssH` vs `GC_skew` `rho_S = -0.361` (`p = 2.12e-04`), vs `chi_KM` `rho_S = -0.425` (`p = 9.63e-06`).
- **Shadow-Strand Stop Barrier (`Table 2`):** `H12` antisense stop density = `11.61%` vs `ND6` antisense = `8.57%`.

### Wet-Lab Mito-to-Nucleus DNA Fueling Coupling Across All `78` Human Samples (`GSE147507`)
| DNA Fueling / Chromatin Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |
|---|---:|---:|---:|
| **Pyrimidine_ETC_Mito** | 8 | **+0.656** (`4.1e-10`) | **+0.693** (`1.2e-11`) |
| **Nuc_DNA_Repl_Repair** | 14 | **+0.579** (`8.5e-08`) | **+0.644** (`6.1e-10`) |
| **Purine_1C_Mito** | 13 | **+0.407** (`4.3e-04`) | **+0.352** (`2.4e-03`) |
| **Chromatin_Methyl_SAM** | 5 | **+0.361** (`1.8e-03`) | **+0.186** (`1.0e-01`) |
| **Chromatin_Open_Acetyl_aKG** | 8 | **-0.098** (`3.9e-01`) | **-0.451** (`6.8e-05`) |
| **Antiviral_dNTP_Weapon** | 4 | **-0.125** (`3.3e-01`) | **-0.320** (`5.2e-03`) |

### Key Gatekeeper Genes Coupling with Mitochondrial OXPHOS (`n = 78` Human Samples)
| Gatekeeper Gene | Pathway Role | Spearman `rho_S` with OXPHOS | Exact `p` | `q_BH` |
|---|---|---:|---:|---:|
| **DHODH** | ETC-Coupled Pyrimidine | **+0.676** | `1.12e-11` | `1.12e-10` |
| **OGG1** | 8-oxoG BER Repair | **+0.627** | `8.17e-10` | `5.45e-09` |
| **POLE** | Leading-Strand Pol epsilon | **+0.550** | `1.88e-07` | `9.40e-07` |
| **TK2** | Mito Pyrimidine Salvage | **+0.546** | `2.37e-07` | `9.48e-07` |
| **MUTYH** | 8-oxoG:A BER Repair | **+0.523** | `9.25e-07` | `3.08e-06` |
| **RRM2** | Ribonucleotide Reductase | **+0.490** | `5.30e-06` | `1.51e-05` |
| **RAD51** | HR DNA Repair | **+0.468** | `1.55e-05` | `3.88e-05` |
| **SHMT2** | Mito 1C Purine | **+0.441** | `5.36e-05` | `1.19e-04` |
| **GOT2** | Mito Aspartate Feeder | **+0.410** | `1.96e-04` | `3.92e-04` |
| **ACLY** | Citrate->Acetyl-CoA (Open) | **+0.394** | `3.54e-04` | `6.23e-04` |
| **DNMT1** | SAM Methyltransferase (Close) | **+0.393** | `3.74e-04` | `6.23e-04` |
| **TYMS** | dTMP Synthase (Pyr) | **+0.373** | `7.78e-04` | `1.20e-03` |
| **BRCA1** | HR DNA Repair | **+0.317** | `4.67e-03` | `6.68e-03` |
| **DGUOK** | Mito Purine Salvage | **+0.284** | `1.19e-02` | `1.59e-02` |
| **MAT2A** | SAM Synthetase (Close) | **+0.148** | `1.95e-01` | `2.17e-01` |
| **MTHFD2** | Mito 1C Purine | **-0.055** | `6.35e-01` | `6.35e-01` |
| **SAMHD1** | dNTP Pool Hydrolase | **-0.120** | `2.97e-01` | `3.13e-01` |
| **MTHFD1L** | Mito Formate Export | **-0.189** | `9.78e-02` | `1.15e-01` |
| **CMPK2** | Antiviral ddhCTP Weapon | **-0.229** | `4.38e-02` | `5.47e-02` |
| **TET2** | aKG DNA Demethylase (Open) | **-0.827** | `1.02e-20` | `2.03e-19` |

## Track H11 — Mitochondrial Thermodynamics, Febrile Stress & Proton-Leak Uncoupling Audit
- **SantaLucia (1998) Duplex Thermal Fragility (`[Na+] = 0.15 M`):** 22 `mt-tRNAs` median $T_m$ = **`84.3 °C`** (min `76.9 °C`) vs 13 OXPHOS `CDS` median $T_m$ = **`86.6 °C`** (`delta = -2.2 °C`, Exact DP MW **`p = 3.15e-02`**).
- **`mt-tRNA` Stem H-Bond Breakage:** ClinVar Pathogenic = **`4/8 (50.0%)`** vs ClinVar Benign = `130/228 (57.0%)` vs H2 Neutral = `18/29 (62.1%)`.
- **Arrhenius ssDNA C->U Deamination Kinetics (`Ea = 117 kJ/mol`):** `37.0°C` = `1.00x`, `38.5°C` = `1.24x`, `40.0°C` = `1.54x`, `41.5°C` = `1.91x`, `50.0°C` = `6.20x`, `54.0°C` = `10.57x`

### Wet-Lab Isothermal (`37 °C`) vs Febrile In-Vivo (`COVID-19 Lung`) Uncoupling & Heat-Shock (`GSE147507`)
| Contrast | Regime | Nuc OXPHOS | ATP Synth (CV) | Proton Leak (UCP/ANT) | UCP2 | PPIF (mPTP) | UPRmt Chaperones | Cytosolic HSP | Pyrogenic Fever |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Calu3_SARS2** | Isothermal_37C | **-0.64** | -0.27 | -0.49 | -1.37 | -0.54 | -0.41 | -0.64 | +3.66 |
| **A549ACE2_SARS2** | Isothermal_37C | **-0.83** | -1.08 | -0.48 | -2.15 | +1.15 | -0.78 | -0.41 | +2.44 |
| **NHBE_SARS2** | Isothermal_37C | **+0.06** | -0.14 | -0.01 | -0.32 | +0.29 | +0.06 | +0.07 | +0.74 |
| **COVID19_Lung** | Febrile_InVivo | **-1.73** | -1.66 | -0.65 | +3.36 | -0.65 | -1.69 | -0.87 | -0.16 |
| **A549_IAV** | Isothermal_37C | **-0.04** | -0.11 | +0.09 | +0.02 | -0.30 | -0.03 | +0.18 | +0.21 |
| **A549_RSV** | Isothermal_37C | **-0.54** | -0.32 | -0.33 | -2.12 | +0.89 | +0.55 | +1.47 | +1.77 |
| **A549_HPIV3** | Isothermal_37C | **-0.43** | -0.27 | -0.09 | -1.43 | +0.04 | -0.12 | +0.08 | +1.09 |

### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)
| Thermal / Uncoupling Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |
|---|---:|---:|---:|
| **Proton_Leak_Uncoupling** | 9 | **+0.782** (`1.4e-16`) | **+0.775** (`2.1e-16`) |
| **ATP_Synthase_ComplexV** | 3 | **+0.720** (`2.6e-13`) | **+0.782** (`1.5e-16`) |
| **Mito_UPRmt_Chaperones** | 9 | **+0.304** (`8.4e-03`) | **+0.248** (`2.9e-02`) |
| **Cytosolic_HeatShock** | 8 | **+0.137** (`2.3e-01`) | **+0.447** (`5.0e-05`) |
| **Pyrogenic_Fever_Axis** | 6 | **-0.702** (`1.4e-12`) | **-0.677** (`1.7e-11`) |

## Track H12 — Antipyretic & Anti-Inflammatory Drug–Mitochondrial Interaction Audit
### Part A: First-Principles Henderson–Hasselbalch & Nernst Inner-Membrane Matrix Trap (`pH_IMS=7.0 -> pH_matrix=8.0`, `dPsi=-160 mV`)
| Drug | Class | `pKa` | `logP` | Matrix Trap Ratio | Protonophore? | Primary Mitochondrial Mechanism |
|---|---|---:|---:|---:|---|---|
| **Salicylate (Aspirin)** | Acidic_Salicylate | 2.97 | 2.26 | **10.00x** | YES | Direct IMM protonophore uncoupler + HADHA/CPT1 beta-oxidation block (Reye risk) |
| **Diclofenac (NSAID)** | Acidic_NSAID | 4.15 | 4.51 | **9.99x** | YES | High-logP protonophore uncoupler + Complex I/ANT inhibition + mPTP opening |
| **Naproxen (NSAID)** | Acidic_NSAID | 4.15 | 3.18 | **9.99x** | YES | COX-1/2 (PTGS1/2) block + concentration-dependent IMM uncoupling |
| **Ibuprofen (NSAID)** | Acidic_NSAID | 4.45 | 3.97 | **9.97x** | YES | COX-1/2 block + alkaline-matrix trap uncoupling & mPTP sensitization at high dose |
| **Paracetamol (APAP)** | Neutral_Anilide | 9.38 | 0.46 | **1.04x** | no | NOT a protonophore; CYP2E1->NAPQI depletes mito GSH -> Complex I/JNK-SAB/mPTP collapse |

### Part B: Live Wet-Lab `GSE147507` Drug-Detox Vulnerability & Ruxolitinib Drug Trial (`n = 78` samples)
- **Complex V Genes in `GSE147507`:** `3` (`ATPAF1, ATPAF2, DMAC2L`; catalytic F1/F0 subunits present: `False`)
- **Direct Wet-Lab Ruxolitinib (JAK1/2 Blocker) Anti-Overclaim Finding (`Series16`):** Ruxolitinib collapses `IFN_Antiviral_Alarm` by **`-4.65 log2FC`** (~25-fold), yet leaves viral OXPHOS (`+0.08`), Reye beta-oxidation (`+0.12`), and APAP GSH detox (`+0.08`) unrescued — proving viral mitochondrial shutdown acts upstream of JAK-STAT IFN signaling.
| Contrast | Nuc OXPHOS | Complex V | Reye Beta-Ox | APAP GSH Detox | APAP JNK/mPTP | Phase-II Conj | COX/PGE2 | Pyrogenic Fever | IFN Alarm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Calu3_SARS2** | **-0.64** | -0.27 | -0.23 | -0.27 | -0.07 | -0.33 | +0.19 | +3.66 | +3.83 |
| **A549ACE2_SARS2** | **-0.83** | -1.08 | -0.92 | -1.21 | -0.32 | -0.81 | +0.27 | +2.44 | +5.31 |
| **A549ACE2_Rux_vsM** | **-0.81** | -0.82 | -0.81 | -1.11 | -0.14 | -0.78 | +0.15 | +1.47 | +0.66 |
| **Rux_Delta_vsS2** | **+0.08** | +0.19 | +0.12 | +0.08 | +0.15 | +0.03 | -0.13 | -0.12 | -4.65 |
| **COVID19_Lung** | **-1.73** | -1.66 | -2.31 | -0.91 | -2.45 | -0.81 | -1.23 | -0.16 | +4.80 |
| **A549_RSV** | **-0.54** | -0.32 | -0.02 | -0.42 | +0.25 | -0.50 | +0.52 | +1.77 | +4.83 |
| **A549_HPIV3** | **-0.43** | -0.27 | -0.00 | -0.33 | +0.08 | -0.13 | +0.31 | +1.09 | +5.66 |
| **A549_IAV** | **-0.04** | -0.11 | +0.00 | -0.08 | +0.08 | -0.22 | -0.06 | +0.21 | -0.81 |

### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)
| Drug / Detox Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |
|---|---:|---:|---:|
| **APAP_GSH_Mito_Detox** | 10 | **+0.740** (`7.9e-14`) | **+0.602** (`8.7e-09`) |
| **ATP_Synthase_ComplexV** | 3 | **+0.720** (`4.2e-13`) | **+0.782** (`1.2e-16`) |
| **Reye_Mito_BetaOxidation** | 8 | **+0.602** (`1.1e-08`) | **+0.680** (`2.1e-11`) |
| **PhaseII_Drug_Conjugation** | 8 | **+0.315** (`8.0e-03`) | **+0.797** (`2.1e-17`) |
| **APAP_JNK_mPTP_Cascade** | 8 | **+0.124** (`3.2e-01`) | **+0.213** (`6.9e-02`) |
| **COX_PGE2_Fever_Targets** | 6 | **+0.036** (`7.5e-01`) | **-0.193** (`9.1e-02`) |
| **IFN_Antiviral_Alarm** | 5 | **-0.220** (`7.0e-02`) | **-0.447** (`5.5e-05`) |
| **Pyrogenic_Fever_Axis** | 6 | **-0.702** (`2.2e-12`) | **-0.677** (`2.1e-11`) |

### Live ClinVar `chrM` Pharmacogenetic Drug-Hypersensitivity Loci (`MT-RNR1`)
| Locus | ClinVar Bucket | Live ClinVar Classification | Clinical Mechanism |
|---|---|---|---|
| `m.1555A>G` | `pathogenic` | Pathogenic; drug response | MT-RNR1 m.1555A>G (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA A-site mimicry) |
| `m.1494C>T` | `likely pathogenic` | Likely pathogenic; drug response | MT-RNR1 m.1494C>T (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA stem closure) |
| `m.1095T>C` | `other` | drug response | MT-RNR1 m.1095T>C (Aminoglycoside-associated sensorineural hearing loss) |
| `m.827A>G` | `uncertain significance` | Uncertain significance; drug response | MT-RNR1 m.827A>G  (Drug-associated mitochondrial auditory vulnerability) |

## Track H13 — Central Dogma Causal Closure (`DNA -> RNA -> tRNA -> Mitoribosome`)
- **DNA-to-RNA G-Quadruplex (`G4`) & `G3+` Hole-Transfer Sink Asymmetry (Ratner 1999):** `(+)` L-strand (12 mRNAs) = **`0`** canonical G4 (`57` `G3+` runs) vs `(-)` H-strand (template / `ND6`) = **`5`** G4 (Exact Binomial `p = 6.25e-02`) and **`400` `G3+` runs (`7.0x`, Exact Binomial `p = 1.66e-64`)**.
- **Ojala–Attardi tRNA Punctuation & Poly-A Stop Completion (`NC_012920.1`):** **`6/13`** human OXPHOS CDS terminate in incomplete `T`/`TA` codons requiring `ELAC2` tRNA cleavage + `MTPAP` polyadenylation to form `UAA` (`7/13` directly 3'-flanked by a tRNA gene).
- **Anticodon Position-35 Native-Strand Deamination Shield:** Pos-35 (hydropathy determinant) is protected from `D_ssH` deamination by its native DNA strand in **`17/22 (77.3%)`** (`p = 0.0169`; `(-)` strand **`7/8`**) vs Pos-34 wobble `9/22` (`p = 0.523`) and Pos-36 `9/22` (`p = 0.523`).
- **Strand-Asymmetric Taurine (`tm5U34`) Wobble-G Bottleneck (`ND6` vs `H12`):** `ND6` (`-` strand) carries **`8` `UUG` Leu codons (`4.60%` of protein)** vs `H12` (`+` strand) **`10` (`0.28%`)** — a **`16.6x`** enrichment (**`Fisher p = 4.98e-07`**); across all 5 taurine-dependent 2-fold boxes, `NNG` share is **`60.6%` in `ND6`** vs **`11.7%` in `H12`** (**`Fisher p = 4.13e-10`**).
- **ClinVar Pathogenic Density on 5 Taurine (`tm5U34`) tRNAs vs 17 Non-Taurine tRNAs:** Pathogenic = `3/8` (`0.8/100bp` vs `0.4/100bp`) vs H2 Neutral = `1/29` (`Fisher p = 2.56e-02`).

### Wet-Lab Central Dogma Shutdown (`GSE147507`, `n = 78`): Mitochondrial vs Cytosolic Control
| Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) | Calu3 SARS2 | A549 SARS2 | Rux Delta | COVID19 Lung |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Mitoribosome_MRPL_MRPS** | 76 | **+0.912** (`3.3e-30`) | **+0.916** (`6.4e-31`) | -0.44 | -0.59 | +0.10 | -1.55 |
| **Cyto_Ribosome_RPL_RPS** | 83 | **+0.661** (`2.2e-10`) | **+0.679** (`4.3e-11`) | -0.13 | -0.56 | +0.00 | -1.09 |
| **mt_aaRS_19_plus_GatCAB** | 21 | **+0.548** (`5.2e-07`) | **+0.575** (`1.3e-07`) | -0.15 | -0.38 | +0.11 | -1.93 |
| **mtRNA_Punctuation_PolyA** | 9 | **+0.245** (`3.8e-02`) | **+0.369** (`1.6e-03`) | -0.34 | -0.08 | +0.08 | -1.60 |
| **mtDNA_Transcription** | 7 | **+0.452** (`6.4e-05`) | **+0.325** (`5.2e-03`) | -0.19 | -0.03 | +0.06 | -2.28 |
| **Mito_Translation_Factors** | 10 | **+0.371** (`1.4e-03`) | **+0.204** (`9.2e-02`) | -0.13 | -0.10 | +0.10 | -1.92 |
| **Cyto_aaRS_Control** | 18 | **+0.175** (`1.4e-01`) | **+0.180** (`1.3e-01`) | +0.42 | -0.60 | +0.14 | -1.98 |
| **mt_tRNA_Wobble_Mod** | 12 | **+0.161** (`1.6e-01`) | **-0.134** (`2.4e-01`) | +0.04 | +0.35 | +0.17 | -2.44 |
| **mtRNA_Degradosome_dsRNA** | 4 | **-0.333** (`4.1e-03`) | **-0.367** (`1.6e-03`) | +0.00 | +0.88 | -0.02 | -0.54 |
| **RNA_Editing_m6A_Sensors** | 13 | **-0.626** (`2.9e-09`) | **-0.513** (`4.0e-06`) | +0.51 | +0.80 | -0.02 | -0.34 |

### Direct Mitoribosome (`MRPL/MRPS`) vs Cytosolic Ribosome (`RPL/RPS`) Selectivity Tests
| Wet-Lab Contrast | Mitoribosome log2FC | Cyto Ribosome log2FC | Mito - Cyto Delta | Exact MW `r_rb` | Exact `p` |
|---|---:|---:|---:|---:|---:|
| **Calu3_SARS2** | -0.44 | -0.13 | **-0.30** | -0.425 | `3.83e-06` |
| **A549ACE2_SARS2** | -0.59 | -0.56 | **-0.02** | +0.036 | `6.99e-01` |
| **Rux_Delta_vsS2** | +0.10 | +0.00 | **+0.09** | +0.451 | `9.43e-07` |
| **COVID19_Lung** | -1.55 | -1.09 | **-0.45** | -0.230 | `1.23e-02` |
| **A549_IAV** | +0.05 | +0.13 | **-0.08** | -0.095 | `3.01e-01` |
| **A549_RSV** | -0.44 | -0.89 | **+0.45** | +0.244 | `7.93e-03` |
| **A549_HPIV3** | -0.19 | -0.83 | **+0.63** | +0.416 | `5.97e-06` |


## Track H14 — Viral (Energy-Parasite) vs Bacterial (Autonomous) Bioenergetic Cascade & Multi-Cohort `chrM-13` Validation
- **Primary `GSE147507` Auto-Discovered Audit (`18` contrasts):** `7` active OXPHOS-shutdown contrasts; **`Warburg − OXPHOS` relative switch positive = `7/7`** (median `+0.354`, Exact Binomial `p = 0.0156`).
- **Independent Wet-Lab GEO Cohorts Audited:** `19` (`GSE147507, GSE157103, GSE152418, GSE171110, GSE152641, GSE156063, GSE161731, GSE149273, GSE152075, GSE81046, GSE154918, GSE185263, GSE107991, GSE89008, GSE124118, GSE100576, GSE120890, GSE99454, GSE125974`).

### Anti-Overclaim 8-Module Bioenergetic Cascade Verdicts (`GSE147507` Active Shutdown Contrasts)
| Module | Med `log2FC` | Up:Down | Within-Series `rho_S` (`q_BH`) | Anti-Overclaim Verdict |
|---|---:|---|---:|---|
| **M1_OXPHOS_ETC** | -0.542 | 0:7 | +1.000 (`0.00e+00`) | `CONFIRMED_COLLAPSE` |
| **M2_Mitoribosome** | -0.437 | 0:7 | +0.916 (`2.56e-31`) | `CONFIRMED_COLLAPSE` |
| **M3_BetaOx_TCA** | -0.367 | 0:7 | +0.760 (`1.37e-15`) | `CONFIRMED_COLLAPSE` |
| **M4_Warburg_Glycolysis** | -0.254 | 2:5 | +0.459 (`2.33e-05`) | `INVERTED_SUPPRESSED_VS_MOCK` |
| **M5_PPP_Ribose_NADPH** | -0.574 | 0:7 | +0.826 (`3.69e-20`) | `INVERTED_SUPPRESSED_VS_MOCK` |
| **M6_Glutamine_Lipid_DMV** | -0.598 | 2:5 | +0.619 (`2.37e-09`) | `INVERTED_SUPPRESSED_VS_MOCK` |
| **M7_Mito_Dynamics_Shield** | -0.188 | 2:5 | +0.582 (`3.14e-08`) | `CO_SUPPRESSED_WITH_OXPHOS` |
| **M8_IFN_ER_Viral_Alarm** | +2.967 | 7:0 | -0.561 (`1.02e-07`) | `CONFIRMED_ACTIVATED` |

### Multi-Cohort Independent Wet-Lab Ledger: Viruses vs Bacteria (`chrM-13`, `NucOX`, Mitonuclear Gap, `M9` Neutrophil Shift, `M10` NF-kB/Itaconate)
| Domain | Compartment | Cohort / Contrast (`n`) | 13 `chrM` (`dn:up`, `p`) | NucOX (23) | Gap (`mt-nuc`) | Warb | IFN (`M8`) | NFkB/Itac (`M10`) | Neut (`M9`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Virus** | `Pure_Cell_Culture` | `Series1:NHBE_SARS-CoV-2` (3v3) | **+0.04** (4:9, `2.7e-01`) | +0.08 | -0.04 | +0.12 | +0.37 | +0.47 | +0.53 |
| **Virus** | `Pure_Cell_Culture` | `Series2:A549_SARS-CoV-2` (3v3) | **+0.30** (0:13, `2.4e-04`) | -0.06 | +0.36 | -0.03 | +1.27 | +0.20 | +0.00 |
| **Virus** | `Pure_Cell_Culture` | `Series3:A549_RSV` (2v2) | **+0.19** (1:12, `3.4e-03`) | -0.11 | +0.30 | +0.16 | +2.86 | +0.14 | -0.02 |
| **Virus** | `Pure_Cell_Culture` | `Series4:A549_IAV` (2v2) | **-0.08** (7:6, `1.0e+00`) | -0.14 | +0.06 | +0.09 | +0.17 | +0.02 | +0.00 |
| **Virus** | `Pure_Cell_Culture` | `Series5:A549_SARS-CoV-2` (3v3) | **-0.30** (10:3, `9.2e-02`) | -0.42 | +0.12 | +0.07 | +0.59 | +0.57 | +0.09 |
| **Virus** | `Pure_Cell_Culture` | `Series7:Calu3_SARS-CoV-2` (3v3) | **+0.20** (3:10, `9.2e-02`) | -0.73 | +0.93 | -0.53 | +2.53 | +1.44 | +0.07 |
| **Virus** | `Pure_Cell_Culture` | `Series8:A549_HPIV3` (3v3) | **+0.66** (0:13, `2.4e-04`) | -0.47 | +1.13 | -0.10 | +3.84 | +0.99 | +0.05 |
| **Virus** | `Pure_Cell_Culture` | `Series8:A549_RSV` (3v3) | **-0.04** (7:6, `1.0e+00`) | -0.51 | +0.47 | +0.99 | +3.18 | +1.46 | +0.16 |
| **Virus** | `Pure_Cell_Culture` | `Series9:NHBE_IAV` (4v4) | **-0.18** (10:3, `9.2e-02`) | -0.20 | +0.02 | +0.13 | +2.40 | +0.52 | +0.01 |
| **Virus** | `Pure_Cell_Culture` | `Series9:NHBE_IAVdNS1` (4v4) | **-0.88** (13:0, `2.4e-04`) | -0.16 | -0.73 | -0.13 | +5.68 | +1.40 | +0.19 |
| **Virus** | `Whole_Blood_PBMC` | `GSE157103:Viral_vs_Control` (100v26) | **-0.16** (10:3, `9.2e-02`) | +0.01 | -0.17 | -0.00 | +1.08 | +0.21 | -0.10 |
| **Virus** | `Whole_Blood_PBMC` | `GSE152418:Viral_vs_Control` (16v17) | **+0.06** (4:9, `2.7e-01`) | +0.24 | -0.18 | +0.06 | +0.57 | -0.44 | +0.18 |
| **Virus** | `Whole_Blood_PBMC` | `GSE171110:Viral_vs_Control` (44v10) | **-0.94** (13:0, `2.4e-04`) | -0.07 | -0.87 | +0.41 | +1.04 | +0.29 | +2.72 |
| **Virus** | `Whole_Blood_PBMC` | `GSE152641:Viral_vs_Control` (62v24) | **-0.38** (13:0, `2.4e-04`) | -0.04 | -0.34 | +0.10 | +1.31 | +0.25 | +1.69 |
| **Virus** | `Airway_Swab_Tissue` | `GSE156063:SARS2_vs_NonViral` (93v100) | **-0.05** (8:5, `5.8e-01`) | +0.18 | -0.23 | -0.09 | +1.74 | -0.94 | -1.68 |
| **Virus** | `Airway_Swab_Tissue` | `GSE156063:OtherVirus_vs_NonViral` (41v100) | **-0.31** (13:0, `2.4e-04`) | -0.23 | -0.08 | +0.25 | +2.31 | +1.01 | -0.30 |
| **Virus** | `Whole_Blood_PBMC` | `GSE161731:COVID19_vs_Healthy` (77v19) | **+0.15** (2:11, `2.2e-02`) | -0.03 | +0.18 | +0.26 | -0.07 | -0.03 | +0.35 |
| **Virus** | `Whole_Blood_PBMC` | `GSE161731:Influenza_vs_Healthy` (17v19) | **-0.52** (13:0, `2.4e-04`) | -0.25 | -0.28 | +0.02 | +1.96 | +0.40 | +0.85 |
| **Virus** | `Whole_Blood_PBMC` | `GSE161731:Seasonal_CoV_vs_Healthy` (61v19) | **+0.10** (4:9, `2.7e-01`) | -0.27 | +0.37 | +0.07 | +0.58 | +0.15 | +0.88 |
| **Bacteria** | `Whole_Blood_PBMC` | `GSE161731:Bacterial_Pneumonia_vs_Healthy` (24v19) | **-1.32** (13:0, `2.4e-04`) | -0.94 | -0.38 | +0.76 | -0.95 | +0.63 | +3.10 |
| **Virus** | `Pure_Cell_Culture` | `GSE149273:RhinovirusA_vs_Mock` (30v30) | **-0.16** (13:0, `2.4e-04`) | -0.20 | +0.04 | -0.17 | +3.35 | +1.26 | +0.15 |
| **Virus** | `Pure_Cell_Culture` | `GSE149273:RhinovirusC_vs_Mock` (30v30) | **-0.11** (13:0, `2.4e-04`) | -0.14 | +0.03 | -0.11 | +3.19 | +0.82 | +0.08 |
| **Virus** | `Airway_Swab_Tissue` | `GSE152075:Viral_vs_Control` (430v54) | **+0.30** (3:9, `1.5e-01`) | -0.90 | +1.20 | -0.54 | +1.73 | +0.82 | +0.42 |
| **Bacteria** | `Pure_Cell_Culture` | `GSE81046:Listeria_Macrophage_vs_Ctrl` (166v166) | **-0.01** (11:2, `2.2e-02`) | -0.38 | +0.37 | +0.20 | +1.62 | +2.57 | -0.29 |
| **Bacteria** | `Pure_Cell_Culture` | `GSE81046:Salmonella_Macrophage_vs_Ctrl` (171v166) | **-0.05** (11:2, `2.2e-02`) | -0.86 | +0.81 | -0.22 | +4.19 | +3.28 | -0.22 |
| **Bacteria** | `Whole_Blood_PBMC` | `GSE154918:Bacterial_SepticShock_vs_Healthy` (29v40) | **-0.77** (13:0, `2.4e-04`) | +0.14 | -0.90 | +0.53 | -0.81 | +0.25 | +3.77 |
| **Bacteria** | `Whole_Blood_PBMC` | `GSE185263:Bacterial_Sepsis_vs_Healthy` (348v44) | **-1.09** (13:0, `2.4e-04`) | +0.29 | -1.38 | +0.44 | +0.81 | +0.58 | +2.77 |
| **Bacteria** | `Whole_Blood_PBMC` | `GSE107991:Active_TB_vs_Healthy` (21v12) | **-0.71** (13:0, `2.4e-04`) | -0.02 | -0.68 | +0.15 | +0.64 | +0.41 | +1.50 |
| **Virus** | `Pure_Cell_Culture` | `GSE89008:IAV_H1N1_HTBE_vs_Mock` (17v26) | **+0.34** (0:13, `2.4e-04`) | -0.09 | +0.42 | -0.23 | +3.67 | +0.38 | -0.01 |
| **Virus** | `Pure_Cell_Culture` | `GSE124118:HSV1_HFF1_8h_vs_Mock` (6v6) | **-0.15** (8:5, `5.8e-01`) | -2.46 | +2.31 | -2.07 | -1.99 | -1.86 | +0.00 |
| **Virus** | `Pure_Cell_Culture` | `GSE124118:HSV1_HFF1_4h_vs_Mock` (6v6) | **+0.99** (4:9, `2.7e-01`) | -1.32 | +2.31 | -0.97 | -1.30 | -1.24 | -0.00 |
| **Virus** | `Pure_Cell_Culture` | `GSE100576:HSV1_TotalRNA_HFF_vs_Mock` (2v2) | **+1.08** (1:12, `3.4e-03`) | -1.19 | +2.27 | -1.09 | -0.02 | -0.11 | -0.08 |
| **Virus** | `Pure_Cell_Culture` | `GSE120890:HCMV_WT_HFF_vs_Mock` (3v3) | **-0.90** (13:0, `2.4e-04`) | -0.75 | -0.15 | -0.47 | -1.40 | -0.07 | -0.02 |
| **Virus** | `Pure_Cell_Culture` | `GSE99454:HCMV_WT_HFF_vs_Mock` (6v12) | **+0.07** (4:9, `2.7e-01`) | +0.36 | -0.29 | +0.01 | +1.48 | +0.29 | -0.08 |
| **Virus** | `Pure_Cell_Culture` | `GSE125974:EBV_Early_d2_7_Bcell_vs_d0` (9v3) | **-0.90** (13:0, `2.4e-04`) | +1.30 | -2.19 | +2.43 | +2.88 | +0.40 | -0.09 |
| **Virus** | `Pure_Cell_Culture` | `GSE125974:EBV_LateLCL_d14_28_Bcell_vs_d0` (9v3) | **-1.38** (13:0, `2.4e-04`) | +1.09 | -2.47 | +2.43 | +2.86 | +0.33 | -0.10 |

### Head-to-Head Exact Mann-Whitney Comparison: Viral vs Bacterial Wet-Lab Contrasts
| Bioenergetic / Immune Metric | `n` (Virus vs Bact) | Med Virus | Med Bacteria | `r_rb` | Exact `p` |
|---|---|---:|---:|---:|---:|
| **chrM_13_log2FC** | 30 vs 6 | -0.064 | -0.737 | +0.511 | `5.18e-02` |
| **Nuc_OXPHOS_log2FC** | 30 vs 6 | -0.151 | -0.201 | -0.011 | `9.84e-01` |
| **mitonuclear_gap** | 30 vs 6 | +0.035 | -0.529 | +0.367 | `1.72e-01` |
| **Warburg_log2FC** | 30 vs 6 | +0.017 | +0.318 | -0.500 | `5.75e-02` |
| **Warburg_minus_OXPHOS** | 30 vs 6 | +0.267 | +0.483 | -0.456 | `8.58e-02` |
| **PPP_log2FC** | 30 vs 6 | -0.160 | +0.004 | -0.400 | `1.35e-01` |
| **IFN_log2FC** | 30 vs 6 | +1.606 | +0.723 | +0.222 | `4.18e-01` |
| **bact_nfkb_itaconate_M10** | 30 vs 6 | +0.315 | +0.601 | -0.500 | `5.75e-02` |
| **neutrophil_shift_M9** | 30 vs 6 | +0.031 | +2.137 | -0.356 | `1.86e-01` |

### Genomic Autonomy Axis on the Klein $V_4$ Torus (10 Energy-Parasite Viruses vs 6 Autonomous Bacteria vs Human `chrM`)
| Metric | Med 10 Viruses (0 ATP / 0 Rib) | Med 6 Bacteria (Autonomous ATP + 70S) | Human `chrM` | Exact MW `p` |
|---|---:|---:|---:|---:|
| **CpG_OE** | 0.558 | 1.138 | 0.641 | `1.10e-02` |
| **PR2_raw_pct** | 59.651 | 82.063 | 53.834 | `2.25e-02` |
| **nonenv_3600_pct** | 27.654 | 32.963 | 14.181 | `3.68e-01` |
| **GC_pct** | 50.977 | 44.342 | 44.363 | `3.68e-01` |
| **cos_BM2_vs_chrM** | -0.020 | -0.010 | 1.000 | `9.58e-01` |

## Track H15 — Full 12-Stage DNA -> RNA -> tRNA -> Ribosome -> TOM/TIM -> OXPHOS Bottleneck Forensics
- **Full Official NCBI GRCh38.p13 Gene Annotation Loaded:** `True` (`194,157` genes across `20` GEO cohorts).
- **Pure-Cell (0% Neutrophil Confounder) Cohorts:** `13` active viral epithelial contrasts vs `2` live bacterial macrophage contrasts (`Listeria`/`Salmonella`).

### Complete 12-Stage Mitochondrial Assembly Line vs 3 Cytosolic Controls (`log2FC`)
| Stage | Pure Viral Epithelium (`dn:up`) | Pure Bacterial Macrophage (`dn:up`) | Airway Viral Swabs | Ruxolitinib Delta (JAK1/2) |
|---|---:|---:|---:|---:|
| **01. mtDNA Repl/Nucleoid** | **-0.190** (10:3) | -0.398 (2:0) | +0.051 | +0.057 |
| **02. mtDNA Transcr (POLRMT)** | **-0.208** (11:2) | -0.662 (2:0) | -0.216 | +0.101 |
| **03. chrM 12 H-mRNAs (+)** | **-0.136** (7:5) | -0.033 (2:0) | -0.039 | n/a |
| **04. chrM ND6 L-mRNA (-)** | **-0.104** (7:5) | -0.042 (2:0) | -0.062 | n/a |
| **05. chrM rRNA/tRNA** | **-0.195** (10:3) | +0.005 (1:1) | -0.769 | -0.138 |
| **06. mtRNA Proc/PolyA** | **-0.184** (12:1) | -0.458 (2:0) | -0.090 | +0.100 |
| **07. mtRNA Degradosome** | **-0.093** (8:5) | -0.174 (1:1) | -0.057 | -0.022 |
| **08. mt-tRNA Mod/Wobble** | **-0.177** (11:2) | -0.662 (2:0) | -0.124 | +0.139 |
| **09. mt-aaRS (19 Charging)** | **-0.213** (12:1) | -0.651 (2:0) | -0.266 | +0.056 |
| **10. Mitoribosome (MRPL/S)** | **-0.393** (13:0) | -0.607 (2:0) | -0.443 | +0.098 |
| **11. TOM/TIM Import Gate** | **-0.331** (13:0) | -0.435 (1:1) | -0.110 | +0.128 |
| **12. Nuclear OXPHOS (23)** | **-0.494** (13:0) | -0.629 (2:0) | -0.558 | +0.081 |
| **X1. Cyto-aaRS (18 Ctrl)** | **-0.204** (8:5) | -0.588 (2:0) | -0.189 | +0.125 |
| **X2. Cyto-Ribosome (RPL/S)** | **-0.341** (11:2) | -0.276 (2:0) | -0.733 | +0.004 |
| **X3. Antiviral tRNA-Cleav** | **+0.549** (4:9) | +0.550 (0:2) | +0.660 | -0.923 |

### Inside-`chrM` & Mitochondrial-vs-Cytosolic Selectivity Forensics
- **Pure Viral `ND6 (-) - H12 (+)`:** median `+0.0867` (neg:pos=`[4, 8]`, `p = 0.388`) | **All Viral (`n=30`):** median `-0.1008` (`p = 0.099`)
- **Pure Viral `PolyA-6 - Complete-7` Stops:** median `-0.0236` (neg:pos=`[7, 5]`, `p = 0.774`)
- **Pure Viral `Mitoribosome - Cytoribosome`:** median `-0.0408` (neg:pos=`[9, 4]`) | **`mt-aaRS - cyto-aaRS`:** median `-0.0463` (neg:pos=`[7, 6]`)
- **Pure Bacterial `Mitoribosome - Cytoribosome`:** median `-0.3323` | **`mt-aaRS - cyto-aaRS`:** median `-0.0624`

### Codon & tRNA Wobble Demand Collision (10 Human Viruses vs Human `chrM` H12 & ND6)
| Genome | Class | `W3` (`A3+T3` %) | `G3` (%) | `UUA` (% of Leu) | `UUG` (% of Leu) | `AGA+AGG` (%) | `cos(H12)` | `cos(ND6)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Human chrM H12 (+)** | `chrM` | 51.8% | 5.0% | 10.4% | 1.6% | 0.00% | 1.000 | 0.315 |
| **Human chrM ND6 (-)** | `chrM` | 61.5% | 35.1% | 42.1% | 42.1% | 0.00% | 0.315 | 1.000 |
| **SARS-CoV-2** | `RNA_Resp` | 71.8% | 12.9% | 27.1% | 18.5% | 1.96% | 0.588 | 0.633 |
| **EBV (HHV-4)** | `DNA_Onco` | 31.9% | 31.1% | 3.9% | 9.9% | 2.44% | 0.657 | 0.499 |
| **KSHV (HHV-8)** | `DNA_Onco` | 38.9% | 29.9% | 8.6% | 13.6% | 2.44% | 0.697 | 0.563 |
| **HCMV (HHV-5)** | `DNA_Herpes` | 29.1% | 32.8% | 5.8% | 15.7% | 0.74% | 0.622 | 0.476 |
| **HBV** | `DNA_Onco` | 51.4% | 22.1% | 10.0% | 18.6% | 3.12% | 0.714 | 0.573 |
| **HCV** | `RNA_Onco` | 31.7% | 29.9% | 3.1% | 12.5% | 2.81% | 0.681 | 0.510 |
| **HPV-16** | `DNA_Onco` | 74.0% | 14.4% | 50.2% | 17.6% | 2.30% | 0.580 | 0.635 |
| **HPV-18** | `DNA_Onco` | 67.0% | 17.5% | 40.3% | 21.8% | 2.06% | 0.613 | 0.655 |
| **HIV-1** | `Retro` | 63.7% | 20.7% | 31.2% | 14.5% | 5.24% | 0.629 | 0.578 |
| **HTLV-1** | `Retro_Onco` | 44.6% | 16.9% | 14.2% | 4.7% | 0.88% | 0.807 | 0.378 |


### Key Molecular Gatekeepers (`PureVirus` vs `PureBact` vs `RuxDelta`)
| Gatekeeper | PureVirus `log2FC` | PureBact `log2FC` | RuxDelta `log2FC` |
|---|---:|---:|---:|
| **TOMM70** | -0.19 | -0.20 | n/a |
| **TIMM23** | -0.43 | -0.14 | +0.07 |
| **POLRMT** | -0.74 | -1.33 | +0.03 |
| **TEFM** | -0.14 | -1.37 | +0.20 |
| **ELAC2** | -0.45 | -0.88 | +0.12 |
| **MTPAP** | -0.19 | -0.15 | +0.14 |
| **LRPPRC** | -0.26 | -0.47 | +0.18 |
| **PNPT1** | +1.95 | +2.25 | -2.12 |
| **SUPV3L1** | -0.19 | -0.22 | -0.02 |
| **TRNT1** | +0.08 | -0.02 | +0.23 |
| **GTPBP3** | -0.55 | -1.39 | -0.17 |
| **MTO1** | -0.02 | -0.73 | +0.46 |
| **TUFM** | -0.54 | -0.60 | +0.14 |
| **SLFN5** | +1.59 | +1.87 | -0.97 |
| **SLFN11** | -0.19 | -0.96 | -1.23 |
| **SLFN12** | +0.26 | -0.16 | -0.10 |
| **ZC3HAV1** | +1.14 | +2.66 | -0.88 |
| **EIF2AK2** | +1.62 | +2.05 | -1.64 |
| **ACOD1** | +0.02 | +7.22 | +0.41 |

## Track H16 — 6-Way Pan-Pathogen Mitochondrial Showdown (`0%` Neutrophil Bias: RNA Resp vs Influenza A vs HSV-1 vs HCMV vs EBV vs Bacteria)
| Stage / Switch | **RNA_Resp** (`n=10`) | **Influenza_A** (`n=4`) | **Herpes_HSV1** (`n=3`) | **Herpes_HCMV** (`n=2`) | **Herpes_EBV** (`n=2`) | **Bacteria_Pure** (`n=2`) |
|---|---:|---:|---:|---:|---:|---:|
| **01. mtDNA Repl/Nucleoid** | -0.114 | -0.097 | -0.938 | +0.078 | +0.447 | -0.398 |
| **02. mtDNA Transcr (POLRMT)** | -0.091 | -0.128 | -1.061 | -0.102 | +0.762 | -0.662 |
| **03. chrM 12 H-mRNAs (+)** | +0.046 | -0.092 | +0.979 | -0.413 | -1.120 | -0.033 |
| **04. chrM ND6 L-mRNA (-)** | -0.058 | -0.102 | +0.492 | -0.377 | -1.306 | -0.042 |
| **05. chrM rRNA/tRNA** | -0.039 | -0.076 | -0.253 | -0.132 | -0.312 | +0.005 |
| **06. mtRNA Proc/PolyA** | -0.069 | -0.130 | -0.959 | -0.097 | +1.212 | -0.458 |
| **07. mtRNA Degradosome** | -0.011 | -0.017 | -0.913 | -0.034 | +0.026 | -0.174 |
| **08. mt-tRNA Mod/Wobble** | -0.032 | -0.095 | -0.880 | +0.001 | +0.912 | -0.662 |
| **09. mt-aaRS (19 Charging)** | -0.210 | -0.166 | -0.903 | +0.083 | +1.302 | -0.651 |
| **10. Mitoribosome (MRPL/S)** | -0.238 | -0.156 | -1.154 | -0.116 | +1.533 | -0.607 |
| **11. TOM/TIM Import Gate** | -0.188 | -0.110 | -0.803 | -0.098 | +0.803 | -0.435 |
| **12. Nuclear OXPHOS (23)** | -0.297 | -0.142 | -1.294 | -0.203 | +1.163 | -0.629 |
| **X1. Cyto-aaRS (18 Ctrl)** | -0.010 | -0.078 | -1.173 | -0.107 | +2.013 | -0.588 |
| **X2. Cyto-Ribosome (RPL/S)** | -0.182 | -0.076 | -1.394 | -0.117 | -0.388 | -0.276 |
| **X3. Antiviral tRNA-Cleav** | +0.579 | +0.617 | -1.160 | +0.080 | +1.995 | +0.550 |
| `Gate:POLRMT` | -0.238 | -0.246 | -0.764 | -0.131 | -0.336 | -1.330 |
| `Gate:TEFM` | -0.072 | -0.077 | -0.905 | -0.157 | +1.833 | -1.365 |
| `Gate:ELAC2` | -0.170 | -0.069 | -0.546 | +0.029 | +1.224 | -0.879 |
| `Gate:PNPT1` | +2.152 | +1.149 | -0.898 | -0.108 | +2.701 | +2.252 |
| `Gate:GTPBP3` | -0.308 | -0.461 | -1.325 | +0.051 | +0.710 | -1.389 |
| `Gate:TUFM` | -0.344 | -0.067 | -0.673 | -0.080 | +1.334 | -0.596 |
| `Gate:UCP2` | -0.728 | -0.323 | -0.277 | -0.841 | +0.045 | -0.766 |
| `Gate:SLFN5` | +1.594 | +0.936 | -1.296 | +0.485 | +4.678 | +1.869 |
| `Gate:SLFN11` | +0.037 | -0.045 | -1.119 | +0.229 | +1.631 | -0.962 |
| `Gate:ZC3HAV1` | +1.427 | +1.085 | -0.454 | +0.154 | -0.674 | +2.659 |
| `Gate:EIF2AK2` | +1.754 | +1.441 | -1.412 | +0.454 | +3.274 | +2.054 |
| `Gate:ACOD1` | +0.000 | +0.233 | +0.175 | +0.236 | +0.001 | +7.221 |

### Exact DP Mann-Whitney Pan-Pathogen Strategy Contrasts (BH-FDR)
| Contrast | Metric | Med A (`n`) | Med B (`n`) | `r_rb` | Exact `p` | `q_BH` |
|---|---|---:|---:|---:|---:|---:|
| `Lytic_RNA_vs_Persist_Herpes` | `Nuclear_OXPHOS` | -0.176 (`14`) | +0.717 (`4`) | -0.536 | `1.27e-01` | `2.25e-01` |
| `Lytic_RNA_vs_Persist_Herpes` | `Mitoribosome` | -0.235 (`14`) | +0.901 (`4`) | -0.500 | `1.58e-01` | `2.25e-01` |
| `Lytic_RNA_vs_Persist_Herpes` | `TOM_TIM_Import` | -0.157 (`14`) | +0.632 (`4`) | -0.500 | `1.58e-01` | `2.25e-01` |
| `Lytic_RNA_vs_Persist_Herpes` | `Mitonuclear_Gap` | +0.135 (`13`) | -1.214 (`4`) | +0.923 | `3.36e-03` | `3.36e-02` |
| `InfluenzaA_vs_RNA_Resp` | `Nuclear_OXPHOS` | -0.142 (`4`) | -0.297 (`10`) | +0.300 | `4.54e-01` | `4.54e-01` |
| `InfluenzaA_vs_RNA_Resp` | `chrM_13_log2FC` | -0.092 (`4`) | +0.046 (`9`) | -0.333 | `4.14e-01` | `4.54e-01` |
| `HSV1_Lytic_vs_HCMV_EBV` | `Nuclear_OXPHOS` | -1.294 (`3`) | +0.717 (`4`) | -1.000 | `5.71e-02` | `1.43e-01` |
| `HSV1_Lytic_vs_HCMV_EBV` | `Mitonuclear_Gap` | +2.273 (`3`) | -1.214 (`4`) | +1.000 | `5.71e-02` | `1.43e-01` |
| `AllPureVirus_vs_PureBact` | `ACOD1` | +0.000 (`21`) | +7.221 (`2`) | -1.000 | `7.91e-03` | `3.95e-02` |
| `AllPureVirus_vs_PureBact` | `POLRMT` | -0.248 (`21`) | -1.330 (`2`) | +0.524 | `2.85e-01` | `3.56e-01` |

### Expanded Herpesvirus & Influenza RefSeq Codon-Wobble Profiles (Added to 10-Virus Panel)
| Virus | Class | Segs | Length (bp) | GC % | CpG O/E | W3 % | Leu-UUA % | UUG % |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **HSV-1 (HHV-1)** | `Alpha_Herpes` | 1 | 152,222 | 68.3% | 1.009 | 16.6% | 1.8% | 9.0% |
| **HSV-2 (HHV-2)** | `Alpha_Herpes` | 1 | 154,675 | 70.4% | 1.059 | 13.0% | 1.0% | 6.5% |
| **VZV (HHV-3)** | `Alpha_Herpes` | 1 | 124,884 | 46.0% | 1.136 | 57.7% | 32.1% | 17.9% |
| **Influenza A (H1N1)** | `Influenza_RNA` | 8 | 13,588 | 43.4% | 0.452 | 55.7% | 10.0% | 20.5% |
| **Influenza B (Lee40)** | `Influenza_RNA` | 8 | 14,452 | 40.2% | 0.331 | 63.1% | 21.8% | 16.9% |

## Track H17 — Whole-Cell 16-Organelle Interactome, Unbiased Genome-Wide Discovery & Organelle Codon-Filter Test
- **Pure-Cell Whole-Cell Corpus (`0%` Neutrophil Bias):** `9` cohorts, `22` matched contrasts, **`12,304`** expressed human protein-coding genes scanned with Zero-RNG (`p = 0`).

### 16-Organelle + 4-Death-Program Pan-Pathogen Matrix (`Median log2FC` + Ruxolitinib JAK1/2 Delta)
| Organelle / Cell-Death Program | **RNA_Resp** (`n=9`) | **Influenza_A** (`n=4`) | **Herpes_HSV1** (`n=3`) | **Herpes_HCMV** (`n=2`) | **Herpes_EBV** (`n=2`) | **Bacteria_Pure** (`n=2`) | **RuxDelta** |
|---|---:|---:|---:|---:|---:|---:|---:|
| **01. Mito chrM (13 mRNAs)** | +0.040 | -0.129 | +0.989 | -0.416 | -1.137 | -0.034 | n/a |
| **02. Mito Nuc-OXPHOS (23)** | -0.195 | -0.142 | -1.294 | -0.203 | +1.163 | -0.629 | +0.081 |
| **03. Mitoribosome+TOM/TIM** | -0.252 | -0.148 | -1.133 | -0.083 | +1.528 | -0.583 | +0.112 |
| **04. ER-Mito MAM / Ca2+** | -0.072 | -0.125 | -1.030 | -0.090 | +0.695 | -0.615 | +0.087 |
| **05. ER Folding & UPR** | -0.029 | +0.121 | -0.994 | -0.189 | +1.283 | +0.096 | +0.005 |
| **06. Golgi & COPI/II** | +0.001 | -0.053 | -1.022 | +0.092 | +0.799 | -0.233 | +0.091 |
| **07. Lysosome & Autophagy** | -0.052 | -0.006 | -1.306 | +0.045 | +0.356 | -0.492 | +0.074 |
| **08. Peroxisome (PEX/VLCFA)** | -0.102 | -0.186 | -1.349 | +0.063 | +0.910 | -0.693 | +0.118 |
| **09. Nuclear Pore (NUP/XPO1)** | -0.106 | -0.044 | -0.562 | -0.074 | +0.847 | -0.450 | +0.126 |
| **10. Spliceosome & Export** | -0.117 | -0.082 | -0.682 | +0.096 | +0.133 | -0.330 | +0.097 |
| **11. Nucleus DNA & Pol II** | -0.185 | -0.180 | -0.973 | -0.048 | +1.412 | -0.782 | +0.110 |
| **12. Cyto Ribosome (80S)** | -0.172 | -0.085 | -1.403 | -0.114 | -0.388 | -0.276 | +0.006 |
| **13. Proteasome (26S UPS)** | -0.026 | -0.085 | -1.367 | -0.066 | +1.306 | -0.135 | -0.018 |
| **14. Cytoskel & Mito Rails** | -0.108 | -0.143 | -0.856 | -0.036 | +0.969 | -0.520 | +0.073 |
| **15. Cell Cycle & Mitosis** | -0.344 | -0.269 | -0.832 | -0.047 | +4.290 | -0.951 | +0.126 |
| **16. Plasma Mem & Lipids** | -0.096 | -0.216 | -1.474 | +0.177 | +1.753 | -0.207 | +0.047 |
| **D1. Apoptosis (BAX/CASP)** | +0.101 | +0.093 | -1.337 | +0.148 | +0.004 | +0.204 | -0.119 |
| **D2. Pyroptosis (NLRP3/GSDMD)** | +0.287 | +0.147 | -0.808 | +0.222 | +0.739 | +1.149 | -0.316 |
| **D3. Necroptosis (RIPK/MLKL)** | +0.296 | +0.181 | -1.336 | +0.088 | +0.807 | +0.574 | -0.619 |
| **D4. Ferroptosis Axis (GPX4)** | -0.040 | -0.075 | -1.399 | +0.180 | +1.177 | -0.138 | +0.084 |

### 16x16 Whole-Cell Organelle Interactome — Closest Organelles Coupled to Nuclear OXPHOS (`n = 22` Pure Contrasts)
| Organelle | Pan-Pathogen `rho_S` | Exact `p` | `q_BH` |
|---|---:|---:|---:|
| **03. Mitoribosome+TOM/TIM** | **+0.986** | `3.57e-17` | `5.35e-16` |
| **11. Nucleus DNA & Pol II** | **+0.950** | `1.35e-11` | `1.01e-10` |
| **13. Proteasome (26S UPS)** | **+0.827** | `2.05e-06` | `1.03e-05` |
| **14. Cytoskel & Mito Rails** | **+0.807** | `5.71e-06` | `2.14e-05` |
| **10. Spliceosome & Export** | **+0.776** | `2.16e-05` | `6.47e-05` |
| **09. Nuclear Pore (NUP/XPO1)** | **+0.726** | `1.33e-04` | `3.31e-04` |
| **04. ER-Mito MAM / Ca2+** | **+0.710** | `2.16e-04` | `4.62e-04` |
| **15. Cell Cycle & Mitosis** | **+0.703** | `2.63e-04` | `4.94e-04` |
| **08. Peroxisome (PEX/VLCFA)** | **+0.644** | `1.21e-03` | `2.02e-03` |
| **07. Lysosome & Autophagy** | **+0.630** | `1.69e-03` | `2.54e-03` |

### Time-Course Organelle Domino Cascades (Who Falls or Activates First?)
- **HSV-1 Alpha-Herpes Lytic Domino (4h -> 8h):** Earliest drop: `16. Plasma Mem & Lipids` (-1.47->-2.68), `12. Cyto Ribosome (80S)` (-1.40->-2.00), `08. Peroxisome (PEX/VLCFA)` (-1.35->-2.15) | Most spared/boosted: `09. Nuclear Pore (NUP/XPO1)` (-0.47->-1.57), `15. Cell Cycle & Mitosis` (+0.12->-0.83), `01. Mito chrM (13 mRNAs)` (+0.99->-0.15)
- **EBV Gamma-Herpes Oncogenic Domino (d2-7 -> d14-28):** Earliest drop: `01. Mito chrM (13 mRNAs)` (-0.90->-1.38), `12. Cyto Ribosome (80S)` (-0.28->-0.49), `10. Spliceosome & Export` (+0.32->-0.06) | Most spared/boosted: `16. Plasma Mem & Lipids` (+1.70->+1.81), `03. Mitoribosome+TOM/TIM` (+1.74->+1.32), `15. Cell Cycle & Mitosis` (+4.25->+4.33)
- **SARS-CoV-2 Permissivity Domino (A549 Low -> Calu3 High):** Earliest drop: `14. Cytoskel & Mito Rails` (-0.11->-0.60), `04. ER-Mito MAM / Ca2+` (-0.08->-0.19), `16. Plasma Mem & Lipids` (-0.07->-0.47) | Most spared/boosted: `06. Golgi & COPI/II` (+0.07->-0.07), `09. Nuclear Pore (NUP/XPO1)` (+0.12->-0.15), `01. Mito chrM (13 mRNAs)` (+0.30->+0.20)

### Unbiased Whole-Genome Scan A — Top Novel Non-Mitochondrial Master Switches Co-Collapsing with OXPHOS (`q_BH < 0.05`: `+4605` / `-85`)
| Gene | NCBI Description | `rho_OXPHOS` | `q_BH` | SARS2-S16 | RuxDelta | JAK-Indep? |
|---|---|---:|---:|---:|---:|---|
| **STOML2** | stomatin like 2 | **+0.979** | `2.33e-11` | -0.84 | +0.15 | YES |
| **UROD** | uroporphyrinogen decarboxylase | **+0.977** | `2.33e-11` | -0.64 | +0.10 | YES |
| **DAD1** | defender against cell death 1 | **+0.974** | `5.58e-11` | -1.01 | +0.10 | YES |
| **SNRPC** | small nuclear ribonucleoprotein polypeptide C | **+0.974** | `5.58e-11` | -0.65 | +0.03 | YES |
| **ATP6V0E2** | ATPase H+ transporting V0 subunit e2 | **+0.973** | `7.08e-11` | -1.96 | +0.31 | no |
| **NDUFA8** | NADH:ubiquinone oxidoreductase subunit A8 | **+0.971** | `1.04e-10` | -0.98 | +0.21 | YES |
| **TRAPPC2L** | trafficking protein particle complex subunit 2L | **+0.971** | `1.04e-10` | -1.50 | +0.38 | no |
| **PSMC5** | proteasome 26S subunit, ATPase 5 | **+0.970** | `1.36e-10` | -1.04 | +0.10 | YES |
| **COMMD9** | COMM domain containing 9 | **+0.965** | `4.83e-10` | -1.13 | +0.05 | YES |
| **POLR2H** | RNA polymerase II, I and III subunit H | **+0.964** | `6.05e-10` | -0.12 | +0.24 | YES |
| **NMRAL1** | NmrA like redox sensor 1 | **+0.963** | `7.03e-10` | -0.95 | -0.13 | YES |
| **PRPF31** | pre-mRNA processing factor 31 | **+0.963** | `7.03e-10` | -1.00 | +0.09 | YES |

### Unbiased Whole-Genome Scan B — Top Lytic-Collapse vs Oncogenic-Herpes-Boost Antipode Genes
| Gene | NCBI Description | Med Lytic | Med Persist Herpes | `r_rb` | Exact `p` | `q_BH` |
|---|---|---:|---:|---:|---:|---:|
| **FADS1** | fatty acid desaturase 1 | -0.51 | +2.66 | -1.000 | `4.13e-04` | `3.81e-02` |
| **FOXM1** | forkhead box M1 | -0.38 | +2.41 | -1.000 | `4.13e-04` | `3.81e-02` |
| **CENPA** | centromere protein A | -0.72 | +1.84 | -1.000 | `4.13e-04` | `3.81e-02` |
| **LMNB2** | lamin B2 | -0.48 | +1.83 | -1.000 | `4.13e-04` | `3.81e-02` |
| **GNPDA1** | glucosamine-6-phosphate deaminase 1 | -0.33 | +1.88 | -1.000 | `4.13e-04` | `3.81e-02` |
| **PHF19** | PHD finger protein 19 | -0.75 | +1.39 | -1.000 | `4.13e-04` | `3.81e-02` |
| **ICMT** | isoprenylcysteine carboxyl methyltransferase | -0.37 | +1.74 | -1.000 | `4.13e-04` | `3.81e-02` |
| **TMEM250** | transmembrane protein 250 | -0.40 | +1.66 | -1.000 | `4.13e-04` | `3.81e-02` |
| **TRIP6** | thyroid hormone receptor interactor 6 | -0.36 | +1.63 | -1.000 | `4.13e-04` | `3.81e-02` |
| **FASN** | fatty acid synthase | -0.28 | +1.69 | -1.000 | `4.13e-04` | `3.81e-02` |

### Unbiased Whole-Genome Scan C — Pure Viral vs Pure Bacterial Discriminators (`ACOD1` Genome-Wide Rank: `#None`)
| Gene | NCBI Description | Med Virus | Med Bacteria | `Delta(B-V)` | `r_rb` | Exact `p` |
|---|---|---:|---:|---:|---:|---:|
| **SOCS3** | suppressor of cytokine signaling 3 | +0.61 | +6.61 | **+5.99** | -1.000 | `8.66e-03` |
| **TNFSF9** | TNF superfamily member 9 | -0.18 | +5.24 | **+5.42** | -1.000 | `8.66e-03` |
| **IL1B** | interleukin 1 beta | +0.29 | +5.70 | **+5.40** | -1.000 | `8.66e-03` |
| **CD274** | CD274 molecule | +1.09 | +6.12 | **+5.03** | -1.000 | `8.66e-03` |
| **ABTB2** | ankyrin repeat and BTB domain containing 2 | +0.67 | +5.61 | **+4.94** | -1.000 | `8.66e-03` |
| **PIM1** | Pim-1 proto-oncogene, serine/threonine kinas | -0.30 | +4.24 | **+4.54** | -1.000 | `8.66e-03` |
| **HAPLN3** | hyaluronan and proteoglycan link protein 3 | +0.48 | +4.85 | **+4.37** | -1.000 | `8.66e-03` |
| **CKB** | creatine kinase B | +0.10 | +4.19 | **+4.10** | -1.000 | `8.66e-03` |
| **HES4** | hes family bHLH transcription factor 4 | -0.02 | +3.88 | **+3.91** | -1.000 | `8.66e-03` |
| **GRAMD1A** | GRAM domain containing 1A | -0.21 | +3.69 | **+3.90** | -1.000 | `8.66e-03` |

### Unbiased Whole-Genome Scan D — Ruxolitinib-Resistant Direct Viral Hijack (`dn=619`, `up=1154`) vs JAK-STAT Reversed (`n=154`)
- **Top Direct Viral Hijack (Unrescued by JAK1/2 Block):** **TM4SF4** (`-3.20`, Rux `-0.04`), **SPP1** (`-2.42`, Rux `-0.14`), **KCNAB2** (`-2.33`, Rux `+0.20`), **SLC51B** (`-2.33`, Rux `+0.01`), **CYBA** (`-2.29`, Rux `-0.09`), **SERPINH1** (`-2.26`, Rux `-0.02`), **SERPINI1** (`-2.13`, Rux `+0.19`), **PRDX1** (`-2.13`, Rux `+0.15`)
- **Top JAK-STAT IFN-Driven (Reversed by Ruxolitinib):** **OASL** (`+6.76`, Rux `-5.06`), **IFIT1** (`+6.68`, Rux `-5.01`), **CMPK2** (`+5.49`, Rux `-4.76`), **MX1** (`+5.31`, Rux `-4.65`), **OAS2** (`+5.60`, Rux `-4.63`), **XAF1** (`+4.64`, Rux `-4.62`), **TNFSF10** (`+4.52`, Rux `-4.59`), **IFITM1** (`+4.37`, Rux `-4.46`)

### Organelle Codon-Filter Theory Test ($\mathbb{T}_4^3$ RefSeq CDS Codon Profile vs Viral Organelle Vulnerability)
| Organelle | CDS `n` | `W3` (`A3+T3` %) | `Leu-UUA` % | `CpG O/E` | `GC` % | `RNA_Resp` `l2FC` | `HSV-1` `l2FC` | `EBV` `l2FC` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **01. Mito chrM (13 mRNAs)** | 13 | 52.3% | 11.3% | 0.651 | 45.0% | +0.040 | +0.989 | -1.137 |
| **02. Mito Nuc-OXPHOS (23)** | 11 | 41.4% | 5.5% | 0.524 | 53.5% | -0.195 | -1.294 | +1.163 |
| **03. Mitoribosome+TOM/TIM** | 11 | 43.7% | 10.1% | 0.561 | 52.3% | -0.252 | -1.133 | +1.528 |
| **04. ER-Mito MAM / Ca2+** | 10 | 41.8% | 6.9% | 0.426 | 49.3% | -0.072 | -1.030 | +0.695 |
| **05. ER Folding & UPR** | 11 | 44.8% | 4.9% | 0.488 | 49.1% | -0.029 | -0.994 | +1.283 |
| **06. Golgi & COPI/II** | 10 | 51.5% | 12.2% | 0.324 | 47.9% | +0.001 | -1.022 | +0.799 |
| **07. Lysosome & Autophagy** | 11 | 37.3% | 4.4% | 0.434 | 53.1% | -0.052 | -1.306 | +0.356 |
| **08. Peroxisome (PEX/VLCFA)** | 11 | 48.0% | 10.0% | 0.431 | 51.6% | -0.102 | -1.349 | +0.910 |
| **09. Nuclear Pore (NUP/XPO1)** | 12 | 57.0% | 13.6% | 0.352 | 46.5% | -0.106 | -0.562 | +0.847 |
| **10. Spliceosome & Export** | 9 | 34.7% | 2.9% | 0.490 | 53.8% | -0.117 | -0.682 | +0.133 |
| **11. Nucleus DNA & Pol II** | 12 | 47.1% | 11.5% | 0.480 | 48.5% | -0.185 | -0.973 | +1.412 |
| **12. Cyto Ribosome (80S)** | 12 | 43.8% | 5.5% | 0.458 | 52.4% | -0.172 | -1.403 | -0.388 |
| **13. Proteasome (26S UPS)** | 10 | 53.1% | 10.3% | 0.474 | 47.2% | -0.026 | -1.367 | +1.306 |
| **14. Cytoskel & Mito Rails** | 11 | 36.7% | 4.8% | 0.522 | 52.8% | -0.108 | -0.856 | +0.969 |
| **15. Cell Cycle & Mitosis** | 12 | 51.7% | 9.8% | 0.386 | 47.6% | -0.344 | -0.832 | +4.290 |
| **16. Plasma Mem & Lipids** | 12 | 36.7% | 5.3% | 0.487 | 54.2% | -0.096 | -1.474 | +1.753 |

| Organelle Codon-Filter Correlation (`15 Nuclear Organelles`) | `rho_S` | Exact `p` | `q_BH` |
|---|---:|---:|---:|
| `W3_pct vs RNA_Resp_med` | **+0.125** | `6.57e-01` | `9.36e-01` |
| `UUA_pct_of_Leu vs RNA_Resp_med` | **+0.018** | `9.50e-01` | `9.50e-01` |
| `CpG_OE vs RNA_Resp_med` | **-0.371** | `1.73e-01` | `9.36e-01` |
| `W3_pct vs HSV1_med` | **+0.154** | `5.85e-01` | `9.36e-01` |
| `W3_pct vs EBV_med` | **+0.214** | `4.43e-01` | `9.36e-01` |
| `CpG_OE vs EBV_med` | **+0.261** | `3.48e-01` | `9.36e-01` |

## Track H18 — Cellular Power-Switch Forensics, 5-Layer Cellular Torus Descent & 4-Axis Virocell Autonomy
- **Pure-Cell Drug-Free Pathogen Corpus (`0%` Neutrophil, `0%` Drug Bias):** `9` cohorts, `22` contrasts, `15,616` inducible-safe protein-coding genes scanned.
- **Direct Wet-Lab Dual-Hit Test (Ruxolitinib JAK1/2 Block, `Series16`):** `PARP9-14/CD38 NAD+ Drain` collapses by **`-2.62 log2FC`** under Ruxolitinib (from `+2.48`), whereas `Heme 8-Enzyme Loop` (`-0.88`, Rux `+0.18`), `[Fe-S] Clusters` (`-0.32`, Rux `+0.20`), and `IMM Power Cables` (`-0.48`, Rux `+0.09`) remain unrescued -> PARP-only shutdown hypothesis falsified: **`True`**.

### 5-Layer Closed Cellular Torus (`Z/5Z`) & Exact Descent Operator (`sum(Delta) == 0`)
| Pathogen / Intervention | L1.Mem/DMV | L2.Nuc/Porin | L3.Cyto/UPS | L4.Heme/FeS | L5.OXPHOS | `D(4->5)` | `D(5->1 Return)` | Max Internal Boundary (`k<=4`) | `chrM - L5` |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| **RNA_Resp** | -0.03 | -0.14 | +0.03 | -0.23 | -0.21 | +0.03 | +0.17 | `D_3to4` (`-0.26`) | +0.25 |
| **Flu_A** | -0.08 | -0.03 | -0.14 | -0.23 | -0.15 | +0.07 | +0.07 | `D_2to3` (`-0.11`) | +0.02 |
| **HSV-1** | -1.11 | -0.38 | -1.29 | -1.07 | -1.34 | -0.27 | +0.23 | `D_2to3` (`-0.91`) | +2.33 |
| **HCMV** | +0.18 | +0.07 | -0.05 | -0.10 | -0.18 | -0.09 | +0.36 | `D_2to3` (`-0.12`) | -0.23 |
| **EBV** | +1.80 | +1.08 | +0.79 | +1.53 | +1.11 | -0.42 | +0.69 | `D_3to4` (`+0.74`) | -2.25 |
| **Bacteria** | -0.42 | -0.74 | -0.22 | -0.85 | -0.60 | +0.25 | +0.18 | `D_3to4` (`-0.62`) | +0.57 |
| **RuxDelta_JAK12** | +0.12 | +0.19 | +0.09 | +0.23 | +0.08 | -0.14 | +0.04 | `D_4to5` (`-0.14`) | n/a |

### 12 Host-Directed Antiviral Chokepoints Across Cellular Layers (L1 -> L5)
| Gene | Layer | Mechanism | `rho_OX` | RNA_Resp | Flu_A | HSV-1 | EBV | Bacteria | SARS2-S16 | RuxDelta |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **FASN** | `L1_Membrane` | De novo fatty-acid synthesis (envelopes / DMV factories) | +0.49 | -0.27 | -0.50 | -0.18 | +2.97 | +0.22 | -1.32 | +0.23 |
| **ATP6V1A** | `L1_Entry` | Endosomal V-ATPase acidification (viral entry / fusion) | +0.41 | -0.01 | +0.10 | -1.52 | +2.45 | -0.42 | -0.67 | +0.22 |
| **SLC25A1** | `L1_L5_Bridge` | Mito citrate export feeding cytosolic acetyl-CoA / lipids | +0.75 | -0.29 | -0.29 | -1.52 | +0.94 | -0.41 | -1.41 | +0.33 |
| **XPO1** | `L2_Nuclear` | Nuclear exportin-1 (Flu vRNPs, HIV Rev, Herpes export) | +0.60 | +0.12 | +0.09 | -1.47 | +0.67 | -1.03 | +1.47 | +0.17 |
| **DHODH** | `L2_L5_Bridge` | ETC-coupled pyrimidine gate (starves viral RNA + boosts ISG) | +0.72 | -0.45 | -0.26 | -0.49 | +1.47 | -0.63 | -0.91 | +0.68 |
| **IMPDH2** | `L2_Nucleic` | De novo guanine/purine nucleotide gate | +0.46 | -0.35 | -0.20 | -1.16 | +1.55 | -0.69 | -0.74 | +0.23 |
| **CMPK2** | `L2_Weapon` | Natural host ddhCTP chain-terminator (JAK-dependent) | +0.28 | +3.91 | +4.43 | -0.40 | +5.03 | +4.30 | +5.49 | -4.76 |
| **SLFN5** | `L3_Codon` | Interferon-induced translation/tRNA restriction factor | +0.13 | +1.60 | +0.94 | -1.30 | +4.68 | +1.87 | -0.12 | -0.97 |
| **EIF2AK2** | `L3_ISR` | dsRNA sensor PKR (eIF2a global translation brake) | +0.27 | +1.92 | +1.44 | -1.41 | +3.27 | +2.05 | +1.59 | -1.64 |
| **RNF5** | `L4_ER_MAM` | ER-MAM E3 ligase degrading MAVS/STING (target to inhibit) | +0.95 | -0.26 | -0.33 | -1.22 | +2.70 | -0.70 | +0.00 | +0.00 |
| **UROD** | `L4_Heme` | Cytosolic 5th heme step (top genome-wide OXPHOS co-collapse) | +0.98 | -0.24 | -0.26 | -1.58 | +1.50 | -0.58 | -0.64 | +0.10 |
| **HMOX1** | `L4_Heme` | Heme oxygenase-1 stress shield (cytoprotective / antiviral) | +0.66 | -0.01 | -0.02 | -1.15 | +1.28 | -2.15 | -0.22 | -0.56 |

### 11 Master Bioenergetic Circuit-Breaker Axes Across 6 Pathogen Families & Ruxolitinib
| Power-Switch Axis | **RNA_Resp** (`n=9`) | **Flu_A** (`n=4`) | **HSV-1** (`n=3`) | **HCMV** (`n=2`) | **EBV** (`n=2`) | **Bacteria** (`n=2`) | `rho_OX` | **RuxDelta** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **P01. Heme Loop (ALAS1..FECH)** | -0.349 | -0.251 | -1.476 | -0.067 | +1.514 | -1.012 | +0.96 | +0.179 |
| **P02. Mito [Fe-S] Clusters** | -0.208 | -0.166 | -1.195 | -0.013 | +0.964 | -0.655 | +0.88 | +0.197 |
| **P03. IMM Power Cables (MPC/ANT)** | -0.217 | -0.166 | -1.241 | -0.086 | +1.081 | -0.469 | +0.92 | +0.089 |
| **P04. PGC-1a / NRF1 Biogenesis** | +0.007 | -0.009 | -0.529 | +0.100 | +0.129 | -0.380 | +0.37 | +0.106 |
| **P05. mTORC1 Anabolic Engine** | -0.156 | -0.141 | -1.576 | +0.033 | +0.220 | -0.484 | +0.84 | +0.099 |
| **P06. AMPK / REDD1 Crisis Brake** | -0.079 | -0.200 | -1.231 | -0.110 | +0.083 | -0.678 | +0.42 | +0.175 |
| **P07. MYC / E2F / FOXM1 Biomass** | -0.229 | -0.203 | -1.161 | +0.344 | +2.370 | -0.704 | +0.71 | +0.120 |
| **P08. HIF-1a / PDK Warburg Gate** | +0.037 | +0.007 | -1.323 | -0.345 | +0.685 | -0.051 | +0.38 | -0.075 |
| **P09a. PARP9-14 / CD38 NAD+ Drain** | +2.125 | +1.265 | -1.833 | +0.260 | +1.937 | +2.029 | +0.15 | -2.623 |
| **P09b. NMNAT / SIRT3 NAD+ Shield** | -0.180 | -0.201 | -1.200 | -0.048 | +0.388 | -1.001 | +0.44 | +0.049 |
| **P10. ISR / PKR / ATF4 Brake** | +0.158 | +0.091 | -1.770 | -0.176 | +1.025 | -0.044 | +0.42 | +0.265 |

### The 8-Enzyme Mito->Cytosol->Mito Heme Loop, [Fe-S] & IMM Power Cables
| Gene | Mechanistic Step | `rho_OX` | `q_BH` | RNA_Resp | HSV-1 | EBV | Bacteria | SARS2-S16 | RuxDelta |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **ALAS1** | 1. Mito Matrix (Gly+SucCoA->ALA) | **+0.57** | `6.97e-03` | -0.03 | -0.56 | +3.38 | +0.26 | -0.74 | +0.07 |
| **ALAD** | 2. Cytosol (ALA->PBG) | **+0.73** | `1.92e-04` | -0.33 | -2.04 | +0.47 | -1.14 | -1.22 | +0.23 |
| **HMBS** | 3. Cytosol (PBG->HMB) | **+0.46** | `3.16e-02` | -0.38 | +0.10 | +2.49 | -1.07 | -1.02 | +0.33 |
| **UROS** | 4. Cytosol (HMB->UroIII) | **+0.86** | `7.46e-07` | -0.18 | -2.04 | +0.98 | -1.01 | -1.51 | +0.12 |
| **UROD** | 5. Cytosol (UroIII->CoproIII) | **+0.98** | `4.26e-14` | -0.24 | -1.58 | +1.50 | -0.58 | -0.64 | +0.10 |
| **CPOX** | 6. Mito IMS (CoproIII->ProtogenIX) | **+0.56** | `6.97e-03` | -0.22 | -1.37 | +3.92 | -1.48 | -0.60 | +0.27 |
| **PPOX** | 7. Mito IMM (ProtogenIX->ProtoIX) | **+0.56** | `6.97e-03` | -0.42 | -1.04 | -0.22 | -1.02 | -0.32 | +0.13 |
| **FECH** | 8. Mito Matrix (Fe2+ -> HEME) | **+0.69** | `6.24e-04` | -0.26 | -1.72 | +1.53 | -1.28 | -1.63 | +0.34 |
| **HMOX1** | Catabolism (Heme Oxygenase 1) | **+0.66** | `1.14e-03` | -0.01 | -1.15 | +1.28 | -2.15 | -0.22 | -0.56 |
| **STOML2** | IMM Cardiolipin Supercomplex | **+0.98** | `4.26e-14` | -0.21 | -1.73 | +1.92 | -0.62 | -0.84 | +0.15 |
| **RNF5** | ER-MAM E3 Ligase (MAVS/STING) | **+0.95** | `4.27e-11` | -0.26 | -1.22 | +2.70 | -0.70 | +0.00 | +0.00 |
| **FXN** | Mito [Fe-S] Frataxin | **+0.86** | `7.46e-07` | -0.36 | -1.03 | +1.10 | -0.53 | -1.44 | +0.57 |
| **MPC1** | IMM Pyruvate Import Carrier 1 | **+0.58** | `6.65e-03` | -0.22 | -1.48 | -0.17 | -0.64 | -0.32 | +0.27 |
| **MPC2** | IMM Pyruvate Import Carrier 2 | **+0.79** | `2.52e-05` | -0.49 | -1.46 | +0.29 | -0.16 | -0.80 | -0.03 |
| **SLC25A1** | IMM Citrate Export (Lipids) | **+0.75** | `1.14e-04` | -0.29 | -1.52 | +0.94 | -0.41 | -1.41 | +0.33 |

### Top Non-Canonical-OXPHOS/MRP/mtRNA Master Switches Co-Collapsing with OXPHOS
| Rank | Gene | Description | `rho_OXPHOS` | `q_BH` | SARS2-S16 | RuxDelta | JAK-Indep? |
|---:|---|---|---:|---:|---:|---:|---|
| 1 | **STOML2** | stomatin like 2 | **+0.979** | `4.36e-11` | -0.84 | +0.15 | YES |
| 2 | **UROD** | uroporphyrinogen decarboxylase | **+0.977** | `4.36e-11` | -0.64 | +0.10 | YES |
| 3 | **DAD1** | defender against cell death 1 | **+0.974** | `8.69e-11` | -1.01 | +0.10 | YES |
| 4 | **SNRPC** | small nuclear ribonucleoprotein polypeptide C | **+0.974** | `8.69e-11` | -0.65 | +0.03 | YES |
| 5 | **ATP6V0E2** | ATPase H+ transporting V0 subunit e2 | **+0.973** | `1.06e-10` | -1.96 | +0.31 | YES |
| 6 | **TRAPPC2L** | trafficking protein particle complex subunit 2L | **+0.971** | `1.95e-10` | -1.50 | +0.38 | YES |
| 7 | **PSMC5** | proteasome 26S subunit, ATPase 5 | **+0.970** | `2.42e-10` | -1.04 | +0.10 | YES |
| 8 | **COMMD9** | COMM domain containing 9 | **+0.965** | `8.29e-10` | -1.13 | +0.05 | YES |
| 9 | **POLR2H** | RNA polymerase II, I and III subunit H | **+0.964** | `1.01e-09` | -0.12 | +0.24 | no |
| 10 | **NMRAL1** | NmrA like redox sensor 1 | **+0.963** | `1.12e-09` | -0.95 | -0.13 | YES |
| 11 | **PRPF31** | pre-mRNA processing factor 31 | **+0.963** | `1.12e-09` | -1.00 | +0.09 | YES |
| 12 | **ATG4B** | autophagy related 4B cysteine peptidase | **+0.962** | `1.37e-09` | +0.34 | -0.23 | up (+S16) |

### Inducible-Safe Genome-Wide Virus vs Bacteria Discriminators (`ACOD1` True Genome-Wide Rank: **`#2`**)
| Rank | Gene | Description | Med Virus | Med Bacteria | `Delta(B-V)` | `r_rb` | Exact `p` |
|---:|---|---|---:|---:|---:|---:|---:|
| 1 | **SLAMF1** | signaling lymphocytic activation molecule family | +0.01 | +7.98 | **+7.98** | -1.000 | `8.66e-03` |
| 2 | **ACOD1** | aconitate decarboxylase 1 | +0.00 | +7.22 | **+7.22** | -1.000 | `8.66e-03` |
| 3 | **CCR7** | C-C motif chemokine receptor 7 | -0.28 | +6.94 | **+7.22** | -1.000 | `8.66e-03` |
| 4 | **TNIP3** | TNFAIP3 interacting protein 3 | +0.23 | +6.86 | **+6.63** | -1.000 | `8.66e-03` |
| 5 | **INHBA** | inhibin subunit beta A | +0.24 | +6.76 | **+6.52** | -1.000 | `8.66e-03` |
| 6 | **PTGS2** | prostaglandin-endoperoxide synthase 2 | +0.40 | +6.53 | **+6.13** | -1.000 | `8.66e-03` |
| 7 | **IL2RA** | interleukin 2 receptor subunit alpha | +0.00 | +6.02 | **+6.02** | -1.000 | `8.66e-03` |
| 8 | **SOCS3** | suppressor of cytokine signaling 3 | +0.61 | +6.61 | **+5.99** | -1.000 | `8.66e-03` |
| 9 | **CCL20** | C-C motif chemokine ligand 20 | +0.82 | +6.70 | **+5.87** | -1.000 | `8.66e-03` |
| 10 | **TM4SF1** | transmembrane 4 L six family member 1 | -0.35 | +5.51 | **+5.86** | -1.000 | `8.66e-03` |

### 4-Axis Quantitative Biological Autonomy Spectrum ('Are Viruses Alive?', Zero-Parameter `p = 0`)
| Biological Class | `n` | Hardware Pillars (`ATP/Rib/tRNA/aaRS/Pol`) | Med Length (bp) | Med `CpG O/E` | Med `PR2-ok` % |
|---|---:|---|---:|---:|---:|
| **Autonomous_Bacteria** | 5 | **`5/5`** | 100,000 | 1.161 | 85.0% |
| **Intracell_Rickettsia** | 1 | **`5/5`** | 100,000 | 0.727 | 79.2% |
| **Endosymbiont_mtDNA** | 3 | **`3/5`** | 69,034 | 0.771 | 98.7% |
| **Giant_dsDNA_Virus** | 1 | **`1/5`** | 1,181,549 | 0.774 | 99.2% |
| **Nuclear_dsDNA_Herpes** | 6 | **`1/5`** | 153,448 | 1.034 | 83.8% |
| **Small_Viral_Genomes** | 9 | **`0-1/5`** | 9,181 | 0.452 | 58.1% |
- **`Bacteria_vs_SmallViruses_CpG`:** `1.138` (`n=6`) vs `0.452` (`n=9`), `r_rb=+0.963`, Exact MW **`p=7.99e-04`**
- **`Bacteria_vs_SmallViruses_PR2`:** `82.063` (`n=6`) vs `58.132` (`n=9`), `r_rb=+1.000`, Exact MW **`p=4.00e-04`**
- **`LargeHerpes_vs_SmallViruses_CpG`:** `1.034` (`n=6`) vs `0.452` (`n=9`), `r_rb=+0.963`, Exact MW **`p=7.99e-04`**
- **`LargeHerpes_vs_SmallViruses_PR2`:** `83.835` (`n=6`) vs `58.132` (`n=9`), `r_rb=+1.000`, Exact MW **`p=4.00e-04`**

## Track H19 — Virus-Free Causal Perturbation & Phenocopy Validation (`Homo sapiens` NCBI `GRCh38.p13`)
- **Live Virus-Free Perturbation Cohorts Audited:** `4` (GSE192760, GSE213976, GSE84631, GSE161733) -> **`9`** matched contrasts.
- **Causal Summary:** `NucOXPHOS < -0.1`: `4/9` | `ATF4` Retrograde ISR Up (`> +0.2`): `5/9` | `ALAS1` Heme Feedback Up (`> +0.2`): `2/9`.

### Virus-Free Perturbations Across Key Bioenergetic Axes (`log2FC` vs Vehicle/Mock)
| Perturbation (`n`) | `chrM-13` | `NucOX` | `P01 Heme` | `P02 Fe-S` | `P08 HIF/Warb` | `P09a PARP` | `P10 ISR` | `ALAS1` | `UROD` | `ATF4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **GSE192760:GSTZ1_KO_Succinylacetone** (3v3) | -0.56 | **-0.38** | -0.36 | -0.31 | +1.05 | +0.25 | -0.02 | +0.00 | -0.63 | -0.77 |
| **GSE213976:IMT1_POLRMT_Block** (3v1) | +0.04 | **+0.17** | +0.15 | +0.14 | +0.20 | +0.20 | +0.05 | +0.14 | +0.23 | +0.12 |
| **GSE84631:Doxycycline_Mitorib** (1v2) | -0.76 | **-0.03** | +0.10 | +0.09 | +0.14 | -0.16 | +0.89 | +0.05 | +0.00 | +1.08 |
| **GSE84631:Actinonin_mtRNA** (2v2) | -0.05 | **-0.19** | +0.17 | +0.13 | -0.20 | -0.15 | +1.52 | +0.16 | -0.10 | +1.12 |
| **GSE84631:MitoBloCK6_Import** (2v2) | +0.15 | **-0.06** | -0.10 | -0.27 | -0.00 | -0.09 | +0.27 | +0.66 | -0.09 | +0.11 |
| **GSE84631:FCCP_Uncoupler** (2v2) | -1.04 | **-0.14** | +0.22 | +0.15 | -0.26 | -0.09 | +0.73 | +0.20 | -0.10 | +0.73 |
| **GSE161733:siCAD_Pyrimidine_KD** (3v3) | +0.08 | **+0.04** | +0.07 | +0.09 | +0.12 | -0.02 | -0.02 | -0.14 | +0.14 | -0.32 |
| **GSE161733:ddC_mtDNA_POLG_Block** (3v3) | -2.36 | **-0.08** | -0.37 | -0.09 | +0.20 | -0.35 | -0.13 | -0.08 | -0.69 | +0.81 |
| **GSE161733:siCAD_plus_ddC_Double** (3v3) | -2.52 | **-0.13** | -0.24 | -0.04 | +0.28 | -0.33 | -0.04 | +0.09 | -0.52 | +0.83 |

### IFN-Free 10-Axis Phenocopy Cosine Similarity + 9-Axis Sensitivity (`no-P08`) & Sign Agreement
| Perturbation | **RNA_Resp** | **Influenza_A** | **Herpes_HSV1** | **Herpes_HCMV** | **Herpes_EBV** | **Bacteria_Pure** | `RNA_Resp` (9-ax no-P08 / Signs) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **GSE192760:GSTZ1_KO_Succinylacetone** | +0.52 | +0.45 | +0.13 | -0.53 | -0.21 | +0.40 | +0.86 (9/10) |
| **GSE213976:IMT1_POLRMT_Block** | -0.71 | -0.73 | -0.90 | -0.19 | +0.83 | -0.76 | -0.85 (3/10) |
| **GSE84631:Doxycycline_Mitorib** | +0.11 | -0.02 | -0.58 | -0.29 | +0.48 | -0.24 | +0.10 (5/10) |
| **GSE84631:Actinonin_mtRNA** | +0.11 | +0.01 | -0.47 | -0.18 | +0.39 | -0.19 | +0.12 (3/10) |
| **GSE84631:MitoBloCK6_Import** | +0.60 | +0.61 | +0.40 | -0.45 | -0.44 | +0.62 | +0.60 (8/10) |
| **GSE84631:FCCP_Uncoupler** | -0.23 | -0.33 | -0.63 | +0.15 | +0.60 | -0.51 | -0.23 (3/10) |
| **GSE161733:siCAD_Pyrimidine_KD** | -0.61 | -0.63 | -0.66 | -0.31 | +0.42 | -0.59 | -0.69 (1/10) |
| **GSE161733:ddC_mtDNA_POLG_Block** | +0.45 | +0.26 | +0.16 | -0.10 | -0.46 | +0.30 | +0.46 (7/10) |
| **GSE161733:siCAD_plus_ddC_Double** | +0.35 | +0.12 | -0.07 | -0.46 | -0.31 | +0.08 | +0.38 (7/10) |
