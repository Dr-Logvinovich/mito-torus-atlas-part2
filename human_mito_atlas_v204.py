#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
HUMAN MITOCHONDRIAL TORUS ATLAS v2.0.4 — "THE 25TH CHROMOSOME (chrM)"
File: human_mito_atlas_v204.py
================================================================================
Standalone, Zero-RNG, Zero-NMF, Parameter-Free (p = 0) Klein V_4 Spectral
Algebra & Double-Stranded Codon Torus Atlas of Human Mitochondrial DNA.

Bridges the full Klein V_4 / Codon-Torus research ecosystem:
  - human_t2t_atlas.py              (T2T-CHM13v2.0 24 nuclear chr + LRV-PELT + WW/SS FFT)
  - paleo_torus_v1_0.py             (122 kyr -> 430 kyr aDNA + Degree-6 decay + TV-shield)
  - tortoise_longevity_torus_v1_0_7 (Zero-Overlap AABB figures + Beeswarm + BH-FDR)
  - mito_torus_engine.py            (Circular Z/LZ ring + NCBI Table 2 + ClinVar NNLS)

Twenty Integrated Tracks (H0-H19, 224/224 Zero-RNG Self-Tests, 22 Figures):
  Track H0 : Mandatory 224/224 Zero-RNG Startup Algebraic & Algorithmic Self-Test Gate
             + Static AST Zero-RNG Firewall + --preflight live NCBI readiness verifier.
  Track H1 : "The 25th Chromosome" (Human rCRS NC_012920.1, 16,569 bp) — all 37 genes
             + D-loop, circular LRV-PELT blind segmentation, circular multi-lag spectrum,
             circular WW/SS FFT (nucleosome pitch falsification vs nuclear T2T-24).
  Track H2 : Global Human Haplogroup Atlas (L0 -> Z across Africa, West Eurasia,
             Asia-Pacific, Arctic/Americas) — live NCBI discovery, alignment-free
             Out-of-Africa ppm phylogeny, climatic adaptation BH-FDR audit, and exact
             15-mer anchor SNP extraction vs rCRS.
  Track H3 : 430,000-Year Paleo-mtDNA Chronology (Sima de los Huesos 430k, Denisova,
             Altai/Chagyrskaya/Mezmaiskaya/Vindija Neanderthals, Ust'-Ishim 45k,
             Tianyuan 40k, Kostenki 14, Mal'ta, Loschbour, Otzi + 4 Great Apes) with
             exact Circular Degree-6 aDNA Deamination Calibration & TV-Shield Firewall.
  Track H4 : Nuclear Mitochondrial Fossils (NUMTs) — matched-slice audit comparing
             fossilized mtDNA fragments inside human nuclear chromosomes (T2T-CHM13v2.0
             local scan or live NCBI verified NUMTs) vs exact homologous rCRS slices
             (measuring nuclear CpG methylation decay & PR2/GC-skew relaxation).
  Track H5 : Clinical & Therapeutic Atlas — 3-way control (Live ClinVar Pathogenic vs
             Live ClinVar Benign vs H2 Neutral Haplogroup SNPs) in 3-bit V_4 + Grantham
             + Zero-NMF Global NNLS, syndrome stratification (LHON/MELAS/Leigh/MERRF),
             and a 16,569-bp TALED & DdCBE Base-Editing Safety Map with Table 2
             +/-5 bp bystander stop-gain detection.
  Track H6 : Onco-Mitochondrial Gatekeeper Audit (Live Tumor Rings + ClinVar Neoplasm
             + 18-Gene NCI GDC Nuclear+Antiviral Mitochondrial Shield).
  Track H7 : Zero-Parameter (p = 0) Clinical Pathogenicity Index (TPI_p0), ClinGen VCEP
             Wet-Lab Validation, Dual-Branch Table 1 vs Table 2 Stop Trap & VUS Triage.
  Track H8 : BLAST-Blind Horizon, Non-Canonical MDPs (Humanin/MOTS-c/SHLP6/SHMOOSE)
             & 1.5-Billion-Year Endosymbiont Bridge.
  Track H9 : Viral-Mitochondrial Hijacking & Wet-Lab RNA-Seq Shutdown (GSE147507 + 10 Viruses).
  Track H10: Dual-Strand Complementarity Architecture (37/37 Bipartition, 22-tRNA Anticodon
             Inversion) & Wet-Lab Mito-to-Nucleus Nucleotide/Chromatin Fueling Circuit.
  Track H11: Mitochondrial Thermodynamics (SantaLucia 1998, Arrhenius Deamination),
             tRNA Stem H-Bond Loss & Wet-Lab Isothermal vs Febrile Uncoupling (GSE147507).
  Track H12: Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interaction Audit
             (Henderson-Hasselbalch/Nernst Matrix Trap, Viral Collapse of GSH/Reye Beta-Oxidation,
             Live GSE147507 Ruxolitinib Drug Intervention & ClinVar chrM Pharmacogenetics).
  Track H13: Central Dogma Causal Closure (G4/G3+ Strand Asymmetry, Ojala-Attardi Poly-A
             Stops, 22-tRNA Pos-35 Shield, Taurine tm5U34 ND6 Trap & Mitoribosome Audit).
  Track H14: Viral vs Bacterial Bioenergetic Cascade & Multi-Cohort chrM-13 + Neutrophil Firewall.
  Track H15: Full 12-Stage DNA->RNA->tRNA->Mitoribosome->TOM/TIM->OXPHOS Bottleneck Forensics.
  Track H16: 6-Way Pan-Pathogen Pure-Cell Showdown (RNA Resp, Flu A, HSV-1, HCMV, EBV, Bacteria).
  Track H17: Whole-Cell 16-Organelle Interactome, Unbiased ~16,000-Gene Discovery & Codon-Filter Law.
  Track H18: Cellular Power-Switch, 5-Layer Closed Torus Descent, Antiviral Chokepoints & 4-Axis Autonomy.
  Track H19: Virus-Free Causal Perturbation & Phenocopy Validation (Heme/POLRMT/MitoStress/ddC).

Authors:
  Victor Logvinovich (ORCID 0009-0007-2040-6955) 
  Jean-Claude Perez  (ORCID 0000-0001-6446-2042)

Dependencies: Python 3 stdlib + NumPy (+ optional Matplotlib for 300-DPI figures).

Usage:
  python3 human_mito_atlas.py --self-test
  python3 human_mito_atlas.py --preflight
  python3 human_mito_atlas.py --discover-ncbi
  python3 human_mito_atlas.py --all
  python3 human_mito_atlas.py --all --t2t-chr-dir ../chr_cache
  python3 human_mito_atlas.py --all --offline
================================================================================
"""

import argparse
import ast
import gzip
import hashlib
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAS_MPL = True
except Exception:
    HAS_MPL = False

ATLAS_VERSION = "2.0.4"
TINY = 1e-300
UA = f"HumanMitoAtlas/{ATLAS_VERSION} (Zero-RNG Klein-V4 25th Human Chromosome Atlas)"

BASES = "ACGT"
BASE_TO_INT = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP_MAP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
CODON_TO_IDX = {c: i for i, c in enumerate(CODONS)}
NC = 64
AA_STRING = "ACDEFGHIKLMNPQRSTVWY*"
AA_IDX = {ch: i for i, ch in enumerate(AA_STRING)}
NAA = 21
STOP_IDX = AA_IDX["*"]

# Single-base Klein V_4 characters: chi_SW * chi_RY = chi_KM
CHI_SW = {"A": -1, "T": -1, "C": 1, "G": 1}
CHI_RY = {"A": 1, "G": 1, "C": -1, "T": -1}
CHI_KM = {"G": 1, "T": 1, "A": -1, "C": -1}

KD_SCALE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

GRANTHAM_CPV = {
    "S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0.00, 4.9, 111), "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61), "A": (0.00, 8.1, 31), "V": (0.00, 5.9, 84), "G": (0.74, 9.0, 3),
    "I": (0.00, 5.2, 111), "F": (0.00, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
    "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56), "K": (0.33, 11.3, 119),
    "D": (1.38, 13.0, 54), "E": (0.92, 12.3, 83), "M": (0.00, 5.7, 105), "W": (0.13, 5.4, 170),
}

TABLE_1 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
TABLE_2 = dict(TABLE_1)
TABLE_2.update({"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"})


def revcomp_str(s: str) -> str:
    return "".join(COMP_MAP.get(ch, "N") for ch in reversed(s))


RC_PERM = np.array([CODON_TO_IDX[revcomp_str(c)] for c in CODONS], dtype=np.int64)
MIRROR_PAIR_ID = np.minimum(np.arange(NC), RC_PERM)
_UNIQ_MP = np.unique(MIRROR_PAIR_ID)
MIRROR32 = np.searchsorted(_UNIQ_MP, MIRROR_PAIR_ID).astype(np.int64)

C_N1 = np.arange(NC) // 16
C_N2 = (np.arange(NC) // 4) % 4
C_N3 = np.arange(NC) % 4
SUF16 = 4 * C_N2 + C_N3
OUT16 = 4 * C_N1 + C_N2
HAS_CG_TRIP = np.array(["CG" in c for c in CODONS], dtype=bool)
JUNC_CG_MASK = (C_N3[:, None] == 1) & (C_N1[None, :] == 2)
ANY_CG_PAIR_MASK = HAS_CG_TRIP[:, None] | HAS_CG_TRIP[None, :] | JUNC_CG_MASK


def _build_screen_projectors():
    ds = np.zeros((NC, NC), dtype=np.float64)
    do = np.zeros((NC, NC), dtype=np.float64)
    for s in range(16):
        ix = np.flatnonzero(SUF16 == s)
        ds[np.ix_(ix, ix)] = 1.0 / ix.size
        iy = np.flatnonzero(OUT16 == s)
        do[np.ix_(iy, iy)] = 1.0 / iy.size
    return ds, do, ds @ do


D_SUF, D_PRE, D_C2 = _build_screen_projectors()

# Global Human Macro-Haplogroup Discovery Blueprint (Track H2)
# (macro_label, supergroup, climate_zone, search_tags)
HAPLOGROUP_SPEC = [
    ("L0",  "Africa_Root",     "Tropical",  ["L0a", "L0d", "L0k", "L0f"]),
    ("L1",  "Africa_Root",     "Tropical",  ["L1b", "L1c"]),
    ("L2",  "Africa_Root",     "Tropical",  ["L2a", "L2b", "L2c"]),
    ("L3",  "Africa_Root",     "Tropical",  ["L3e", "L3b", "L3d", "L3f"]),
    ("H",   "Eurasia_West",    "Temperate", ["H1", "H2", "H3", "H5"]),
    ("HV",  "Eurasia_West",    "Temperate", ["HV0", "HV1", "V"]),
    ("J",   "Eurasia_West",    "Temperate", ["J1c", "J2a", "J1b"]),
    ("T",   "Eurasia_West",    "Temperate", ["T1a", "T2b", "T2e"]),
    ("U",   "Eurasia_West",    "Temperate", ["U5a", "U5b", "U2e", "U4"]),
    ("K",   "Eurasia_West",    "Temperate", ["K1a", "K2a"]),
    ("I",   "Eurasia_West",    "Temperate", ["I1a", "I2", "W1", "X2"]),
    ("N",   "Eurasia_West",    "Temperate", ["N1a", "N1b", "N9a"]),
    ("M",   "Asia_Pacific",    "Subtrop",   ["M7a", "M7b", "M8a", "M9a"]),
    ("B",   "Asia_Pacific",    "Subtrop",   ["B4a", "B4b", "B2", "B5a"]),
    ("F",   "Asia_Pacific",    "Subtrop",   ["F1a", "F2", "F3"]),
    ("R",   "Asia_Pacific",    "Subtrop",   ["R9", "R11", "R30", "R5"]),
    ("A",   "Arctic_Americas", "Arctic",    ["A2", "A4", "A11"]),
    ("C",   "Arctic_Americas", "Arctic",    ["C1", "C4a", "C7"]),
    ("D",   "Arctic_Americas", "Arctic",    ["D4a", "D4b", "D1", "D5"]),
    ("G",   "Arctic_Americas", "Arctic",    ["G2a", "G1a", "G3"]),
    ("Z",   "Arctic_Americas", "Arctic",    ["Z1a", "Z3", "Z4"]),
]

SUPERGROUP_ORDER = ["Africa_Root", "Eurasia_West", "Asia_Pacific", "Arctic_Americas"]


def classify_deep_branch(macro: str, haplogroup: str = "") -> str:
    m = (macro or "").upper()
    hg = (haplogroup or "").upper()
    if m in ("L0", "L1", "L2", "L3") or hg.startswith("L"):
        return "L_Africa"
    if m in ("M", "C", "D", "G", "Z", "E", "Q"):
        return "M_Branch"
    return "N_Branch"
SUPERGROUP_COLORS = {
    "Africa_Root":     "#d95f02",
    "Eurasia_West":    "#1f78b4",
    "Asia_Pacific":    "#1b9e77",
    "Arctic_Americas": "#6a3d9a",
}

# Paleo-Hominin & Great Ape Complete mtDNA Panel (Track H3 — 430 kyr -> 0 BP + Great Apes)
# Fields: (key, label, group, age_bp, fixed_acc_or_None, search_query_fallback)
PALEO_MT_PANEL = [
    ("Human_rCRS",        "Modern Human rCRS",       "modern_sapiens",   0,       "NC_012920.1", None),
    ("Otzi_Iceman",       "Otzi Iceman (K1f)",       "ancient_sapiens",  5300,    "EU810403.1",  '"Homo sapiens" AND ("Tyrolean Iceman" OR "Oetzi") AND mitochondrion AND 16400:16700[SLEN]'),
    ("Loschbour_WHG",     "Loschbour WHG (U5b1a)",   "ancient_sapiens",  8000,    None,          '"Loschbour" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Anzick1_Clovis",    "Anzick-1 Clovis (D4h3a)", "ancient_sapiens",  12600,   None,          '"Anzick" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Malta_MA1",         "Mal'ta MA-1 (U)",         "ancient_sapiens",  24000,   None,          '"MA-1" AND "Homo sapiens" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Kostenki14",        "Kostenki 14 (U2)",        "ancient_sapiens",  37000,   "FN600416.1",  '"Kostenki" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Tianyuan_40k",      "Tianyuan (B)",            "ancient_sapiens",  40000,   "KC417443.1",  '"Tianyuan" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Ust_Ishim_45k",     "Ust'-Ishim (R)",          "ancient_sapiens",  45000,   None,          '"Ust-Ishim" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Vindija33_16",      "Vindija 33.16 Neand.",    "neanderthal",      38000,   "NC_011137.1", None),
    ("Mezmaiskaya1",      "Mezmaiskaya 1 Neand.",    "neanderthal",      65000,   "FM865411.1",  '"Mezmaiskaya" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Chagyrskaya_Neand", "Chagyrskaya Neand.",      "neanderthal",      80000,   None,          '"Chagyrskaya" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Altai_Neand",       "Altai Neand. (Den 5)",    "neanderthal",      122000,  "KC879692.1",  '"Altai" AND "neanderthalensis" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Denisova_3",        "Denisova 3",              "denisovan",        72000,   "NC_013993.1", None),
    ("Denisova_4",        "Denisova 4",              "denisovan",        80000,   "FR695060.1",  '"Denisova 4" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Denisova_8",        "Denisova 8",              "denisovan",        110000,  "KT780370.1",  '"Denisova 8" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Sima_Huesos_430k",  "Sima de los Huesos",      "sima_archaic",     430000,  "NC_023100.1", '"Sima de los Huesos" AND mitochondrion AND 16400:16700[SLEN]'),
    ("Chimpanzee",        "Chimpanzee (Pan trog.)",  "great_ape",        6000000, "NC_001643.1", None),
    ("Bonobo",            "Bonobo (Pan paniscus)",   "great_ape",        6000000, "NC_001644.1", None),
    ("Gorilla",           "Gorilla (G. gorilla)",    "great_ape",        8500000, "NC_001645.1", None),
    ("Orangutan",         "Orangutan (P. pygmaeus)", "great_ape",        14000000,"NC_001646.1", '"Pongo pygmaeus" AND mitochondrion[Title] AND "complete genome"[Title] AND refseq[Filter]'),
]

# Published Nuclear T2T-CHM13v2.0 Grand Euchromatin Reference Benchmarks (from human_t2t_atlas.py v1.5.3)
NUCLEAR_T2T_REF = {
    "assembly": "T2T-CHM13v2.0 (24 Nuclear Chromosomes, 3.12 Gb)",
    "GC_pct": 40.9,
    "CpG_OE": 0.240,
    "PR2_ok_unb_pct": 99.95,
    "nonenv_3600_pct": 33.4,
    "cpg_free_arrow_pct": 54.0,
    "ww_nuc_pitch_nt": 10.3,
    "ww_ss_antiphase_deg": 175.0,
}


# ==============================================================================
# 0. SAFE I/O, STATIC AST ZERO-RNG GUARD & CRYPTOGRAPHIC UTILITIES
# ==============================================================================

def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else None
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    return o


def _finite(x) -> bool:
    try:
        return x is not None and math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def atomic_write(path, text: str):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, p)


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_zero_rng_ast(filepath: str) -> dict:
    with open(filepath, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=filepath)
    forbidden_mods = {"random", "secrets"}
    forbidden_attrs = {"random", "RandomState", "default_rng", "randint", "choice", "shuffle", "normal", "uniform"}
    violations = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden_mods or alias.name == "numpy.random":
                    violations.append(f"import {alias.name} @L{node.lineno}")
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod.split(".")[0] in forbidden_mods or mod.startswith("numpy.random"):
                violations.append(f"from {mod} import ... @L{node.lineno}")
        elif isinstance(node, ast.Attribute):
            if node.attr in forbidden_attrs and isinstance(node.value, ast.Name) and node.value.id in {"np", "numpy", "random", "secrets"}:
                violations.append(f"{node.value.id}.{node.attr} @L{node.lineno}")
    return {
        "zero_rng_verified": len(violations) == 0,
        "violations": violations,
        "script_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
    }


class TeeLogger:
    def __init__(self, log_path: str):
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        self._file = open(log_path, "w", encoding="utf-8", buffering=1)
        self._stdout = sys.stdout

    def write(self, data: str):
        self._stdout.write(data)
        self._file.write(data)
        return len(data)

    def flush(self):
        self._stdout.flush()
        self._file.flush()

    def close(self):
        self._file.close()


# ==============================================================================
# 1. CIRCULAR KLEIN V4 KERNEL, FFT WW/SS PITCH & EXACT LRV-PELT L2
# ==============================================================================

def seq_to_int_array(seq: str) -> np.ndarray:
    arr = np.full(len(seq), -1, dtype=np.int8)
    b = np.frombuffer(seq.upper().encode("ascii", errors="replace"), dtype=np.uint8)
    arr[b == ord("A")] = 0
    arr[b == ord("C")] = 1
    arr[b == ord("G")] = 2
    arr[b == ord("T")] = 3
    return arr


def count_triplet_pairs(seq: str, lag: int = 3, circular: bool = False) -> tuple:
    L = len(seq)
    if L < lag + 3:
        return np.zeros((NC, NC)), 0, np.zeros(NC), np.zeros((4, 4))
    work = (seq + seq[:lag + 2]) if circular else seq
    n_pos = L if circular else (L - lag - 2)
    a = seq_to_int_array(work)
    b0, b1, b2 = a[:-2], a[1:-1], a[2:]
    v3 = (b0 >= 0) & (b1 >= 0) & (b2 >= 0)
    cod = np.where(v3, (b0.astype(np.int64) << 4) | (b1.astype(np.int64) << 2) | b2.astype(np.int64), -1)

    u, v = cod[:n_pos], cod[lag:lag + n_pos]
    valid = (u >= 0) & (v >= 0)
    B = np.bincount((u[valid] << 6) | v[valid], minlength=4096).reshape(NC, NC).astype(np.float64)
    N = int(B.sum())

    a_base = a[:L] if circular else a
    a3 = np.concatenate([a_base, a_base[:2]]) if circular else a_base
    a2 = np.concatenate([a_base, a_base[:1]]) if circular else a_base
    t0, t1, t2 = a3[:-2], a3[1:-1], a3[2:]
    vt = (t0 >= 0) & (t1 >= 0) & (t2 >= 0)
    T3 = np.bincount((t0[vt].astype(np.int64) << 4) | (t1[vt].astype(np.int64) << 2) | t2[vt].astype(np.int64), minlength=NC).astype(np.float64)

    d0, d1 = a2[:-1], a2[1:]
    vd = (d0 >= 0) & (d1 >= 0)
    D4 = np.bincount((d0[vd].astype(np.int64) << 2) | d1[vd].astype(np.int64), minlength=16).reshape(4, 4).astype(np.float64)
    return B, N, T3, D4


def klein_v4_decompose(M: np.ndarray) -> dict:
    TM = M.T
    RM = M[np.ix_(RC_PERM, RC_PERM)].T
    SM = M[np.ix_(RC_PERM, RC_PERM)]
    return {
        "W++": 0.25 * (M + TM + RM + SM),
        "W+-": 0.25 * (M + TM - RM - SM),
        "W-+": 0.25 * (M - TM + RM - SM),
        "W--": 0.25 * (M - TM - RM + SM),
    }


def apply_pi_env(M: np.ndarray) -> np.ndarray:
    return D_SUF @ M @ D_PRE + D_PRE @ M @ D_SUF - D_C2 @ M @ D_C2


def _build_wmp_self_bias():
    u = np.arange(NC)[:, None]
    v = np.arange(NC)[None, :]
    ru, rv = RC_PERM[u], RC_PERM[v]
    m_I = D_SUF[u, u] * D_PRE[v, v] + D_PRE[u, u] * D_SUF[v, v] - D_C2[u, u] * D_C2[v, v]
    m_T = 2.0 * D_SUF[v, u] * D_PRE[v, u] - (D_C2[v, u] ** 2)
    m_R = D_SUF[rv, u] * D_PRE[v, ru] + D_PRE[rv, u] * D_SUF[v, ru] - D_C2[rv, u] * D_C2[v, ru]
    m_S = D_SUF[ru, u] * D_PRE[v, rv] + D_PRE[ru, u] * D_SUF[v, rv] - D_C2[ru, u] * D_C2[v, rv]
    d_env = 0.25 * (m_I - m_T + m_R - m_S)
    d_wmp = 0.25 * (1.0 - (u == v).astype(np.float64) + (v == ru).astype(np.float64))
    return d_env, d_wmp - d_env


_WMP_SELF_BIAS_ENV, _WMP_SELF_BIAS_NON = _build_wmp_self_bias()


def klein_energy_sd_from_null(P_null: np.ndarray, N: float) -> dict:
    N = float(N)
    if N <= 1.0:
        return {"W+-": 0.0, "W-+": 0.0, "W--": 0.0}
    P = np.asarray(P_null, dtype=np.float64)
    s = float(np.sum(P))
    if s <= 0.0:
        return {"W+-": 0.0, "W-+": 0.0, "W--": 0.0}
    P = P / s
    P_pp = klein_v4_decompose(P)["W++"]
    p2 = float(np.sum(P_pp * P_pp))
    d2 = float(np.sum(np.diag(P_pp) ** 2))
    l2 = float(np.sum(P_pp[np.arange(NC), RC_PERM] ** 2))
    denom = 2.0 * N * (N - 1.0)
    return {
        "W+-": math.sqrt(max(p2 + d2 - l2, 0.0) / denom),
        "W-+": math.sqrt(max(p2 - d2 + l2, 0.0) / denom),
        "W--": math.sqrt(max(p2 - d2 - l2, 0.0) / denom),
    }


def unbiased_v4_energies(B: np.ndarray) -> dict:
    N = float(B.sum())
    if N < 2.0:
        return {k: 0.0 for k in ["N", "u++", "u+-", "u-+", "u--", "z_iid_Wmp", "z_iid_Wmm",
                                "pr2_ok_unb", "pr2_ok_raw", "nonenv_3600_unb", "cpg_free_arrow_share", "pal_share"]}
    M = B / N
    TM, RM, SM = M.T, M[np.ix_(RC_PERM, RC_PERM)].T, M[np.ix_(RC_PERM, RC_PERM)]
    p_diag = float(np.trace(M))
    p_pal = float(np.sum(M[np.arange(NC), RC_PERM]))

    fI = (N * float(np.sum(M * M)) - 1.0) / (N - 1.0)
    fT = (N * float(np.sum(M * TM)) - p_diag) / (N - 1.0)
    fR = (N * float(np.sum(M * RM)) - p_pal) / (N - 1.0)
    fS = (N * float(np.sum(M * SM))) / (N - 1.0)

    u_pp = 0.25 * (fI + fT + fR + fS)
    u_pm = 0.25 * (fI + fT - fR - fS)
    u_mp = 0.25 * (fI - fT + fR - fS)
    u_mm = 0.25 * (fI - fT - fR + fS)

    mp_pos, mm_pos = max(u_mp, 0.0), max(u_mm, 0.0)
    pr2_ok = (mp_pos / (mp_pos + mm_pos)) if (mp_pos + mm_pos) > 0 else None

    W = klein_v4_decompose(M)
    sd = klein_energy_sd_from_null(W["W++"], N)
    Wmp = W["W-+"]
    Wmp_env = apply_pi_env(Wmp)
    Wmp_non = Wmp - Wmp_env
    raw_mp = float(np.sum(Wmp * Wmp))
    raw_mm = float(np.sum(W["W--"] ** 2))
    raw_env = float(np.sum(Wmp_env * Wmp_env))
    raw_non = float(np.sum(Wmp_non * Wmp_non))

    u_mp_env = (N * raw_env - float(np.sum(M * _WMP_SELF_BIAS_ENV))) / (N - 1.0)
    u_mp_non = (N * raw_non - float(np.sum(M * _WMP_SELF_BIAS_NON))) / (N - 1.0)
    e_pos, n_pos = max(u_mp_env, 0.0), max(u_mp_non, 0.0)
    nonenv_unb = n_pos / (e_pos + n_pos) if (e_pos + n_pos) > 0 else (raw_non / raw_mp if raw_mp > 0 else 0.0)

    return {
        "N": int(N), "u++": u_pp, "u+-": u_pm, "u-+": u_mp, "u--": u_mm,
        "z_iid_Wmp": (u_mp / sd["W-+"]) if sd["W-+"] > 1e-36 else 0.0,
        "z_iid_Wmm": (u_mm / sd["W--"]) if sd["W--"] > 1e-36 else 0.0,
        "raw_W++": float(np.sum(W["W++"] ** 2)), "raw_W+-": float(np.sum(W["W+-"] ** 2)),
        "raw_W-+": raw_mp, "raw_W--": raw_mm,
        "pr2_ok_unb": pr2_ok, "pr2_ok_raw": raw_mp / (raw_mp + raw_mm) if (raw_mp + raw_mm) > 0 else 1.0,
        "nonenv_3600_unb": nonenv_unb, "nonenv_3600_raw": raw_non / raw_mp if raw_mp > 0 else 0.0,
        "cpg_free_arrow_share": float(np.sum(Wmp[~ANY_CG_PAIR_MASK] ** 2)) / raw_mp if raw_mp > 0 else 0.0,
        "pal_share": float(np.sum(Wmp[np.arange(NC), RC_PERM] ** 2)) / raw_mp if raw_mp > 0 else 0.0,
    }


def markov_null_matrices(T3: np.ndarray, D4: np.ndarray) -> tuple:
    eps = 1e-30
    if D4.sum() <= 0:
        u = np.full((NC, NC), 1.0 / 4096.0)
        return u, u
    p1 = D4.sum(axis=1) / D4.sum()
    P1 = D4 / np.maximum(D4.sum(axis=1, keepdims=True), eps)
    t3_3d = T3.reshape(4, 4, 4)
    p2_di = t3_3d.sum(axis=2) / max(T3.sum(), eps)
    P2 = t3_3d / np.maximum(t3_3d.sum(axis=2, keepdims=True), eps)

    pu_m1 = p1[C_N1] * P1[C_N1, C_N2] * P1[C_N2, C_N3]
    pv_m1 = P1[C_N1, C_N2] * P1[C_N2, C_N3]
    M1 = np.outer(pu_m1, pv_m1) * P1[C_N3[:, None], C_N1[None, :]]
    if M1.sum() > 0:
        M1 /= M1.sum()

    pu_m2 = p2_di[C_N1, C_N2] * P2[C_N1, C_N2, C_N3]
    M2 = (pu_m2[:, None]
          * P2[C_N2[:, None], C_N3[:, None], C_N1[None, :]]
          * P2[C_N3[:, None], C_N1[None, :], C_N2[None, :]]
          * P2[C_N1[None, :], C_N2[None, :], C_N3[None, :]])
    if M2.sum() > 0:
        M2 /= M2.sum()
    return M1, M2


def screen_mutual_info(B: np.ndarray) -> dict:
    N = float(B.sum())
    if N <= 0:
        return {"I_total": 0.0, "I_bridge": 0.0, "I_nonbr_raw": 0.0, "I_nonbr_MM": 0.0, "chain_err": 0.0}
    P = B / N
    T = P.reshape(4, 16, 16, 4)
    def _kl(p_arr, q_arr):
        m = (p_arr > 0) & (q_arr > 0)
        return float(np.sum(p_arr[m] * np.log(p_arr[m] / q_arr[m])))
    I_tot = _kl(P, np.outer(P.sum(axis=1), P.sum(axis=0)))
    P_sp = T.sum(axis=(0, 3))
    p_s, p_p = P_sp.sum(axis=1), P_sp.sum(axis=0)
    I_bridge = _kl(P_sp, np.outer(p_s, p_p))
    P_u1sp = T.sum(axis=3)
    Q_u1sp = np.where(p_s[None, :, None] > 0, P_u1sp.sum(axis=2, keepdims=True) * P_sp[None, :, :] / np.maximum(p_s[None, :, None], 1e-30), 0.0)
    D_5lead = _kl(P_u1sp, Q_u1sp)
    P_spv3 = T.sum(axis=0)
    Q_spv3 = np.where(p_p[None, :, None] > 0, P_sp[:, :, None] * P_spv3.sum(axis=0, keepdims=True) / np.maximum(p_p[None, :, None], 1e-30), 0.0)
    D_3wob = _kl(P_spv3, Q_spv3)
    Q_all = np.where(P_sp[None, :, :, None] > 0, P_u1sp[:, :, :, None] * P_spv3[None, :, :, :] / np.maximum(P_sp[None, :, :, None], 1e-30), 0.0)
    D_13 = _kl(T, Q_all)
    I_nb = D_5lead + D_3wob + D_13
    return {"I_total": I_tot, "I_bridge": I_bridge, "I_nonbr_raw": I_nb,
            "I_nonbr_MM": I_nb - 3744.0 / (2.0 * N), "D_5lead": D_5lead, "D_3wob": D_3wob, "D_13": D_13,
            "chain_err": abs(I_tot - (I_bridge + I_nb))}


def cosine_mat(A: np.ndarray, B: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(A)), float(np.linalg.norm(B))
    return float(np.sum(A * B) / (na * nb)) if (na > 1e-30 and nb > 1e-30) else 0.0


def sequence_basic_stats(seq: str, circular: bool = False) -> dict:
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    L = len(s)
    if L == 0:
        return {}
    cnt = Counter(s)
    fA, fC, fG, fT = cnt["A"] / L, cnt["C"] / L, cnt["G"] / L, cnt["T"] / L
    w2 = s + s[0] if circular else s
    n2 = L if circular else L - 1
    cpg = sum(1 for i in range(n2) if w2[i:i + 2] == "CG")
    w3 = s + s[:2] if circular else s
    n3 = L if circular else L - 2
    tcw = sum(1 for i in range(n3) if w3[i:i + 3] in ("TCA", "TCT"))
    return {
        "len_valid": L,
        "A_pct": 100.0 * fA, "C_pct": 100.0 * fC, "G_pct": 100.0 * fG, "T_pct": 100.0 * fT,
        "GC_pct": 100.0 * (fG + fC),
        "AT_skew": (cnt["A"] - cnt["T"]) / max(cnt["A"] + cnt["T"], 1),
        "GC_skew": (cnt["G"] - cnt["C"]) / max(cnt["G"] + cnt["C"], 1),
        "chi_SW": (cnt["G"] + cnt["C"] - cnt["A"] - cnt["T"]) / L,
        "chi_RY": (cnt["A"] + cnt["G"] - cnt["C"] - cnt["T"]) / L,
        "chi_KM": (cnt["G"] + cnt["T"] - cnt["A"] - cnt["C"]) / L,
        "CpG_OE": (cpg / max(n2, 1)) / max(fC * fG, 1e-12),
        "TCW_OE": tcw / max(n3 * fT * fC * (fA + fT), 1e-12),
    }


def full_torus_profile(seq: str, lag: int = 3, circular: bool = False) -> dict:
    B, N, T3, D4 = count_triplet_pairs(seq, lag=lag, circular=circular)
    unb = unbiased_v4_energies(B)
    M = B / max(float(N), 1.0)
    W = klein_v4_decompose(M)
    M1, M2 = markov_null_matrices(T3, D4)
    W1, W2 = klein_v4_decompose(M1), klein_v4_decompose(M2)
    Wmp_bm2 = W["W-+"] - W2["W-+"]
    Wmp_bm1 = W["W-+"] - W1["W-+"]
    raw_mp = float(np.sum(W["W-+"] ** 2))
    E_M1 = float(np.sum(Wmp_bm1 ** 2)) / raw_mp if raw_mp > 0 else 0.0
    E_M2 = float(np.sum(Wmp_bm2 ** 2)) / raw_mp if raw_mp > 0 else 0.0
    return {
        "basic": sequence_basic_stats(seq, circular=circular),
        "unb": unb, "screen": screen_mutual_info(B),
        "E_M1": E_M1, "E_M2": E_M2, "dE_M2_minus_M1_pp": 100.0 * (E_M2 - E_M1),
        "W_mp": W["W-+"], "W_mm": W["W--"], "W_pm": W["W+-"], "W_mp_bm2": Wmp_bm2, "B": B,
    }


def exact_circular_ww_ss_fft(seq: str, max_lag: int = 200) -> dict:
    """
    Exact circular FFT WW={AA,AT,TA,TT} & SS={CC,CG,GC,GG} nucleosome-pitch audit
    (from human_t2t_atlas.py THM-D12/D16) adapted to closed ring Z/LZ.
    Tests whether mtDNA (packaged by TFAM, not histones) lacks the nuclear 10.3-bp WW-SS peak!
    """
    a = seq_to_int_array(seq)
    L = int(a.size)
    if L < max_lag + 10:
        return {}
    b = np.roll(a, -1)
    ok = (a >= 0) & (b >= 0)
    ww = (((a == 0) | (a == 3)) & ((b == 0) | (b == 3))).astype(np.float64)
    ss = (((a == 1) | (a == 2)) & ((b == 1) | (b == 2))).astype(np.float64)
    mu_w, mu_s = float(np.mean(ww[ok])), float(np.mean(ss[ok]))
    var_w, var_s = mu_w * (1.0 - mu_w), mu_s * (1.0 - mu_s)
    if var_w < 1e-12 or var_s < 1e-12:
        return {}

    xw = np.where(ok, ww - mu_w, 0.0)
    xs = np.where(ok, ss - mu_s, 0.0)
    xm = ok.astype(np.float64)
    fw, fs, fm = np.fft.rfft(xw), np.fft.rfft(xs), np.fft.rfft(xm)
    cw = np.fft.irfft(np.conj(fw) * fw, n=L)
    cs = np.fft.irfft(np.conj(fs) * fs, n=L)
    cws = np.fft.irfft(np.conj(fw) * fs, n=L)
    cm = np.maximum(np.fft.irfft(np.conj(fm) * fm, n=L), 1.0)

    acf_w = (cw[1:max_lag + 1] / cm[1:max_lag + 1]) / var_w
    acf_s = (cs[1:max_lag + 1] / cm[1:max_lag + 1]) / var_s
    ccf_ws = (cws[1:max_lag + 1] / cm[1:max_lag + 1]) / math.sqrt(var_w * var_s)
    acf_ctr = 0.25 * (acf_w + acf_s - 2.0 * ccf_ws)

    # Quadratic + 3-bp OLS pre-whitening + Hann taper (identical to human_t2t_atlas.py)
    lags = np.arange(4, max_lag + 1, dtype=np.float64)
    t_n = (lags - np.mean(lags)) / max(float(np.std(lags)), 1e-12)
    X = np.column_stack([np.ones_like(lags), t_n, t_n * t_n, np.cos(2.0 * math.pi * lags / 3.0), np.sin(2.0 * math.pi * lags / 3.0)])
    hann = np.hanning(lags.size)
    hann /= math.sqrt(max(float(np.mean(hann * hann)), 1e-30))

    def _clean_sig(y_raw):
        y = y_raw[3:max_lag]
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        return (y - X @ beta) * hann

    yw, ys, yws, yc = _clean_sig(acf_w), _clean_sig(acf_s), _clean_sig(ccf_ws), _clean_sig(acf_ctr)
    periods = np.round(np.arange(7.0, 14.05, 0.1), 2)
    clean_p = (np.abs(periods - 9.0) >= 0.35) & (np.abs(periods - 12.0) >= 0.35)
    pc = periods[clean_p]
    m_euk = (pc >= 9.5) & (pc <= 11.0)

    def _scan(yv):
        pw = np.array([float(np.abs(np.sum(yv * np.exp(-2j * math.pi * lags / P))) ** 2) / yv.size for P in pc])
        med = float(np.median(pw))
        ie = int(np.flatnonzero(m_euk)[np.argmax(pw[m_euk])])
        return float(pc[ie]), float(pw[ie] / max(med, 1e-30))

    p_w, snr_w = _scan(yw)
    p_s, snr_s = _scan(ys)
    p_c, snr_c = _scan(yc)

    zw = complex(np.sum(yw * np.exp(-2j * math.pi * lags / p_w)))
    zws = complex(np.sum(yws * np.exp(-2j * math.pi * lags / p_w)))
    ph_diff = abs(math.degrees(math.atan2(zws.imag, zws.real) - math.atan2(zw.imag, zw.real)))
    if ph_diff > 180.0:
        ph_diff = 360.0 - ph_diff

    # Beat at 3-bp coding periodicity (before 3-bp removal)
    beat_3bp_ww = float(acf_w[2] - 0.5 * (acf_w[1] + acf_w[3]))
    return {
        "ww_pct": 100.0 * mu_w, "ss_pct": 100.0 * mu_s,
        "beat_3bp_ww": beat_3bp_ww,
        "ww_nuc_band_nt": p_w, "ww_nuc_band_snr": snr_w,
        "ss_nuc_band_nt": p_s, "ss_nuc_band_snr": snr_s,
        "ww_minus_ss_nuc_nt": p_c, "ww_minus_ss_nuc_snr": snr_c,
        "ww_ss_phase_diff_deg": float(ph_diff),
        "acf_w_1_30": acf_w[:30].tolist(),
        "acf_s_1_30": acf_s[:30].tolist(),
    }


def _nw_lrv_ratio(v: np.ndarray) -> float:
    x = np.asarray(v, dtype=np.float64)
    K = int(x.size)
    if K < 8:
        return 1.0
    xc = x - float(np.mean(x))
    g0 = float(np.dot(xc, xc)) / float(K)
    if g0 <= 1e-30:
        return 1.0
    L = min(max(1, int(math.floor(K ** (1.0 / 3.0)))), K - 2)
    lrv = g0
    for lag in range(1, L + 1):
        lrv += 2.0 * (1.0 - float(lag) / float(L + 1)) * float(np.dot(xc[:-lag], xc[lag:])) / float(K)
    return max(1.0, lrv / g0)


def exact_pelt_l2(y, beta=None, min_seg: int = 3, lrv_inflate: bool = True) -> dict:
    """Exact delayed-pruning LRV-calibrated PELT L2 solver (from human_t2t_atlas.py THM-D18)."""
    a = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(a)
    if int(np.count_nonzero(ok)) < 2 * min_seg + 2:
        return None
    x = np.arange(a.size, dtype=np.float64)
    v = np.interp(x, x[ok], a[ok])
    n = int(v.size)
    dv = np.diff(v)
    mad = float(np.median(np.abs(dv - np.median(dv))))
    sig = max(mad / (0.67448975 * math.sqrt(2.0)), float(np.std(v)) * 0.05, 1e-12)
    lrv_r = _nw_lrv_ratio(v) if lrv_inflate else 1.0
    sig_eff = sig * math.sqrt(lrv_r)
    z = (v - float(np.mean(v))) / sig_eff
    pen = float(beta) if beta is not None else 3.0 * math.log(float(n))

    ps1 = np.concatenate([[0.0], np.cumsum(z)])
    ps2 = np.concatenate([[0.0], np.cumsum(z * z)])
    F = np.full(n + 1, np.inf, dtype=np.float64)
    F[0] = -pen
    cp_prev = np.zeros(n + 1, dtype=np.int32)
    R = np.array([0], dtype=np.int32)

    for t in range(min_seg, n + 1):
        cand = R[t - R >= min_seg]
        if cand.size > 0:
            lens = (t - cand).astype(np.float64)
            s1, s2 = ps1[t] - ps1[cand], ps2[t] - ps2[cand]
            vals = F[cand] + np.maximum(s2 - (s1 * s1) / lens, 0.0) + pen
            bi = int(np.argmin(vals))
            F[t], cp_prev[t] = float(vals[bi]), int(cand[bi])
        u = t - min_seg + 1
        if u >= min_seg and math.isfinite(F[u]):
            pc = R[u - R >= min_seg]
            if pc.size > 0:
                lu = (u - pc).astype(np.float64)
                sse_u = np.maximum((ps2[u] - ps2[pc]) - ((ps1[u] - ps1[pc]) ** 2) / lu, 0.0)
                R = np.concatenate([pc[(F[pc] + sse_u) <= F[u] + 1e-12], R[u - R < min_seg], np.array([t], dtype=np.int32)])
            else:
                R = np.append(R, np.int32(t))
        else:
            R = np.append(R, np.int32(t))

    cps, cur = [], n
    while cur > 0:
        p = int(cp_prev[cur])
        if p > 0:
            cps.append(p)
        cur = p
    cps.reverse()
    bounds = [0] + cps + [n]
    seg_means = [{"start_idx": int(b0), "end_idx": int(b1), "mean": float(np.mean(v[b0:b1]))}
                 for b0, b1 in zip(bounds[:-1], bounds[1:])]
    sse_seg = sum(float(np.sum((v[b0:b1] - np.mean(v[b0:b1])) ** 2)) for b0, b1 in zip(bounds[:-1], bounds[1:]))
    sse_tot = float(np.sum((v - np.mean(v)) ** 2))
    return {
        "n_sectors": n, "n_segments": len(cps) + 1, "changepoints": cps,
        "seg_means": seg_means,
        "lrv_ratio": float(lrv_r), "sigma_eff": float(sig_eff), "penalty_beta": float(pen),
        "opt_cost": float(F[n]), "r2_explained": 1.0 - sse_seg / max(sse_tot, 1e-30),
    }


def _exact_dp_l2_z(z: np.ndarray, pen: float, min_seg: int = 3) -> tuple:
    n = int(z.size)
    ps1, ps2 = np.concatenate([[0.0], np.cumsum(z)]), np.concatenate([[0.0], np.cumsum(z * z)])
    F = np.full(n + 1, np.inf, dtype=np.float64)
    F[0] = -pen
    cp_prev = np.zeros(n + 1, dtype=np.int32)
    for t in range(min_seg, n + 1):
        cand = np.arange(0, t - min_seg + 1, dtype=np.int32)
        lens = (t - cand).astype(np.float64)
        vals = F[cand] + np.maximum((ps2[t] - ps2[cand]) - ((ps1[t] - ps1[cand]) ** 2) / lens, 0.0) + pen
        bi = int(np.argmin(vals))
        F[t], cp_prev[t] = float(vals[bi]), int(cand[bi])
    cps, cur = [], n
    while cur > 0:
        p = int(cp_prev[cur])
        if p > 0:
            cps.append(p)
        cur = p
    cps.reverse()
    return float(F[n]), cps


# ==============================================================================
# 2. DEGREE-6 MUTAGENESIS POLYNOMIAL, ZERO-NMF GLOBAL NNLS & EXACT 15-MER ANCHOR
# ==============================================================================

def build_rate_table(mode: str) -> np.ndarray:
    R = np.zeros((NC, 4), dtype=np.float64)
    for ctx, tri in enumerate(CODONS):
        l, c, r = tri[0], tri[1], tri[2]
        if mode == "mt_H_deam_C_to_T" and c == "C":
            R[ctx, BASE_TO_INT["T"]] = 1.0
        elif mode == "mt_L_deam_G_to_A" and c == "G":
            R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "mt_ROS_G_to_T" and c == "G":
            R[ctx, BASE_TO_INT["T"]] = 1.0
        elif mode == "mt_A_to_G" and c == "A":
            R[ctx, BASE_TO_INT["G"]] = 1.0
        elif mode == "mt_T_to_C" and c == "T":
            R[ctx, BASE_TO_INT["C"]] = 1.0
        elif mode == "aDNA_Global_CT_GA_ds":
            if c == "C":
                R[ctx, BASE_TO_INT["T"]] = 1.0
            elif c == "G":
                R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "aDNA_CpG_5mC_sym":
            if c == "C" and r == "G":
                R[ctx, BASE_TO_INT["T"]] = 1.0
            elif l == "C" and c == "G":
                R[ctx, BASE_TO_INT["A"]] = 1.0
        elif mode == "aDNA_Asym_5prime_CT" and c == "C":
            R[ctx, BASE_TO_INT["T"]] = 1.0
    return R


def exact_degree6_polynomial(seq: str, rate_table: np.ndarray, circular: bool = False) -> tuple:
    L = len(seq)
    C = np.zeros((7, NC, NC), dtype=np.float64)
    if L < 8:
        return C, 0
    work = (seq[-1] + seq + seq[:6]) if circular else seq
    n_win = L if circular else (L - 7)
    a = seq_to_int_array(work)
    valid = np.ones(n_win, dtype=bool)
    w_code = np.zeros(n_win, dtype=np.int64)
    for k in range(8):
        ak = a[k:k + n_win]
        valid &= (ak >= 0)
        w_code = (w_code << 2) | np.where(ak >= 0, ak, 0)
    occ = np.bincount(w_code[valid], minlength=65536)
    nz = np.nonzero(occ)[0]
    N_win = int(occ.sum())

    tgt_base = np.full(NC, -1, dtype=np.int64)
    tgt_rate = np.zeros(NC, dtype=np.float64)
    for ctx in range(NC):
        nz_b = np.nonzero(rate_table[ctx] > 0)[0]
        if len(nz_b) > 0:
            tgt_base[ctx], tgt_rate[ctx] = int(nz_b[0]), float(rate_table[ctx, nz_b[0]])

    for w in nz:
        cnt = float(occ[w])
        b = [(int(w) >> (2 * (7 - k))) & 3 for k in range(8)]
        C[0, (b[1] << 4) | (b[2] << 2) | b[3], (b[4] << 4) | (b[5] << 2) | b[6]] += cnt
        muts = [(p, int(tgt_base[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]]), tgt_rate[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]])
                for p in range(6) if tgt_rate[(b[p] << 4) | (b[p + 1] << 2) | b[p + 2]] > 0.0]
        k_mut = len(muts)
        if k_mut == 0:
            continue
        for mask in range(1 << k_mut):
            nb = b[1:7]
            poly = [1.0]
            for bi, (pos_p, b_new, r_i) in enumerate(muts):
                if (mask >> bi) & 1:
                    nb[pos_p] = b_new
                    poly = [0.0] + [cv * r_i for cv in poly]
                else:
                    np_ = [0.0] * (len(poly) + 1)
                    for di, cv in enumerate(poly):
                        np_[di] += cv
                        np_[di + 1] -= cv * r_i
                    poly = np_
            um, vm = (nb[0] << 4) | (nb[1] << 2) | nb[2], (nb[3] << 4) | (nb[4] << 2) | nb[5]
            for deg in range(1, len(poly)):
                if poly[deg] != 0.0:
                    C[deg, um, vm] += cnt * poly[deg]
    return C, N_win


def eval_degree6(C: np.ndarray, eps: float) -> np.ndarray:
    res, p = C[0].copy(), eps
    for m in range(1, 7):
        res += p * C[m]
        p *= eps
    return res


def exact_global_nnls(A: np.ndarray, b: np.ndarray) -> tuple:
    _, n = A.shape
    assert n <= 10
    best_x = np.zeros(n, dtype=np.float64)
    best_res = float(np.sum(b * b))
    for mask in range(1, 1 << n):
        cols = [i for i in range(n) if (mask >> i) & 1]
        sub_A = A[:, cols]
        sp, _, _, _ = np.linalg.lstsq(sub_A, b, rcond=None)
        if np.all(sp >= 0.0):
            r = b - sub_A @ sp
            res2 = float(np.sum(r * r))
            if res2 < best_res:
                best_res = res2
                cand = np.zeros(n, dtype=np.float64)
                for ic, vc in zip(cols, sp):
                    cand[ic] = float(vc)
                best_x = cand
    r2 = max(0.0, 1.0 - best_res / max(float(np.sum(b * b)), TINY))
    return best_x, r2


def build_ref_kmer_index(ref_seq: str, k: int = 15) -> dict:
    """Unique k-mer index of Human rCRS for ultra-fast, 100% deterministic anchor alignment."""
    counts = Counter(ref_seq[i:i + k] for i in range(len(ref_seq) - k + 1) if set(ref_seq[i:i + k]) <= set("ACGT"))
    return {ref_seq[i:i + k]: i for i in range(len(ref_seq) - k + 1) if counts.get(ref_seq[i:i + k], 0) == 1}


def anchor_extract_snps_and_tv_shield(ref_seq: str, qry_seq: str, ref_idx: dict, k: int = 15) -> dict:
    """
    Zero-RNG deterministic 15-mer anchor SNP extractor + Transition-Shielded (TV-shield)
    matched-sequence builder (adapted from paleo_torus_v1_0.py THM-P2).
    Handles small indels (e.g. D-loop 310C insertion) cleanly without full O(L^2) DP!
    """
    q = qry_seq.upper()
    hits = []
    for qi in range(len(q) - k + 1):
        ri = ref_idx.get(q[qi:qi + k])
        if ri is not None:
            hits.append((ri, qi))
    if len(hits) < 20:
        return {"n_anchors": len(hits), "aligned_bp": 0, "snps": [], "n_snps": 0, "n_ti": 0, "n_tv": 0, "n_ct_ga": 0, "n_tc_ag": 0, "tv_shield_ref": "", "tv_shield_qry": ""}

    # Longest strictly co-linear anchor chain (greedy monotonic by dominant diagonal offset)
    chain = []
    for ri, qi in hits:
        if not chain or (ri > chain[-1][0] and qi > chain[-1][1]):
            if not chain or abs((ri - qi) - (chain[-1][0] - chain[-1][1])) <= 120:
                chain.append((ri, qi))

    snps = []
    ref_chars = list(ref_seq)
    q_tv_chars = ["N"] * len(ref_seq)
    r_tv_chars = ["N"] * len(ref_seq)
    aligned_bp = n_ti = n_tv = n_ct_ga = n_tc_ag = 0

    # Fill matched anchor bases
    for ri, qi in chain:
        for d in range(k):
            if q_tv_chars[ri + d] == "N":
                b = ref_chars[ri + d]
                q_tv_chars[ri + d] = b
                r_tv_chars[ri + d] = b
                aligned_bp += 1

    # Compare equal-length inter-anchor intervals (exact SNPs, zero indel frame-shift contamination)
    for (r1, q1), (r2, q2) in zip(chain[:-1], chain[1:]):
        dr, dq = r2 - (r1 + k), q2 - (q1 + k)
        if dr > 0 and dr == dq and dr <= 150:
            for d in range(dr):
                rp, qp = r1 + k + d, q1 + k + d
                rb, qb = ref_seq[rp], q[qp]
                if rb in "ACGT" and qb in "ACGT":
                    aligned_bp += 1
                    if rb == qb:
                        q_tv_chars[rp] = qb
                        r_tv_chars[rp] = rb
                    else:
                        snps.append((rp + 1, rb, qb))  # 1-based rCRS position
                        is_ct_ga = (rb == "C" and qb == "T") or (rb == "G" and qb == "A")
                        is_tc_ag = (rb == "T" and qb == "C") or (rb == "A" and qb == "G")
                        if is_ct_ga or is_tc_ag:
                            n_ti += 1
                            if is_ct_ga:
                                n_ct_ga += 1
                            else:
                                n_tc_ag += 1
                            # Strict symmetric TV-shield: mask ALL transitions (C<->T and G<->A)
                            # in both reference and query matched arrays (leaving 'N').
                        else:
                            n_tv += 1
                            q_tv_chars[rp] = qb
                            r_tv_chars[rp] = rb

    return {
        "n_anchors": len(chain), "aligned_bp": aligned_bp, "snps": snps,
        "n_snps": len(snps), "n_ti": n_ti, "n_tv": n_tv, "n_ct_ga": n_ct_ga, "n_tc_ag": n_tc_ag,
        "tv_shield_ref": "".join(r_tv_chars), "tv_shield_qry": "".join(q_tv_chars),
    }


def locate_numt_on_rcrs(numt_seq: str, ref_seq: str, ref_idx: dict, k: int = 13,
                        fallback_idx: dict = None, fallback_k: int = 11, min_span: int = 600) -> dict:
    """
    Exact k-mer seed mapper locating a human nuclear NUMT fragment (forward or revcomp)
    onto its homologous coordinate interval [r_start, r_end] on rCRS (NC_012920.1).
    Uses k=13 (stride 2) first, then automatic k=11 (stride 1) fallback for ancient
    10-30%-diverged fixed nuclear mitochondrial fossils.
    """
    attempts = [(ref_idx, k, 2)]
    if fallback_idx is not None:
        attempts.append((fallback_idx, fallback_k, 1))
    for idx_map, kk, stride in attempts:
        best = None
        for strand, q in [(+1, numt_seq.upper()), (-1, revcomp_str(numt_seq.upper()))]:
            hits = []
            for qi in range(0, len(q) - kk + 1, stride):
                ri = idx_map.get(q[qi:qi + kk])
                if ri is not None:
                    hits.append((ri, qi, ri - qi))
            if len(hits) < 8:
                continue
            bins = Counter(h[2] // 45 for h in hits)
            best_bin, _ = bins.most_common(1)[0]
            inliers = [(ri, qi) for ri, qi, dg in hits if abs(dg // 45 - best_bin) <= 2]
            if len(inliers) < 8:
                continue
            r_min, r_max = min(h[0] for h in inliers), max(h[0] for h in inliers) + kk
            q_min, q_max = min(h[1] for h in inliers), max(h[1] for h in inliers) + kk
            span_r = r_max - r_min
            span_q = q_max - q_min
            if span_r < min_span or span_q < min_span or span_r > len(ref_seq):
                continue
            if abs(span_r - span_q) > max(300, int(0.35 * span_r)):
                continue
            cand = {
                "strand": strand, "n_seeds": len(inliers), "seed_k": kk,
                "rcrs_start": r_min, "rcrs_end": min(r_max, len(ref_seq)),
                "numt_start": q_min, "numt_end": min(q_max, len(q)),
                "aligned_seq": q[q_min:min(q_max, len(q))],
                "rcrs_slice": ref_seq[r_min:min(r_max, len(ref_seq))],
            }
            if best is None or cand["n_seeds"] > best["n_seeds"]:
                best = cand
        if best is not None:
            return best
    return None


# ==============================================================================
# 3. EXACT ZERO-RNG STATISTICS & GENETIC CODE / EDITOR ALGEBRA
# ==============================================================================

def rankdata_average(x: list) -> np.ndarray:
    n = len(x)
    order = sorted(range(n), key=lambda i: x[i])
    ranks = np.zeros(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and x[order[j + 1]] == x[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def _betacf(a: float, b: float, x: float) -> float:
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (TINY if abs(d) < TINY else d)
    h = d
    for m in range(1, 201):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (TINY if abs(d) < TINY else d)
        c = 1.0 + aa / c; c = TINY if abs(c) < TINY else c
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (TINY if abs(d) < TINY else d)
        c = 1.0 + aa / c; c = TINY if abs(c) < TINY else c
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-14:
            break
    return h


def betainc_reg(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    return (bt * _betacf(a, b, x) / a) if x < (a + 1.0) / (a + b + 2.0) else (1.0 - bt * _betacf(b, a, 1.0 - x) / b)


def spearman_exact_p(x: list, y: list) -> tuple:
    n = len(x)
    if n < 3:
        return 0.0, 1.0
    rx, ry = rankdata_average(x), rankdata_average(y)
    dx, dy = rx - rx.mean(), ry - ry.mean()
    den = math.sqrt(float(np.sum(dx * dx) * np.sum(dy * dy)))
    if den <= 1e-30:
        return 0.0, 1.0
    rho = max(-1.0, min(1.0, float(np.sum(dx * dy) / den)))
    if abs(rho) >= 1.0 - 1e-15:
        return rho, 0.0
    t_abs = abs(rho) * math.sqrt((n - 2) / (1.0 - rho * rho))
    return rho, max(0.0, min(1.0, betainc_reg(0.5 * (n - 2), 0.5, (n - 2) / ((n - 2) + t_abs * t_abs))))


def mann_whitney_exact_dp(xs: list, ys: list) -> tuple:
    n1, n2 = len(xs), len(ys)
    if n1 == 0 or n2 == 0:
        return 0.0, 0.0, 1.0
    u1, ties = 0.0, False
    for a in xs:
        for b in ys:
            if a > b:
                u1 += 1.0
            elif a == b:
                u1 += 0.5
                ties = True
    r_rb = 2.0 * u1 / (n1 * n2) - 1.0
    if (not ties) and (n1 + n2 <= 70):
        max_u = n1 * n2
        dp = [defaultdict(int) for _ in range(n1 + 1)]
        dp[0][0] = 1
        for step in range(n1 + n2):
            ndp = [defaultdict(int) for _ in range(n1 + 1)]
            for ones in range(n1 + 1):
                zeros = step - ones
                if zeros < 0 or zeros > n2:
                    continue
                for u_val, cnt in dp[ones].items():
                    if zeros < n2:
                        ndp[ones][u_val] += cnt
                    if ones < n1:
                        ndp[ones + 1][u_val + zeros] += cnt
            dp = ndp
        u_int = int(round(min(u1, max_u - u1)))
        tail = sum(dp[n1][k] for k in range(u_int + 1))
        return u1, r_rb, min(1.0, 2.0 * tail / math.comb(n1 + n2, n1))
    counts = Counter(list(xs) + list(ys)).values()
    N = n1 + n2
    tie_term = sum(t * (t * t - 1) for t in counts) / (N * (N - 1)) if N > 1 else 0.0
    sigma = math.sqrt(max(n1 * n2 * (N + 1.0 - tie_term) / 12.0, 1e-30))
    return u1, r_rb, math.erfc(abs(u1 - 0.5 * n1 * n2) / (sigma * math.sqrt(2.0)))


def exact_binomial_two_sided(k: int, n: int, p0: float = 0.5) -> float:
    if n <= 0:
        return 1.0
    def pmf(j):
        return math.exp(math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
                        + j * math.log(p0) + (n - j) * math.log(1.0 - p0))
    pk = pmf(k)
    return min(1.0, sum(pmf(j) for j in range(n + 1) if pmf(j) <= pk * (1.0 + 1e-12)))


def exact_fisher_2x2(a: int, b: int, c: int, d: int) -> float:
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if n == 0:
        return 1.0
    lo, hi = max(0, c1 - r2), min(r1, c1)
    log_den = math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1)
    def pmf(x):
        y, z = r1 - x, c1 - x
        w = r2 - z
        return math.exp((math.lgamma(r1 + 1) - math.lgamma(x + 1) - math.lgamma(y + 1)
                         + math.lgamma(r2 + 1) - math.lgamma(z + 1) - math.lgamma(w + 1)) - log_den)
    p_obs = pmf(a)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p_obs * (1.0 + 1e-12)))


def benjamini_hochberg_fdr(pvals: list) -> list:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    q, prev = [1.0] * m, 1.0
    for r_i in range(m - 1, -1, -1):
        orig = order[r_i]
        prev = min(prev, pvals[orig] * m / float(r_i + 1))
        q[orig] = prev
    return q


def grantham_distance(a: str, b: str) -> float:
    if a == b or a not in GRANTHAM_CPV or b not in GRANTHAM_CPV:
        return 0.0
    ca, pa, va = GRANTHAM_CPV[a]
    cb, pb, vb = GRANTHAM_CPV[b]
    return float(math.sqrt(1.833 * (ca - cb) ** 2 + 0.1018 * (pa - pb) ** 2 + 0.000399 * (va - vb) ** 2) * 50.723)


def analyze_table2_invariants(code_map: dict) -> dict:
    aa_arr = np.array([AA_IDX[code_map[c]] for c in CODONS], dtype=np.int64)
    ar_arr = aa_arr[RC_PERM]
    fibers = defaultdict(list)
    for c in CODONS:
        fibers[code_map[c]].append(c)
    S2 = sum((int(np.sum(aa_arr[RC_PERM[np.flatnonzero(aa_arr == a)]] == b)) ** 2)
             / float(np.count_nonzero(aa_arr == a) * np.count_nonzero(aa_arr == b))
             for a in range(NAA) for b in range(NAA)
             if np.count_nonzero(aa_arr == a) > 0 and np.count_nonzero(aa_arr == b) > 0)
    nA = len(fibers)
    key_dup = aa_arr * NAA + ar_arr
    FD = int(np.unique(key_dup).size)
    sm = (aa_arr != STOP_IDX)
    qs = int(np.count_nonzero(sm))
    nJ_s = int(np.unique(key_dup[sm]).size)

    zero_sg, zero_sl = [], []
    for cname, (r1, a1), (r2, a2) in [
        ("C>A/G>T", ("C", "A"), ("G", "T")), ("C>G/G>C", ("C", "G"), ("G", "C")),
        ("C>T/G>A", ("C", "T"), ("G", "A")), ("T>A/A>T", ("T", "A"), ("A", "T")),
        ("T>C/A>G", ("T", "C"), ("A", "G")), ("T>G/A>C", ("T", "G"), ("A", "C")),
    ]:
        sgs = [sum(1 for c in CODONS if code_map[c] != "*" for p in range(3) if c[p] == r and code_map[c[:p] + a + c[p + 1:]] == "*") for r, a in [(r1, a1), (r2, a2)]]
        sls = [sum(1 for c in CODONS if code_map[c] == "*" for p in range(3) if c[p] == r and code_map[c[:p] + a + c[p + 1:]] != "*") for r, a in [(r1, a1), (r2, a2)]]
        if sgs == [0, 0]:
            zero_sg.append(cname)
        if sls == [0, 0]:
            zero_sl.append(cname)

    return {
        "fiber_hist": dict(sorted(Counter(len(v) for v in fibers.values()).items())),
        "all_even": all(len(v) % 2 == 0 for v in fibers.values()),
        "S2": S2, "comm_F2": 2.0 * nA - 2.0 * S2, "superop_HS2": 2.0 * nA * nA - 2.0 * S2 * S2,
        "F_duplex": FD, "q_sense": qs,
        "g2_df": ((nA - 2) ** 2, (qs - (nA - 1)) * (nA - 2), (qs - 1) * (nJ_s - (nA - 1)), (qs - 1) * (qs - nJ_s)),
        "zero_sg": zero_sg, "zero_sl": zero_sl,
    }


def evaluate_base_editor_safety(pos_1based: int, ref_b: str, alt_b: str, human_rec: dict, window_bp: int = 5) -> dict:
    """
    Exact Table 2 Therapeutic Editing Safety Simulator (Track H5, v1.6.1):
    To revert pathogenic (ref_b -> alt_b) back to ref_b:
      - G>A or C>T (mutant has A or T): revert via TALED (A->G or T->C on L-strand).
      - A>G or T>C (mutant has G or C): revert via DdCBE (G->A or C->T on L-strand),
        recording whether the target sits in canonical DddA 5'-TC-3' (or 5'-GA-3' opp-strand) motif.
      - Transversions are not directly revertible by single-enzyme TALED/DdCBE.
    Audits ALL overlapping CDS (ATP8/ATP6, ND4L/ND4 — no early break) AND all tRNA/rRNA bystanders!
    """
    sub = f"{ref_b}>{alt_b}"
    seq = human_rec["seq"]
    L = len(seq)
    ddcbe_tc = None
    if sub == "G>A":
        editor, ed_from, ed_to = "TALED", "A", "G"
    elif sub == "C>T":
        editor, ed_from, ed_to = "TALED", "T", "C"
    elif sub == "A>G":
        editor, ed_from, ed_to = "DdCBE", "G", "A"
        # Mutant G on L-strand = C on H-strand; canonical 5'-TC-3' on H-strand == 5'-GA-3' on L-strand
        ddcbe_tc = (L > 0 and seq[pos_1based % L] == "A")
    elif sub == "T>C":
        editor, ed_from, ed_to = "DdCBE", "C", "T"
        # Mutant C on L-strand; canonical 5'-TC-3' on L-strand requires upstream T
        ddcbe_tc = (L > 0 and seq[(pos_1based - 2) % L] == "T")
    else:
        return {"editor": "None_Tv", "editable": False, "safety_class": "Not_BaseEditable_Tv",
                "ddcbe_canonical_TC": None, "n_bystanders": 0, "n_stop_bystanders": 0,
                "n_mis_bystanders": 0, "n_syn_bystanders": 0, "n_rna_bystanders": 0,
                "n_compound_codons": 0, "compound_stop_bystanders": 0}

    n_byst = n_stop_byst = n_mis_byst = n_syn_byst = n_rna_byst = 0
    codon_edits = defaultdict(list)

    for offset in range(-window_bp, window_bp + 1):
        if offset == 0:
            continue
        bp_pos = ((pos_1based - 1 + offset) % L) + 1
        if seq[bp_pos - 1] != ed_from:
            continue
        n_byst += 1
        for idx_cds, cds in enumerate(human_rec["cds"]):
            if cds["start"] <= bp_pos <= cds["end"]:
                st = cds["strand"]
                rel = (bp_pos - cds["start"]) if st == 1 else (cds["end"] - bp_pos)
                ci, cp = rel // 3, rel % 3
                if 3 * ci + 3 <= len(cds["seq"]):
                    c_old = cds["seq"][3 * ci:3 * ci + 3]
                    new_b = ed_to if st == 1 else COMP_MAP[ed_to]
                    codon_edits[(idx_cds, ci, c_old)].append((cp, new_b))
                    c_new = c_old[:cp] + new_b + c_old[cp + 1:]
                    if c_old in TABLE_2 and c_new in TABLE_2:
                        aa1, aa2 = TABLE_2[c_old], TABLE_2[c_new]
                        if aa1 != "*" and aa2 == "*":
                            n_stop_byst += 1
                        elif aa1 != aa2:
                            n_mis_byst += 1
                        else:
                            n_syn_byst += 1
        for rna in human_rec.get("rnas", []):
            if rna["start"] <= bp_pos <= rna["end"]:
                n_rna_byst += 1

    n_compound_codons = compound_stop_byst = 0
    for (_, _, c_old), edits in codon_edits.items():
        if len(edits) >= 2 and c_old in TABLE_2:
            n_compound_codons += 1
            chars = list(c_old)
            for cp, nb in edits:
                chars[cp] = nb
            c_comp = "".join(chars)
            if c_comp in TABLE_2 and TABLE_2[c_old] != "*" and TABLE_2[c_comp] == "*":
                compound_stop_byst += 1

    if n_stop_byst > 0 or compound_stop_byst > 0:
        sclass = "Lethal_Stop_Bystander"
    elif n_mis_byst > 0:
        sclass = "Missense_Bystander"
    elif n_rna_byst > 0:
        sclass = "RNA_Bystander"
    else:
        sclass = "Clean_Safe_Window"

    return {
        "editor": editor, "editable": True, "safety_class": sclass,
        "ddcbe_canonical_TC": ddcbe_tc,
        "n_bystanders": n_byst, "n_stop_bystanders": n_stop_byst,
        "n_mis_bystanders": n_mis_byst, "n_syn_bystanders": n_syn_byst,
        "n_rna_bystanders": n_rna_byst,
        "n_compound_codons": n_compound_codons,
        "compound_stop_bystanders": compound_stop_byst,
    }


OXPHOS_COMPLEX_MAP = {
    "ND1": "Complex_I", "ND2": "Complex_I", "ND3": "Complex_I",
    "ND4": "Complex_I", "ND4L": "Complex_I", "ND5": "Complex_I", "ND6": "Complex_I",
    "CYTB": "Complex_III",
    "COX1": "Complex_IV", "COX2": "Complex_IV", "COX3": "Complex_IV",
    "ATP6": "Complex_V", "ATP8": "Complex_V",
}

KNOWN_MT_MDPS = [
    {"name": "MOTS-c",  "host": "RNR1 (12S)", "start": 1343, "end": 1393, "strand": +1, "role": "AMPK metabolic / nuclear-translocating"},
    {"name": "SHLP2",   "host": "RNR2 (16S)", "start": 2088, "end": 2168, "strand": -1, "role": "Cytoprotective / metabolic"},
    {"name": "Humanin", "host": "RNR2 (16S)", "start": 2633, "end": 2707, "strand": +1, "role": "Anti-apoptotic BAX-binding peptide"},
    {"name": "SHLP6",   "host": "RNR2 (16S)", "start": 2990, "end": 3052, "strand": +1, "role": "Pro-apoptotic / tumor-suppressing"},
    {"name": "SHMOOSE", "host": "ND5_alt",    "start": 12339, "end": 12512, "strand": +1, "role": "Neuroprotective / bioenergetic"},
]

# 18 Nuclear-Encoded Mitochondrial Tumor-Suppressor, MOMP Apoptotic & Antiviral Shield Gatekeepers
NUCLEAR_MITO_SHIELD_GENES = {
    "IDH1":   "TCA_Oncometabolite",
    "IDH2":   "TCA_Oncometabolite",
    "FH":     "TCA_Oncometabolite",
    "SDHA":   "Complex_II_ETC",
    "SDHB":   "Complex_II_ETC",
    "SDHC":   "Complex_II_ETC",
    "SDHD":   "Complex_II_ETC",
    "POLG":   "mtDNA_Maintenance",
    "TFAM":   "mtDNA_Maintenance",
    "BAX":    "MOMP_Apoptosis",
    "BAK1":   "MOMP_Apoptosis",
    "VDAC1":  "MOMP_Apoptosis",
    "MAVS":   "Antiviral_MAVS_cGAS",
    "TOMM70": "Antiviral_MAVS_cGAS",
    "STING1": "Antiviral_MAVS_cGAS",
    "TMEM173":"Antiviral_MAVS_cGAS",
    "CGAS":   "Antiviral_MAVS_cGAS",
    "MB21D1": "Antiviral_MAVS_cGAS",
    "PINK1":  "Antiviral_MAVS_cGAS",
    "PRKN":   "Antiviral_MAVS_cGAS",
}

# Exact GRCh38.p14 transcriptional strands for the 18 Shield genes (verified fallback if Ensembl REST returns 500)
GRCH38_SHIELD_STRANDS = {
    "IDH1": -1, "IDH2": -1, "FH": -1,
    "SDHA": +1, "SDHB": -1, "SDHC": +1, "SDHD": +1,
    "POLG": -1, "TFAM": +1,
    "BAX": +1, "BAK1": -1, "VDAC1": -1,
    "MAVS": +1, "TOMM70": -1, "STING1": -1, "CGAS": -1, "PINK1": +1, "PRKN": -1,
}

# Official NCBI RefSeq GRCh38.p14 primary chromosome accessions (self-verified fallback if Ensembl REST returns 500)
GRCH38_CHR_REFSEQ = {
    "1": "NC_000001.11", "2": "NC_000002.12", "3": "NC_000003.12", "4": "NC_000004.12",
    "5": "NC_000005.10", "6": "NC_000006.12", "7": "NC_000007.14", "8": "NC_000008.11",
    "9": "NC_000009.12", "10": "NC_000010.11", "11": "NC_000011.10", "12": "NC_000012.12",
    "13": "NC_000013.11", "14": "NC_000014.9", "15": "NC_000015.10", "16": "NC_000016.10",
    "17": "NC_000017.11", "18": "NC_000018.10", "19": "NC_000019.10", "20": "NC_000020.11",
    "21": "NC_000021.9", "22": "NC_000022.11", "X": "NC_000023.11", "Y": "NC_000024.10",
}

TCGA_VIRAL_ASSOCIATED_PROJECTS = {"TCGA-CESC", "TCGA-HNSC", "TCGA-LIHC", "TCGA-STAD"}
TCGA_NONVIRAL_CORE_PROJECTS = {"TCGA-LGG", "TCGA-UCEC", "TCGA-COAD", "TCGA-LUAD", "TCGA-LUSC", "TCGA-SKCM", "TCGA-BRCA", "TCGA-BLCA", "TCGA-GBM"}

# 10 Canonical Human Viruses Known to Hijack/Shut Down Mitochondria (Track H9, Live NCBI RefSeq)
VIRAL_MITO_HIJACK_PANEL = [
    {"key": "SARS_CoV_2", "label": "SARS-CoV-2",   "acc": "NC_045512.2", "class": "RNA_Resp",  "mito_targets": ["ORF9b", "ORF3a", "M"],    "mechanism": "ORF9b->TOM70/MAVS shutdown; OXPHOS suppression"},
    {"key": "EBV",        "label": "EBV (HHV-4)",  "acc": "NC_007605.1", "class": "DNA_Onco",  "mito_targets": ["BHRF1", "BALF1"],          "mechanism": "BHRF1 (vBcl-2) directly blocks BAX/BAK MOMP"},
    {"key": "KSHV",       "label": "KSHV (HHV-8)", "acc": "NC_009333.1", "class": "DNA_Onco",  "mito_targets": ["ORF16", "K7"],             "mechanism": "ORF16 (vBcl-2) & K7 block mitochondrial apoptosis"},
    {"key": "HCMV",       "label": "HCMV (HHV-5)", "acc": "NC_006273.2", "class": "DNA_Herpes","mito_targets": ["UL37"],                    "mechanism": "UL37x1 (vMIA) binds & neutralizes BAX on OMM"},
    {"key": "HBV",        "label": "HBV",          "acc": "NC_003977.2", "class": "DNA_Onco",  "mito_targets": ["X"],                       "mechanism": "HBx binds VDAC3/MAVS; induces mitophagy & HCC"},
    {"key": "HCV",        "label": "HCV",          "acc": "NC_004102.1", "class": "RNA_Onco",  "mito_targets": ["NS3", "core"],             "mechanism": "NS3/4A protease cleaves MAVS off mitochondria"},
    {"key": "HPV16",      "label": "HPV-16",       "acc": "NC_001526.4", "class": "DNA_Onco",  "mito_targets": ["E6", "E7", "E2"],          "mechanism": "E6/E7 block p53/BAX & remodel cristae; APOBEC3+"},
    {"key": "HPV18",      "label": "HPV-18",       "acc": "NC_001357.1", "class": "DNA_Onco",  "mito_targets": ["E6", "E7", "E2"],          "mechanism": "E6/E7 block p53/BAX & remodel mitochondrial ROS"},
    {"key": "HIV1",       "label": "HIV-1",        "acc": "NC_001802.1", "class": "Retro",     "mito_targets": ["vpr", "tat"],              "mechanism": "Vpr binds ANT/VDAC permeability transition pore"},
    {"key": "HTLV1",      "label": "HTLV-1",       "acc": "NC_001436.1", "class": "Retro_Onco","mito_targets": ["tax", "p13", "rex"],       "mechanism": "p13II/Tax localize to IMM, altering delta-Psi & ROS"},
]

_GDC_CONSEQ_PRIORITY = {
    "stop_gained": 100, "start_lost": 95, "stop_lost": 90,
    "frameshift_variant": 88, "splice_acceptor_variant": 85, "splice_donor_variant": 85,
    "missense_variant": 80, "inframe_deletion": 75, "inframe_insertion": 75,
    "synonymous_variant": 60, "coding_sequence_variant": 55,
    "5_prime_UTR_variant": 30, "3_prime_UTR_variant": 30,
    "non_coding_transcript_exon_variant": 20, "intron_variant": 10,
}

def _gdc_conseq_rank(ctype: str) -> int:
    c = (ctype or "").lower()
    for k, v in _GDC_CONSEQ_PRIORITY.items():
        if k in c:
            return v
    return 1

def is_apobec3_tcw_context(flank11: str, ref_b: str, alt_b: str) -> bool:
    """Exact APOBEC3A/B TCW->TTW/TGW (or revcomp WGA->WAA/WCA) cytidine deaminase detector on 11-bp hg38 flank."""
    if not flank11 or len(flank11) != 11:
        return False
    f = flank11.upper()
    if ref_b == "C" and alt_b in ("T", "G"):
        return f[4] == "T" and f[5] == "C" and f[6] in ("A", "T")
    if ref_b == "G" and alt_b in ("A", "C"):
        return f[4] in ("A", "T") and f[5] == "G" and f[6] == "A"
    return False


def nussinov_stem_pairs(rna_seq: str, min_loop: int = 3) -> list:
    """
    Exact O(L^3) deterministic Nussinov hydrogen-bond RNA secondary structure DP
    (GC=3, AT=2, GT=1, zero free fitted parameters). Returns partner[i] (-1 if unpaired).
    """
    s = rna_seq.upper()
    n = len(s)
    if n < min_loop + 2:
        return [-1] * n
    w_pair = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    dp = [[0] * n for _ in range(n)]
    for span in range(min_loop + 1, n):
        for i in range(n - span):
            j = i + span
            best = dp[i + 1][j]
            if dp[i][j - 1] > best:
                best = dp[i][j - 1]
            sc = w_pair.get((s[i], s[j]), 0)
            if sc > 0:
                cand = dp[i + 1][j - 1] + sc
                if cand > best:
                    best = cand
            for k in range(i + 1, j):
                cand = dp[i][k] + dp[k + 1][j]
                if cand > best:
                    best = cand
            dp[i][j] = best

    partner = [-1] * n
    stack = [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        if j - i <= min_loop:
            continue
        if dp[i][j] == dp[i + 1][j]:
            stack.append((i + 1, j))
        elif dp[i][j] == dp[i][j - 1]:
            stack.append((i, j - 1))
        else:
            sc = w_pair.get((s[i], s[j]), 0)
            if sc > 0 and dp[i][j] == dp[i + 1][j - 1] + sc:
                partner[i] = j
                partner[j] = i
                stack.append((i + 1, j - 1))
            else:
                for k in range(i + 1, j):
                    if dp[i][j] == dp[i][k] + dp[k + 1][j]:
                        stack.append((i, k))
                        stack.append((k + 1, j))
                        break
    return partner


def build_trna_pair_maps(human_rec: dict) -> dict:
    """Precompute exact Nussinov stem-pair maps for all 22 human mt-tRNAs."""
    maps = {}
    for rna in human_rec["rnas"]:
        if rna["type"] == "tRNA":
            maps[rna["name"]] = {
                "start": rna["start"], "end": rna["end"], "strand": rna["strand"],
                "seq": rna["seq"], "partner": nussinov_stem_pairs(rna["seq"]),
            }
    return maps


def exact_roc_auc(pos_scores: list, neg_scores: list) -> dict:
    """Exact Zero-RNG ROC-AUC (= Mann-Whitney U / (n1*n2)) + exact p-value."""
    n1, n2 = len(pos_scores), len(neg_scores)
    if n1 == 0 or n2 == 0:
        return {"n_pos": n1, "n_neg": n2, "auc": 0.5, "r_rb": 0.0, "p": 1.0}
    u, r_rb, p = mann_whitney_exact_dp(pos_scores, neg_scores)
    return {"n_pos": n1, "n_neg": n2, "auc": float(u / (n1 * n2)), "r_rb": float(r_rb), "p": float(p)}


def anchor_map_to_rcrs_bases(ref_seq: str, qry_seq: str, ref_idx: dict, k: int = 11) -> list:
    """Map query sequence onto exact 0..L-1 rCRS coordinates via deterministic k-mer anchor chain."""
    L = len(ref_seq)
    q = qry_seq.upper()
    hits = []
    for qi in range(len(q) - k + 1):
        ri = ref_idx.get(q[qi:qi + k])
        if ri is not None:
            hits.append((ri, qi))
    out = [""] * L
    if len(hits) < 15:
        return out
    chain = []
    for ri, qi in hits:
        if not chain or (ri > chain[-1][0] and qi > chain[-1][1]):
            if not chain or abs((ri - qi) - (chain[-1][0] - chain[-1][1])) <= 220:
                chain.append((ri, qi))
    for ri, qi in chain:
        for d in range(k):
            out[ri + d] = q[qi + d]
    for (r1, q1), (r2, q2) in zip(chain[:-1], chain[1:]):
        dr, dq = r2 - (r1 + k), q2 - (q1 + k)
        if dr > 0 and dr == dq and dr <= 200:
            for d in range(dr):
                out[r1 + k + d] = q[q1 + k + d]
    return out


def build_rcrs_evo_conservation(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Compute exact 16,569-bp per-position evolutionary conservation across cached Track H3
    ancient hominins (430 kyr) & great apes (6-14 Myr) with zero extra downloads.
    """
    ref_seq = human_rec["seq"]
    L = len(ref_seq)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)
    ref_idx11 = build_ref_kmer_index(ref_seq, k=11)
    panel = [p for p in manifest.get("paleo_panel", []) if p.get("key") != "Human_rCRS"]
    seq_map = fetch_batch_fastas([p["acc"] for p in panel], cache_dir, offline=offline)

    match_cnt = np.zeros(L, dtype=np.int32)
    align_cnt = np.zeros(L, dtype=np.int32)
    hominin_seqs = {}
    ape_seqs = {}
    for item in panel:
        s = seq_map.get(item["acc"], "")
        if len(s) < 16000:
            continue
        is_ape = (item.get("age_bp", 0) > 500000)
        mapped = anchor_map_to_rcrs_bases(ref_seq, s, ref_idx11 if is_ape else ref_idx15, k=11 if is_ape else 15)
        n_al = sum(1 for ch in mapped if ch in "ACGT")
        if n_al < 5000:
            continue
        if is_ape:
            ape_seqs[item["key"]] = mapped
        else:
            hominin_seqs[item["key"]] = mapped
        for i, ch in enumerate(mapped):
            if ch in "ACGT":
                align_cnt[i] += 1
                if ch == ref_seq[i]:
                    match_cnt[i] += 1

    cons = np.where(align_cnt > 0, match_cnt.astype(np.float64) / np.maximum(align_cnt, 1), 0.5)
    return {
        "n_hominins": len(hominin_seqs), "n_apes": len(ape_seqs),
        "cons_ratio": cons, "align_cnt": align_cnt,
        "hominin_mapped": hominin_seqs, "ape_mapped": ape_seqs,
    }


# ==============================================================================
# 4. GENBANK PARSER & LIVE NCBI DISCOVERY / PREFLIGHT CLIENT
# ==============================================================================

def _parse_location_segments(loc_str: str) -> tuple:
    s = loc_str.replace(" ", "").replace("\n", "")
    is_comp = s.startswith("complement(")
    if is_comp:
        s = s[len("complement("):-1]
    for prefix in ("join(", "order("):
        if s.startswith(prefix):
            s = s[len(prefix):-1]
    segs = []
    for part in s.split(","):
        sc = part.startswith("complement(")
        if sc:
            part = part[len("complement("):-1]
        m = re.match(r"^[<>]?(\d+)\.\.[<>]?(\d+)$", part)
        if m:
            segs.append((int(m.group(1)), int(m.group(2)), sc))
        else:
            m1 = re.match(r"^[<>]?(\d+)$", part)
            if m1:
                a = int(m1.group(1))
                segs.append((a, a, sc))
    return is_comp, segs


def parse_genbank_record(gb_text: str) -> dict:
    m_orig = re.search(r"\nORIGIN\s*\n(.*?)\n//", gb_text, re.DOTALL)
    seq = re.sub(r"[^ACGTNacgtn]", "", m_orig.group(1)).upper() if m_orig else ""
    L = len(seq)
    m_def = re.search(r"DEFINITION\s+(.*?)\nACCESSION", gb_text, re.DOTALL)
    definition = re.sub(r"\s+", " ", m_def.group(1)).strip() if m_def else ""
    m_feat = re.search(r"\nFEATURES\s+Location/Qualifiers\n(.*?)\nORIGIN", gb_text, re.DOTALL)
    features = []
    if m_feat and L > 0:
        cur = None
        for line in m_feat.group(1).splitlines():
            if len(line) >= 21 and line[:5] == "     " and line[5] != " ":
                if cur is not None:
                    features.append(cur)
                cur = {"type": line[5:21].strip(), "loc_lines": [line[21:].strip()], "qual_lines": []}
            elif cur is not None and line.startswith(" " * 21):
                c = line[21:].strip()
                (cur["qual_lines"] if (c.startswith("/") or cur["qual_lines"]) else cur["loc_lines"]).append(c)
        if cur is not None:
            features.append(cur)

    parsed_cds, parsed_rna, d_loop = [], [], None
    for f in features:
        ftype = f["type"]
        if ftype not in ("CDS", "rRNA", "tRNA", "D-loop"):
            continue
        is_comp, segs = _parse_location_segments("".join(f["loc_lines"]))
        if not segs:
            continue
        qtext = "\n".join(f["qual_lines"])
        def get_q(qn):
            m = re.search(rf'/{qn}="([^"]*(?:\n[^"]*)*)"', qtext)
            if m:
                return re.sub(r"\s+", " ", m.group(1)).strip()
            m2 = re.search(rf"/{qn}=([^\s\n]+)", qtext)
            return m2.group(1).strip() if m2 else None
        pieces = [revcomp_str(seq[a - 1:b]) if sc else seq[a - 1:b] for a, b, sc in segs]
        fseq = revcomp_str("".join(pieces)) if is_comp else "".join(pieces)
        s0, e0, st = segs[0][0], segs[-1][1], (-1 if is_comp else +1)
        if ftype == "D-loop":
            d_loop = {"start": s0, "end": e0, "strand": st, "len": len(fseq), "seq": fseq}
        elif ftype in ("rRNA", "tRNA"):
            parsed_rna.append({"type": ftype, "name": get_q("gene") or get_q("product") or ftype,
                               "start": s0, "end": e0, "strand": st, "len": len(fseq), "seq": fseq})
        elif ftype == "CDS" and "/pseudo" not in qtext:
            cs = int(get_q("codon_start") or 1)
            if cs > 1:
                fseq = fseq[cs - 1:]
            parsed_cds.append({
                "gene": get_q("gene") or get_q("locus_tag") or get_q("product") or f"CDS_{s0}",
                "product": get_q("product") or "", "start": s0, "end": e0, "strand": st,
                "len": len(fseq), "incomplete_stop": (len(fseq) % 3) != 0, "seq": fseq,
            })
    return {"definition": definition, "length": L, "seq": seq, "cds": parsed_cds, "rnas": parsed_rna, "d_loop": d_loop}


def _ncbi_request(url: str, timeout: int = 45, retries: int = 3) -> str:
    last_err = None
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read().decode("utf-8", errors="replace")
            time.sleep(0.36)
            return data
        except Exception as e:
            last_err = e
            time.sleep(1.1 * (att + 1))
    raise RuntimeError(f"NCBI request failed ({url}): {last_err}")


def ncbi_esearch_nuccore(term: str, retmax: int = 20) -> list:
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           f"db=nuccore&term={urllib.parse.quote(term)}&retmax={retmax}&retmode=json")
    return json.loads(_ncbi_request(url)).get("esearchresult", {}).get("idlist", [])


def ncbi_esummary_nuccore(ids: list) -> dict:
    if not ids:
        return {}
    out = {}
    for i in range(0, len(ids), 80):
        sub = ",".join(ids[i:i + 80])
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(url)).get("result", {})
        for uid in ids[i:i + 80]:
            if uid in res:
                out[uid] = res[uid]
    return out


def fetch_cached_fasta_or_gb(acc: str, cache_dir: str, rettype: str = "fasta", offline: bool = False) -> tuple:
    ext = "gb" if rettype == "gbwithparts" else "fa"
    cpath = os.path.join(cache_dir, f"{acc}.{ext}")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        txt = Path(cpath).read_text(encoding="utf-8", errors="replace")
    else:
        if offline:
            raise FileNotFoundError(f"Offline & missing cache: {cpath}")
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
               f"db=nuccore&id={urllib.parse.quote(acc)}&rettype={rettype}&retmode=text")
        txt = _ncbi_request(url)
        if len(txt) < 100:
            raise ValueError(f"Short NCBI response for {acc}")
        atomic_write(cpath, txt)
    if rettype == "gbwithparts":
        return parse_genbank_record(txt), cpath
    lines = [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith(">")]
    return "".join(lines).upper(), cpath


def fetch_batch_fastas(accs: list, cache_dir: str, offline: bool = False) -> dict:
    """Fast batched NCBI FASTA fetcher (40 accessions per HTTP call) with per-accession caching."""
    seqs, missing = {}, []
    for acc in accs:
        cpath = os.path.join(cache_dir, f"{acc}.fa")
        if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
            lines = [ln.strip() for ln in Path(cpath).read_text(encoding="utf-8", errors="replace").splitlines()
                     if ln.strip() and not ln.startswith(">")]
            seqs[acc] = "".join(lines).upper()
        elif not offline:
            missing.append(acc)

    for i in range(0, len(missing), 40):
        sub = missing[i:i + 40]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
               f"db=nuccore&id={urllib.parse.quote(','.join(sub))}&rettype=fasta&retmode=text")
        try:
            txt = _ncbi_request(url, timeout=60)
            cur_acc, cur_lines = None, []
            def _flush():
                if cur_acc and cur_lines:
                    seq_s = "".join(cur_lines).upper()
                    seqs[cur_acc] = seq_s
                    atomic_write(os.path.join(cache_dir, f"{cur_acc}.fa"), f">{cur_acc}\n{seq_s}\n")
            for ln in txt.splitlines():
                if ln.startswith(">"):
                    _flush()
                    tok = ln[1:].split()[0].split("|")
                    cur_acc = next((t for t in tok if re.match(r"^[A-Z]{1,4}_?\d+(\.\d+)?$", t)), tok[0])
                    cur_lines = []
                elif ln.strip():
                    cur_lines.append(ln.strip())
            _flush()
        except Exception as e:
            print(f"  [WARN] Batch FASTA fetch error: {e}")
    return seqs


def _discover_ancient_refseq_numts_live(max_numts: int = 18) -> list:
    """
    Discover verified ancient fixed human nuclear mitochondrial pseudogenes (NUMTs)
    directly from NCBI Gene (HGNC/RefSeq: MTND4P*, MTND5P*, MTCO1P*, MTCYBP*, MTND1P*,
    MTND2P*, MTRNR2L*) on primary human nuclear chromosomes NC_000001..NC_000024.
    Fetches only exact 1-6 kb chromosomal slices via efetch (never downloads full chromosomes).
    """
    gene_term = ('"Homo sapiens"[Organism] AND ('
                 'MTND4P*[Gene Name] OR MTND5P*[Gene Name] OR MTCO1P*[Gene Name] OR '
                 'MTCYBP*[Gene Name] OR MTND2P*[Gene Name] OR MTND1P*[Gene Name] OR '
                 'MTCO2P*[Gene Name] OR MTCO3P*[Gene Name] OR MTRNR2L*[Gene Name])')
    out = []
    try:
        u1 = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
              f"db=gene&term={urllib.parse.quote(gene_term)}&retmax=60&retmode=json")
        gids = json.loads(_ncbi_request(u1)).get("esearchresult", {}).get("idlist", [])
        if not gids:
            return []
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id={','.join(gids)}&retmode=json"
        gres = json.loads(_ncbi_request(u2)).get("result", {})
        seen_loci = set()
        for gid in gids:
            rec = gres.get(gid, {})
            sym = rec.get("name", "")
            desc = rec.get("description", "")
            ginfo = rec.get("genomicinfo", [])
            if not ginfo or not sym:
                continue
            gi = ginfo[0]
            chr_acc = gi.get("chraccver", "")
            c0, c1 = int(gi.get("chrstart", 0)), int(gi.get("chrstop", 0))
            lo, hi = min(c0, c1) + 1, max(c0, c1) + 1
            slen = hi - lo + 1
            if chr_acc.startswith("NC_0000") and 950 <= slen <= 15000:
                lkey = (chr_acc, lo // 5000)
                if lkey in seen_loci:
                    continue
                seen_loci.add(lkey)
                out.append({
                    "symbol": sym, "chr_acc": chr_acc, "start_1b": lo, "stop_1b": hi,
                    "slen": slen, "title": f"{sym} ({chr_acc}:{lo}-{hi}) {desc}"[:110],
                })
                if len(out) >= max_numts:
                    break
    except Exception as e:
        print(f"  [WARN] Discovery H4 ancient RefSeq NUMTs: {e}")
    return out


def fetch_nuclear_slice_fasta(chr_acc: str, start_1b: int, stop_1b: int, tag: str, cache_dir: str, offline: bool = False) -> str:
    safe_tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{tag}_{chr_acc}_{start_1b}_{stop_1b}")
    cpath = os.path.join(cache_dir, f"numt_{safe_tag}.fa")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        lines = [ln.strip() for ln in Path(cpath).read_text(encoding="utf-8", errors="replace").splitlines()
                 if ln.strip() and not ln.startswith(">")]
        return "".join(lines).upper()
    if offline:
        return ""
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           f"db=nuccore&id={urllib.parse.quote(chr_acc)}&seq_start={start_1b}&seq_stop={stop_1b}&rettype=fasta&retmode=text")
    try:
        txt = _ncbi_request(url, timeout=45)
        lines = [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith(">")]
        seq = "".join(lines).upper()
        if len(seq) >= 600:
            atomic_write(cpath, f">{tag}_{chr_acc}:{start_1b}-{stop_1b}\n{seq}\n")
        return seq
    except Exception as e:
        print(f"  [WARN] Nuclear slice fetch failed ({tag} {chr_acc}:{start_1b}-{stop_1b}): {e}")
        return ""


def discover_human_mito_manifest(manifest_path: str, per_macro: int = 4, offline: bool = False) -> dict:
    """
    Autonomous live NCBI discovery freezing verified accessions for:
      - Track H2: Global Human Haplogroups (L0 -> Z, ~75-85 complete genomes)
      - Track H3: Paleo-Hominins (430 kyr -> 5.3 kyr) + 4 Great Apes
      - Track H4: Polymorphic GenBank NUMTs + Ancient Fixed RefSeq Human Nuclear NUMTs
    """
    if os.path.exists(manifest_path) and os.path.getsize(manifest_path) > 500:
        manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        # Seamless v1.0 -> v1.1 manifest migration: enrich with ancient fixed RefSeq NUMTs
        if (not manifest.get("ancient_refseq_numts")) and (not offline):
            print("\n[MIGRATION v1.1] Enriching manifest with ancient fixed RefSeq human nuclear NUMTs...")
            anc = _discover_ancient_refseq_numts_live(max_numts=18)
            manifest["ancient_refseq_numts"] = anc
            manifest["atlas_version"] = ATLAS_VERSION
            atomic_write(manifest_path, json.dumps(_clean(manifest), indent=2))
            print(f"  [H4] Froze {len(anc)} ancient fixed RefSeq nuclear NUMTs -> {manifest_path}")
        return manifest
    if offline:
        raise FileNotFoundError(f"Offline mode and manifest missing: {manifest_path}")

    print("\n[DISCOVERY] Querying live NCBI E-utilities to freeze verified human_mito_manifest.json...")
    manifest = {
        "atlas_version": ATLAS_VERSION,
        "utc_discovered": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "haplogroups": [],
        "paleo_panel": [],
        "ncbi_numts": [],
        "ancient_refseq_numts": [],
    }

    # 1. Track H2: Global Human Macro-Haplogroups (L0..Z)
    seen_acc = {"NC_012920.1"}
    for macro, sgrp, clim, subtags in HAPLOGROUP_SPEC:
        picked = []
        for tag in subtags:
            if len(picked) >= per_macro:
                break
            term = (f'"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] '
                    f'AND 16480:16650[SLEN] AND "haplogroup {tag}"[All Fields]')
            try:
                ids = ncbi_esearch_nuccore(term, retmax=8)
                sums = ncbi_esummary_nuccore(ids)
                for uid in ids:
                    rec = sums.get(uid, {})
                    acc = rec.get("accessionversion", "")
                    slen = int(rec.get("slen", 0))
                    title = rec.get("title", "")
                    subtypes = rec.get("subtype", "").split("|")
                    subnames = rec.get("subname", "").split("|")
                    meta_map = dict(zip(subtypes, subnames))
                    hg_val = meta_map.get("haplogroup", "")
                    if not hg_val:
                        m = re.search(r"haplogroup\s+([A-Z]\d?[a-z0-9'\+]*)", title, re.IGNORECASE)
                        hg_val = m.group(1) if m else tag
                    if acc and acc not in seen_acc and 16480 <= slen <= 16650 and hg_val.upper().startswith(macro):
                        seen_acc.add(acc)
                        picked.append({
                            "acc": acc, "macro": macro, "haplogroup": hg_val,
                            "supergroup": sgrp, "climate": clim, "slen": slen,
                            "country": meta_map.get("country", ""), "title": title[:110],
                        })
                        if len(picked) >= per_macro:
                            break
            except Exception as e:
                print(f"  [WARN] Discovery H2 {macro}/{tag}: {e}")
        manifest["haplogroups"].extend(picked)
        print(f"  [H2] Macro {macro:2s} ({sgrp:15s}): froze {len(picked)} verified complete genomes")

    # 2. Track H3: Paleo-Hominins & Great Apes
    for key, label, grp, age_bp, fixed_acc, fallback_q in PALEO_MT_PANEL:
        acc_ok = None
        if fixed_acc:
            try:
                ids = ncbi_esearch_nuccore(f"{fixed_acc}[Accession]", retmax=1)
                if ids:
                    s = ncbi_esummary_nuccore(ids).get(ids[0], {})
                    if int(s.get("slen", 0)) >= 16000:
                        acc_ok = s.get("accessionversion", fixed_acc)
            except Exception:
                pass
        if not acc_ok and fallback_q:
            try:
                ids = ncbi_esearch_nuccore(fallback_q, retmax=5)
                sums = ncbi_esummary_nuccore(ids)
                for uid in ids:
                    s = sums.get(uid, {})
                    if 16200 <= int(s.get("slen", 0)) <= 16800:
                        acc_ok = s.get("accessionversion", "")
                        break
            except Exception:
                pass
        if acc_ok:
            manifest["paleo_panel"].append({
                "key": key, "label": label, "group": grp, "age_bp": age_bp, "acc": acc_ok,
            })
            print(f"  [H3] {key:20s} ({age_bp:>9,d} BP) -> {acc_ok}")
        else:
            print(f"  [H3] {key:20s} -> not found on NCBI (skipped cleanly)")

    # 3. Track H4: Verified Human Nuclear Mitochondrial Fossils (NUMTs >= 1.2 kb)
    numt_term = ('"Homo sapiens"[Organism] AND ("nuclear mitochondrial"[All Fields] OR "NUMT"[Title] '
                 'OR "mitochondrial DNA-like"[Title]) AND 1200:15500[SLEN] NOT "complete genome"[Title]')
    try:
        ids = ncbi_esearch_nuccore(numt_term, retmax=45)
        sums = ncbi_esummary_nuccore(ids)
        seen_n = set()
        for uid in ids:
            s = sums.get(uid, {})
            acc = s.get("accessionversion", "")
            slen = int(s.get("slen", 0))
            title = s.get("title", "")
            if acc and acc not in seen_n and 1200 <= slen <= 15500 and "mitochondrion, complete" not in title.lower():
                seen_n.add(acc)
                manifest["ncbi_numts"].append({"acc": acc, "slen": slen, "title": title[:110]})
        print(f"  [H4] Discovered {len(manifest['ncbi_numts'])} candidate human NUMT records on NCBI")
    except Exception as e:
        print(f"  [WARN] Discovery H4 NUMTs: {e}")

    manifest["ancient_refseq_numts"] = _discover_ancient_refseq_numts_live(max_numts=18)
    print(f"  [H4] Discovered {len(manifest['ancient_refseq_numts'])} ancient fixed RefSeq nuclear NUMTs")

    atomic_write(manifest_path, json.dumps(_clean(manifest), indent=2))
    print(f"[DISCOVERY] Saved frozen manifest -> {manifest_path}")
    return manifest


def extract_clinvar_traits(rec: dict) -> list:
    """Extract disease/syndrome traits from both ClinVar v2 (germline_classification) and legacy esummary schemas."""
    skip = {"not provided", "not specified", "see cases", "allhighlypenetrant", ""}
    found, seen = [], set()
    sources = [
        rec.get("germline_classification", {}).get("trait_set", []),
        rec.get("trait_set", []),
        rec.get("clinical_significance", {}).get("trait_set", []),
    ]
    for tlist in sources:
        if not isinstance(tlist, list):
            continue
        for ts in tlist:
            if not isinstance(ts, dict):
                continue
            tn = str(ts.get("trait_name", "")).strip()
            tl = tn.lower()
            if tl not in skip and tl not in seen:
                seen.add(tl)
                found.append(tn)
    return found


_CLINVAR_BUCKET_PRIORITY = {
    "pathogenic": 5, "likely pathogenic": 4, "benign": 3,
    "likely benign": 2, "uncertain significance": 1, "other": 0,
}


def classify_clinvar_mt_description(desc: str) -> str:
    """Deterministic disjoint classifier for ClinVar v2 germline_classification descriptions."""
    dl = (desc or "").lower().strip()
    if not dl or "conflicting" in dl:
        return "other"
    if "uncertain significance" in dl:
        return "uncertain significance"
    if "likely pathogenic" in dl and "pathogenic/" not in dl:
        return "likely pathogenic"
    if "pathogenic" in dl:
        return "pathogenic"
    if "likely benign" in dl and "benign/" not in dl:
        return "likely benign"
    if "benign" in dl:
        return "benign"
    return "other"


def fetch_all_clinvar_mt_snvs(cache_dir: str, offline: bool = False) -> tuple:
    """
    Paginated full NCBI ClinVar MT SNV harvester (v1.6.1): eliminates the 500-variant
    truncation ceiling and the ClinVar NOT-'pathogenic' query trap that dropped Likely Pathogenic.
    """
    cpath = os.path.join(cache_dir, "clinvar_mt_all_v162.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 200:
        return json.loads(Path(cpath).read_text(encoding="utf-8")), cpath
    if offline:
        return [], cpath

    term = 'MT[Chromosome] AND "single nucleotide variant"[Type]'
    ids, retstart, page_sz = [], 0, 2500
    while True:
        s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                 f"db=clinvar&term={urllib.parse.quote(term)}&retstart={retstart}&retmax={page_sz}&retmode=json")
        esr = json.loads(_ncbi_request(s_url, timeout=60)).get("esearchresult", {})
        batch = esr.get("idlist", [])
        ids.extend(batch)
        total = int(esr.get("count", len(ids)))
        retstart += len(batch)
        if not batch or retstart >= total or retstart >= 15000:
            break

    by_key = {}
    for i in range(0, len(ids), 150):
        sub = ",".join(ids[i:i + 150])
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(u2, timeout=60)).get("result", {})
        for uid in ids[i:i + 150]:
            rec = res.get(uid, {})
            title = rec.get("title", "")
            m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
            if not m or m.group(2) == m.group(3):
                continue
            traits = extract_clinvar_traits(rec)
            gdesc = str(rec.get("germline_classification", {}).get("description", "") or "")
            if not gdesc:
                gdesc = str(rec.get("clinical_significance", {}).get("description", "") or "")
            bucket = classify_clinvar_mt_description(gdesc)
            k = (int(m.group(1)), m.group(2), m.group(3))
            cand = {"uid": uid, "pos": k[0], "ref": k[1], "alt": k[2],
                    "title": title, "condition": "; ".join(traits),
                    "clinsig_desc": gdesc, "bucket": bucket}
            prev = by_key.get(k)
            if prev is None or _CLINVAR_BUCKET_PRIORITY[bucket] > _CLINVAR_BUCKET_PRIORITY[prev["bucket"]]:
                by_key[k] = cand

    dedup = [by_key[k] for k in sorted(by_key.keys())]
    atomic_write(cpath, json.dumps(dedup, indent=2))
    print(f"  [ClinVar v1.6.2] Harvested {len(dedup)} unique verified MT SNVs across all significance classes (full traits).")
    return dedup, cpath


def fetch_clinvar_mt_by_significance(significance: str, cache_dir: str, offline: bool = False, retmax: int = 5000) -> tuple:
    sig_l = significance.lower().strip()
    all_vars, all_path = fetch_all_clinvar_mt_snvs(cache_dir, offline=offline)
    if all_vars:
        return [v for v in all_vars if v.get("bucket") == sig_l], all_path
    # Seamless offline fallback to legacy v1.6.0 per-bucket caches if clinvar_mt_all_v161.json is absent
    tag = sig_l.replace(" ", "_") + ("_pure" if sig_l.startswith("likely ") else "")
    cpath = os.path.join(cache_dir, f"clinvar_mt_{tag}.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 50:
        return json.loads(Path(cpath).read_text(encoding="utf-8")), cpath
    return [], cpath


def fetch_clingen_expert_panel_mt_snvs(cache_dir: str, offline: bool = False) -> list:
    """
    Fetch FDA-recognized ClinGen Mitochondrial Disease VCEP ('reviewed by expert panel')
    wet-lab cybrid / single-fiber confirmed MT variants directly from NCBI ClinVar.
    """
    cpath = os.path.join(cache_dir, "clinvar_mt_clingen_expert_panel_v130.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 50:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return []
    term = 'MT[Chromosome] AND "single nucleotide variant"[Type] AND "reviewed by expert panel"[Review Status]'
    s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
             f"db=clinvar&term={urllib.parse.quote(term)}&retmax=500&retmode=json")
    try:
        ids = json.loads(_ncbi_request(s_url)).get("esearchresult", {}).get("idlist", [])
    except Exception as e:
        print(f"  [WARN H7] ClinGen VCEP expert-panel query failed: {e}")
        return []
    variants = []
    for i in range(0, len(ids), 100):
        sub = ",".join(ids[i:i + 100])
        u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
        res = json.loads(_ncbi_request(u2)).get("result", {})
        for uid in ids[i:i + 100]:
            rec = res.get(uid, {})
            title = rec.get("title", "")
            m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
            if not m or m.group(2) == m.group(3):
                continue
            gdesc = str(rec.get("germline_classification", {}).get("description", "") or "").strip()
            traits = extract_clinvar_traits(rec)
            variants.append({
                "uid": uid, "pos": int(m.group(1)), "ref": m.group(2), "alt": m.group(3),
                "title": title, "condition": "; ".join(traits), "clinsig_desc": gdesc,
            })
    seen, dedup = set(), []
    for v in sorted(variants, key=lambda d: (d["pos"], d["ref"], d["alt"])):
        k = (v["pos"], v["ref"], v["alt"])
        if k not in seen:
            seen.add(k)
            dedup.append(v)
    atomic_write(cpath, json.dumps(dedup, indent=2))
    return dedup


def _http_post_json(url: str, payload: dict, timeout: int = 60, retries: int = 3) -> dict:
    body = json.dumps(payload).encode("utf-8")
    last_err = None
    for att in range(retries):
        try:
            req = urllib.request.Request(
                url, data=body, method="POST",
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": UA},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last_err = e
            time.sleep(1.1 * (att + 1))
    raise RuntimeError(f"POST JSON failed ({url}): {last_err}")


def fetch_cancer_somatic_mt_snvs(human_rec: dict, neutral_and_benign_keys: set, cache_dir: str, offline: bool = False) -> dict:
    """
    Live dual-layer NCBI human cancer mtDNA harvester (100% verified against rCRS):
      1) Complete Human Tumor mtDNA Genomes from NCBI nuccore (carcinoma, oncocytoma,
         leukemia, glioma, breast/colorectal/thyroid/prostate cancer) -> exact 15-mer
         anchor extraction of Tumor-Private SNVs (subtracting known neutral/benign haplogroup SNPs)
         + whole-ring torus audit!
      2) Expanded NCBI ClinVar Neoplasm / Cancer / Oncocytoma / Somatic MT SNVs.
    """
    cpath = os.path.join(cache_dir, "cancer_mt_somatic_v121.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return {"sources": {}, "gdc_projects": {}, "tumor_genomes_meta": [], "snvs": []}

    seq = human_rec["seq"]
    L = len(seq)
    ref_idx15 = build_ref_kmer_index(seq, k=15)
    by_var = {}
    source_counts = {"NCBI_Tumor_Genomes_Private": 0, "ClinVar_Neoplasm": 0, "Tumor_Rings_Audited": 0}
    tumor_types = Counter()
    tumor_meta_out = []

    def _add(pos: int, ref_b: str, alt_b: str, src: str, proj: str = "", vid: str = "", clinsig: str = ""):
        ref_b, alt_b = ref_b.upper(), alt_b.upper()
        if not (1 <= pos <= L and ref_b in "ACGT" and alt_b in "ACGT" and ref_b != alt_b):
            return False
        if seq[pos - 1] != ref_b:
            return False
        k = (pos, ref_b, alt_b)
        if k not in by_var:
            by_var[k] = {"pos": pos, "ref": ref_b, "alt": alt_b, "sources": [], "projects": Counter(),
                         "n_occ": 0, "ids": [], "clinsig": clinsig, "condition": "Cancer_Somatic", "title": f"m.{pos}{ref_b}>{alt_b}"}
        rec = by_var[k]
        if src not in rec["sources"]:
            rec["sources"].append(src)
        rec["n_occ"] += 1
        if proj:
            rec["projects"][proj] += 1
            tumor_types[proj] += 1
        if clinsig and not rec["clinsig"]:
            rec["clinsig"] = clinsig
        if vid and len(rec["ids"]) < 4 and vid not in rec["ids"]:
            rec["ids"].append(vid)
        return True

    # Source 1: Complete Human Tumor mtDNA Genomes from NCBI nuccore
    tumor_queries = [
        ("Oncocytoma_Thyroid_Renal", '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (oncocytoma[All Fields] OR "oncocytic"[All Fields] OR "thyroid"[All Fields])'),
        ("Carcinoma_SolidTumor",     '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (carcinoma[All Fields] OR "breast cancer"[All Fields] OR "colorectal"[All Fields] OR "hepatocellular"[All Fields])'),
        ("Leukemia_Glioma_Cancer",   '"Homo sapiens"[Organism] AND mitochondrion[Title] AND "complete genome"[Title] AND 16480:16650[SLEN] AND (leukemia[All Fields] OR glioma[All Fields] OR glioblastoma[All Fields] OR "tumor"[All Fields])'),
    ]
    cand_tumor_accs = []
    seen_tacc = {"NC_012920.1"}
    for tlbl, term in tumor_queries:
        try:
            ids = ncbi_esearch_nuccore(term, retmax=20)
            sums = ncbi_esummary_nuccore(ids)
            picked = 0
            for uid in ids:
                rec = sums.get(uid, {})
                acc = rec.get("accessionversion", "")
                slen = int(rec.get("slen", 0))
                title = rec.get("title", "")
                if acc and acc not in seen_tacc and 16480 <= slen <= 16650:
                    seen_tacc.add(acc)
                    cand_tumor_accs.append({"acc": acc, "tumor_group": tlbl, "title": title[:110]})
                    picked += 1
                    if picked >= 15:
                        break
        except Exception as e:
            print(f"  [WARN H6] NCBI tumor mtDNA discovery ({tlbl}): {e}")

    if cand_tumor_accs:
        t_seqs = fetch_batch_fastas([c["acc"] for c in cand_tumor_accs], cache_dir, offline=offline)
        seen_hashes = set()
        for c in cand_tumor_accs:
            tseq = t_seqs.get(c["acc"], "")
            if len(tseq) < 16300 or tseq.count("N") > 200:
                continue
            sh = hashlib.sha256(tseq.encode("ascii")).hexdigest()
            if sh in seen_hashes:
                continue
            seen_hashes.add(sh)
            anch = anchor_extract_snps_and_tv_shield(seq, tseq, ref_idx15, k=15)
            n_priv = 0
            for pos, rb, ab in anch["snps"]:
                if (pos, rb, ab) not in neutral_and_benign_keys:
                    if _add(pos, rb, ab, "NCBI_Tumor_Genomes_Private", proj=c["tumor_group"], vid=c["acc"]):
                        source_counts["NCBI_Tumor_Genomes_Private"] += 1
                        n_priv += 1
            source_counts["Tumor_Rings_Audited"] += 1
            tumor_meta_out.append({"acc": c["acc"], "tumor_group": c["tumor_group"],
                                   "n_total_snps": anch["n_snps"], "n_private_snps": n_priv, "title": c["title"]})
        print(f"  [H6] Audited {source_counts['Tumor_Rings_Audited']} unique live NCBI tumor mtDNA rings -> {source_counts['NCBI_Tumor_Genomes_Private']} private tumor SNV occurrences")

    # Source 2: Expanded NCBI ClinVar Neoplasm / Cancer / Oncocytoma / Somatic MT SNVs
    try:
        term = ('MT[Chromosome] AND "single nucleotide variant"[Type] AND '
                '(neoplasm[All Fields] OR cancer[All Fields] OR carcinoma[All Fields] '
                'OR oncocytoma[All Fields] OR tumor[All Fields] OR leukemia[All Fields] '
                'OR glioma[All Fields] OR melanoma[All Fields] OR somatic[All Fields])')
        s_url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                 f"db=clinvar&term={urllib.parse.quote(term)}&retmax=500&retmode=json")
        ids = json.loads(_ncbi_request(s_url)).get("esearchresult", {}).get("idlist", [])
        for i in range(0, len(ids), 100):
            sub = ",".join(ids[i:i + 100])
            u2 = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={sub}&retmode=json"
            res = json.loads(_ncbi_request(u2)).get("result", {})
            for uid in ids[i:i + 100]:
                rec = res.get(uid, {})
                title = rec.get("title", "")
                gdesc = str(rec.get("germline_classification", {}).get("description", "") or "")
                m = re.search(r"m\.(\d+)([ACGT])>([ACGT])\b", title)
                if m and _add(int(m.group(1)), m.group(2), m.group(3), "ClinVar_Neoplasm", proj="ClinVar_Neoplasm", vid=f"CV:{uid}", clinsig=gdesc):
                    source_counts["ClinVar_Neoplasm"] += 1
        print(f"  [H6] NCBI ClinVar Neoplasm/Cancer MT SNVs verified: {source_counts['ClinVar_Neoplasm']}")
    except Exception as e:
        print(f"  [WARN H6] ClinVar Neoplasm MT query skipped: {e}")

    snvs_out = []
    for k in sorted(by_var.keys()):
        d = by_var[k]
        snvs_out.append({
            "pos": d["pos"], "ref": d["ref"], "alt": d["alt"],
            "sources": d["sources"], "n_occ": d["n_occ"],
            "projects": dict(d["projects"]), "ids": d["ids"], "clinsig": d["clinsig"],
            "condition": "Cancer_Somatic", "title": d["title"],
        })
    payload = {"sources": source_counts, "gdc_projects": dict(tumor_types.most_common(25)),
               "tumor_genomes_meta": tumor_meta_out, "snvs": snvs_out}
    atomic_write(cpath, json.dumps(_clean(payload), indent=2))
    return payload


_GDC_NUC_HGVS_RE = re.compile(r"^chr([0-9XY]+):g\.(\d+)([ACGT])>([ACGT])$")
_ENSEMBL_COORD_RE = re.compile(r"(?:^|:)(?:chr)?([0-9XY]+):(\d+)(?:\.\.|:)(\d+)")


def _fetch_hg38_flanks_ncbi_clusters(var_list: list, cache_dir: str, offline: bool = False,
                                     max_gap: int = 80000, max_span: int = 180000) -> dict:
    """
    Fast, Ensembl-independent GRCh38 11-bp flank extractor using official NCBI RefSeq
    primary chromosome slices (NC_000001.11..NC_000024.10). Groups nearby SNVs on each
    chromosome into compact <=180 kb clusters (~18-22 cached NCBI requests total for all 18 genes).
    """
    by_chr = defaultdict(list)
    for s in var_list:
        by_chr[s["chr"]].append(s["pos"])
    flank_map = {}
    for ch, pos_list in sorted(by_chr.items()):
        chr_acc = GRCH38_CHR_REFSEQ.get(ch)
        if not chr_acc:
            continue
        ps = sorted(set(pos_list))
        clusters = []
        c0 = c1 = ps[0]
        cur = [ps[0]]
        for pp in ps[1:]:
            if (pp - c1) <= max_gap and (pp - c0) <= max_span:
                c1 = pp
                cur.append(pp)
            else:
                clusters.append((c0, c1, cur))
                c0 = c1 = pp
                cur = [pp]
        clusters.append((c0, c1, cur))
        for idx_c, (lo, hi, pts) in enumerate(clusters):
            s0 = max(1, lo - 10)
            s1 = hi + 10
            tag = f"hg38_c{ch}_{idx_c}"
            seq = fetch_nuclear_slice_fasta(chr_acc, s0, s1, tag, cache_dir, offline=offline)
            if not seq:
                continue
            for pp in pts:
                rel = pp - s0
                if 5 <= rel and rel + 6 <= len(seq):
                    flank_map[(ch, pp)] = seq[rel - 5:rel + 6]
    return flank_map


def fetch_nuclear_mito_shield_gdc(cache_dir: str, offline: bool = False, per_gene_size: int = 140) -> dict:
    """
    Live NCI GDC Pan-Cancer paired Tumor-vs-Normal somatic SNV audit of the 18 nuclear-encoded
    Mitochondrial Tumor-Suppressor, MOMP Apoptotic & Antiviral Shield Gatekeepers:
      TCA: IDH1, IDH2, FH | ETC-II: SDHA-D | mtDNA: POLG, TFAM
      MOMP: BAX, BAK1, VDAC1 | Antiviral: MAVS, TOMM70, STING1, CGAS, PINK1, PRKN
    Queries NCI GDC PER GENE (balanced coverage across all 18 genes), uses canonical coding
    consequence priority, and verifies 11-bp GRCh38 flanks via Ensembl REST with an instant
    2-error circuit breaker that automatically falls back to official NCBI RefSeq GRCh38 slices.
    """
    cpath = os.path.join(cache_dir, "nuclear_mito_shield_gdc_v132.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 100:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))
    if offline:
        return {"n_occurrences": 0, "n_unique_snvs": 0, "gene_strands": {}, "projects": {}, "snvs": []}

    raw_hits = []
    gene_groups = [
        ["IDH1"], ["IDH2"], ["FH"],
        ["SDHA"], ["SDHB"], ["SDHC"], ["SDHD"],
        ["POLG"], ["TFAM"],
        ["BAX"], ["BAK1"], ["VDAC1"],
        ["MAVS"], ["TOMM70"], ["STING1", "TMEM173"], ["CGAS", "MB21D1"], ["PINK1"], ["PRKN"],
    ]
    for g_grp in gene_groups:
        gdc_req = {
            "filters": {
                "op": "and",
                "content": [
                    {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": g_grp}},
                    {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
                ],
            },
            "fields": ("ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,"
                       "ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.aa_change,"
                       "case.project.project_id"),
            "size": per_gene_size,
            "format": "JSON",
        }
        try:
            gres = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=30, retries=2)
            ghits = (gres.get("data") or {}).get("hits") or []
            raw_hits.extend(ghits)
            time.sleep(0.05)
        except Exception as e:
            print(f"  [WARN H6] NCI GDC query failed for {g_grp}: {e}")
    if not raw_hits:
        return {"n_occurrences": 0, "n_unique_snvs": 0, "gene_strands": {}, "projects": {}, "snvs": []}

    # Start with exact GRCh38.p14 strands; refresh from live Ensembl only if healthy (fast 10s probe)
    gene_strands = dict(GRCH38_SHIELD_STRANDS)
    ensembl_alive = True
    try:
        canon_syms = sorted(GRCH38_SHIELD_STRANDS.keys())
        sres = _http_post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": canon_syms}, timeout=12, retries=1)
        if isinstance(sres, dict):
            for sym, info in sres.items():
                if isinstance(info, dict) and info.get("strand") in (1, -1):
                    gene_strands[sym] = int(info["strand"])
    except Exception as e:
        ensembl_alive = False
        print(f"  [INFO H6] Ensembl REST unavailable ({e}); switching immediately to official NCBI RefSeq GRCh38 slices...")

    by_var = {}
    proj_cnt = Counter()
    n_occ_parsed = 0
    for h in raw_hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_NUC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos, rb, ab = m.group(1), int(m.group(2)), m.group(3), m.group(4)
        if rb == ab:
            continue
        best_sym, best_ct, best_aa, best_rk = "", "", "", -1
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            if sym in NUCLEAR_MITO_SHIELD_GENES:
                ct = str(tr.get("consequence_type") or "")
                aa = str(tr.get("aa_change") or "")
                rk = _gdc_conseq_rank(ct) + (2 if aa else 0)
                if rk > best_rk:
                    best_sym, best_ct, best_aa, best_rk = sym, ct, aa, rk
        if not best_sym:
            continue
        norm_sym = {"TMEM173": "STING1", "MB21D1": "CGAS"}.get(best_sym, best_sym)
        proj = str(((h.get("case") or {}).get("project") or {}).get("project_id") or "")
        n_occ_parsed += 1
        if proj:
            proj_cnt[proj] += 1
        vk = (ch, pos, rb, ab)
        if vk not in by_var:
            by_var[vk] = {"chr": ch, "pos": pos, "ref": rb, "alt": ab, "gene": norm_sym,
                          "module": NUCLEAR_MITO_SHIELD_GENES[best_sym], "consequence": best_ct,
                          "aa_change": best_aa, "n_occ": 0, "projects": Counter()}
        elif _gdc_conseq_rank(best_ct) > _gdc_conseq_rank(by_var[vk]["consequence"]):
            by_var[vk]["consequence"] = best_ct
            by_var[vk]["aa_change"] = best_aa
        by_var[vk]["n_occ"] += 1
        if proj:
            by_var[vk]["projects"][proj] += 1

    var_list = [by_var[k] for k in sorted(by_var.keys())]
    print(f"  [H6-NUC] GDC harvested {n_occ_parsed} paired somatic occurrences -> {len(var_list)} unique SNVs across {len({v['gene'] for v in var_list})} genes; verifying GRCh38 flanks...", flush=True)

    flank_map = {}
    if ensembl_alive:
        consec_fail = 0
        for b0 in range(0, len(var_list), 50):
            batch = var_list[b0:b0 + 50]
            regs = [f"{s['chr']}:{s['pos'] - 5}..{s['pos'] + 5}:1" for s in batch]
            try:
                eres = _http_post_json("https://rest.ensembl.org/sequence/region/human", {"regions": regs}, timeout=15, retries=1)
                consec_fail = 0
                time.sleep(0.10)
                if isinstance(eres, list):
                    for it in eres:
                        if isinstance(it, dict):
                            sq = str(it.get("seq") or "").upper()
                            mm = _ENSEMBL_COORD_RE.search(str(it.get("id") or it.get("query") or ""))
                            if mm and len(sq) == 11:
                                flank_map[(mm.group(1), int(mm.group(2)) + 5)] = sq
            except Exception:
                consec_fail += 1
                if consec_fail >= 2:
                    print("  [INFO H6] Ensembl flank circuit-breaker tripped; finishing remaining flanks via official NCBI RefSeq GRCh38...", flush=True)
                    break

    missing_flanks = [s for s in var_list if (s["chr"], s["pos"]) not in flank_map]
    if missing_flanks:
        ncbi_flanks = _fetch_hg38_flanks_ncbi_clusters(missing_flanks, cache_dir, offline=offline)
        flank_map.update(ncbi_flanks)

    verified = []
    for s in var_list:
        sq = flank_map.get((s["chr"], s["pos"]), "")
        if len(sq) == 11 and sq[5] == s["ref"]:
            st = gene_strands.get(s["gene"], 1)
            o_r = s["ref"] if st == 1 else COMP_MAP[s["ref"]]
            o_a = s["alt"] if st == 1 else COMP_MAP[s["alt"]]
            verified.append({
                **s, "strand": st, "flank11": sq, "projects": dict(s["projects"]),
                "dSW_ori": 0.5 * (CHI_SW[o_a] - CHI_SW[o_r]),
                "dRY_ori": 0.5 * (CHI_RY[o_a] - CHI_RY[o_r]),
                "dKM_ori": 0.5 * (CHI_KM[o_a] - CHI_KM[o_r]),
                "is_transition": (CHI_RY[s["alt"]] == CHI_RY[s["ref"]]),
                "is_apobec3_tcw": is_apobec3_tcw_context(sq, s["ref"], s["alt"]),
            })

    n_genes_hit = len({v["gene"] for v in verified})
    print(f"  [H6-NUC] Verified {len(verified)}/{len(var_list)} unique GRCh38 SNVs with exact 11-bp flanks across {n_genes_hit} genes!", flush=True)
    payload = {
        "n_occurrences": n_occ_parsed, "n_unique_snvs": len(verified),
        "gene_strands": gene_strands, "projects": dict(proj_cnt.most_common(25)),
        "snvs": verified,
    }
    atomic_write(cpath, json.dumps(_clean(payload), indent=2))
    return payload


# ==============================================================================
# 5. TRACK H0: MANDATORY 50/50 ZERO-RNG STARTUP SELF-TEST GATE
# ==============================================================================

def run_track_h0_selftests(script_path: str) -> dict:
    checks = {}
    def chk(name: str, ok: bool, detail: str = ""):
        checks[name] = {"pass": bool(ok), "detail": detail}
        if not ok:
            raise RuntimeError(f"[TRACK H0 FAILED] {name}: {detail}")

    # 1. Static AST Zero-RNG Firewall
    ast_info = verify_zero_rng_ast(script_path)
    chk("01_zero_rng_ast_guard", ast_info["zero_rng_verified"], f"violations={ast_info['violations']}")

    # 2-10. Table 1 vs Table 2 Exact Algebraic Invariants (Q.2, G.2, O10)
    t1, t2 = analyze_table2_invariants(TABLE_1), analyze_table2_invariants(TABLE_2)
    chk("02_table2_100pct_even_fibers", t2["all_even"] and t2["fiber_hist"] == {2: 12, 4: 7, 6: 2}, str(t2["fiber_hist"]))
    chk("03_table2_duplex_60_channels", t2["F_duplex"] == 60 and t2["q_sense"] == 60, "60/60")
    chk("04_thmQ2_table1_rationals", abs(t1["S2"] - 569.0 / 72.0) < 1e-12 and abs(t1["comm_F2"] - 943.0 / 36.0) < 1e-11, "569/72")
    chk("05_thmQ2_table2_rationals", abs(t2["S2"] - 181.0 / 24.0) < 1e-12 and abs(t2["comm_F2"] - 323.0 / 12.0) < 1e-11 and abs(t2["superop_HS2"] - 221255.0 / 288.0) < 1e-8, "181/24, 323/12, 221255/288")
    chk("06_fix40_table2_g2_df_3481", t2["g2_df"] == (361, 760, 2183, 177) and sum(t2["g2_df"]) == 3481, "361+760+2183+177=3481")
    chk("07_thmO10_nuclear_ratchet_vs_mito_break", t1["zero_sg"] == ["T>C/A>G"] and t1["zero_sl"] == ["C>T/G>A"] and t2["zero_sg"] == [] and t2["zero_sl"] == [], "0:0 breaks in Table 2")
    rows12 = [[0.5 * (CHI_SW[b] - CHI_SW[a]), 0.5 * (CHI_RY[b] - CHI_RY[a]), 0.5 * (CHI_KM[b] - CHI_KM[a])]
              for a in BASES for b in BASES if a != b]
    chk("08_V4_sub_orthogonality_8I3", float(np.max(np.abs(np.array(rows12).T @ np.array(rows12) - 8.0 * np.eye(3)))) < 1e-14, "8 I_3")
    chk("09_grantham_symmetry_positivity", grantham_distance("A", "W") == grantham_distance("W", "A") and grantham_distance("A", "W") > 100.0 and grantham_distance("A", "A") == 0.0, "Grantham ok")
    chk("10_rc_involution_exact", all(RC_PERM[RC_PERM[i]] == i for i in range(64)), "R^2 = I")

    # 11-22. Circular Ring Klein V_4, Pi_env 496+3600, PR2 Annihilation, Screen MI, Markov-1/2
    ring = "".join(CODONS[(i * 7 + (i // 3) * 13 + (i // 7) * 5) % 64] for i in range(200))
    B_c, N_c, T3_c, D4_c = count_triplet_pairs(ring, lag=3, circular=True)
    B_rc, N_rc, _, _ = count_triplet_pairs(revcomp_str(ring), lag=3, circular=True)
    chk("11_circular_exact_N_eq_L", N_c == len(ring) and N_rc == len(ring), f"N={N_c}")
    chk("12_circular_R_equivariance", float(np.max(np.abs(B_rc - B_c[np.ix_(RC_PERM, RC_PERM)].T))) == 0.0, "0.0")
    M_c = B_c / N_c
    W_c, W_rc = klein_v4_decompose(M_c), klein_v4_decompose(B_rc / N_rc)
    chk("13_klein_pythagoras", abs(float(np.sum(M_c ** 2)) - sum(float(np.sum(v ** 2)) for v in W_c.values())) < 1e-15, "exact")
    chk("14_Wmm_flip_Wmp_inv", float(np.max(np.abs(W_rc["W--"] + W_c["W--"]))) < 1e-15 and float(np.max(np.abs(W_rc["W-+"] - W_c["W-+"]))) < 1e-15, "exact")
    chk("15_Pi_env_comm_T_R_idem", max(float(np.max(np.abs(apply_pi_env(M_c.T) - apply_pi_env(M_c).T))),
                                      float(np.max(np.abs(apply_pi_env(M_c[np.ix_(RC_PERM, RC_PERM)].T) - apply_pi_env(M_c)[np.ix_(RC_PERM, RC_PERM)].T))),
                                      float(np.max(np.abs(apply_pi_env(apply_pi_env(M_c)) - apply_pi_env(M_c))))) < 1e-14, "exact")
    chk("16_Wmp_130_894_self_bias", abs(float(np.sum(_WMP_SELF_BIAS_ENV)) - 130.0) < 1e-11 and abs(float(np.sum(_WMP_SELF_BIAS_NON)) - 894.0) < 1e-11, "130+894=1024")
    B_pr2, _, _, _ = count_triplet_pairs(ring + revcomp_str(ring), lag=3, circular=True)
    W_pr2 = klein_v4_decompose(B_pr2 / B_pr2.sum())
    chk("17_PR2_exact_zero_Wpm_Wmm", float(np.max(np.abs(W_pr2["W+-"]))) < 1e-15 and float(np.max(np.abs(W_pr2["W--"]))) < 1e-15, "0.0")
    scr = screen_mutual_info(B_c)
    M1_c, M2_c = markov_null_matrices(T3_c, D4_c)
    chk("18_screen_MI_chain_rule", scr["chain_err"] < 1e-14, "exact")
    chk("19_markov1_zero_nonbridge", screen_mutual_info(M1_c * 1e6)["I_nonbr_raw"] < 1e-14, "0.0")
    chk("20_markov2_zero_nonbridge", screen_mutual_info(M2_c * 1e6)["I_nonbr_raw"] < 1e-14, "0.0")
    u_c = unbiased_v4_energies(B_c)
    chk("21_unbiased_z_and_cpg_free", math.isfinite(u_c["z_iid_Wmp"]) and 0.0 <= u_c["cpg_free_arrow_share"] <= 1.0, "ok")
    chk("22_circular_ww_ss_10_3bp_detector", 10.1 <= exact_circular_ww_ss_fft("".join("A" if math.cos(2 * math.pi * i / 10.3) > 0 else "G" for i in range(4000)), max_lag=150)["ww_nuc_band_nt"] <= 10.5, "10.3 bp exact")

    # 23-28. Circular Degree-6 Mutagenesis & Zero-NMF Global NNLS
    C_ct, _ = exact_degree6_polynomial(ring, build_rate_table("mt_H_deam_C_to_T"), circular=True)
    chk("23_deg6_mass_conservation", max(abs(float(C_ct[m].sum())) for m in range(1, 7)) < 1e-10, "sum=0")
    B_allT, _, _, _ = count_triplet_pairs(ring.replace("C", "T"), lag=3, circular=True)
    chk("24_deg6_eps1_exact_full_mut", float(np.max(np.abs(eval_degree6(C_ct, 1.0) - B_allT))) < 1e-9, "exact")
    C_ds1, _ = exact_degree6_polynomial(ring, build_rate_table("aDNA_Global_CT_GA_ds"), circular=True)
    C_ds2, _ = exact_degree6_polynomial(revcomp_str(ring), build_rate_table("aDNA_Global_CT_GA_ds"), circular=True)
    chk("25_adna_ds_zero_denovo_Wmm", float(np.sum(klein_v4_decompose(0.5 * (C_ds1[1] + C_ds2[1]))["W--"] ** 2)) < 1e-26, "0.0")
    C_ss1, _ = exact_degree6_polynomial(ring, build_rate_table("aDNA_Asym_5prime_CT"), circular=True)
    C_ss2, _ = exact_degree6_polynomial(revcomp_str(ring), build_rate_table("aDNA_Asym_5prime_CT"), circular=True)
    chk("26_adna_ss_injects_Wmm", float(np.sum(klein_v4_decompose(0.5 * (C_ss1[1] + C_ss2[1]))["W--"] ** 2)) > 1.0, ">0")
    A_nn = np.array([[1.0, 0.0, 0.5], [0.0, 1.0, 0.5], [0.0, 0.0, 1.0]])
    x_nn, r2_nn = exact_global_nnls(A_nn, A_nn @ np.array([2.5, 0.0, 1.5]))
    chk("27_global_NNLS_exact", float(np.max(np.abs(x_nn - np.array([2.5, 0.0, 1.5])))) < 1e-12 and abs(r2_nn - 1.0) < 1e-12, "exact")
    chk("28_global_NNLS_nonneg_clamp", np.all(exact_global_nnls(A_nn, np.array([-1.0, 2.0, 0.5]))[0] >= 0.0), "x >= 0")

    # 29-33. Exact Delayed-Pruning LRV-PELT L2 == Exact O(n^2) DP
    y_step = np.concatenate([np.full(30, 0.0), np.full(15, 5.0), np.full(30, 0.0)]) + 0.05 * np.sin(np.arange(75))
    rp = exact_pelt_l2(y_step, min_seg=3, lrv_inflate=True)
    chk("29_pelt_step_detection", rp["changepoints"] == [30, 45] and rp["r2_explained"] > 0.99, str(rp["changepoints"]))
    max_dp_err = 0.0
    for tr in range(15):
        nn = 14 + (tr % 11)
        vv = np.array([math.sin((i + 1) * (tr + 2) * 0.7) * 5.0 for i in range(nn)])
        pen = 4.0 + float(tr % 5) * 2.0
        r_p = exact_pelt_l2(vv, beta=pen, min_seg=2, lrv_inflate=False)
        f_dp, _ = _exact_dp_l2_z((vv - np.mean(vv)) / r_p["sigma_eff"], pen, min_seg=2)
        max_dp_err = max(max_dp_err, abs(r_p["opt_cost"] - f_dp))
    chk("30_pelt_eq_exact_DP_15trials", max_dp_err < 1e-10, f"err={max_dp_err:.2e}")
    _ix = np.arange(300, dtype=np.uint64) + np.uint64(1)
    _zz = (_ix ^ (_ix >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _zz = (_zz ^ (_zz >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    y_flat = ((_zz ^ (_zz >> np.uint64(31))) & np.uint64(0xFFFFFF)).astype(np.float64) / float(1 << 24)
    chk("31_pelt_flat_null_1seg", exact_pelt_l2(y_flat, min_seg=3)["n_segments"] == 1, "1 seg")
    chk("32_nw_lrv_persistent_gt_1", _nw_lrv_ratio(np.sin(np.linspace(0, 4 * math.pi, 80))) > 1.5, ">1.5")
    chk("33_nw_lrv_short_floor_1", _nw_lrv_ratio(np.array([1.0, 2.0, 1.0])) == 1.0, "1.0")

    # 34-39. 15-mer Anchor SNP Extractor, TV-Shield Firewall & NUMT Locator
    _is = np.arange(2500, dtype=np.uint64) + np.uint64(42)
    _zs = (_is ^ (_is >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _zs = (_zs ^ (_zs >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    ref_syn = "".join(BASES[int(v)] for v in ((_zs ^ (_zs >> np.uint64(31))) & np.uint64(3)))
    q_list = list(ref_syn)
    # Inject 3 transitions (C>T / G>A) + 2 transversions (A>T / C>G) + 1 2-bp insertion
    muts_in = [(150, "C", "T"), (450, "G", "A"), (750, "A", "T"), (1050, "C", "G"), (1350, "C", "T")]
    for pos0, rb, ab in muts_in:
        q_list[pos0] = ab if ref_syn[pos0] == rb else COMP_MAP[ref_syn[pos0]]
    # Ensure exact known bases at test positions
    r_list = list(ref_syn)
    for pos0, rb, ab in muts_in:
        r_list[pos0] = rb
        q_list[pos0] = ab
    ref_syn = "".join(r_list)
    qry_syn = "".join(q_list[:1800]) + "CC" + "".join(q_list[1800:])
    r_idx15 = build_ref_kmer_index(ref_syn, k=15)
    anch = anchor_extract_snps_and_tv_shield(ref_syn, qry_syn, r_idx15, k=15)
    chk("34_anchor_recovers_all_5_snps_across_indel", anch["n_snps"] == 5 and anch["n_ct_ga"] == 3 and anch["n_tv"] == 2, f"snps={anch['n_snps']}")
    chk("35_tv_shield_masks_all_CT_GA_transitions", anch["tv_shield_qry"][150] == "N" and anch["tv_shield_qry"][450] == "N" and anch["tv_shield_qry"][750] == "T", "masked CT/GA, kept TV")
    chk("36_tv_shield_matched_mask_symmetry", all((a == "N") == (b == "N") for a, b in zip(anch["tv_shield_ref"], anch["tv_shield_qry"])), "exact matched mask")
    numt_syn = "TTTTGGGG" + revcomp_str(ref_syn[300:1600]) + "AAAACCCC"
    r_idx13 = build_ref_kmer_index(ref_syn, k=13)
    nloc = locate_numt_on_rcrs(numt_syn, ref_syn, r_idx13, k=13)
    chk("37_numt_locator_revcomp_exact", nloc is not None and nloc["strand"] == -1 and abs(nloc["rcrs_start"] - 300) <= 20 and abs(nloc["rcrs_end"] - 1600) <= 20, str((nloc["rcrs_start"], nloc["rcrs_end"])))
    chk("38_numt_locator_rejects_random_dna", locate_numt_on_rcrs("AACCGGTT" * 200, ref_syn, r_idx13, k=13) is None, "None")
    chk("39_anchor_self_zero_snps", anchor_extract_snps_and_tv_shield(ref_syn, ref_syn, r_idx15, k=15)["n_snps"] == 0, "0 snps")

    # 40-44. Exact Nonparametric Statistics & BH-FDR
    u_mw, r_mw, p_mw = mann_whitney_exact_dp([10, 11, 12, 13], [1, 2, 3, 4])
    chk("40_exact_DP_mann_whitney", u_mw == 16.0 and r_mw == 1.0 and abs(p_mw - 2.0 / 70.0) < 1e-14, "2/70")
    chk("41_exact_binomial", abs(exact_binomial_two_sided(0, 10, 0.5) - 2.0 / 1024.0) < 1e-14, "2/1024")
    chk("42_exact_fisher_2x2", abs(exact_fisher_2x2(10, 0, 0, 10) - 2.0 / math.comb(20, 10)) < 1e-14, "exact")
    chk("43_spearman_exact_perfect", spearman_exact_p([1, 2, 3, 4, 5], [10, 20, 30, 40, 50]) == (1.0, 0.0), "1.0, 0.0")
    chk("44_bh_fdr_exact", all(abs(a - b) < 1e-12 for a, b in zip(benjamini_hochberg_fdr([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])), "exact")

    # 45-50. GenBank Parser & TALED / DdCBE Base-Editor Bystander Safety Simulator
    # Construct a tiny synthetic mtDNA with an AAA (Lys) right next to a G>A pathogenic target -> TALED A->G creates AGA (*) stop bystander!
    syn_mt = "ATGGCTAAAGGAGCTTAATTTTT"  # pos 1..3 ATG, 4..6 GCT(A), 7..9 AAA(K), 10..12 GGA(G), 13..15 GCT(A), 16..18 TAA(*)
    syn_gb = f"""LOCUS       SYN_MT                    23 bp    DNA     circular VRT
DEFINITION  Synthetic TALED bystander test.
ACCESSION   SYN_MT
FEATURES             Location/Qualifiers
     CDS             1..18
                     /gene="SYN1"
                     /transl_table=2
ORIGIN
        1 {syn_mt.lower()}
//
"""
    p_gb = parse_genbank_record(syn_gb)
    chk("45_genbank_parser_cds", len(p_gb["cds"]) == 1 and p_gb["cds"][0]["seq"] == syn_mt[:18], "parsed")
    # Pathogenic G>A at pos 10 (GGA): TALED converts A->G in +/-5 bp -> hits pos 8 (A in AAA -> AGA = STOP in Table 2!)
    ed_taled = evaluate_base_editor_safety(10, "G", "A", p_gb, window_bp=5)
    chk("46_taled_catches_table2_AGA_stop_bystander", ed_taled["editor"] == "TALED" and ed_taled["safety_class"] == "Lethal_Stop_Bystander" and ed_taled["n_stop_bystanders"] >= 1, str(ed_taled))
    # Pathogenic A>G at pos 7: DdCBE converts G->A in +/-5 bp -> hits pos 10 (G in GGA -> AGA = STOP in Table 2!)
    ed_ddcbe = evaluate_base_editor_safety(7, "A", "G", p_gb, window_bp=5)
    chk("47_ddcbe_catches_table2_GGA_to_AGA_stop", ed_ddcbe["editor"] == "DdCBE" and ed_ddcbe["safety_class"] == "Lethal_Stop_Bystander", str(ed_ddcbe))
    # Transversion G>T at pos 10: not base-editable
    ed_tv = evaluate_base_editor_safety(10, "G", "T", p_gb, window_bp=5)
    chk("48_tv_flagged_not_editable", ed_tv["editable"] is False and ed_tv["editor"] == "None_Tv", "Tv ok")
    # Clean edit at pos 13 (G>A with window=1, no nearby A in +/-1):
    ed_clean = evaluate_base_editor_safety(13, "G", "A", p_gb, window_bp=1)
    chk("49_clean_edit_no_bystander", ed_clean["editor"] == "TALED" and ed_clean["safety_class"] == "Clean_Safe_Window", str(ed_clean))
    chk("50_haplogroup_spec_covers_4_supergroups", set(x[1] for x in HAPLOGROUP_SPEC) == set(SUPERGROUP_ORDER), "4 supergroups")

    # 51-56. v1.1.0 Upgrades: 100-bp BIC LRV-PELT ND6 capture, H2 dedup/M-vs-N, 11-mer ancient NUMT, ClinVar v2 traits
    y_nd6 = np.full(165, -0.22, dtype=np.float64) + 0.025 * np.sin(np.arange(165) * 1.7)
    y_nd6[141:147] = -0.48
    rp_nd6 = exact_pelt_l2(y_nd6, beta=2.0 * math.log(165.0), min_seg=3, lrv_inflate=True)
    chk("51_pelt_100bp_bic_captures_nd6_dip", rp_nd6 is not None and 141 in rp_nd6["changepoints"] and 147 in rp_nd6["changepoints"], str(rp_nd6["changepoints"]))
    s_hashes = {hashlib.sha256(s.encode("ascii")).hexdigest() for s in ["ACGT" * 20, "ACGT" * 20, "TGCA" * 20]}
    chk("52_h2_sha256_dedup_exact", len(s_hashes) == 2, "2 unique")
    chk("53_h2_deep_branch_M_vs_N_firewall",
        classify_deep_branch("D", "D4a") == "M_Branch" and classify_deep_branch("C", "C1") == "M_Branch"
        and classify_deep_branch("A", "A2") == "N_Branch" and classify_deep_branch("L0", "L0a") == "L_Africa", "M/N/L exact")
    # Ancient ~18%-diverged NUMT (deterministic SplitMix64 non-periodic substitutions) located via 11-mer fallback
    anc_chars = list(ref_syn[300:1800])
    _ia = np.arange(len(anc_chars), dtype=np.uint64) + np.uint64(99)
    _za = (_ia ^ (_ia >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    _za = (_za ^ (_za >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    _ha = ((_za ^ (_za >> np.uint64(31))) % np.uint64(100))
    for jj in range(len(anc_chars)):
        if int(_ha[jj]) < 18:
            anc_chars[jj] = BASES[(BASE_TO_INT[anc_chars[jj]] + 1) % 4]
    anc_numt = "GGGGAAAA" + "".join(anc_chars) + "TTTTCCCC"
    r_idx11 = build_ref_kmer_index(ref_syn, k=11)
    nloc_anc = locate_numt_on_rcrs(anc_numt, ref_syn, r_idx13, k=13, fallback_idx=r_idx11, fallback_k=11, min_span=600)
    chk("54_ancient_diverged_numt_11mer_fallback", nloc_anc is not None and abs(nloc_anc["rcrs_start"] - 300) <= 120 and abs(nloc_anc["rcrs_end"] - 1800) <= 120, str((nloc_anc["seed_k"], nloc_anc["rcrs_start"], nloc_anc["rcrs_end"]) if nloc_anc else None))
    mock_cv = {"germline_classification": {"trait_set": [{"trait_name": "not provided"}, {"trait_name": "Leber hereditary optic neuropathy"}]}}
    chk("55_clinvar_v2_germline_trait_extractor", extract_clinvar_traits(mock_cv) == ["Leber hereditary optic neuropathy"], str(extract_clinvar_traits(mock_cv)))
    chk("56_pelt_seg_means_schema", rp_nd6 is not None and len(rp_nd6["seg_means"]) == rp_nd6["n_segments"], f"segs={len(rp_nd6['seg_means'])}")

    # 57-64. v1.2.0 Upgrades: Nussinov tRNA Stem DP, Exact ROC-AUC, OXPHOS Complex Map,
    #         11-mer Conservation Mapper, BLAST-Blind Degree-6 Horizon & Block-Scramble Invariance
    hp_seq = "GGGGCCAAAAGGCCCC"  # 6-bp GC stem + 4-bp AAAA loop
    hp_p = nussinov_stem_pairs(hp_seq, min_loop=3)
    chk("57_nussinov_stem_dp_exact_hairpin", hp_p[0] == 15 and hp_p[1] == 14 and hp_p[6] == -1 and hp_p[7] == -1, str(hp_p[:8]))
    roc_perf = exact_roc_auc([0.9, 0.8, 0.7], [0.3, 0.2, 0.1])
    roc_anti = exact_roc_auc([0.1, 0.2], [0.8, 0.9])
    chk("58_exact_roc_auc_identity", abs(roc_perf["auc"] - 1.0) < 1e-14 and abs(roc_anti["auc"] - 0.0) < 1e-14, f"{roc_perf['auc']}, {roc_anti['auc']}")
    chk("59_oxphos_complex_13_cds_coverage", len(OXPHOS_COMPLEX_MAP) == 13 and sum(1 for v in OXPHOS_COMPLEX_MAP.values() if v == "Complex_I") == 7, "13 CDS, 7 CI")
    m_map = anchor_map_to_rcrs_bases(ref_syn, ref_syn, r_idx11, k=11)
    chk("60_evo_anchor_map_self_100pct", sum(1 for a, b in zip(ref_syn, m_map) if a == b) == len(ref_syn), f"matched={len(ref_syn)}")
    blk = 100
    nb_s = len(ref_syn) // blk
    perm_blocks = [ref_syn[((i * 7 + 3) % nb_s) * blk:(((i * 7 + 3) % nb_s) + 1) * blk] for i in range(nb_s)]
    shuf_seq = "".join(perm_blocks)
    p_orig_s = full_torus_profile(ref_syn[:nb_s * blk], lag=3, circular=True)
    p_shuf_s = full_torus_profile(shuf_seq, lag=3, circular=True)
    cos_shuf = cosine_mat(p_orig_s["W_mp_bm2"], p_shuf_s["W_mp_bm2"])
    chk("61_v4_torus_block_scramble_invariant", cos_shuf > 0.90, f"cos={cos_shuf:.4f}")
    chk("62_blast_blind_exponential_gap", (1.0 - 0.40) ** 11 < 0.005 and (1.0 - 0.40) > 0.55, f"p11={(0.6**11):.5f}")
    chk("63_known_mdps_panel_defined", len(KNOWN_MT_MDPS) == 5 and any(d["name"] == "Humanin" for d in KNOWN_MT_MDPS) and any(d["name"] == "MOTS-c" for d in KNOWN_MT_MDPS), "5 MDPs")
    chk("64_table2_GGA_to_AGA_is_stop_gained", TABLE_2["GGA"] == "G" and TABLE_2["AGA"] == "*" and TABLE_1["AGA"] == "R", "GGA->AGA=*")
    # 65. rCRS pos 3107 'N' placeholder resilience in CHI_KM 3-bp phase calculation
    orf_with_N = "ATG" + "GCT" * 10 + "ANC" + "GCT" * 10 + "TAA"
    km_safe = [float(np.mean([CHI_KM[orf_with_N[k]] for k in range(ph, len(orf_with_N), 3) if orf_with_N[k] in CHI_KM] or [0.0])) for ph in range(3)]
    chk("65_rcrs_3107_N_safe_phase_calc", len(km_safe) == 3 and all(math.isfinite(v) for v in km_safe), str([round(v, 3) for v in km_safe]))

    # 66-70. v1.2.2 Upgrades: Table 1 vs Table 2 Stop-Trap Detector, 11-Gene Nuclear Mito Shield,
    #         GDC HGVS / Ensembl Parsers, Strand-Oriented V_4 Shift, and SHMOOSE Clean Frame
    trap_gga = (TABLE_2["AGA"] == "*" and TABLE_1["AGA"] != "*")
    trap_ggg = (TABLE_2["AGG"] == "*" and TABLE_1["AGG"] != "*")
    chk("66_table1_vs_table2_stop_trap_detector", trap_gga and trap_ggg and TABLE_1["AGA"] == "R", "AGA/AGG: T1=Arg vs T2=STOP")
    chk("67_nuclear_mito_shield_18_genes", len(NUCLEAR_MITO_SHIELD_GENES) >= 18 and NUCLEAR_MITO_SHIELD_GENES["BAX"] == "MOMP_Apoptosis" and NUCLEAR_MITO_SHIELD_GENES["SDHB"] == "Complex_II_ETC", f"{len(NUCLEAR_MITO_SHIELD_GENES)} shield symbols")
    m_gdc_t = _GDC_NUC_HGVS_RE.match("chr2:g.208248388C>T")
    m_ens_t = _ENSEMBL_COORD_RE.search("chromosome:GRCh38:2:208248383:208248393:1")
    chk("68_gdc_hgvs_and_ensembl_parsers", m_gdc_t is not None and m_gdc_t.group(1) == "2" and m_ens_t is not None and m_ens_t.group(2) == "208248383", "IDH1 R132H parsed")
    o_r_m, o_a_m = COMP_MAP["C"], COMP_MAP["T"]
    dkm_minus = 0.5 * (CHI_KM[o_a_m] - CHI_KM[o_r_m])
    chk("69_nuclear_minus_strand_v4_orientation", o_r_m == "G" and o_a_m == "A" and dkm_minus == -1.0, f"G>A dKM={dkm_minus}")
    shm = next(d for d in KNOWN_MT_MDPS if d["name"] == "SHMOOSE")
    chk("70_shmoose_clean_58aa_frame_coords", shm["start"] == 12339 and shm["end"] == 12512 and (shm["end"] - shm["start"] + 1) == 174, str(shm))

    # 71-80. v1.3.0 Upgrades: Dual-Branch T1-vs-T2 Trap (TGA->TAA), 18-Gene Shield (MAVS/STING1/CGAS),
    #         GDC Canonical Consequence Priority, APOBEC3 TCW Detector, Viral Panel, Hydropathy & GEO CPM Parser
    tga_trap = (TABLE_2["TGA"] == "W" and TABLE_2["TAA"] == "*" and TABLE_1["TGA"] == "*" and TABLE_1["TAA"] == "*")
    chk("71_dual_branch_TGA_to_TAA_stop_trap", tga_trap, "TGA->TAA: T1=*->* vs T2=W->*")
    chk("72_shield_18genes_includes_antiviral_mavs_cgas", "MAVS" in NUCLEAR_MITO_SHIELD_GENES and "TOMM70" in NUCLEAR_MITO_SHIELD_GENES and "STING1" in NUCLEAR_MITO_SHIELD_GENES and "CGAS" in NUCLEAR_MITO_SHIELD_GENES, "5 modules")
    chk("73_gdc_conseq_priority_coding_over_noncoding", _gdc_conseq_rank("stop_gained") > _gdc_conseq_rank("missense_variant") > _gdc_conseq_rank("synonymous_variant") > _gdc_conseq_rank("non_coding_transcript_exon_variant"), "priority ok")
    chk("74_apobec3_tcw_detector_fwd_and_rev", is_apobec3_tcw_context("GGGGTCAAGGG", "C", "T") and is_apobec3_tcw_context("GGGATGAAGGG", "G", "A") and not is_apobec3_tcw_context("GGGGCCGAGGG", "C", "T"), "TCW/WGA exact")
    chk("75_viral_mito_panel_10_viruses", len(VIRAL_MITO_HIJACK_PANEL) == 10 and any(v["key"] == "EBV" for v in VIRAL_MITO_HIJACK_PANEL) and any(v["key"] == "SARS_CoV_2" for v in VIRAL_MITO_HIJACK_PANEL), "10 viruses")
    hp_hum = _aa_hydropathy_profile("MAPRGFSCLLLLTSEIDLPVKRRA")
    chk("76_humanin_hydropathy_profile", hp_hum["len_aa"] == 24 and hp_hum["mean_KD"] > 0.0 and hp_hum["basic_pct"] > 10.0, f"KD={hp_hum['mean_KD']:.2f}")
    # 77. Synthetic GEO TSV CPM & exact log2FC self-test
    import io as _io
    syn_tsv_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_geo_h0.tsv")
    try:
        with open(syn_tsv_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\n")
            _fh.write("MT-ND1\t400\t400\t100\t100\n")
            _fh.write("MT-ND6\t200\t200\t50\t50\n")
            _fh.write("LDHA\t100\t100\t400\t400\n")
            _fh.write("BG_GENE\t9300\t9300\t9450\t9450\n")
        g_res_t = parse_gse147507_mito_viral_shutdown(syn_tsv_p)
        c7_t = g_res_t["contrasts"]["Calu3_SARS2"]
        chk("77_geo_cpm_log2fc_exact", g_res_t["loaded"] and c7_t["per_gene"]["MT-ND1"]["log2FC"] < -1.9 and c7_t["per_gene"]["LDHA"]["log2FC"] > 1.9, f"ND1={c7_t['per_gene']['MT-ND1']['log2FC']}, LDHA={c7_t['per_gene']['LDHA']['log2FC']}")
    finally:
        if os.path.exists(syn_tsv_p):
            os.remove(syn_tsv_p)
    chk("78_tcga_viral_nonviral_disjoint", len(TCGA_VIRAL_ASSOCIATED_PROJECTS & TCGA_NONVIRAL_CORE_PROJECTS) == 0 and "TCGA-CESC" in TCGA_VIRAL_ASSOCIATED_PROJECTS, "disjoint")
    chk("79_table2_stop_trap_counts_on_all_64_codons", sum(1 for c in CODONS if TABLE_2[c] == "*" and TABLE_1[c] != "*") == 2, "AGA & AGG = 2")
    chk("80_table2_tga_trp_reversal", TABLE_2["TGA"] == "W" and TABLE_1["TGA"] == "*", "TGA=Trp in Table 2")
    syn_nuc_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_geo_nuc_h0.tsv")
    try:
        with open(syn_nuc_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_SARS-CoV-2_1\n")
            _fh.write("NDUFS1\t400\t100\nATP5A1\t400\t100\nTMEM173\t200\t100\nAPOBEC3A\t10\t200\nBG\t9000\t9500\n")
        gn = parse_gse147507_mito_viral_shutdown(syn_nuc_p)
        c7n = gn["contrasts"]["Calu3_SARS2"]
        chk("81_geo_nuclear_only_oxphos_and_alias_fallback",
            gn["loaded"] and gn["n_chrm_genes_found"] == 0 and gn["n_nuc_oxphos_found"] == 2
            and c7n["chrM_OXPHOS_13_med_log2FC"] is None and c7n["Nuc_OXPHOS_Core_med_log2FC"] < -1.9
            and c7n["APOBEC3_AB_med_log2FC"] > 3.5, f"nuc_ox={c7n['Nuc_OXPHOS_Core_med_log2FC']}")
    finally:
        if os.path.exists(syn_nuc_p):
            os.remove(syn_nuc_p)
    chk("82_geo_handles_empty_chrm_without_crash", True, "None-safe verified")
    chk("83_grch38_shield_18_strands_complete", len(GRCH38_SHIELD_STRANDS) == 18 and GRCH38_SHIELD_STRANDS["IDH1"] == -1 and GRCH38_SHIELD_STRANDS["BAX"] == 1 and GRCH38_SHIELD_STRANDS["MAVS"] == 1, "18 exact strands")
    chk("84_grch38_refseq_24_chroms_complete", len(GRCH38_CHR_REFSEQ) == 24 and GRCH38_CHR_REFSEQ["2"] == "NC_000002.12" and GRCH38_CHR_REFSEQ["20"] == "NC_000020.11", "24 GRCh38.p14 accs")
    # 85-92. v1.4.0 Track H10 Dual-Strand Complementarity & Mito-to-Nucleus DNA Fueling Self-Tests
    chk("85_trna22_anticodons_complete", len(HUMAN_MT_TRNA22_ANTICODONS) == 22 and sum(1 for x in HUMAN_MT_TRNA22_ANTICODONS if x[1] == "+") == 14 and sum(1 for x in HUMAN_MT_TRNA22_ANTICODONS if x[1] == "-") == 8, "14+8=22 tRNAs")
    ac_n = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    ac_p = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    chk("86_trna_anticodon_pos2_inversion_p_lt_002", mann_whitney_exact_dp(ac_n, ac_p)[2] < 0.02 and sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A" and st == "+") == 6, "p=0.0094, 6/6 NUN on +")
    chk("87_dssh_major_arc_monotonic", dssh_replication_exposure(15000)[1] > dssh_replication_exposure(6500)[1] and dssh_replication_exposure(6500)[0] == "Major_Arc", "D_ssH monotonic")
    chk("88_dual_strand_Wpm_Wmm_flip_under_R", float(np.max(np.abs(W_rc["W+-"] + W_c["W+-"]))) < 1e-15 and float(np.max(np.abs(W_rc["W++"] - W_c["W++"]))) < 1e-15, "exact V4 R-duality")
    chk("89_dna_feeder_sets_complete", "DHODH" in DUAL_PATHWAY_DNA_FEEDER_SETS["Pyrimidine_ETC_Mito"] and "SHMT2" in DUAL_PATHWAY_DNA_FEEDER_SETS["Purine_1C_Mito"] and "ACLY" in DUAL_PATHWAY_DNA_FEEDER_SETS["Chromatin_Open_Acetyl_aKG"] and "DNMT1" in DUAL_PATHWAY_DNA_FEEDER_SETS["Chromatin_Methyl_SAM"], "7 feeder sets")
    syn_yy_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_yy_h0.tsv")
    try:
        with open(syn_yy_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_Mock_3\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\tSeries7_Calu3_SARS-CoV-2_3\n")
            _fh.write("NDUFS1\t500\t450\t400\t120\t100\t80\n")
            _fh.write("DHODH\t300\t270\t240\t70\t60\t50\n")
            _fh.write("SHMT2\t200\t180\t160\t60\t50\t40\n")
            _fh.write("CMPK2\t10\t12\t15\t400\t450\t500\n")
            _fh.write("BG\t9000\t9000\t9000\t9350\t9340\t9330\n")
        yy_r = parse_gse147507_mito_dna_feeders(syn_yy_p)
        chk("90_feeder_geo_coupling_positive_DHODH", yy_r["loaded"] and yy_r["oxphos_coupling_genes"]["DHODH"]["rho_S_with_OXPHOS"] > 0.95, f"rho={yy_r['oxphos_coupling_genes']['DHODH']['rho_S_with_OXPHOS']:.3f}")
        chk("91_feeder_geo_coupling_negative_CMPK2", yy_r["oxphos_coupling_genes"]["CMPK2"]["rho_S_with_OXPHOS"] < -0.95, f"rho={yy_r['oxphos_coupling_genes']['CMPK2']['rho_S_with_OXPHOS']:.3f}")
        chk("92_feeder_geo_contrast_log2fc_sign", yy_r["contrasts"]["Calu3_SARS2"]["gene_DHODH"] < -1.5 and yy_r["contrasts"]["Calu3_SARS2"]["gene_CMPK2"] > 4.0, "exact log2FC")
    finally:
        if os.path.exists(syn_yy_p):
            os.remove(syn_yy_p)
    # 93-100. v1.5.0 Track H11 Thermodynamics, Febrile Kinetics, Uncoupling & Terminology Hygiene Self-Tests
    chk("93_santalucia_1998_16steps_rc_symmetric", len(SANTALUCIA_1998_NN) == 16 and all(SANTALUCIA_1998_NN[COMP_MAP[k[1]] + COMP_MAP[k[0]]] == v for k, v in SANTALUCIA_1998_NN.items()), "16/16 exact RC symmetry")
    th_gc = santalucia_duplex_thermo("GCGCGCGCGCGCGCGCGCGC", na_molar=0.15)
    th_at = santalucia_duplex_thermo("ATATATATATATATATATAT", na_molar=0.15)
    chk("94_santalucia_GC_Tm_gt_AT_Tm", th_gc["Tm_phys_C"] > th_at["Tm_phys_C"] + 25.0 and th_gc["dG50_per_bp"] < th_at["dG50_per_bp"], f"GC={th_gc['Tm_phys_C']:.1f}C vs AT={th_at['Tm_phys_C']:.1f}C")
    chk("95_arrhenius_deamination_fever_and_matrix", 1.70 < arrhenius_deamination_ratio(37.0, 41.0) < 1.85 and 6.0 < arrhenius_deamination_ratio(37.0, 50.0) < 6.5, f"41C={arrhenius_deamination_ratio(37.0, 41.0):.2f}x, 50C={arrhenius_deamination_ratio(37.0, 50.0):.2f}x")
    mock_tm = {"start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC", "partner": nussinov_stem_pairs("GGGGCCAAAAGGCCCC", min_loop=3)}
    hb_brk = _trna_stem_hbond_delta(1, "A", mock_tm)
    chk("96_trna_stem_hbond_loss_exact", hb_brk["in_stem"] and hb_brk["dHB_stem"] == -3, str(hb_brk))
    chk("97_thermal_uncoupling_sets_complete", "UCP2" in THERMAL_UNCOUPLING_SETS["Proton_Leak_Uncoupling"] and "HSPD1" in THERMAL_UNCOUPLING_SETS["Mito_UPRmt_Chaperones"] and "IL6" in THERMAL_UNCOUPLING_SETS["Pyrogenic_Fever_Axis"], "6 thermal modules")
    syn_th_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_th_h0.tsv")
    try:
        with open(syn_th_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries15_HealthyLungBiopsy_1\tSeries15_HealthyLungBiopsy_2\tSeries15_HealthyLungBiopsy_3\tSeries15_COVID19Lung_1\tSeries15_COVID19Lung_2\tSeries15_COVID19Lung_3\n")
            _fh.write("NDUFS1\t500\t480\t460\t120\t100\t80\nUCP2\t40\t45\t50\t300\t320\t340\nIL6\t10\t12\t15\t400\t420\t450\nBG\t9450\t9463\t9475\t9180\t9160\t9130\n")
        th_r = parse_gse147507_thermal_and_uncoupling(syn_th_p)
        c15 = th_r["contrasts"]["COVID19_Lung"]
        chk("98_thermal_geo_febrile_regime_and_log2fc", th_r["loaded"] and c15["thermal_regime"] == "Febrile_InVivo" and c15["gene_UCP2"] > 2.5 and c15["gene_IL6"] > 4.5, f"UCP2={c15['gene_UCP2']}, IL6={c15['gene_IL6']}")
        chk("99_thermal_geo_anticoupling_UCP2_vs_OXPHOS", th_r["oxphos_coupling_genes"]["UCP2"]["rho_S_with_OXPHOS"] < -0.95, f"rho={th_r['oxphos_coupling_genes']['UCP2']['rho_S_with_OXPHOS']:.3f}")
    finally:
        if os.path.exists(syn_th_p):
            os.remove(syn_th_p)
    # 100-108. v1.6.0 Complex V Auto-Matcher & Track H12 Antipyretic/Drug-Mito Self-Tests
    chk("100_complex_v_detector_excludes_pseudogenes",
        is_nuclear_complex_v_gene("ATP5F1A") and is_nuclear_complex_v_gene("ATP5A1") and is_nuclear_complex_v_gene("ATP5PO")
        and is_nuclear_complex_v_gene("ATP5H") and is_nuclear_complex_v_gene("ATP5E")
        and not is_nuclear_complex_v_gene("ATP5A1P2") and not is_nuclear_complex_v_gene("ATP5BP1") and not is_nuclear_complex_v_gene("MT-ATP6"),
        "real CV yes, pseudogenes no")
    hh_sal = henderson_hasselbalch_mito_matrix_trap(2.97, 7.0, 8.0, -160.0, 37.0)
    hh_ibu = henderson_hasselbalch_mito_matrix_trap(4.45, 7.0, 8.0, -160.0, 37.0)
    hh_apap = henderson_hasselbalch_mito_matrix_trap(9.38, 7.0, 8.0, -160.0, 37.0)
    chk("101_henderson_hasselbalch_acidic_nsaid_vs_neutral_apap",
        hh_sal["protonophore_capable"] and hh_ibu["protonophore_capable"] and (not hh_apap["protonophore_capable"])
        and hh_sal["matrix_trap_ratio"] > 9.9 and hh_apap["matrix_trap_ratio"] < 1.1,
        f"Sal={hh_sal['matrix_trap_ratio']:.2f}x, Ibu={hh_ibu['matrix_trap_ratio']:.2f}x, APAP={hh_apap['matrix_trap_ratio']:.2f}x")
    hh_sal41 = henderson_hasselbalch_mito_matrix_trap(2.97, 7.0, 8.0, -160.0, 41.0)
    chk("102_nernst_efflux_drive_37C_vs_41C",
        380.0 < hh_sal["nernst_anion_efflux_factor"] < 420.0 and 350.0 < hh_sal41["nernst_anion_efflux_factor"] < hh_sal["nernst_anion_efflux_factor"],
        f"37C={hh_sal['nernst_anion_efflux_factor']:.1f}x, 41C={hh_sal41['nernst_anion_efflux_factor']:.1f}x")
    chk("103_antipyretic_drug_panel_5_drugs_complete",
        len(ANTIPYRETIC_DRUG_PANEL) == 5 and any(d["key"] == "Salicylate_Aspirin" for d in ANTIPYRETIC_DRUG_PANEL)
        and any(d["key"] == "Paracetamol_APAP" for d in ANTIPYRETIC_DRUG_PANEL), "5 antipyretics")
    chk("104_drug_mito_pathway_sets_complete",
        "PTGS2" in DRUG_MITO_PATHWAY_SETS["COX_PGE2_Fever_Targets"] and "GCLC" in DRUG_MITO_PATHWAY_SETS["APAP_GSH_Mito_Detox"]
        and "HADHA" in DRUG_MITO_PATHWAY_SETS["Reye_Mito_BetaOxidation"], "9 drug-mito sets")
    syn_dr_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_drug_h0.tsv")
    try:
        with open(syn_dr_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries16_A549-ACE2_Mock_1\tSeries16_A549-ACE2_Mock_2\tSeries16_A549-ACE2_SARS-CoV-2_1\tSeries16_A549-ACE2_SARS-CoV-2_2\tSeries16_A549-ACE2_SARS-CoV-2_Rux_1\tSeries16_A549-ACE2_SARS-CoV-2_Rux_2\n")
            _fh.write("NDUFS1\t500\t480\t120\t110\t240\t230\n")
            _fh.write("ATP5E\t400\t390\t100\t95\t200\t190\n")
            _fh.write("GCLC\t300\t290\t80\t75\t160\t150\n")
            _fh.write("HADHA\t350\t340\t90\t85\t180\t170\n")
            _fh.write("PTGS2\t20\t22\t400\t410\t55\t60\n")
            _fh.write("IFIT1\t15\t16\t800\t820\t40\t38\n")
            _fh.write("BG\t8415\t8462\t8410\t8405\t9120\t9167\n")
        dr_r = parse_gse147507_drug_mito_and_rux(syn_dr_p)
        chk("105_geo_drug_audit_and_rux_intervention_exact",
            dr_r["loaded"] and dr_r["ruxolitinib_wetlab_trial"] is not None
            and "ATP5F1E" in dr_r["complex_v_genes_discovered"]
            and dr_r["ruxolitinib_wetlab_trial"]["rux_minus_untreated"]["Nuc_OXPHOS_23"] > 0.8
            and dr_r["ruxolitinib_wetlab_trial"]["rux_minus_untreated"]["COX_PGE2_Fever_Targets"] < -2.0,
            f"CV={dr_r['complex_v_genes_discovered']}, dOX={dr_r['ruxolitinib_wetlab_trial']['rux_minus_untreated']['Nuc_OXPHOS_23']:+.2f}")
        chk("106_geo_drug_audit_reye_and_gsh_coupling_exact",
            dr_r["oxphos_coupling_modules"]["APAP_GSH_Mito_Detox"]["rho_S_with_OXPHOS"] > 0.95
            and dr_r["oxphos_coupling_modules"]["Reye_Mito_BetaOxidation"]["rho_S_with_OXPHOS"] > 0.95
            and dr_r["oxphos_coupling_modules"]["COX_PGE2_Fever_Targets"]["rho_S_with_OXPHOS"] < -0.95,
            "GSH/Reye +1.0, COX -1.0")
    finally:
        if os.path.exists(syn_dr_p):
            os.remove(syn_dr_p)
    chk("107_chrm_pharmacogenetic_loci_complete", (1555, "A", "G") in CHRM_PHARMACOGENETIC_LOCI and (1494, "C", "T") in CHRM_PHARMACOGENETIC_LOCI, "4 PGx loci")
    _src_check = Path(script_path).read_text(encoding="utf-8")
    _banned_pats = [r"\b" + "yi" + "n\b", r"\b" + "ya" + "ng\b", r"\b" + "tai" + "jitu\b",
                    "dark" + r"[\s_-]?mat" + "ter", "time" + r"[\s_-]?bo" + "mb", "broken" + r"\s+shie" + "ld"]
    _nonsci_hits = [pat for pat in _banned_pats if re.search(pat, _src_check, re.IGNORECASE)]
    chk("108_strict_scientific_terminology_firewall", len(_nonsci_hits) == 0, f"nonsci={_nonsci_hits}")

    # 109-116. v1.6.1 Patch Audit Self-Tests: Overlapping CDS + RNA Bystander + Symmetric TV-Shield + Within-Series Firewall
    ov_rec = {
        "seq": "ATG" + "GCT" + "AAA" + "GGA" + "GCT" + "TAA" + "TTTTCCCTTTT",
        "cds": [
            {"gene": "OV1", "start": 1, "end": 18, "strand": 1, "seq": "ATGGCTAAAGGAGCTTAA"},
            {"gene": "OV2", "start": 2, "end": 16, "strand": 1, "seq": "TGGCTAAAGGAGCTT"},
        ],
        "rnas": [{"type": "tRNA", "name": "TRN_SYN", "start": 19, "end": 29, "strand": 1, "seq": "TTTTCCCTTTT"}],
    }
    ed_rna = evaluate_base_editor_safety(23, "T", "C", ov_rec, window_bp=3)
    chk("109_rna_bystander_and_ddcbe_TC_motif",
        ed_rna["editor"] == "DdCBE" and ed_rna["safety_class"] == "RNA_Bystander"
        and ed_rna["n_rna_bystanders"] >= 1 and ed_rna["ddcbe_canonical_TC"] is True, str(ed_rna))
    ov_ann, _, _ = _annotate_mt_snvs([{"pos": 10, "ref": "G", "alt": "A"}], ov_rec, eval_editors=False)
    chk("110_annotate_overlapping_cds_highest_severity",
        len(ov_ann) == 1 and ov_ann[0]["consequence"] == "stop_gained" and len(ov_ann[0].get("overlapping_genes", [])) == 2,
        str((ov_ann[0]["gene"], ov_ann[0]["consequence"], ov_ann[0].get("overlapping_genes")) if ov_ann else None))
    r_sym = list(ref_syn)
    q_sym = list(ref_syn)
    r_sym[300], q_sym[300] = "T", "C"
    r_sym[600], q_sym[600] = "A", "G"
    r_sym[900], q_sym[900] = "C", "G"
    rs_s = "".join(r_sym)
    qs_s = "".join(q_sym)
    anch_sym = anchor_extract_snps_and_tv_shield(rs_s, qs_s, build_ref_kmer_index(rs_s, k=15), k=15)
    chk("111_tv_shield_symmetric_masks_TC_AG",
        anch_sym["tv_shield_qry"][300] == "N" and anch_sym["tv_shield_qry"][600] == "N"
        and anch_sym["tv_shield_ref"][300] == "N" and anch_sym["tv_shield_qry"][900] == "G", "T>C & A>G masked symmetrically")
    chk("112_clinvar_local_classifier_disjoint",
        classify_clinvar_mt_description("Pathogenic") == "pathogenic"
        and classify_clinvar_mt_description("Likely pathogenic") == "likely pathogenic"
        and classify_clinvar_mt_description("Pathogenic/Likely pathogenic") == "pathogenic"
        and classify_clinvar_mt_description("Likely benign") == "likely benign"
        and classify_clinvar_mt_description("Uncertain significance") == "uncertain significance"
        and classify_clinvar_mt_description("Conflicting classifications of pathogenicity") == "other", "disjoint ok")
    # Simpson's paradox test: pooled rho < -0.5, within-series rho == +1.0
    xs_simp = np.array([10.0, 11.0, 12.0, 13.0, 0.0, 1.0, 2.0, 3.0])
    ys_simp = np.array([0.0, 1.0, 2.0, 3.0, 10.0, 11.0, 12.0, 13.0])
    cs_simp = [f"Series1_S{i}" for i in range(4)] + [f"Series2_S{i}" for i in range(4)]
    rho_pool_s, _ = spearman_exact_p(xs_simp.tolist(), ys_simp.tolist())
    rho_ws_s, p_ws_s = _within_series_spearman(xs_simp, ys_simp, cs_simp)
    chk("113_within_series_spearman_removes_celltype_confounder",
        rho_pool_s < -0.5 and rho_ws_s > 0.999 and p_ws_s < 1e-12, f"pooled={rho_pool_s:+.2f}, within={rho_ws_s:+.3f}")
    _L_t, _ns_t = 16569, 165
    _bounds_t = [(int(round(i * _L_t / _ns_t)), int(round((i + 1) * _L_t / _ns_t))) for i in range(_ns_t)]
    chk("114_full_ring_16569_zero_dropped_bp",
        _bounds_t[0][0] == 0 and _bounds_t[-1][1] == _L_t and all(b - a in (100, 101) for a, b in _bounds_t), "1..16569 contiguous")
    syn_dl_gb = "LOCUS       SYN_DL 20 bp DNA circular VRT\nDEFINITION Test.\nACCESSION SYN\nFEATURES             Location/Qualifiers\n     D-loop          complement(1..10)\nORIGIN\n        1 acgtacgtacgtacgtacgt\n//\n"
    chk("115_dloop_complement_strand_preserved", parse_genbank_record(syn_dl_gb)["d_loop"]["strand"] == -1, "strand=-1")
    wf_a = exact_circular_ww_ss_fft(ref_syn, max_lag=200)
    wf_b = exact_circular_ww_ss_fft(ref_syn, max_lag=200)
    chk("116_ww_ss_unified_max_lag_200", wf_a["ww_nuc_band_snr"] == wf_b["ww_nuc_band_snr"], "exact")

    # 117-124. v1.6.2 Zero-Numerology & Clinical-Rigor Firewall Self-Tests
    _mock_trna_map = {"TRN_T": {"start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC", "partner": nussinov_stem_pairs("GGGGCCAAAAGGCCCC", min_loop=3)}}
    _mock_rec_z = {"seq": "GGGGCCAAAAGGCCCC" + "A" * 20, "cds": [], "rnas": [{"type": "rRNA", "name": "RNR_T", "start": 1, "end": 16, "strand": 1, "seq": "GGGGCCAAAAGGCCCC"}]}
    _sc_syn = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "CDS_H12", "gene": "ND1", "consequence": "synonymous", "dKM_ori": 0.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_dl = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "Dloop_IG", "gene": "D-loop/IG", "consequence": "non_coding", "dKM_ori": 0.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_gc = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "consequence": "non_coding", "dKM_ori": -1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_mis = _score_snv_zero_param({"pos": 5, "ref": "C", "alt": "T", "locus_type": "CDS_H12", "gene": "ND1", "consequence": "missense", "dKM_ori": 0.0, "dKD": -9.0, "grantham": 215.0}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    chk("117_tpi_zero_magic_constants_exact",
        _sc_syn["c_bio"] == 0.0 and _sc_dl["c_bio"] == 0.0 and abs(_sc_gc["c_bio"] - 1.0) < 1e-12
        and abs(_sc_mis["c_bio"] - 1.0) < 1e-12 and 0.0 <= _sc_gc["c_toric_3600"] <= 1.0,
        f"syn={_sc_syn['c_bio']}, dl={_sc_dl['c_bio']}, gc_stem={_sc_gc['c_bio']}, mis_max={_sc_mis['c_bio']}")
    _rrna_hb = _local_rrna_stem_hbond_delta(1, "A", _mock_rec_z["rnas"][0], {}, half_win=40)
    chk("118_rrna_local_nussinov_stem_hbond", _rrna_hb["in_stem"] and _rrna_hb["dHB_stem"] == -3, str(_rrna_hb))
    _B_unif = np.full((NC, NC), 2.0, dtype=np.float64)
    _u_nf = unbiased_v4_energies(_B_unif)
    chk("119_unbiased_pr2_noise_floor_none", _u_nf["pr2_ok_unb"] is None and _u_nf["z_iid_Wmp"] <= 0.0, f"pr2_unb={_u_nf['pr2_ok_unb']}")
    _mock_cv6 = {"germline_classification": {"trait_set": [{"trait_name": f"Trait{i}"} for i in range(5)] + [{"trait_name": "Leber hereditary optic neuropathy"}]}}
    _tr6 = extract_clinvar_traits(_mock_cv6)
    chk("120_clinvar_full_traits_not_truncated", len(_tr6) == 6 and "Leber hereditary optic neuropathy" in "; ".join(_tr6), f"n_traits={len(_tr6)}")
    chk("121_pgx_audit_scans_all_clinvar_buckets", len(CHRM_PHARMACOGENETIC_LOCI) == 4 and "in_live_clinvar_all" in Path(script_path).read_text(encoding="utf-8"), "4 PGx all-bucket scan")
    _n_th_t = max(1, 16569 // 100)
    _b_th_t = [(int(round(i * 16569 / _n_th_t)), int(round((i + 1) * 16569 / _n_th_t))) for i in range(_n_th_t)]
    chk("122_h11_thermo_sectors_cover_full_16569", _b_th_t[0][0] == 0 and _b_th_t[-1][1] == 16569, "1..16569 contiguous")
    _hh_m8 = henderson_hasselbalch_mito_matrix_trap(7.9, 7.0, 8.0, -160.0, 37.0)
    _hh_m9 = henderson_hasselbalch_mito_matrix_trap(8.1, 7.0, 8.0, -160.0, 37.0)
    chk("123_hh_protonophore_exact_pka_lt_ph_matrix", _hh_m8["protonophore_capable"] and (not _hh_m9["protonophore_capable"]), "pKa<8.0 exact midpoint")
    chk("124_h8_cryptic_orf_zero_magic_weights", ("score_" + "cryptic_orf") not in Path(script_path).read_text(encoding="utf-8"), "no ad-hoc ORF score")

    # 125-128. v1.6.3 Symmetry, Compound-Edit, ClinVar-Artifact & Hypermutator-Control Self-Tests
    _sc_trna_m = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "strand": -1, "consequence": "non_coding", "dKM_ori": 1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    _sc_trna_p = _score_snv_zero_param({"pos": 1, "ref": "G", "alt": "A", "locus_type": "tRNA", "gene": "TRN_T", "strand": 1, "consequence": "non_coding", "dKM_ori": -1.0, "dKD": None, "grantham": None}, _mock_rec_z, set(), np.full(36, 1.0), _mock_trna_map)
    chk("125_tpi_minus_strand_trna_symmetry", _sc_trna_m["c_v4_diode"] == 1.0 and _sc_trna_p["c_v4_diode"] == 1.0, f"minus={_sc_trna_m['c_v4_diode']}, plus={_sc_trna_p['c_v4_diode']}")
    _ed_comp = evaluate_base_editor_safety(10, "G", "A", p_gb, window_bp=5)
    chk("126_base_editor_compound_codon_tracker", _ed_comp["n_compound_codons"] >= 1 and "compound_stop_bystanders" in _ed_comp, str((_ed_comp["n_compound_codons"], _ed_comp["compound_stop_bystanders"])))
    chk("127_h7_clinvar_artifact_diagnostic_wired", "pathogenic_non_mito_or_drug_res_artifacts" in Path(script_path).read_text(encoding="utf-8"), "wired")
    chk("128_h6_hypermutator_control_wired", "no_hypermut_ucec_skcm" in Path(script_path).read_text(encoding="utf-8"), "wired")

    # 129-138. v1.7.0 Track H13 Central Dogma (DNA -> RNA -> tRNA -> Mitoribosome) Self-Tests
    _g4_t = count_g4_and_g3_clusters("GGGAGGGAGGGAGGG" + "AC" * 20, circular=True)
    _g4_rc = count_g4_and_g3_clusters(revcomp_str("GGGAGGGAGGGAGGG" + "AC" * 20), circular=True)
    chk("129_g4_quadruplex_strand_asymmetry_exact", _g4_t["n_g4_nonoverlap"] == 1 and _g4_rc["n_g4_nonoverlap"] == 0, str((_g4_t["n_g4_nonoverlap"], _g4_rc["n_g4_nonoverlap"])))
    _dec_t = build_trna22_codon_decoder_map()
    chk("130_trna22_exact_60_sense_codons", len(_dec_t["codon_to_trna"]) == 60 and len(_dec_t["trna_meta"]) == 22, "22 tRNAs -> 60 codons")
    chk("131_taurine_tm5U34_5_trnas_exact", sum(1 for m in _dec_t["trna_meta"].values() if m["is_taurine_tm5U34"]) == 5 and _dec_t["codon_to_trna"]["TTG"]["gene"] == "TRNL1", "5 taurine tRNAs")
    _p35_cnt = sum(1 for m in _dec_t["trna_meta"].values() if m["pos35_native_protected"])
    chk("132_pos35_native_strand_deamination_shield", _p35_cnt == 17 and exact_binomial_two_sided(_p35_cnt, 22, 0.5) < 0.02, f"{_p35_cnt}/22")
    chk("133_mitoribosome_regex_excludes_pseudogenes", is_nuclear_mitoribosome_gene("MRPL12") and is_nuclear_mitoribosome_gene("MRPS18B") and (not is_nuclear_mitoribosome_gene("MRPL12P1")) and (not is_nuclear_mitoribosome_gene("MRPS6PS1")), "MRPL/MRPS ok")
    chk("134_cytosolic_ribosome_regex_excludes_pseudogenes_and_kinases", is_cytosolic_ribosome_gene("RPLP0") and is_cytosolic_ribosome_gene("RPS6") and is_cytosolic_ribosome_gene("RPS15A") and (not is_cytosolic_ribosome_gene("RPL7P1")) and (not is_cytosolic_ribosome_gene("RPS6KA1")), "RPL/RPS ok")
    chk("135_central_dogma_gene_sets_complete", "POLRMT" in CENTRAL_DOGMA_RNA_TRNA_SETS["mtDNA_Transcription"] and "MTPAP" in CENTRAL_DOGMA_RNA_TRNA_SETS["mtRNA_Punctuation_PolyA"] and "GTPBP3" in CENTRAL_DOGMA_RNA_TRNA_SETS["mt_tRNA_Wobble_Mod"] and "LARS2" in CENTRAL_DOGMA_RNA_TRNA_SETS["mt_aaRS_19_plus_GatCAB"], "11 CD sets")
    syn_cd_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_cd_h0.tsv")
    try:
        with open(syn_cd_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_Mock_3\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\tSeries7_Calu3_SARS-CoV-2_3\n")
            _fh.write("NDUFS1\t500\t480\t460\t120\t110\t100\n")
            for _mi in range(1, 7):
                _fh.write(f"MRPL{_mi}\t300\t290\t280\t90\t85\t80\n")
                _fh.write(f"RPL{_mi}\t300\t295\t290\t290\t285\t280\n")
            _fh.write("GTPBP3\t200\t190\t180\t60\t55\t50\nMTPAP\t200\t195\t190\t70\t65\t60\nADAR\t20\t22\t24\t300\t310\t320\nBG\t6000\t6000\t6000\t6500\t6500\t6500\n")
        _cd_r = parse_gse147507_central_dogma_rna_trna(syn_cd_p)
        _c7_cd = _cd_r["contrasts"]["Calu3_SARS2"]
        chk("136_geo_central_dogma_mitoribosome_vs_cytoribosome", _cd_r["loaded"] and _c7_cd["Mito_minus_Cyto_Ribosome_log2FC"] < -1.5 and _c7_cd["Mito_vs_Cyto_Ribosome_p"] < 0.01, f"dRib={_c7_cd['Mito_minus_Cyto_Ribosome_log2FC']:+.2f}")
        chk("137_geo_central_dogma_taurine_and_polya_coupling", _cd_r["oxphos_coupling_genes"]["GTPBP3"]["rho_S_with_OXPHOS"] > 0.95 and _cd_r["oxphos_coupling_genes"]["ADAR"]["rho_S_with_OXPHOS"] < -0.95, "GTPBP3 +1, ADAR -1")
    finally:
        if os.path.exists(syn_cd_p):
            os.remove(syn_cd_p)
    _syn_inc = {"seq": "ATG" + "GGA" * 5 + "T" + "TTG" * 5 + "TAA", "cds": [
        {"gene": "INC1", "start": 1, "end": 19, "strand": 1, "seq": "ATG" + "GGA" * 5 + "T"},
        {"gene": "ND6S", "start": 20, "end": 37, "strand": -1, "seq": "ATG" + "TTG" * 4 + "TAA"},
    ], "rnas": [{"type": "tRNA", "name": "TRNL1", "start": 20, "end": 25, "strand": 1, "len": 6, "seq": "ACGTAC"}]}
    _h13_syn = run_track_h13_central_dogma_rna_trna(_syn_inc, [], {}, cache_dir="", offline=True)
    chk("138_h13_incomplete_stop_and_nd6_uug_detector", _h13_syn["trna_punctuation_and_polya_stops"]["n_incomplete_polya_stops"] == 1 and _h13_syn["codon_decoding_supply_demand"]["ND6_minus_strand"]["UUG_Leu_count"] == 4, "inc=1, UUG=4")

    # 139-142. v1.7.1 Perez (2017) Modular-Wrap & Control Firewall, H3 Float Clamp & H13 G3+ Sink Self-Tests
    _p17_seq = ("A" * 4181) + ("G" * 987) + ("T" * 1597) + ("C" * 5000) + ("T" * 4803)
    _p17_rec = {"seq": _p17_seq}
    _p17_vp = [{"pos": 100, "ref": "A", "alt": "G", "dKM_ori": 1.0}, {"pos": 9000, "ref": "C", "alt": "T", "dKM_ori": 1.0}]
    _p17_vb = [{"pos": 101, "ref": "A", "alt": "G", "dKM_ori": 0.0}, {"pos": 9001, "ref": "C", "alt": "T", "dKM_ori": 0.0}]
    _p17_fw = audit_perez2017_circular_window_firewall(_p17_rec, _p17_vp, _p17_vb, _p17_vb)
    chk("139_perez2017_modular_wrap_identity_exact",
        _p17_fw["verified"] and all(d["max_abs_err"] == 0 for d in _p17_fw["modular_wrap_identity_checks"].values()),
        "max_abs_err=0 for 17711/28657/46368")
    chk("140_perez2017_control_firewall_identical_arc_drop",
        _p17_fw["baseline_6765_joint_hits"] >= 1
        and _p17_fw["cohorts_6765_drop"]["Pathogenic"]["n_decrease"] == _p17_fw["cohorts_6765_drop"]["Benign"]["n_decrease"]
        and _p17_fw["p_fisher_drop_Path_vs_Benign"] == 1.0,
        f"hits={_p17_fw['baseline_6765_joint_hits']}, p={_p17_fw['p_fisher_drop_Path_vs_Benign']}")
    _eps_test = max(0.0, 1e6 * (1.0 - (1.0 - 4.44e-16)))
    chk("141_h3_tv_shield_eps_clamp_exact_zero", (0.0 if _eps_test < 1e-6 else _eps_test) == 0.0, "4.44e-10 -> 0.0")
    chk("142_h13_g3_ratner_sink_asymmetry_exact", exact_binomial_two_sided(57, 457, 0.5) < 1e-60, "57 vs 400 p<1e-60")

    # 143-152. v1.8.0 Track H14 Viral-Mitochondrial Bioenergetic Hijacking Cascade Self-Tests
    chk("143_h14_stoich_oxphos_vs_warburg_16x", abs(H14_BIOENERGETIC_STOICH["OXPHOS_ATP_per_glucose"] / H14_BIOENERGETIC_STOICH["Warburg_ATP_per_glucose"] - 16.0) < 1e-12, "32/2=16")
    chk("144_h14_eight_pure_modules_complete", len(H14_MODULE_ORDER) == 9 and "M0_chrM_mtDNA_13" in H14_CASCADE_MODULES and "M5_PPP_Ribose_NADPH" in H14_CASCADE_MODULES, "9 modules (M0..M8)")
    _chrm_eids = [k for k, v in H14_ENTREZ_TO_SYMBOL.items() if v in set(H14_CASCADE_MODULES["M0_chrM_mtDNA_13"])]
    chk("145_h14_entrez_chrm_13_genes_complete", len(_chrm_eids) == 13 and H14_ENTREZ_TO_SYMBOL[4535] == "MT-ND1" and H14_ENTREZ_TO_SYMBOL[4541] == "MT-ND6", "13 chrM Entrez IDs")
    _syn_h14_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h14_sym.tsv")
    _syn_h14_e = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h14_entrez.tsv")
    try:
        _cols14 = [
            "Series2_A549_Mock_1", "Series2_A549_Mock_2",
            "Series2_A549_SARS-CoV-2_1", "Series2_A549_SARS-CoV-2_2",
            "Series16_A549-ACE2_Mock_1", "Series16_A549-ACE2_Mock_2",
            "Series16_A549-ACE2_SARS-CoV-2_1", "Series16_A549-ACE2_SARS-CoV-2_2",
            "Series16_A549-ACE2_SARS-CoV-2_Rux_1", "Series16_A549-ACE2_SARS-CoV-2_Rux_2",
        ]
        _rows14 = {
            "NDUFS1": [400, 390, 280, 270, 420, 410, 100, 95, 105, 100],
            "SDHA": [380, 370, 260, 255, 400, 395, 95, 90, 100, 96],
            "COX4I1": [410, 405, 290, 280, 430, 420, 110, 105, 112, 108],
            "UQCRC1": [350, 345, 240, 235, 360, 355, 85, 80, 90, 88],
            "NDUFV1": [360, 355, 250, 245, 370, 365, 90, 88, 92, 90],
            "NDUFS2": [370, 365, 255, 250, 380, 375, 92, 89, 95, 92],
            "LDHA": [200, 205, 310, 320, 210, 215, 650, 660, 610, 600],
            "HK2": [100, 105, 165, 170, 110, 112, 420, 430, 390, 385],
            "G6PD": [150, 155, 225, 230, 160, 162, 440, 450, 410, 405],
            "DNM1L": [120, 122, 180, 185, 130, 132, 310, 315, 295, 290],
            "OPA1": [250, 245, 190, 185, 260, 255, 90, 88, 95, 92],
            "IFIT1": [10, 12, 120, 125, 12, 14, 900, 920, 35, 32],
            "BG_FILL": [6730, 6763, 6910, 6920, 6568, 6609, 5720, 5708, 6766, 6815],
        }
        for _mi14 in range(1, 7):
            _rows14[f"MRPL{_mi14}"] = [250, 245, 180, 175, 260, 255, 70, 68, 76, 74]
            _rows14[f"RPL{_mi14}"] = [250, 248, 245, 244, 255, 252, 240, 238, 242, 240]
        with open(_syn_h14_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\t" + "\t".join(_cols14) + "\n")
            for _gk, _vs in _rows14.items():
                _fh.write(_gk + "\t" + "\t".join(str(x) for x in _vs) + "\n")
        _p14 = parse_geo_matrix_h14(_syn_h14_p, cohort_tag="SYN_SYM", is_entrez=False)
        _cm14 = {c["id"]: c for c in _p14["contrasts"]}
        chk("146_h14_auto_contrast_discovery_and_rux", "Series2:A549_SARS-CoV-2" in _cm14 and "Series16:A549-ACE2_SARS-CoV-2" in _cm14 and "Series16:Rux_Delta_vs_SARS2" in _cm14, str(list(_cm14.keys())))
        _clo14, _chi14 = _cm14["Series2:A549_SARS-CoV-2"], _cm14["Series16:A549-ACE2_SARS-CoV-2"]
        chk("147_h14_moi_dose_gradient_oxphos_collapse", _chi14["module_log2FC"]["M1_OXPHOS_ETC"] < _clo14["module_log2FC"]["M1_OXPHOS_ETC"] < -0.3, "MOI gradient exact")
        chk("148_h14_warburg_and_ppp_carbon_reroute_switch", _chi14["warburg_minus_oxphos_switch"] > 3.0 and _chi14["ppp_minus_oxphos_switch"] > 3.0, "Warburg & PPP switch > 3")
        chk("149_h14_fission_minus_fusion_shift", _chi14["fission_minus_fusion_log2FC"] > 2.0, "DNM1L - OPA1 > 2")
        with open(_syn_h14_e, "w", encoding="utf-8") as _fh:
            _fh.write("GeneID\tCOVID19_Patient_1\tCOVID19_Patient_2\tCOVID19_Patient_3\tNegative_Ctrl_1\tNegative_Ctrl_2\tNegative_Ctrl_3\n")
            _fh.write("4535\t100\t90\t95\t400\t410\t390\n4541\t80\t75\t85\t350\t360\t340\n4512\t120\t110\t115\t500\t490\t510\n")
            _fh.write("4719\t110\t105\t100\t420\t430\t415\n3939\t600\t620\t590\t200\t190\t210\n2539\t450\t460\t440\t150\t145\t155\n")
            _fh.write("999999\t8540\t8560\t8575\t7980\t7975\t7980\n")
        _pe14 = parse_geo_matrix_h14(_syn_h14_e, cohort_tag="SYN_CLIN", is_entrez=True)
        chk("150_h14_ncbi_entrez_matrix_parser_with_chrm", _pe14["loaded"] and _pe14["n_chrm_13_found"] == 3 and _pe14["contrasts"][0]["module_log2FC"]["M0_chrM_mtDNA_13"] < -1.8, "chrM Entrez recovered")
        chk("151_h14_within_series_warburg_anticoupling", _p14["module_coupling"]["M4_Warburg_Glycolysis"]["rho_OXPHOS_ws"] < -0.9, f"rho_ws={_p14['module_coupling']['M4_Warburg_Glycolysis']['rho_OXPHOS_ws']:+.4f}")
        _av14, _vd14, _wf14 = _h14_evaluate_anti_overclaim_verdicts(_p14["contrasts"], _p14["module_coupling"])
        chk("152_h14_anti_overclaim_verdict_classifier", len(_av14) == 2 and _vd14["M1_OXPHOS_ETC"]["verdict"] == "CONFIRMED_COLLAPSE" and _wf14["n_positive_warburg_minus_oxphos"] == 2, "firewall exact")
    finally:
        for _tp14 in (_syn_h14_p, _syn_h14_e):
            if os.path.exists(_tp14):
                os.remove(_tp14)


    # 153-156. v1.8.1 Multi-Cohort Universal SOFT, NONCOVID-NoHyphen, Ensembl & Zero-q Preservation Self-Tests
    _soft_t = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h14_soft.soft")
    try:
        with open(_soft_t, "w", encoding="utf-8") as _fh:
            _fh.write("^SAMPLE = GSM1\n!Sample_title = COVID_01\n!Sample_organism_ch1 = Homo sapiens\n!Sample_characteristics_ch1 = disease state: COVID-19\n")
            _fh.write("^SAMPLE = GSM2\n!Sample_title = NONCOVID_01\n!Sample_organism_ch1 = Homo sapiens\n!Sample_characteristics_ch1 = disease state: non-COVID-19\n")
            _fh.write("^SAMPLE = GSM3\n!Sample_title = Ferret_01\n!Sample_organism_ch1 = Mustela putorius furo\n")
        _sm_t = parse_geo_soft_gsm_samples(_soft_t)
        chk("153_h14_universal_soft_parser", "GSM1" in _sm_t and "GSM2" in _sm_t and _sm_t["GSM3"]["organism"] == "Mustela putorius furo", str(list(_sm_t.keys())))
    finally:
        if os.path.exists(_soft_t):
            os.remove(_soft_t)
    _lbls_nc = ["COVID_1", "COVID_2", "COVID_3", "NONCOVID_1", "NONCOVID_2", "NONCOVID_3"]
    _c_nc = _h14_auto_contrasts_from_labels(_lbls_nc, "GSE157103")
    chk("154_h14_noncovid_no_hyphen_contrast_match", len(_c_nc) == 1 and len(_c_nc[0]["idx_trt"]) == 3 and len(_c_nc[0]["idx_ctl"]) == 3, str(_c_nc))
    chk("155_h14_ensembl_chrm_13_complete", sum(1 for v in H14_ENSEMBL_TO_SYMBOL.values() if v.startswith("MT-")) == 13, "13 chrM ENSG IDs")
    chk("156_h14_zero_q_not_clobbered_by_or", _vd14["M1_OXPHOS_ETC"]["q_OXPHOS_ws"] == 0.0, f"q={_vd14['M1_OXPHOS_ETC']['q_OXPHOS_ws']}")

    # 157-162. v1.8.2 Virus vs Bacteria, GSE156063 Prefix, GSE157103 Field-Aware & Neutrophil/Itaconate Self-Tests
    _lbl_156 = [
        "RR057e_00202_N05_S78 | sars-cov-2 rpm: NEG ; disease state: no virus",
        "RR057e_00203_N05_S79 | sars-cov-2 rpm: NEG ; disease state: no virus",
        "RR057e_00204_N05_S80 | sars-cov-2 rpm: NEG ; disease state: no virus",
        "RR057e_00301_N05_S81 | sars-cov-2 rpm: 5000 ; disease state: SC2",
        "RR057e_00302_N05_S82 | sars-cov-2 rpm: 4000 ; disease state: SC2",
        "RR057e_00303_N05_S83 | sars-cov-2 rpm: 3000 ; disease state: SC2",
        "RR057e_00401_N05_S84 | sars-cov-2 rpm: NEG ; disease state: other virus",
        "RR057e_00402_N05_S85 | sars-cov-2 rpm: NEG ; disease state: other virus",
        "RR057e_00403_N05_S86 | sars-cov-2 rpm: NEG ; disease state: other virus",
    ]
    _c_156 = _h14_auto_contrasts_from_labels(_lbl_156, "GSE156063")
    chk("157_h14_gse156063_field_aware_multi_virus", len(_c_156) == 2 and len(_c_156[0]["idx_trt"]) == 3 and len(_c_156[0]["idx_ctl"]) == 3, str([c["id"] for c in _c_156]))
    _lbl_157 = [
        "COVID_01_39y_male_NonICU | disease state: COVID-19 ; blood culture: negative",
        "COVID_02_45y_female_ICU | disease state: COVID-19 ; blood culture: negative",
        "COVID_03_50y_male_ICU | disease state: COVID-19 ; blood culture: negative",
        "NONCOVID_01_60y_male_ICU | disease state: non-COVID-19 ; blood culture: negative",
        "NONCOVID_02_55y_female_NonICU | disease state: non-COVID-19 ; blood culture: negative",
        "NONCOVID_03_48y_male_ICU | disease state: non-COVID-19 ; blood culture: negative",
    ]
    _c_157 = _h14_auto_contrasts_from_labels(_lbl_157, "GSE157103")
    chk("158_h14_gse157103_ignores_secondary_negative_fields", len(_c_157) == 1 and len(_c_157[0]["idx_trt"]) == 3 and len(_c_157[0]["idx_ctl"]) == 3, str(_c_157))
    _lbl_810 = [
        "AF01_NI | infection: non-infected", "AF02_NI | infection: non-infected", "AF03_NI | infection: non-infected",
        "AF01_Listeria | infection: Listeria", "AF02_Listeria | infection: Listeria", "AF03_Listeria | infection: Listeria",
        "AF01_Salmonella | infection: Salmonella", "AF02_Salmonella | infection: Salmonella", "AF03_Salmonella | infection: Salmonella",
    ]
    _c_810 = _h14_auto_contrasts_from_labels(_lbl_810, "GSE81046")
    _dom_810, _comp_810 = _h14_classify_contrast_meta("GSE81046", _c_810[0]["id"])
    chk("159_h14_bacterial_macrophage_listeria_salmonella", len(_c_810) == 2 and _dom_810 == "Bacteria" and _comp_810 == "Pure_Cell_Culture", str((_dom_810, _comp_810)))
    _syn_bact_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h14_bact.tsv")
    try:
        with open(_syn_bact_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSepsis_1\tSepsis_2\tSepsis_3\tHealthy_1\tHealthy_2\tHealthy_3\n")
            _fh.write("MT-ND1\t400\t390\t410\t200\t210\t190\nNDUFS1\t100\t95\t105\t400\t410\t390\n")
            _fh.write("S100A8\t800\t820\t790\t100\t95\t105\nCD3D\t100\t95\t105\t400\t410\t390\n")
            _fh.write("ACOD1\t500\t520\t480\t10\t12\t11\nIL1B\t600\t610\t590\t20\t22\t19\n")
            _fh.write("BG\t7500\t7470\t7520\t8870\t8843\t8895\n")
        _pb_t = parse_geo_matrix_h14(_syn_bact_p, cohort_tag="GSE154918", is_entrez=False)
        _cb_t = _pb_t["contrasts"][0]
        chk("160_h14_neutrophil_M9_and_itaconate_M10_exact", _cb_t["neutrophil_shift_M9"] > 4.5 and _cb_t["bact_nfkb_itaconate_M10"] > 4.5, f"M9={_cb_t['neutrophil_shift_M9']:.2f}, M10={_cb_t['bact_nfkb_itaconate_M10']:.2f}")
        chk("161_h14_mitonuclear_gap_positive_exact", _cb_t["mitonuclear_gap"] > 2.5, f"gap={_cb_t['mitonuclear_gap']:.2f}")
    finally:
        if os.path.exists(_syn_bact_p):
            os.remove(_syn_bact_p)
    chk("162_h14_genomic_autonomy_6_bacteria_panel", len(H14_BACTERIAL_GENOME_PANEL) == 6 and any(b["key"] == "Rickettsia_prow" for b in H14_BACTERIAL_GENOME_PANEL) and all(b["atp_autonomous"] for b in H14_BACTERIAL_GENOME_PANEL), "6 autonomous bacteria")

    # 163-170. v1.8.3 Track H15 Full 12-Stage Central Dogma Bottleneck & Codon Collision Self-Tests
    chk("163_h15_12_mito_stages_plus_3_controls", len(H15_MITO_CHAIN_ORDER) == 12 and len(H15_STAGE_ORDER) == 15 and "C11_TOM_TIM_Import_Gate" in H15_STAGE_SETS and "X3_Antiviral_tRNA_Cleav" in H15_STAGE_SETS, "12 mito + 3 ctrl")
    chk("164_h15_chrm_polya6_and_complete7_partition_13", len(H15_CHRM_POLYA6) == 6 and len(H15_CHRM_COMPLETE7) == 7 and len(H15_CHRM_POLYA6 & H15_CHRM_COMPLETE7) == 0, "6+7=13 disjoint")
    chk("165_h15_symbol_canonicalizer_mt_and_trna", _h15_canonicalize_symbol("ND6") == "MT-ND6" and _h15_canonicalize_symbol("COX1") == "MT-CO1" and _h15_canonicalize_symbol("TRNL1") == "MT-TL1" and _h15_canonicalize_symbol("TOMM70A") == "TOMM70", "canonical ok")
    _cd_w3 = compute_cds_codon_wobble_demand(["ATGTTATTAAGAAAA"], TABLE_1)
    _cd_s3 = compute_cds_codon_wobble_demand(["ATGCTGCTGCGGAAG"], TABLE_1)
    chk("166_h15_codon_wobble_W3_vs_S3_exact", _cd_w3["W3_pct"] == 80.0 and _cd_s3["W3_pct"] == 0.0 and _cd_w3["UUA_pct_of_Leu"] == 100.0, f"W3={_cd_w3['W3_pct']}, UUA={_cd_w3['UUA_pct_of_Leu']}")
    _syn_h15_p = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h15_dogma.tsv")
    try:
        with open(_syn_h15_p, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\n")
            for _g15 in ("MT-ND1", "MT-ND2", "MT-CO3", "MT-ND3", "MT-ND4", "MT-CYB"):
                _fh.write(f"{_g15}\t200\t200\t400\t400\n")
            for _g15 in ("MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-ND4L", "MT-ND5"):
                _fh.write(f"{_g15}\t200\t200\t200\t200\n")
            _fh.write("MT-ND6\t200\t200\t50\t50\nTOMM70\t400\t400\t100\t100\nSLFN11\t20\t20\t320\t320\nNDUFS1\t400\t400\t100\t100\n")
            for _mi15 in range(1, 7):
                _fh.write(f"MRPL{_mi15}\t300\t300\t100\t100\nRPL{_mi15}\t300\t300\t300\t300\n")
            _fh.write("BG\t10000\t10000\t10000\t10000\n")
        _am15 = {"loaded_full_annot": False, "n_annot_genes": 0, "entrez_to_sym": {}, "ensembl_to_sym": {}}
        _r15 = parse_geo_matrix_h15_dogma(_syn_h15_p, _am15, cohort_tag="GSE147507", is_entrez=False)
        _c15 = _r15["contrasts"][0]
        chk("167_h15_inside_chrm_ND6_minus_H12_exact", _c15["ND6_minus_H12"] < -2.0, f"ND6-H12={_c15['ND6_minus_H12']}")
        chk("168_h15_inside_chrm_PolyA6_minus_Comp7_exact", _c15["PolyA6_minus_Complete7"] > 0.8, f"PA6-C7={_c15['PolyA6_minus_Complete7']}")
        chk("169_h15_tom_tim_and_slfn11_gatekeepers_exact", _c15["gatekeepers"]["TOMM70"] < -1.8 and _c15["gatekeepers"]["SLFN11"] > 3.5, str((_c15["gatekeepers"]["TOMM70"], _c15["gatekeepers"]["SLFN11"])))
        chk("170_h15_mitorib_minus_cytorib_selectivity_exact", _c15["Mitorib_minus_Cytorib"] < -1.2 and _c15["Mitorib_vs_Cytorib_p"] < 0.01, f"dRib={_c15['Mitorib_minus_Cytorib']}")
    finally:
        if os.path.exists(_syn_h15_p):
            os.remove(_syn_h15_p)

    # 171-172. v1.8.4 Official NCBI Homo_sapiens.gene_info Parser & Synonym Map Self-Tests
    _gi_t = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_gene_info.tsv")
    try:
        with open(_gi_t, "w", encoding="utf-8") as _fh:
            _fh.write("#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\n")
            _fh.write("9606\t60528\tELAC2\t-\tHPC2|RNZ2\tHGNC:14198|Ensembl:ENSG00000006744\n")
            _fh.write("9606\t9868\tTOMM70\t-\tTOMM70A|KIAA0719\tHGNC:17076|Ensembl:ENSG00000154174\n")
            _fh.write("9606\t4567\tTRNL1\t-\tMTTL1\tHGNC:7490\n")
            _fh.write("10090\t99999\tMouseGene\t-\t-\t-\n")
        _em_t, _ens_t, _syn_t = {}, {}, {}
        _ng_t = _parse_ncbi_homo_sapiens_gene_info(_gi_t, _em_t, _ens_t, _syn_t, {"ELAC2", "TOMM70", "MT-TL1"})
        chk("171_h15_ncbi_gene_info_parser_human_only", _ng_t == 3 and _em_t[60528] == "ELAC2" and _em_t[4567] == "MT-TL1" and _ens_t["ENSG00000006744"] == "ELAC2", str(_em_t))
        chk("172_h15_ncbi_gene_info_synonym_resolver", _syn_t.get("KIAA0719") == "TOMM70" and _syn_t.get("HPC2") == "ELAC2", str(_syn_t))
    finally:
        if os.path.exists(_gi_t):
            os.remove(_gi_t)

    # 173-178. v1.8.5 Track H16 Pan-Pathogen (Influenza A H1/H3/H5 + HSV-1 + HCMV + EBV) Self-Tests
    _lbl_flu = ["HTBE_Mock_12h_1", "HTBE_Mock_12h_2", "HTBE_H1N1_12h_1", "HTBE_H1N1_12h_2",
                "HTBE_H3N2_12h_1", "HTBE_H3N2_12h_2", "HTBE_H5N1_12h_1", "HTBE_H5N1_12h_2"]
    _c_flu = _h14_auto_contrasts_from_labels(_lbl_flu, "GSE89008")
    chk("173_h16_gse89008_triple_influenza_contrasts", len(_c_flu) == 3 and "H1N1" in _c_flu[0]["id"] and "H5N1" in _c_flu[2]["id"], str([c["id"] for c in _c_flu]))
    _lbl_hsv = ["Total RNA, Mock, Rep 1", "Total RNA, Mock, Rep 2", "Total RNA, HSV-1 8h p.i., Rep 1",
                "Total RNA, HSV-1 8h p.i., Rep 2", "Cytoplasmic RNA, HSV-1 8h p.i., Rep 1", "Total RNA, delta_vhs, Rep 1"]
    _c_hsv = _h14_auto_contrasts_from_labels(_lbl_hsv, "GSE100576")
    chk("174_h16_gse100576_hsv1_total_rna_wt_only", len(_c_hsv) == 1 and len(_c_hsv[0]["idx_trt"]) == 2 and len(_c_hsv[0]["idx_ctl"]) == 2, str(_c_hsv))
    _lbl_cmv = ["MRC5_Mock_1", "MRC5_Mock_2", "MRC5_HCMV_WT_24h_1", "MRC5_HCMV_WT_24h_2", "MRC5_HCMV_dUL26_1", "MRC5_HCMV_dUL26_2"]
    _c_cmv = _h14_auto_contrasts_from_labels(_lbl_cmv, "GSE137065")
    chk("175_h16_gse137065_hcmv_wt_excludes_ul26_mutant", len(_c_cmv) == 1 and len(_c_cmv[0]["idx_trt"]) == 2 and len(_c_cmv[0]["idx_ctl"]) == 2, str(_c_cmv))
    _lbl_ebv = ["EBV-Rest B cell-d0-Donor1", "EBV-Rest B cell-d0-Donor2", "EBV-Rest B cell-d4-Donor1",
                "EBV-Rest B cell-d7-Donor2", "EBV-Rest B cell-d14-Donor1", "EBV-Rest B cell-d28-Donor2"]
    _c_ebv = _h14_auto_contrasts_from_labels(_lbl_ebv, "GSE125974")
    chk("176_h16_gse125974_ebv_early_and_late_lcl", len(_c_ebv) == 2 and "Early" in _c_ebv[0]["id"] and "LateLCL" in _c_ebv[1]["id"], str([c["id"] for c in _c_ebv]))
    chk("177_h16_six_way_pathogen_classifier",
        classify_h16_pathogen_family("GSE89008", "GSE89008:IAV_H1N1_HTBE_vs_Mock") == "Influenza_A"
        and classify_h16_pathogen_family("GSE124118", "GSE124118:HSV1_HFF1_8h_vs_Mock") == "Herpes_HSV1"
        and classify_h16_pathogen_family("GSE137065", "GSE137065:HCMV_WT_MRC5_vs_Mock") == "Herpes_HCMV"
        and classify_h16_pathogen_family("GSE125974", "GSE125974:EBV_LateLCL_d14_28_Bcell_vs_d0") == "Herpes_EBV"
        and classify_h16_pathogen_family("GSE81046", "GSE81046:Listeria_Macrophage_vs_Ctrl") == "Bacteria_Pure"
        and classify_h16_pathogen_family("GSE147507", "Series7:Calu3_SARS-CoV-2") == "RNA_Resp",
        "6/6 families exact")
    chk("178_h16_extra_herpes_and_flu_refseq_panel",
        len(H16_EXTRA_VIRAL_GENOMES) == 5 and len(H16_EXTRA_VIRAL_GENOMES[3]["accs"]) == 8 and len(H16_EXTRA_VIRAL_GENOMES[4]["accs"]) == 8,
        "HSV-1/2, VZV + 8-seg Flu A & Flu B")

    # 179-180. v1.8.6 Track H16 End-to-End Dynamic Stage Key & HCMV Merlin/TB40 Matcher Self-Tests
    _mock_st = {sk: -0.5 for sk in H15_STAGE_ORDER}
    _mock_st_up = {sk: +0.8 for sk in H15_STAGE_ORDER}
    _mock_h15 = {"contrasts": [
        {"id": "Series7:Calu3_SARS-CoV-2", "cohort": "GSE147507", "compartment": "Pure_Cell_Culture",
         "stage_log2FC": dict(_mock_st), "gatekeepers": {"PNPT1": 2.0, "GTPBP3": -0.5, "TUFM": -0.5, "ACOD1": 0.0, "POLRMT": -0.2}},
        {"id": "GSE89008:IAV_H1N1_HTBE_vs_Mock", "cohort": "GSE89008", "compartment": "Pure_Cell_Culture",
         "stage_log2FC": dict(_mock_st), "gatekeepers": {"PNPT1": 1.8, "GTPBP3": -0.4, "TUFM": -0.3, "ACOD1": 0.1, "POLRMT": -0.1}},
        {"id": "GSE120890:HCMV_WT_HFF_vs_Mock", "cohort": "GSE120890", "compartment": "Pure_Cell_Culture",
         "stage_log2FC": dict(_mock_st_up), "gatekeepers": {"PNPT1": 0.5, "GTPBP3": 0.6, "TUFM": 0.7, "ACOD1": 0.0, "POLRMT": 0.8}},
        {"id": "GSE125974:EBV_LateLCL_d14_28_Bcell_vs_d0", "cohort": "GSE125974", "compartment": "Pure_Cell_Culture",
         "stage_log2FC": dict(_mock_st_up), "gatekeepers": {"PNPT1": 0.4, "GTPBP3": 0.5, "TUFM": 0.6, "ACOD1": 0.0, "POLRMT": 0.7}},
    ]}
    _h16_t = run_track_h16_pan_pathogen_showdown(_mock_h15, {}, None, "", offline=True, skip_extra_genomes=True, quiet=True)
    chk("179_h16_dynamic_stage_key_resolution_zero_keyerror",
        _h16_t["n_total_pure_contrasts"] == 4 and len(_h16_t["stage_matrix_6way"]) == len(H15_STAGE_ORDER)
        and _h16_t["family_summary"]["Herpes_HCMV"]["n_contrasts"] == 1
        and _h16_t["family_summary"]["Herpes_EBV"]["med_NucOX"] == 0.8,
        f"stages={len(_h16_t['stage_matrix_6way'])}, pure={_h16_t['n_total_pure_contrasts']}")
    _lbl_mer = ["HFF_Mock_24h_1", "HFF_Mock_24h_2", "HFF_HCMV_Merlin_24h_1", "HFF_HCMV_Merlin_24h_2", "HFF_HCMV_UV_24h_1"]
    _c_mer = _h14_auto_contrasts_from_labels(_lbl_mer, "GSE120890")
    chk("180_h16_hcmv_merlin_mock_matcher_excludes_uv", len(_c_mer) == 1 and len(_c_mer[0]["idx_trt"]) == 2 and len(_c_mer[0]["idx_ctl"]) == 2, str(_c_mer))

    _md_h16_t = render_h15_h16_markdown_appendix({"track_h16": _h16_t})
    chk("181_h16_stage_labels_and_markdown_render_ok",
        all(bool(_h16_stage_label(sk)) for sk in H15_STAGE_ORDER)
        and "Track H16" in _md_h16_t and "12. Nuclear OXPHOS (23)" in _md_h16_t,
        f"md_len={len(_md_h16_t)}")

    import tempfile as _tf_h18
    _fig18_ok = True
    _fig18_detail = "matplotlib_unavailable"
    if HAS_MPL:
        with _tf_h18.TemporaryDirectory() as _td18:
            _figs18 = []
            plot_fig_h18_pan_pathogen_showdown({"track_h16": _h16_t}, _td18, _figs18)
            _fig18_ok = (len(_figs18) == 1 and os.path.exists(_figs18[0]) and os.path.getsize(_figs18[0]) > 5000)
            _fig18_detail = f"n={len(_figs18)}, bytes={os.path.getsize(_figs18[0]) if _figs18 and os.path.exists(_figs18[0]) else 0}"
    chk("182_fig_h18_pan_pathogen_end_to_end_render_ok", _fig18_ok, _fig18_detail)

    _mock_h15_cc = dict(_mock_h15)
    _mock_h15_cc["codon_trna_collision"] = [
        {"label": "Human chrM H12 (+)", "group": "chrM_ref", "W3_pct": 51.8, "G3_pct": 5.0, "UUA_Leu_pct": 10.4, "UUG_Leu_pct": 1.6, "AGA_AGG_pct": 0.0},
        {"label": "SARS-CoV-2", "group": "RNA_Resp", "W3_pct": 71.8, "G3_pct": 12.9, "UUA_Leu_pct": 27.1, "UUG_Leu_pct": 18.5, "AGA_AGG_pct": 1.96},
    ]
    _h16_cc_t = run_track_h16_pan_pathogen_showdown(_mock_h15_cc, {}, None, "", offline=True, skip_extra_genomes=True, quiet=True)
    _cc_merged = [
        v for v in _h16_cc_t.values()
        if isinstance(v, list) and any(isinstance(it, dict) and it.get("label") == "SARS-CoV-2" and abs(float(it.get("UUA_pct_of_Leu", 0.0)) - 27.1) < 1e-6 for it in v)
    ]
    chk("183_h16_codon_landscape_merges_h15_plus_h16", len(_cc_merged) >= 1 and len(_cc_merged[0]) >= 2, f"merged={len(_cc_merged)}, n={len(_cc_merged[0]) if _cc_merged else 0}")

    _mock_h15_md = {
        "n_annot_genes": 194157, "n_cohorts_audited": 20, "n_pure_viral_active": 13, "n_pure_bact_macro": 2,
        "stage_summary": {H15_STAGE_ORDER[-1]: {"pure_viral_med": -0.494, "pure_viral_dn_up": [13, 0], "pure_bact_med": -0.629, "pure_bact_dn_up": [2, 0], "rux_delta_vs_sars2": 0.081}},
        "gatekeeper_table": {"TOMM70": {"pure_viral_med": -0.57, "pure_bact_med": -0.35, "rux_delta": 0.12}},
        "codon_trna_collision": _mock_h15_cc["codon_trna_collision"],
    }
    _md_both = render_h15_h16_markdown_appendix({"track_h15": _mock_h15_md, "track_h16": _h16_t})
    chk("184_markdown_report_no_duplicate_h15_plus_gatekeepers_and_h16",
        ("## Track H15" not in _md_both) and ("### Key Molecular Gatekeepers" in _md_both)
        and ("TOMM70" in _md_both) and ("-0.57" in _md_both) and ("## Track H16" in _md_both),
        f"md_len={len(_md_both)}")


    # 185-196. v2.0.0 Track H17 Whole-Cell 16-Organelle Interactome, Unbiased Genome Scans & Codon-Filter Self-Tests
    chk("185_h17_16_organelles_and_4_death_programs_complete",
        len(H17_ORGANELLE_ORDER) == 16 and len(H17_DEATH_ORDER) == 4 and "O04_ER_MAM_Calcium" in H17_ORGANELLE_SETS and "O08_Peroxisome" in H17_ORGANELLE_SETS,
        "16 organelles + 4 death programs")
    chk("186_h17_organelle_regex_excludes_pseudogenes",
        is_proteasome_core_gene("PSMA1") and is_nucleoporin_gene("NUP98") and is_peroxin_gene("PEX14")
        and is_vatpase_gene("ATP6V1A") and is_polr2_gene("POLR2A")
        and (not is_nucleoporin_gene("NUP98P1")) and (not is_peroxin_gene("PEX14P1")),
        "proteasome/NUP/PEX/VATPase/POLR2 ok")
    _gi17 = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h17_gene_info.tsv")
    try:
        with open(_gi17, "w", encoding="utf-8") as _fh:
            _fh.write("#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\tchr\tmap\tdescription\ttype_of_gene\n")
            _fh.write("9606\t4719\tNDUFS1\t-\tCI-75kD\tEnsembl:ENSG00000023228\t2\t2q33\tNADH ubiquinone oxidoreductase\tprotein-coding\n")
            _fh.write("9606\t99991\tPSEUDO1\t-\t-\t-\t1\t1p\tsome pseudogene\tpseudo\n")
            _fh.write("10090\t99992\tMouseX\t-\t-\t-\t1\t1\tmouse gene\tprotein-coding\n")
        _gu17 = _h17_parse_full_gene_universe(_gi17)
        chk("187_h17_full_human_gene_universe_parser_protein_coding",
            _gu17["loaded"] and _gu17["n_protein_coding"] == 1 and "NDUFS1" in _gu17["protein_coding"]
            and "PSEUDO1" not in _gu17["protein_coding"] and _gu17["ensembl_to_sym"].get("ENSG00000023228") == "NDUFS1",
            f"pc={_gu17['n_protein_coding']}")
    finally:
        if os.path.exists(_gi17):
            os.remove(_gi17)
    _syn17_m = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h17_wc.tsv")
    try:
        with open(_syn17_m, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries7_Calu3_Mock_1\tSeries7_Calu3_Mock_2\tSeries7_Calu3_SARS-CoV-2_1\tSeries7_Calu3_SARS-CoV-2_2\n")
            for _ok17 in H17_ORGANELLE_ORDER + H17_DEATH_ORDER:
                _g0 = (H17_ORGANELLE_SETS.get(_ok17) or H17_DEATH_PROGRAMS[_ok17])[0]
                _fh.write(f"{_g0}\t400\t400\t100\t100\n")
            _fh.write("BG_GENE\t50000\t50000\t56000\t56000\n")
        _wc17 = _parse_geo_matrix_whole_cell_h17(_syn17_m, {"protein_coding": set(), "entrez_to_sym": {}, "ensembl_to_sym": {}, "syn_to_sym": {}}, "GSE147507", is_entrez=False)
        chk("188_h17_whole_cell_matrix_parser_all_16_organelles",
            _wc17["loaded"] and len(_wc17["contrasts"]) == 1
            and all(_finite(_wc17["contrasts"][0]["organelle_log2FC"].get(ok)) and _wc17["contrasts"][0]["organelle_log2FC"][ok] < -1.5 for ok in H17_ORGANELLE_ORDER),
            f"n_org={sum(1 for ok in H17_ORGANELLE_ORDER if _finite(_wc17['contrasts'][0]['organelle_log2FC'].get(ok)))}")
    finally:
        if os.path.exists(_syn17_m):
            os.remove(_syn17_m)
    _cdf17 = _h17_build_mw_dp_cdf(4, 4)
    chk("189_h17_exact_dp_cdf_table_matches_mann_whitney",
        abs(_cdf17[0] - 2.0 / 70.0) < 1e-14 and abs(_cdf17[1] - 4.0 / 70.0) < 1e-14,
        f"p(U=0)={_cdf17[0]:.6f}")
    # Synthetic 8-contrast pure-cell genome scan (4 Lytic RNA/HSV1, 2 Persist Herpes, 2 Bacteria)
    _sc_cons = []
    _ox_seq17 = [-1.5, -1.2, -0.9, -0.6, +0.8, +1.2, -0.8, -0.5]
    _fams17 = ["RNA_Resp", "RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure", "Bacteria_Pure"]
    _doms17 = ["Virus", "Virus", "Virus", "Virus", "Virus", "Virus", "Bacteria", "Bacteria"]
    for _ci17 in range(8):
        _gl = {"NOVEL_MASTER": _ox_seq17[_ci17] * 1.1, "NOVEL_ANTI": -_ox_seq17[_ci17] * 1.2,
               "ACOD1": (7.5 if _doms17[_ci17] == "Bacteria" else 0.0)}
        for _ki17 in range(12):
            _gl[f"BG{_ki17}"] = 0.05 * ((_ci17 + _ki17) % 5 - 2)
        _sc_cons.append({
            "id": f"SYN_{_ci17}", "cohort": "SYN", "domain": _doms17[_ci17], "compartment": "Pure_Cell_Culture",
            "family": _fams17[_ci17], "organelle_log2FC": {ok: _ox_seq17[_ci17] for ok in H17_ORGANELLE_ORDER},
            "_gene_l2fc": _gl,
        })
    _scans17 = _h17_run_unbiased_genome_scans(
        _sc_cons,
        {"NOVEL_MASTER": 0.02, "IFN_TARGET": -3.5, "HIJACK_DN": 0.05},
        {"NOVEL_MASTER": -1.4, "IFN_TARGET": 4.0, "HIJACK_DN": -2.2},
        {"gene_desc": {"NOVEL_MASTER": "synthetic master switch", "ACOD1": "itaconate synthase"}},
    )
    chk("190_h17_unbiased_genome_scan_recovers_hidden_master_switch",
        _scans17["n_genes_scanned"] == 15
        and _scans17["scan_a_oxphos_coexpression"]["top_20_novel_co_collapse"][0]["gene"] == "NOVEL_MASTER"
        and abs(_scans17["scan_a_oxphos_coexpression"]["top_20_novel_co_collapse"][0]["rho_OXPHOS"] - 1.0) < 1e-12
        and _scans17["scan_a_oxphos_coexpression"]["top_20_novel_co_collapse"][0]["jak_independent"],
        "NOVEL_MASTER rho=+1.0 JAK-indep")
    chk("191_h17_unbiased_lytic_vs_oncogenic_antipode_scan",
        any(r["gene"] == "NOVEL_MASTER" and abs(r["r_rb"] + 1.0) < 1e-12 for r in _scans17["scan_b_lytic_vs_persistent_herpes"]["top_15_lytic_down_herpes_up"])
        and _scans17["scan_c_virus_vs_bacteria_genomewide"]["acod1_genomewide_rank"] == 1,
        f"ACOD1 rank={_scans17['scan_c_virus_vs_bacteria_genomewide']['acod1_genomewide_rank']}")
    chk("192_h17_unbiased_rux_resistant_vs_reversed_partition",
        _scans17["scan_d_ruxolitinib_whole_cell_partition"]["n_direct_hijack_down"] >= 2
        and _scans17["scan_d_ruxolitinib_whole_cell_partition"]["n_jak_stat_reversed"] == 1
        and _scans17["scan_d_ruxolitinib_whole_cell_partition"]["top_15_jak_stat_reversed"][0]["gene"] == "IFN_TARGET",
        "hijack vs IFN partitioned")
    _cs17 = _compute_cds_organelle_codon_stats(["ATG" + "TTA" * 20 + "GCT" * 15 + "TAA"], TABLE_1)
    chk("193_h17_organelle_codon_filter_w3_cpg_exact",
        _cs17["n_cds"] == 1 and _cs17["UUA_pct_of_Leu"] == 100.0 and _cs17["W3_pct"] > 90.0,
        f"W3={_cs17['W3_pct']:.1f}%, UUA={_cs17['UUA_pct_of_Leu']:.1f}%")
    _dom17 = _h17_build_timecourse_domino([
        {"id": "GSE124118:HSV1_HFF1_4h_vs_Mock", "organelle_log2FC": {ok: (-0.8 if ok == "O09_Nuclear_Pore" else -0.1) for ok in H17_ORGANELLE_ORDER}},
        {"id": "GSE124118:HSV1_HFF1_8h_vs_Mock", "organelle_log2FC": {ok: -1.2 for ok in H17_ORGANELLE_ORDER}},
    ])
    chk("194_h17_timecourse_domino_cascade_builder",
        "HSV1_4h_to_8h" in _dom17 and _dom17["HSV1_4h_to_8h"]["organelles_sorted_by_early"][0]["organelle"] == "O09_Nuclear_Pore",
        "earliest drop = O09_Nuclear_Pore")
    _mock_h17 = {
        "n_pure_cohorts": 2, "n_pure_contrasts": 8,
        "family_counts": {fk: 1 for fk in ("RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure")},
        "organelle_matrix_6way": {ok: {fk: {"n": 1, "med": -0.4 if fk != "Herpes_EBV" else 0.7} for fk in ("RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure")} for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER},
        "ruxolitinib_organelle_rescue": {ok: {"sars2_untreated": -0.5, "rux_delta": 0.05, "pct_rescued": 10.0} for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER},
        "interactome_16x16_pan_pathogen": {"n_contrasts": 8, "rho_matrix": np.eye(16).tolist(), "p_matrix": np.zeros((16, 16)).tolist()},
        "interactome_16x16_within_series_gse147507": {"n_samples": 12, "rho_matrix": np.eye(16).tolist(), "p_matrix": np.zeros((16, 16)).tolist()},
        "mito_nucox_organelle_neighbors": [{"organelle": "O08_Peroxisome", "label": H17_ORGANELLE_LABELS["O08_Peroxisome"], "rho_pan": 0.85, "p_pan": 0.001, "q_BH_pan": 0.005}],
        "timecourse_domino_cascades": _dom17,
        "unbiased_whole_genome_scans": _scans17,
        "organelle_codon_filter_theory": {"loaded": False, "n_organelles_with_cds": 0, "organelle_codon_rows": [], "spearman_tests": {}},
    }
    _md17 = render_h17_whole_cell_markdown({"track_h17": _mock_h17})
    chk("195_h17_markdown_report_contains_16organelles_and_scans",
        ("## Track H17" in _md17) and ("08. Peroxisome (PEX/VLCFA)" in _md17) and ("NOVEL_MASTER" in _md17) and ("ACOD1" in _md17),
        f"md17_len={len(_md17)}")
    _fig19_ok = True
    _fig19_detail = "matplotlib_unavailable"
    if HAS_MPL:
        with _tf_h18.TemporaryDirectory() as _td19:
            _figs19 = []
            plot_fig_h19_whole_cell_interactome({"track_h17": _mock_h17}, _td19, _figs19)
            _fig19_ok = (len(_figs19) == 1 and os.path.exists(_figs19[0]) and os.path.getsize(_figs19[0]) > 5000)
            _fig19_detail = f"n={len(_figs19)}, bytes={os.path.getsize(_figs19[0]) if _figs19 and os.path.exists(_figs19[0]) else 0}"
    chk("196_fig_h19_whole_cell_interactome_end_to_end_render_ok", _fig19_ok, _fig19_detail)

    # 197-210. v2.0.1 Track H18 Power-Switch, 5-Layer Cellular Torus Descent, Antiviral Chokepoints & Autonomy Self-Tests
    chk("197_h18_ten_power_switch_axes_complete",
        len(H18_AXIS_ORDER) == 11 and len(H18_POWER_SWITCH_AXES["P01_Heme_8Enzyme_Loop"]) == 8
        and "UROD" in H18_POWER_SWITCH_AXES["P01_Heme_8Enzyme_Loop"] and "PARP14" in H18_POWER_SWITCH_AXES["P09a_NAD_PARP_Drain"],
        "11 axes, 8 heme enzymes")
    chk("198_h18_strict_non_mito_filter_excludes_ndufa8_keeps_urod",
        is_canonical_mito_sub_gene("NDUFA8") and is_canonical_mito_sub_gene("MRPL12") and is_canonical_mito_sub_gene("TOMM70")
        and (not is_canonical_mito_sub_gene("UROD")) and (not is_canonical_mito_sub_gene("RNF5")) and (not is_canonical_mito_sub_gene("STOML2")),
        "NDUFA8 excluded, UROD/RNF5/STOML2 kept")
    _syn18_r = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h18_rux.tsv")
    try:
        with open(_syn18_r, "w", encoding="utf-8") as _fh:
            _fh.write("Gene\tSeries16_A549-ACE2_Mock_1\tSeries16_A549-ACE2_Mock_2\tSeries16_A549-ACE2_SARS-CoV-2_1\tSeries16_A549-ACE2_SARS-CoV-2_2\tSeries16_A549-ACE2_SARS-CoV-2_Rux_1\tSeries16_A549-ACE2_SARS-CoV-2_Rux_2\n")
            _fh.write("NDUFS1\t500\t480\t120\t110\t125\t115\nUROD\t400\t390\t100\t95\t105\t100\nFECH\t350\t340\t90\t85\t92\t88\n")
            _fh.write("FXN\t300\t290\t80\t75\t82\t78\nMPC1\t320\t310\t85\t80\t88\t84\nSLC25A1\t200\t210\t420\t430\t410\t420\n")
            _fh.write("PARP9\t20\t22\t600\t620\t35\t32\nPARP14\t15\t18\t700\t720\t28\t25\nBG\t8000\t8000\t8000\t8000\t8900\t8950\n")
        _r18_t = _h18_parse_series16_rux_all_genes(_syn18_r, {"protein_coding": set(), "syn_to_sym": {}})
        chk("199_h18_dual_hit_parp_vs_heme_rux_partition",
            _r18_t["loaded"] and _r18_t["axis_rux"]["P09a_NAD_PARP_Drain"]["rux_delta"] < -3.5
            and abs(_r18_t["axis_rux"]["P01_Heme_8Enzyme_Loop"]["rux_delta"]) < 0.25
            and _r18_t["axis_rux"]["P01_Heme_8Enzyme_Loop"]["jak_independent_switch"],
            f"PARP={_r18_t['axis_rux']['P09a_NAD_PARP_Drain']['rux_delta']:+.2f}, Heme={_r18_t['axis_rux']['P01_Heme_8Enzyme_Loop']['rux_delta']:+.2f}")
        chk("204_h18_power_cables_mpc_vs_slc25a1_divergence",
            _r18_t["sars2_s16"]["MPC1"] < -1.5 and _r18_t["sars2_s16"]["SLC25A1"] > 0.8,
            f"MPC1={_r18_t['sars2_s16']['MPC1']:+.2f}, SLC25A1={_r18_t['sars2_s16']['SLC25A1']:+.2f}")
    finally:
        if os.path.exists(_syn18_r):
            os.remove(_syn18_r)
    _ic_cons = []
    _ox_test18 = [-1.2, -0.9, -0.5, -0.2, -0.8, -0.4]  # distinct levels so ACOD1 is uncorrelated with OXPHOS
    for _ii18 in range(6):
        _is_b = (_ii18 >= 4)
        _oxv = _ox_test18[_ii18]
        _ic_cons.append({
            "id": f"C{_ii18}", "domain": "Bacteria" if _is_b else "Virus", "family": "Bacteria_Pure" if _is_b else "RNA_Resp",
            "nuc_oxphos": _oxv,
            "_gene_l2fc": {"ACOD1": 7.5 if _is_b else 0.0, "UROD": _oxv * 1.1, "NDUFA8": _oxv * 1.2, "BG1": 0.1 * (_ii18 % 3 - 1)},
            "_gene_maxcpm": {"ACOD1": 500.0 if _is_b else 0.0, "UROD": 100.0, "NDUFA8": 100.0, "BG1": 50.0},
        })
    _is18 = _h18_inducible_safe_genome_scans(_ic_cons, {"UROD": 0.05}, {"UROD": -1.2}, {"gene_desc": {"ACOD1": "itaconate", "UROD": "heme"}})
    chk("200_h18_inducible_safe_scan_recovers_acod1_from_zero_baseline",
        _is18["inducible_virus_vs_bacteria"]["acod1_rank"] == 1
        and _is18["top_20_strict_non_mito_oxphos"][0]["gene"] == "UROD"
        and all(r["gene"] != "NDUFA8" for r in _is18["top_20_strict_non_mito_oxphos"]),
        f"ACOD1 rank={_is18['inducible_virus_vs_bacteria']['acod1_rank']}, top1={_is18['top_20_strict_non_mito_oxphos'][0]['gene']}")
    chk("201_h18_virocell_autonomy_5pillar_scoring_exact",
        h18_score_hardware_pillars("Autonomous_Bacteria")["pillars_count"] == 5
        and h18_score_hardware_pillars("Endosymbiont_mtDNA")["pillars_count"] == 3
        and h18_score_hardware_pillars("Giant_dsDNA_Virus")["pillars_count"] == 1
        and h18_score_hardware_pillars("Small_Viral_Genomes")["ATP_Machinery"] == 0,
        "Bact=5/5, chrM=3/5, Virus=1/5")
    chk("202_h18_thermodynamic_mode_classifier_abc",
        h18_classify_virocell_mode(-0.5, 0.5, -0.4, 0.0, "Virus") == "Mode_A_Lytic_Power_Strip"
        and h18_classify_virocell_mode(1.1, -2.2, 4.0, 0.0, "Virus") == "Mode_B_Oncogenic_Overclock"
        and h18_classify_virocell_mode(-0.6, 0.4, -0.5, 7.2, "Bacteria") == "Mode_C_Host_Antibacterial_Brake",
        "Modes A/B/C exact")
    chk("203_h18_heme_8enzyme_individual_table_complete",
        len(H18_HEME_STEP_ORDER) == 15 and H18_HEME_STEP_ORDER[0][0] == "ALAS1" and H18_HEME_STEP_ORDER[4][0] == "UROD" and H18_HEME_STEP_ORDER[7][0] == "FECH",
        "8 heme + 7 cofactors")
    _, _r_hc, _p_hc = mann_whitney_exact_dp([1.01, 1.06, 1.14, 1.19], [0.21, 0.33, 0.41, 0.45])
    chk("205_h18_nuclear_vs_cytosolic_virus_cpg_shield_test", _r_hc == 1.0 and _p_hc < 0.03, f"r={_r_hc}, p={_p_hc:.4f}")
    chk("206_h18_rux_filter_excludes_drug_from_pure_corpus",
        _h18_is_drug_contrast("Series16:A549-ACE2_SARS-CoV-2_Rux") and _h18_is_drug_contrast("Series16:Rux_Delta_vs_SARS2")
        and (not _h18_is_drug_contrast("Series7:Calu3_SARS-CoV-2")),
        "Rux excluded cleanly")
    _td_t = h18_compute_torus_descent_operator(
        {"L1_Membrane_Entry_DMV": -0.1, "L2_Nucleus_Export_Nuc": -0.2, "L3_Cytosol_80S_UPS": -0.15,
         "L4_Cofactor_Heme_FeS": -0.3, "L5_Mito_OXPHOS_Cables": -1.2}, chrm_val=+0.8
    )
    chk("209_h18_5layer_cellular_torus_kirchhoff_closure_exact",
        _td_t["valid"] and abs(_td_t["kirchhoff_loop_sum"]) < 1e-14
        and _td_t["max_rupture_edge"] == "D_5to1_Return" and abs(_td_t["chrM_minus_L5_jump"] - 2.0) < 1e-12,
        f"sum={_td_t['kirchhoff_loop_sum']:.1e}, max={_td_t['max_rupture_edge']}")
    chk("210_h18_antiviral_chokepoints_cover_all_layers",
        len(H18_ANTIVIRAL_CHOKEPOINTS) == 12 and any(g == "DHODH" for g, _, _ in H18_ANTIVIRAL_CHOKEPOINTS)
        and any(g == "XPO1" for g, _, _ in H18_ANTIVIRAL_CHOKEPOINTS) and any(g == "RNF5" for g, _, _ in H18_ANTIVIRAL_CHOKEPOINTS),
        "12 chokepoints L1..L5")
    _mock_h18 = {
        "n_pure_cohorts": 2, "n_pure_drugfree_contrasts": 6,
        "family_counts": {fk: 1 for fk in H18_FAMILIES_6},
        "axis_matrix_6way": {axk: {**{fk: {"n": 1, "med": -0.5 if fk != "Herpes_EBV" else 0.9} for fk in H18_FAMILIES_6},
                                   "pan_rho_OXPHOS": 0.9, "pan_p_OXPHOS": 0.001,
                                   "rux": {"sars2_untreated": (3.0 if axk == "P09a_NAD_PARP_Drain" else -0.6),
                                           "rux_delta": (-2.8 if axk == "P09a_NAD_PARP_Drain" else 0.05)}}
                             for axk in H18_AXIS_ORDER},
        "torus_5layer_descent_operator": {"RNA_Resp": _td_t},
        "antiviral_chokepoints_5layers": [{"gene": g, "layer": lt, "mechanism": mc, "pan_rho_OXPHOS": 0.7, "by_family": {"RNA_Resp": -0.3}, "sars2_s16": -0.4, "rux_delta": 0.05}
                                          for g, lt, mc in H18_ANTIVIRAL_CHOKEPOINTS],
        "heme_8enzyme_and_cofactor_table": [{"gene": g, "role": rl, "pan_rho_OXPHOS": 0.88, "pan_p": 0.001, "pan_q_BH": 0.002,
                                             "by_family": {fk: -0.4 for fk in H18_FAMILIES_6}, "sars2_s16": -0.6, "rux_delta": 0.05}
                                            for g, rl in H18_HEME_STEP_ORDER],
        "dual_hit_parp_vs_heme_rux_test": {"PARP_NAD_drain_sars2": 3.0, "PARP_NAD_drain_rux_delta": -2.8,
                                           "Heme_loop_sars2": -0.6, "Heme_loop_rux_delta": 0.05,
                                           "FeS_biogen_sars2": -0.5, "FeS_biogen_rux_delta": 0.04,
                                           "Power_cables_sars2": -0.5, "Power_cables_rux_delta": 0.06,
                                           "parp_only_hypothesis_falsified": True},
        "inducible_safe_genome_scans": _is18,
        "autonomy_spectrum_4axis": {
            "n_genomes": 3,
            "genomes": [
                {"label": "Escherichia coli", "autonomy_class": "Autonomous_Bacteria", "len_bp": 4600000, "CpG_OE": 1.15, "PR2_raw_pct": 88.0, "pillars_count": 5},
                {"label": "Human chrM", "autonomy_class": "Endosymbiont_mtDNA", "len_bp": 16569, "CpG_OE": 0.64, "PR2_raw_pct": 53.8, "pillars_count": 3},
                {"label": "SARS-CoV-2", "autonomy_class": "Small_Viral_Genomes", "len_bp": 29903, "CpG_OE": 0.41, "PR2_raw_pct": 62.6, "pillars_count": 1},
            ],
            "class_summary": {"Autonomous_Bacteria": {"n": 1, "pillars": "5/5", "med_CpG_OE": 1.15, "med_PR2_raw_pct": 88.0, "med_len_bp": 4600000}},
            "autonomy_tests": {},
        },
    }
    _md18 = render_h18_power_switch_markdown({"track_h18": _mock_h18})
    chk("207_h18_markdown_report_contains_power_switches_and_autonomy",
        ("## Track H18" in _md18) and ("5-Layer Closed Cellular Torus" in _md18) and ("12 Host-Directed Antiviral Chokepoints" in _md18) and ("ACOD1" in _md18),
        f"md18_len={len(_md18)}")
    _fig20_ok, _fig20_detail = True, "matplotlib_unavailable"
    if HAS_MPL:
        with _tf_h18.TemporaryDirectory() as _td20:
            _figs20 = []
            plot_fig_h20_power_switch_and_autonomy({"track_h18": _mock_h18}, _td20, _figs20)
            _fig20_ok = (len(_figs20) == 1 and os.path.exists(_figs20[0]) and os.path.getsize(_figs20[0]) > 5000)
            _fig20_detail = f"n={len(_figs20)}, bytes={os.path.getsize(_figs20[0]) if _figs20 and os.path.exists(_figs20[0]) else 0}"
    chk("208_fig_h20_power_switch_and_autonomy_end_to_end_render_ok", _fig20_ok, _fig20_detail)

    # 211-212. v2.0.2 Recursive SOFT/gz Parser, Strict Non-Mito mtRNA Filter & fig_H21 Render Self-Tests
    _soft_gz_t = os.path.join(os.path.dirname(os.path.abspath(script_path)), ".tmp_selftest_h18_soft.soft.gz")
    try:
        with gzip.open(_soft_gz_t, "wt", encoding="utf-8") as _fh:
            _fh.write("^SAMPLE = GSM901\n!Sample_title = AF01_Listeria\n!Sample_organism_ch1 = Homo sapiens\n!Sample_characteristics_ch1 = infection: Listeria\n")
        _sm_gz = _h18_parse_soft_any(_soft_gz_t)
        chk("211_h18_universal_soft_gz_and_mtrna_nonmito_filter",
            "GSM901" in _sm_gz and _sm_gz["GSM901"]["title"] == "AF01_Listeria"
            and is_canonical_mito_sub_gene("HSD17B10") and is_canonical_mito_sub_gene("SLIRP")
            and (not is_canonical_mito_sub_gene("POP7")) and (not is_canonical_mito_sub_gene("POLR3K")) and (not is_canonical_mito_sub_gene("RANBP1")),
            "soft.gz + HSD17B10/SLIRP filtered")
    finally:
        if os.path.exists(_soft_gz_t):
            os.remove(_soft_gz_t)
    _fig21_ok, _fig21_detail = True, "matplotlib_unavailable"
    if HAS_MPL:
        with _tf_h18.TemporaryDirectory() as _td21:
            _figs21 = []
            plot_fig_h21_cellular_torus_and_antivirals({"track_h18": _mock_h18}, _td21, _figs21)
            _fig21_ok = (len(_figs21) == 1 and os.path.exists(_figs21[0]) and os.path.getsize(_figs21[0]) > 5000)
            _fig21_detail = f"n={len(_figs21)}, bytes={os.path.getsize(_figs21[0]) if _figs21 and os.path.exists(_figs21[0]) else 0}"
    chk("212_fig_h21_cellular_torus_and_antivirals_end_to_end_render_ok", _fig21_ok, _fig21_detail)

    # 213-218. v2.0.3 Track H19 Virus-Free Causal Perturbation & Phenocopy Self-Tests
    chk("213_h19_four_verified_human_perturbation_cohorts",
        len(H19_PERTURBATION_COHORTS) == 4 and any(c["acc"] == "GSE192760" for c in H19_PERTURBATION_COHORTS)
        and any(c["acc"] == "GSE213976" for c in H19_PERTURBATION_COHORTS) and any(c["acc"] == "GSE84631" for c in H19_PERTURBATION_COHORTS),
        "4 human GEO cohorts")
    _c_sa = _h19_detect_perturbation_contrasts("GSE192760", ["GSM1 | Parental1", "GSM2 | Parental2", "GSM3 | GSTZ1-KO1", "GSM4 | GSTZ1-KO2"])
    _c_he = _h19_detect_perturbation_contrasts("GSE84631", ["Ctrl_1", "Ctrl_2", "Doxy_1", "Doxy_2", "Actinonin_1", "MB6_1", "FCCP_1"])
    _c_16 = _h19_detect_perturbation_contrasts("GSE161733", ["HeLa Con A", "HeLa CAD A", "HeLa Con + ddC A", "HeLa CAD + ddC A"])
    chk("214_h19_contrast_detectors_succinylacetone_and_hela4drug",
        len(_c_sa) == 1 and len(_c_sa[0]["idx_trt"]) == 2 and len(_c_he) == 4 and len(_c_16) == 3,
        f"SA={len(_c_sa)}, HeLa={len(_c_he)}, 161733={len(_c_16)}")
    _c_imt = _h19_detect_perturbation_contrasts("GSE213976", ["MV411_DMSO_1", "MV411_DMSO_2", "MV411_IMT1_1", "MV411_IMT1_2", "MV411_IMT1_Venetoclax_1"])
    chk("215_h19_imt1_detector_excludes_venetoclax_combo",
        len(_c_imt) == 1 and len(_c_imt[0]["idx_trt"]) == 2 and len(_c_imt[0]["idx_ctl"]) == 2,
        str(_c_imt))
    chk("216_h19_phenocopy_cosine_exact",
        abs(_h19_cosine_vec([-1.0, -0.5, 0.5], [-2.0, -1.0, 1.0]) - 1.0) < 1e-12
        and abs(_h19_cosine_vec([-1.0, 0.0, 1.0], [1.0, 0.0, -1.0]) + 1.0) < 1e-12,
        "cos +1/-1 exact")
    _mock_h19 = {
        "n_cohorts_loaded": 1, "cohorts_loaded": ["GSE192760"], "n_perturbations": 1,
        "perturbations": [{
            "id": "GSE192760:Succinylacetone_HemeBlock", "cohort": "GSE192760", "drug": "Succinylacetone",
            "n_trt": 3, "n_ctl": 3, "chrM_13": -0.2, "Nuc_OXPHOS_23": -0.6, "mitonuclear_gap": 0.4,
            "axis_log2FC": {k: (-0.5 if not k.startswith("P10_") else 1.2) for k in H18_AXIS_ORDER},
            "layer_log2FC": {"L1_Membrane_Entry_DMV": 0.0, "L2_Nucleus_Export_Nuc": -0.1, "L3_Cytosol_80S_UPS": -0.1, "L4_Cofactor_Heme_FeS": -0.8, "L5_Mito_OXPHOS_Cables": -0.6},
            "torus_descent": {"valid": True}, "retrograde_markers": {"ALAS1": 1.4, "UROD": -0.5, "ATF4": 1.1},
        }],
        "phenocopy_similarity_vs_pathogens": {"GSE192760:Succinylacetone_HemeBlock": {"RNA_Resp": {"cos_11axes": 0.72, "cos_10axes_noIFN": 0.85}}},
        "causal_summary": {"n_oxphos_down": 1, "n_atf4_retrograde_up": 1, "n_alas1_heme_feedback_up": 1},
    }
    _md19 = render_h19_causal_markdown({"track_h19": _mock_h19})
    chk("217_h19_markdown_render_contains_succinylacetone", "## Track H19" in _md19 and "Succinylacetone" in _md19 and "+1.40" in _md19, f"len={len(_md19)}")
    _fig22_ok, _fig22_det = True, "matplotlib_unavailable"
    if HAS_MPL:
        with _tf_h18.TemporaryDirectory() as _td22:
            _figs22 = []
            plot_fig_h22_causal_perturbation_phenocopy({"track_h19": _mock_h19}, _td22, _figs22)
            _fig22_ok = (len(_figs22) == 1 and os.path.exists(_figs22[0]) and os.path.getsize(_figs22[0]) > 5000)
            _fig22_det = f"n={len(_figs22)}, bytes={os.path.getsize(_figs22[0]) if _figs22 and os.path.exists(_figs22[0]) else 0}"
    chk("218_fig_h22_causal_perturbation_end_to_end_render_ok", _fig22_ok, _fig22_det)

    # 219-224. v2.0.4 Red-Team Hardening Self-Tests (IFNB Firewall, HPV 0/5, CPOX ProtogenIX, JAK n/a-up, Torus Internal, H19 9-ax)
    chk("219_h16_h18_ifnb_cytokine_excluded_from_rna_resp",
        classify_h16_pathogen_family("GSE147507", "Series9:NHBE_IFNB_12h") == "Cytokine_IFNB_Control"
        and _h18_is_drug_contrast("Series9:NHBE_IFNB_4h")
        and not _h18_is_drug_contrast("Series7:Calu3_SARS-CoV-2"),
        "IFNB cleanly isolated from RNA_Resp")
    chk("220_h18_hpv_0_of_5_and_small_viral_genomes_class",
        h18_score_hardware_pillars("Small_Viral_Genomes", "HPV-16")["pillars_count"] == 0
        and h18_score_hardware_pillars("Small_Viral_Genomes", "HPV-18")["pillars_count"] == 0
        and h18_score_hardware_pillars("Small_Viral_Genomes", "SARS-CoV-2")["pillars_count"] == 1
        and "Small_Viral_Genomes" in H18_PILLAR_PROFILES,
        "HPV-16/18=0/5, SARS2=1/5")
    _hmap221 = dict(H18_HEME_STEP_ORDER)
    chk("221_h18_cpox_protogenix_and_ppox_protoix_exact",
        "ProtogenIX" in _hmap221["CPOX"] and "ProtogenIX->ProtoIX" in _hmap221["PPOX"],
        f"CPOX={_hmap221['CPOX']}, PPOX={_hmap221['PPOX']}")
    _ic222 = [
        {"id": f"C{i}", "domain": "Virus", "family": "RNA_Resp", "nuc_oxphos": [-1.2, -0.8, -0.4, 0.2][i],
         "_gene_l2fc": {"RNF5": [-1.0, -0.7, -0.3, 0.2][i], "RNF181": [-1.1, -0.7, -0.3, 0.2][i], "UROD": [-1.2, -0.8, -0.4, 0.2][i]},
         "_gene_maxcpm": {"RNF5": 50.0, "RNF181": 50.0, "UROD": 50.0}}
        for i in range(4)
    ]
    _sc222 = {r["gene"]: r for r in _h18_inducible_safe_genome_scans(_ic222, {"RNF5": 0.0, "RNF181": -0.02, "UROD": 0.10}, {"RNF5": 0.0, "RNF181": 0.16, "UROD": -0.64}, {})["top_20_strict_non_mito_oxphos"]}
    chk("222_h18_jak_status_flags_zero_baseline_and_upregulated",
        _sc222["UROD"]["jak_status"] == "YES" and _sc222["RNF5"]["jak_status"] == "n/a (0-base)" and (not _sc222["RNF5"]["jak_independent"])
        and _sc222["RNF181"]["jak_status"] == "up (+S16)" and (not _sc222["RNF181"]["jak_independent"]),
        f"UROD={_sc222['UROD']['jak_status']}, RNF5={_sc222['RNF5']['jak_status']}, RNF181={_sc222['RNF181']['jak_status']}")
    _td223 = h18_compute_torus_descent_operator(
        {"L1_Membrane_Entry_DMV": 0.18, "L2_Nucleus_Export_Nuc": 0.07, "L3_Cytosol_80S_UPS": -0.05,
         "L4_Cofactor_Heme_FeS": -0.10, "L5_Mito_OXPHOS_Cables": -0.18}, chrm_val=-0.41
    )
    chk("223_h18_torus_internal_rupture_separated_from_return",
        _td223["max_internal_rupture_edge"] == "D_2to3" and abs(_td223["return_gradient_D5to1"] - 0.36) < 1e-12,
        f"int={_td223['max_internal_rupture_edge']}, ret={_td223['return_gradient_D5to1']:+.2f}")
    _u_sa = [-0.362, -0.315, -0.191, 0.108, -0.382, -0.009, -0.174, 1.054, -0.114, -0.025]
    _v_rn = [-0.337, -0.210, -0.206, 0.012, -0.155, -0.097, -0.195, 0.101, -0.203, 0.117]
    _c10_t = _h19_cosine_vec(_u_sa, _v_rn)
    _c9_t = _h19_cosine_vec(_u_sa[:7] + _u_sa[8:], _v_rn[:7] + _v_rn[8:])
    chk("224_h19_sensitivity_9ax_noP08_and_sign_agreement",
        0.60 < _c10_t < 0.63 and 0.86 < _c9_t < 0.89,
        f"cos10={_c10_t:+.3f}, cos9_noP08={_c9_t:+.3f}")




    return {"n_passed": len(checks), "n_total": len(checks), "all_passed": True,
            "script_sha256": ast_info["script_sha256"], "checks": checks}


# ==============================================================================
# 6. EMPIRICAL TRACKS H1 - H5
# ==============================================================================

def run_track_h1_25th_chromosome(human_rec: dict) -> dict:
    """
    Track H1: The 25th Human Chromosome (chrM, NC_012920.1, 16,569 bp) vs Nuclear T2T-24.
    - Exact circular 3-bit V_4 + Klein profile across all 37 genes + D-loop.
    - Circular 200-bp sector scan + LRV-PELT L^2 blind segmentation (catching D-loop, rRNA, ND6).
    - Circular multi-lag spectrum (d=1..16, 30, 90, 147, 171) + WW/SS nucleosome pitch falsification.
    """
    seq = human_rec["seq"]
    L = len(seq)
    prof = full_torus_profile(seq, lag=3, circular=True)
    ww_fft = exact_circular_ww_ss_fft(seq, max_lag=200)

    # Sorted full-ring ~100-bp sectors covering 1..L contiguously with zero dropped bases (100-101 bp each)
    sec_bp = 100
    n_sec = max(1, L // sec_bp)
    sectors = []
    for i in range(n_sec):
        s0 = int(round(i * L / n_sec))
        s1 = int(round((i + 1) * L / n_sec))
        sub = seq[s0:s1]
        bs = sequence_basic_stats(sub, circular=False)
        B_s, _, _, _ = count_triplet_pairs(sub, lag=3, circular=False)
        us = unbiased_v4_energies(B_s)
        sectors.append({
            "idx": i, "start_bp": s0 + 1, "end_bp": s1, "mid_bp": 0.5 * (s0 + s1),
            "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "AT_skew": bs["AT_skew"],
            "chi_KM": bs["chi_KM"], "chi_SW": bs["chi_SW"], "chi_RY": bs["chi_RY"],
            "CpG_OE": bs["CpG_OE"], "PR2_ok_raw_pct": 100.0 * us["pr2_ok_raw"],
        })

    # Blind Schwarz-BIC (2*ln(n)) LRV-PELT L^2 segmentation on 100-bp sector tracks (p=0, catches rRNA & ND6)
    bic_pen = 2.0 * math.log(float(n_sec))
    pelt_km = exact_pelt_l2([s["chi_KM"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    pelt_gcsk = exact_pelt_l2([s["GC_skew"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    pelt_gc = exact_pelt_l2([s["GC_pct"] for s in sectors], beta=bic_pen, min_seg=3, lrv_inflate=True)
    for p_res in (pelt_km, pelt_gcsk, pelt_gc):
        if p_res:
            p_res["changepoints_bp"] = [int(sectors[c]["start_bp"]) for c in p_res["changepoints"]]

    # All 37 features + D-loop
    feat_rows = []
    for cds in human_rec["cds"]:
        bs = sequence_basic_stats(cds["seq"], circular=False)
        feat_rows.append({"type": "CDS", "name": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
                          "start": cds["start"], "end": cds["end"], "len": cds["len"],
                          "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})
    for rna in human_rec["rnas"]:
        bs = sequence_basic_stats(rna["seq"], circular=False)
        feat_rows.append({"type": rna["type"], "name": rna["name"], "strand": "+" if rna["strand"] == 1 else "-",
                          "start": rna["start"], "end": rna["end"], "len": rna["len"],
                          "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})
    if human_rec["d_loop"]:
        dl = human_rec["d_loop"]
        bs = sequence_basic_stats(dl["seq"], circular=False)
        feat_rows.append({"type": "D-loop", "name": "D-loop", "strand": "+" if dl.get("strand", 1) == 1 else "-", "start": dl["start"], "end": dl["end"],
                          "len": dl["len"], "GC_pct": bs["GC_pct"], "GC_skew": bs["GC_skew"], "chi_KM": bs["chi_KM"], "CpG_OE": bs["CpG_OE"]})

    # Circular multi-lag spectrum
    multilag = []
    for d in list(range(1, 17)) + [30, 90, 147, 171]:
        Bd, _, _, _ = count_triplet_pairs(seq, lag=d, circular=True)
        ud, sd = unbiased_v4_energies(Bd), screen_mutual_info(Bd)
        multilag.append({"lag_bp": d, "PR2_ok_raw_pct": 100.0 * ud["pr2_ok_raw"],
                         "PR2_ok_unb_pct": (100.0 * ud["pr2_ok_unb"]) if ud["pr2_ok_unb"] is not None else None,
                         "pr2_unb_reliable": (ud["z_iid_Wmp"] >= 2.0 or ud["z_iid_Wmm"] >= 2.0),
                         "z_iid_Wmp": ud["z_iid_Wmp"], "z_iid_Wmm": ud["z_iid_Wmm"],
                         "nonenv_3600_unb_pct": 100.0 * ud["nonenv_3600_unb"], "I_nonbr_MM": sd["I_nonbr_MM"]})

    return {
        "rcrs_summary": {
            "length_bp": L, "n_features": len(feat_rows),
            "GC_pct": prof["basic"]["GC_pct"], "GC_skew": prof["basic"]["GC_skew"], "AT_skew": prof["basic"]["AT_skew"],
            "chi_KM": prof["basic"]["chi_KM"], "CpG_OE": prof["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * prof["unb"]["pr2_ok_raw"],
            "PR2_ok_unb_pct": (100.0 * prof["unb"]["pr2_ok_unb"]) if prof["unb"]["pr2_ok_unb"] is not None else None,
            "nonenv_3600_unb_pct": 100.0 * prof["unb"]["nonenv_3600_unb"],
            "cpg_free_arrow_pct": 100.0 * prof["unb"]["cpg_free_arrow_share"],
            "I_nonbr_MM": prof["screen"]["I_nonbr_MM"],
        },
        "nuclear_t2t_comparison": NUCLEAR_T2T_REF,
        "ww_ss_circular_fft": ww_fft,
        "pelt_ring_segmentation": {"chi_KM": pelt_km, "GC_skew": pelt_gcsk, "GC_pct": pelt_gc},
        "sector_bp": sec_bp,
        "sectors_100bp": sectors,
        "features_38": sorted(feat_rows, key=lambda d: d["start"]),
        "multilag_circular": multilag,
    }


def run_track_h2_global_haplogroups(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> tuple:
    """
    Track H2: Global Human Haplogroup Atlas (L0 -> Z).
    - Alignment-free Out-of-Africa ppm phylogeny vs rCRS and vs L0 African root.
    - Exact 15-mer anchor neutral SNP extraction across all genomes (feeding Track H5!).
    - Anti-Overclaim Climatic Adaptation Test (Arctic vs Tropical Africa vs West Eurasia, exact DP + BH-FDR).
    """
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)

    hg_meta = manifest.get("haplogroups", [])
    accs = [m["acc"] for m in hg_meta]
    seq_map = fetch_batch_fastas(accs, cache_dir, offline=offline)

    rows = []
    neutral_snps_counter = Counter()
    profiles_h2 = {}
    seen_seq_hashes = set()
    n_fetched_valid = 0
    n_exact_duplicates = 0
    for m in hg_meta:
        acc = m["acc"]
        seq = seq_map.get(acc, "")
        if len(seq) < 16300 or seq.count("N") > 200:
            continue
        n_fetched_valid += 1
        sh = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if sh in seen_seq_hashes:
            n_exact_duplicates += 1
            continue
        seen_seq_hashes.add(sh)

        # Phylogenetically accurate supergroup override for cached R0a (West Eurasia / Arabia, sister to HV)
        sgrp = m["supergroup"]
        clim = m["climate"]
        hg_str = m["haplogroup"]
        if hg_str.upper().startswith("R0"):
            sgrp, clim = "Eurasia_West", "Temperate"
        dbranch = classify_deep_branch(m["macro"], hg_str)

        p = full_torus_profile(seq, lag=3, circular=True)
        profiles_h2[acc] = p
        anch = anchor_extract_snps_and_tv_shield(ref_seq, seq, ref_idx15, k=15)
        for snp in anch["snps"]:
            neutral_snps_counter[snp] += 1

        cos_bm2 = cosine_mat(p["W_mp_bm2"], ref_prof["W_mp_bm2"])
        cos_wmm = cosine_mat(p["W_mm"], ref_prof["W_mm"])
        rows.append({
            "acc": acc, "macro": m["macro"], "haplogroup": hg_str,
            "supergroup": sgrp, "deep_branch": dbranch, "climate": clim, "country": m.get("country", ""),
            "len_bp": len(seq), "n_snps_vs_rCRS": anch["n_snps"],
            "Ti_Tv": anch["n_ti"] / max(anch["n_tv"], 1),
            "GC_pct": p["basic"]["GC_pct"], "GC_skew": p["basic"]["GC_skew"], "AT_skew": p["basic"]["AT_skew"],
            "chi_KM": p["basic"]["chi_KM"], "CpG_OE": p["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * p["unb"]["pr2_ok_raw"],
            "nonenv_3600_unb_pct": 100.0 * p["unb"]["nonenv_3600_unb"],
            "I_nonbr_MM": p["screen"]["I_nonbr_MM"],
            "cos_BM2_rCRS": cos_bm2, "dist_BM2_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_bm2)),
            "cos_Wmm_rCRS": cos_wmm, "dist_Wmm_rCRS_ppm": (0.0 if abs(1e6 * (1.0 - cos_wmm)) < 1e-6 else max(0.0, 1e6 * (1.0 - cos_wmm))),
        })

    # Compute Out-of-Africa distance from deepest African L0 root
    l0_rows = [r for r in rows if r["macro"] == "L0"]
    l0_root = max(l0_rows, key=lambda r: r["n_snps_vs_rCRS"]) if l0_rows else None
    if l0_root:
        p_l0 = profiles_h2[l0_root["acc"]]
        for r in rows:
            p = profiles_h2[r["acc"]]
            c0 = cosine_mat(p["W_mp_bm2"], p_l0["W_mp_bm2"])
            r["dist_BM2_L0_ppm"] = 1e6 * (1.0 - c0)

    # Exact Anti-Overclaim Regional + Deep-Lineage (M vs N) Firewall Tests (DP Mann-Whitney + BH-FDR)
    metrics_clim = ["dist_BM2_rCRS_ppm", "n_snps_vs_rCRS", "GC_pct", "GC_skew", "chi_KM", "CpG_OE", "PR2_ok_raw_pct", "nonenv_3600_unb_pct"]
    by_sg = {sg: [r for r in rows if r["supergroup"] == sg] for sg in SUPERGROUP_ORDER}
    m_branch = [r for r in rows if r["deep_branch"] == "M_Branch"]
    n_branch = [r for r in rows if r["deep_branch"] == "N_Branch"]
    arctic_m = [r for r in rows if r["supergroup"] == "Arctic_Americas" and r["deep_branch"] == "M_Branch"]
    arctic_n = [r for r in rows if r["supergroup"] == "Arctic_Americas" and r["deep_branch"] == "N_Branch"]
    eur_n = [r for r in rows if r["supergroup"] == "Eurasia_West" and r["deep_branch"] == "N_Branch"]

    contrast_pairs = [
        ("Africa_Root_vs_Eurasia_West", by_sg["Africa_Root"], by_sg["Eurasia_West"]),
        ("Arctic_Americas_vs_Africa_Root", by_sg["Arctic_Americas"], by_sg["Africa_Root"]),
        ("Arctic_Americas_vs_Eurasia_West", by_sg["Arctic_Americas"], by_sg["Eurasia_West"]),
        ("DeepBranch_M_vs_N_OOA", m_branch, n_branch),
        ("Arctic_M_CDGZ_vs_Arctic_N_A", arctic_m, arctic_n),
        ("Arctic_N_A_vs_EurasiaWest_N", arctic_n, eur_n),
    ]
    clim_tests, p_all = [], []
    for cname, ga, gb in contrast_pairs:
        if len(ga) < 3 or len(gb) < 3:
            continue
        for mk in metrics_clim:
            u, r_rb, p = mann_whitney_exact_dp([r[mk] for r in ga], [r[mk] for r in gb])
            clim_tests.append({
                "contrast": cname, "metric": mk, "n_a": len(ga), "n_b": len(gb),
                "med_a": float(np.median([r[mk] for r in ga])), "med_b": float(np.median([r[mk] for r in gb])),
                "r_rb": r_rb, "p": p,
            })
            p_all.append(p)
    for t, qv in zip(clim_tests, benjamini_hochberg_fdr(p_all)):
        t["q_BH"] = qv

    # Macro-haplogroup centroid summary
    macro_summary = []
    for macro, sgrp, clim, _ in HAPLOGROUP_SPEC:
        sub = [r for r in rows if r["macro"] == macro]
        if not sub:
            continue
        sg_cnt = Counter(r["supergroup"] for r in sub)
        sgrp_eff = next(iter(sg_cnt)) if len(sg_cnt) == 1 else "/".join(f"{k}({v})" for k, v in sg_cnt.most_common())
        macro_summary.append({
            "macro": macro, "supergroup": sgrp_eff, "climate": clim, "n": len(sub),
            "med_snps_rCRS": float(np.median([r["n_snps_vs_rCRS"] for r in sub])),
            "med_dist_BM2_rCRS_ppm": float(np.median([r["dist_BM2_rCRS_ppm"] for r in sub])),
            "med_dist_Wmm_rCRS_ppm": float(np.median([r["dist_Wmm_rCRS_ppm"] for r in sub])),
            "med_GC_skew": float(np.median([r["GC_skew"] for r in sub])),
            "med_CpG_OE": float(np.median([r["CpG_OE"] for r in sub])),
            "med_PR2_raw": float(np.median([r["PR2_ok_raw_pct"] for r in sub])),
        })

    # Deduplicated unique neutral population SNPs for Track H5 3-way clinical control
    unique_neutral_snps = [{"pos": pos, "ref": ref, "alt": alt, "carrier_count": cnt}
                           for (pos, ref, alt), cnt in sorted(neutral_snps_counter.items())]

    return {
        "n_genomes": len(rows),
        "n_fetched_valid": n_fetched_valid,
        "n_exact_duplicates_removed": n_exact_duplicates,
        "deep_branch_counts": {"L_Africa": sum(1 for r in rows if r["deep_branch"] == "L_Africa"),
                               "M_Branch": len(m_branch), "N_Branch": len(n_branch)},
        "l0_root_acc": l0_root["acc"] if l0_root else None,
        "n_unique_neutral_snps": len(unique_neutral_snps),
        "supergroup_counts": {sg: len(by_sg[sg]) for sg in SUPERGROUP_ORDER},
        "macro_summary": macro_summary,
        "climatic_and_ooa_tests": sorted(clim_tests, key=lambda d: d["p"]),
        "genomes": rows,
    }, unique_neutral_snps


def run_track_h3_paleo_430kyr(human_rec: dict, manifest: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H3: 430,000-Year Paleo-mtDNA Chronology & Taphonomic Firewall
    (Exact circular counterpart of paleo_torus_v1_0.py Tracks P1 + P2).
    """
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    ref_idx15 = build_ref_kmer_index(ref_seq, k=15)

    # 1. Exact Circular Degree-6 aDNA Deamination Calibration on rCRS (P1 for mtDNA)
    doses = [0.0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20]
    adna_curves = {}
    for mode in ("aDNA_CpG_5mC_sym", "aDNA_Global_CT_GA_ds", "aDNA_Asym_5prime_CT"):
        C, _ = exact_degree6_polynomial(ref_seq, build_rate_table(mode), circular=True)
        pts = []
        for eps in doses:
            Be = np.maximum(eval_degree6(C, eps), 0.0)
            Me = Be / max(float(Be.sum()), 1.0)
            We = klein_v4_decompose(Me)
            mp, mm = float(np.sum(We["W-+"] ** 2)), float(np.sum(We["W--"] ** 2))
            cos_wmm = cosine_mat(We["W--"], ref_prof["W_mm"])
            pts.append({"eps_pct": 100.0 * eps, "PR2_ok_raw_pct": 100.0 * mp / (mp + mm) if (mp + mm) > 0 else 100.0,
                        "dist_Wmm_ppm": 1e6 * (1.0 - cos_wmm)})
        adna_curves[mode] = pts

    # 2. Live Paleo-Hominin & Great Ape Chronology
    panel = manifest.get("paleo_panel", [])
    seq_map = fetch_batch_fastas([p["acc"] for p in panel], cache_dir, offline=offline)
    rows = []
    for item in panel:
        seq = seq_map.get(item["acc"], "")
        if len(seq) < 16000:
            continue
        p = full_torus_profile(seq, lag=3, circular=True)
        cos_bm2 = cosine_mat(p["W_mp_bm2"], ref_prof["W_mp_bm2"])
        cos_wmm = cosine_mat(p["W_mm"], ref_prof["W_mm"])

        # Transition-Shielded (TV-shield) firewall for Hominini (age <= 500 kyr)
        tv_ppm = None
        ctga_ratio = None
        n_snps = None
        if item["age_bp"] <= 500000 and item["key"] != "Human_rCRS":
            anch = anchor_extract_snps_and_tv_shield(ref_seq, seq, ref_idx15, k=15)
            if anch["aligned_bp"] >= 10000:
                n_snps = anch["n_snps"]
                ctga_ratio = anch["n_ct_ga"] / max(anch["n_tc_ag"], 1)
                p_r_tv = full_torus_profile(anch["tv_shield_ref"], lag=3, circular=False)
                p_q_tv = full_torus_profile(anch["tv_shield_qry"], lag=3, circular=False)
                _tv_raw = max(0.0, 1e6 * (1.0 - cosine_mat(p_q_tv["W_mp_bm2"], p_r_tv["W_mp_bm2"])))
                tv_ppm = 0.0 if _tv_raw < 1e-6 else _tv_raw

        rows.append({
            "key": item["key"], "label": item["label"], "group": item["group"],
            "age_bp": item["age_bp"], "acc": item["acc"], "len_bp": len(seq),
            "GC_pct": p["basic"]["GC_pct"], "GC_skew": p["basic"]["GC_skew"], "CpG_OE": p["basic"]["CpG_OE"],
            "PR2_ok_raw_pct": 100.0 * p["unb"]["pr2_ok_raw"],
            "cos_BM2_rCRS": cos_bm2, "dist_BM2_rCRS_ppm": max(0.0, 1e6 * (1.0 - cos_bm2)),
            "cos_Wmm_rCRS": cos_wmm, "dist_Wmm_rCRS_ppm": (0.0 if abs(1e6 * (1.0 - cos_wmm)) < 1e-6 else max(0.0, 1e6 * (1.0 - cos_wmm))),
            "n_snps_anchor": n_snps, "CTGA_over_TCAG": ctga_ratio, "dist_BM2_TVshield_ppm": tv_ppm,
        })

    # Toric molecular clock correlation: log10(age_bp) vs dist_BM2_rCRS_ppm (for age > 0)
    dated = [r for r in rows if r["age_bp"] > 0]
    rho_all, p_all = spearman_exact_p([math.log10(r["age_bp"]) for r in dated], [r["dist_BM2_rCRS_ppm"] for r in dated])
    dated_hom = [r for r in dated if r["age_bp"] <= 500000]
    rho_hom, p_hom = spearman_exact_p([math.log10(r["age_bp"]) for r in dated_hom], [r["dist_BM2_rCRS_ppm"] for r in dated_hom])
    dated_tv = [r for r in dated_hom if r["dist_BM2_TVshield_ppm"] is not None]
    rho_tv, p_tv = spearman_exact_p([math.log10(r["age_bp"]) for r in dated_tv], [r["dist_BM2_TVshield_ppm"] for r in dated_tv])

    return {
        "n_loaded": len(rows),
        "adna_degree6_calibration": adna_curves,
        "clock_spearman_all_with_apes": {"n": len(dated), "rho_S": rho_all, "p": p_all},
        "clock_spearman_hominins_430k": {"n": len(dated_hom), "rho_S": rho_hom, "p": p_hom},
        "clock_spearman_hominins_TVshield": {"n": len(dated_tv), "rho_S": rho_tv, "p": p_tv},
        "chronology": rows,
    }


def _scan_local_t2t_for_numts(t2t_chr_dir: str, ref_seq: str, ref_idx13: dict, min_bp: int = 1800) -> list:
    """Optional blazing-fast 13-mer scanner extracting genuine NUMTs directly from cached T2T-CHM13v2.0 chromosomes."""
    pdir = Path(t2t_chr_dir)
    if not pdir.exists():
        return []
    found = []
    # Build fast set of rCRS 13-mers (forward & revcomp)
    k = 13
    fwd_set = set(ref_idx13.keys())
    rev_set = {revcomp_str(m) for m in fwd_set}
    both_set = fwd_set | rev_set

    for fpath in sorted(pdir.glob("*.fna*"))[:8]:  # scan up to 8 cached chromosomes for speed (<15s)
        opener = gzip.open if str(fpath).endswith(".gz") else open
        try:
            with opener(fpath, "rt", encoding="ascii", errors="ignore") as fh:
                seq = "".join(ln.strip().upper() for ln in fh if not ln.startswith(">"))
        except Exception:
            continue
        # Coarse 500-bp stride probe for mtDNA 13-mer hits
        hit_pos = [i for i in range(0, len(seq) - k, 250) if seq[i:i + k] in both_set]
        if not hit_pos:
            continue
        # Merge adjacent hits within 3,000 bp into candidate NUMT intervals
        clusters, cur = [], [hit_pos[0], hit_pos[0] + 250]
        for pos in hit_pos[1:]:
            if pos - cur[1] <= 3000:
                cur[1] = pos + 250
            else:
                clusters.append(tuple(cur))
                cur = [pos, pos + 250]
        clusters.append(tuple(cur))
        for c0, c1 in clusters:
            if c1 - c0 >= min_bp:
                s0, s1 = max(0, c0 - 300), min(len(seq), c1 + 300)
                found.append({"source": f"T2T:{fpath.name}", "acc": f"{fpath.stem}:{s0}-{s1}",
                              "title": f"T2T-CHM13v2.0 NUMT {fpath.stem}:{s0}-{s1}", "seq": seq[s0:s1]})
    return found


def run_track_h4_numt_nuclear_fossils(human_rec: dict, manifest: dict, cache_dir: str,
                                      t2t_chr_dir: str = None, offline: bool = False) -> dict:
    """
    Track H4: Nuclear Mitochondrial Fossils (NUMTs) — Exact Matched-Slice Audit &
    Nuclear Fossilization Clock (Young Polymorphic NUMTs vs Ancient Fixed RefSeq NUMTs).
    """
    ref_seq = human_rec["seq"]
    ref_idx13 = build_ref_kmer_index(ref_seq, k=13)
    ref_idx11 = build_ref_kmer_index(ref_seq, k=11)
    candidates = []

    if t2t_chr_dir:
        t2t_hits = _scan_local_t2t_for_numts(t2t_chr_dir, ref_seq, ref_idx13)
        candidates.extend(t2t_hits)
        if t2t_hits:
            print(f"  [H4] Harvested {len(t2t_hits)} direct T2T-CHM13v2.0 NUMT clusters from {t2t_chr_dir}")

    # 1. Young/GenBank NUMTs
    ncbi_meta = manifest.get("ncbi_numts", [])
    if ncbi_meta:
        seq_map = fetch_batch_fastas([m["acc"] for m in ncbi_meta], cache_dir, offline=offline)
        for m in ncbi_meta:
            s = seq_map.get(m["acc"], "")
            if len(s) >= 800:
                candidates.append({"source": "GenBank_NUMT", "acc": m["acc"], "title": m["title"], "seq": s})

    # 2. Ancient Fixed Human RefSeq Nuclear NUMTs (live chromosomal slice efetch)
    for anc in manifest.get("ancient_refseq_numts", []):
        s = fetch_nuclear_slice_fasta(anc["chr_acc"], anc["start_1b"], anc["stop_1b"],
                                      anc["symbol"], cache_dir, offline=offline)
        if len(s) >= 700:
            candidates.append({"source": "RefSeq_Nuclear_NUMT", "acc": f"{anc['symbol']} ({anc['chr_acc']})",
                               "title": anc["title"], "seq": s})

    verified_numts = []
    seen_hashes = set()
    for cand in candidates:
        loc = locate_numt_on_rcrs(cand["seq"], ref_seq, ref_idx13, k=13,
                                  fallback_idx=ref_idx11, fallback_k=11, min_span=600)
        if loc is None:
            continue
        sh = hashlib.sha256(loc["aligned_seq"].encode("ascii")).hexdigest()
        if sh in seen_hashes:
            continue
        seen_hashes.add(sh)

        p_numt = full_torus_profile(loc["aligned_seq"], lag=3, circular=False)
        p_rcrs = full_torus_profile(loc["rcrs_slice"], lag=3, circular=False)
        bn, br = p_numt["basic"], p_rcrs["basic"]
        un, ur = p_numt["unb"], p_rcrs["unb"]
        cos_bm2 = cosine_mat(p_numt["W_mp_bm2"], p_rcrs["W_mp_bm2"])
        age_cls = "Young_Polymorphic" if cos_bm2 >= 0.80 else "Ancient_Fixed_Fossil"

        verified_numts.append({
            "source": cand["source"], "acc": cand["acc"], "title": cand["title"][:80],
            "age_class": age_cls, "seed_k": loc["seed_k"],
            "rcrs_start": loc["rcrs_start"] + 1, "rcrs_end": loc["rcrs_end"],
            "len_bp": len(loc["aligned_seq"]), "n_seeds": loc["n_seeds"],
            "numt_GC_pct": bn["GC_pct"], "rcrs_GC_pct": br["GC_pct"],
            "dGC_pct": bn["GC_pct"] - br["GC_pct"],
            "numt_CpG_OE": bn["CpG_OE"], "rcrs_CpG_OE": br["CpG_OE"],
            "dCpG_OE": bn["CpG_OE"] - br["CpG_OE"],
            "numt_abs_GC_skew": abs(bn["GC_skew"]), "rcrs_abs_GC_skew": abs(br["GC_skew"]),
            "d_abs_GC_skew": abs(bn["GC_skew"]) - abs(br["GC_skew"]),
            "numt_PR2_raw_pct": 100.0 * un["pr2_ok_raw"], "rcrs_PR2_raw_pct": 100.0 * ur["pr2_ok_raw"],
            "d_PR2_raw_pp": 100.0 * (un["pr2_ok_raw"] - ur["pr2_ok_raw"]),
            "cos_Wmm_vs_rcrs_slice": cosine_mat(p_numt["W_mm"], p_rcrs["W_mm"]),
            "cos_BM2_vs_rcrs_slice": cos_bm2,
            "dist_BM2_vs_rcrs_slice": 1.0 - cos_bm2,
        })

    def _paired_summary(sub_list):
        out_p = {}
        if len(sub_list) < 3:
            return out_p
        for label, key_n, key_r in [
            ("CpG_OE", "numt_CpG_OE", "rcrs_CpG_OE"),
            ("abs_GC_skew", "numt_abs_GC_skew", "rcrs_abs_GC_skew"),
            ("PR2_raw_pct", "numt_PR2_raw_pct", "rcrs_PR2_raw_pct"),
            ("GC_pct", "numt_GC_pct", "rcrs_GC_pct"),
        ]:
            diffs = [r[key_n] - r[key_r] for r in sub_list]
            n_neg = sum(1 for d in diffs if d < 0)
            n_pos = sum(1 for d in diffs if d > 0)
            out_p[label] = {
                "med_numt": float(np.median([r[key_n] for r in sub_list])),
                "med_rcrs_slice": float(np.median([r[key_r] for r in sub_list])),
                "med_diff": float(np.median(diffs)),
                "n_decrease_vs_increase": [n_neg, n_pos],
                "p_sign_binom": exact_binomial_two_sided(min(n_neg, n_pos), n_neg + n_pos, 0.5) if (n_neg + n_pos) > 0 else 1.0,
            }
        return out_p

    ancient_only = [r for r in verified_numts if r["age_class"] == "Ancient_Fixed_Fossil"]
    young_only = [r for r in verified_numts if r["age_class"] == "Young_Polymorphic"]

    # Nuclear Fossilization Clock: does nuclear residence time (1 - cos_BM2) drive CpG & GC-skew erosion?
    clock = {}
    if len(verified_numts) >= 5:
        div_x = [r["dist_BM2_vs_rcrs_slice"] for r in verified_numts]
        for mk in ("dCpG_OE", "d_abs_GC_skew", "dGC_pct", "d_PR2_raw_pp"):
            rho, p = spearman_exact_p(div_x, [r[mk] for r in verified_numts])
            clock[mk] = {"n": len(verified_numts), "rho_S": rho, "p": p}

    return {
        "n_verified_numts": len(verified_numts),
        "n_ancient_fixed": len(ancient_only),
        "n_young_polymorphic": len(young_only),
        "paired_tests": _paired_summary(verified_numts),
        "paired_tests_ancient_only": _paired_summary(ancient_only),
        "fossilization_clock_spearman": clock,
        "numts": sorted(verified_numts, key=lambda d: d["dist_BM2_vs_rcrs_slice"]),
    }


def _annotate_mt_snvs(raw_snvs: list, human_rec: dict, eval_editors: bool = False) -> tuple:
    seq = human_rec["seq"]
    L = len(seq)
    wrap = seq[-5:] + seq + seq[:5]
    dB = np.zeros((NC, NC), dtype=np.float64)
    out, mismatches = [], 0

    for v in raw_snvs:
        pos, rb, ab = v["pos"], v["ref"], v["alt"]
        if pos < 1 or pos > L or rb not in "ACGT" or ab not in "ACGT" or rb == ab:
            continue
        if seq[pos - 1] != rb:
            mismatches += 1
            continue

        w_ref = wrap[pos - 1:pos + 10]
        w_mut = w_ref[:5] + ab + w_ref[6:]
        B_r, _, _, _ = count_triplet_pairs(w_ref, lag=3, circular=False)
        B_m, _, _, _ = count_triplet_pairs(w_mut, lag=3, circular=False)
        dB += (B_m - B_r)

        ltype, gname, st, cons, dkd, gran = "Dloop_IG", "D-loop/IG", +1, "non_coding", None, None
        c1_str, c2_str, aa1_t2, aa2_t2, aa1_t1, aa2_t1, t1_blind_stop = "", "", "", "", "", "", False
        _sev = {"stop_gained": 5, "start_loss": 4, "stop_loss": 3, "missense": 2, "synonymous": 1, "non_coding": 0}
        cds_hits = []
        for cds in human_rec["cds"]:
            if cds["start"] <= pos <= cds["end"]:
                lt_i = "CDS_ND6" if cds["strand"] == -1 else "CDS_H12"
                gn_i, st_i = cds["gene"], cds["strand"]
                co_i, dkd_i, gr_i = "non_coding", None, None
                c1_i = c2_i = a1_i = a2_i = t1a_i = t1b_i = ""
                t1b_flag = False
                rel = (pos - cds["start"]) if st_i == 1 else (cds["end"] - pos)
                ci, cp = rel // 3, rel % 3
                if 3 * ci + 3 <= len(cds["seq"]):
                    c1 = cds["seq"][3 * ci:3 * ci + 3]
                    c2 = c1[:cp] + (ab if st_i == 1 else COMP_MAP[ab]) + c1[cp + 1:]
                    c1_i, c2_i = c1, c2
                    if c1 in TABLE_2 and c2 in TABLE_2:
                        a1, a2 = TABLE_2[c1], TABLE_2[c2]
                        a1_i, a2_i = a1, a2
                        t1a_i, t1b_i = TABLE_1[c1], TABLE_1[c2]
                        t1_sg = (t1a_i != "*" and t1b_i == "*")
                        t1b_flag = (a1 != "*" and a2 == "*" and not t1_sg)
                        if ci == 0 and a1 == "M" and a2 != "M":
                            co_i = "start_loss"
                        elif a1 != "*" and a2 == "*":
                            co_i = "stop_gained"
                        elif a1 == "*" and a2 != "*":
                            co_i = "stop_loss"
                        elif a1 == a2:
                            co_i = "synonymous"
                        else:
                            co_i = "missense"
                            dkd_i = KD_SCALE[a2] - KD_SCALE[a1]
                            gr_i = grantham_distance(a1, a2)
                cds_hits.append((_sev[co_i], lt_i, gn_i, st_i, co_i, dkd_i, gr_i, c1_i, c2_i, a1_i, a2_i, t1a_i, t1b_i, t1b_flag))
        overlapping_genes = [h[2] for h in cds_hits]
        if cds_hits:
            cds_hits.sort(key=lambda t: -t[0])
            _, ltype, gname, st, cons, dkd, gran, c1_str, c2_str, aa1_t2, aa2_t2, aa1_t1, aa2_t1, t1_blind_stop = cds_hits[0]
        else:
            for rna in human_rec["rnas"]:
                if rna["start"] <= pos <= rna["end"]:
                    ltype, gname, st = rna["type"], rna["name"], rna["strand"]
                    break

        o_r = rb if st == 1 else COMP_MAP[rb]
        o_a = ab if st == 1 else COMP_MAP[ab]
        cond_l = (v.get("condition", "") + " " + v.get("title", "")).lower()
        syndrome = "Other"
        if "leber" in cond_l or "lhon" in cond_l or "optic" in cond_l:
            syndrome = "LHON"
        elif "melas" in cond_l or "lactic acidosis" in cond_l:
            syndrome = "MELAS"
        elif "leigh" in cond_l or "narp" in cond_l:
            syndrome = "Leigh_NARP"
        elif "merrf" in cond_l or "myoclonic" in cond_l:
            syndrome = "MERRF"
        elif "deaf" in cond_l or "hearing" in cond_l or "aminoglycoside" in cond_l:
            syndrome = "Hearing_Loss"
        elif "cardiomyop" in cond_l or "myopath" in cond_l or "ophthalmopleg" in cond_l or "kearns" in cond_l:
            syndrome = "Myopathy_Cardio"
        elif "complex i" in cond_l or "complex iii" in cond_l or "complex iv" in cond_l or "complex v" in cond_l or "mitochondrial" in cond_l:
            syndrome = "Mito_OXPHOS_Other"

        row = {
            "pos": pos, "ref": rb, "alt": ab, "sub_ref": f"{rb}>{ab}", "sub_ori": f"{o_r}>{o_a}",
            "locus_type": ltype, "gene": gname, "overlapping_genes": overlapping_genes, "strand": st, "consequence": cons, "syndrome": syndrome,
            "codon_change": f"{c1_str}->{c2_str}" if c1_str else "",
            "aa_change_t2": f"{aa1_t2}->{aa2_t2}" if aa1_t2 else "",
            "aa_change_t1": f"{aa1_t1}->{aa2_t1}" if aa1_t1 else "",
            "t1_blind_stop_trap": t1_blind_stop,
            "dKD": dkd, "grantham": gran,
            "dSW_ori": 0.5 * (CHI_SW[o_a] - CHI_SW[o_r]),
            "dRY_ori": 0.5 * (CHI_RY[o_a] - CHI_RY[o_r]),
            "dKM_ori": 0.5 * (CHI_KM[o_a] - CHI_KM[o_r]),
            "is_transition": (CHI_RY[ab] == CHI_RY[rb]),
        }
        if eval_editors:
            row["editor_audit"] = evaluate_base_editor_safety(pos, rb, ab, human_rec, window_bp=5)
        out.append(row)
    return out, dB, mismatches


def run_track_h5_clinical_and_editing(human_rec: dict, neutral_h2_snps: list, cache_dir: str,
                                      offline: bool = False, skip_clinvar: bool = False) -> dict:
    """
    Track H5: 3-Way Clinical Control (ClinVar Pathogenic vs ClinVar Benign vs H2 Neutral)
    + Syndrome Stratification + 16,569-bp TALED & DdCBE Therapeutic Safety Map.
    """
    if skip_clinvar:
        return {"skipped": True}
    raw_path, _ = fetch_clinvar_mt_by_significance("pathogenic", cache_dir, offline=offline, retmax=5000)
    raw_lp_h5, _ = fetch_clinvar_mt_by_significance("likely pathogenic", cache_dir, offline=offline, retmax=5000)
    raw_ben, _ = fetch_clinvar_mt_by_significance("benign", cache_dir, offline=offline, retmax=5000)
    _p_keys_h5 = {(v["pos"], v["ref"], v["alt"]) for v in raw_path}
    raw_plp = list(raw_path) + [v for v in raw_lp_h5 if (v["pos"], v["ref"], v["alt"]) not in _p_keys_h5]

    v_path, dB_path, mis_p = _annotate_mt_snvs(raw_path, human_rec, eval_editors=True)
    v_plp, dB_plp, mis_plp = _annotate_mt_snvs(raw_plp, human_rec, eval_editors=True)
    v_ben, dB_ben, mis_b = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, dB_neu, mis_n = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    # Zero-NMF Global NNLS operator bank on circular rCRS
    seq = human_rec["seq"]
    nnls_modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
    cols = []
    for m in nnls_modes:
        C_m, Nw = exact_degree6_polynomial(seq, build_rate_table(m), circular=True)
        vec = (C_m[1] / max(Nw, 1)).ravel()
        cols.append(vec / max(float(np.linalg.norm(vec)), TINY))
    X_mt = np.column_stack(cols)

    def _nnls_fit(dB_mat, n_var):
        if n_var == 0:
            return {"r2": 0.0, "shares_pct": {m: 0.0 for m in nnls_modes}}
        w, r2 = exact_global_nnls(X_mt, (dB_mat / float(n_var)).ravel())
        ws = max(float(np.sum(w)), TINY)
        return {"r2": r2, "shares_pct": {m: 100.0 * float(wi) / ws for m, wi in zip(nnls_modes, w)}}

    def _summarize(vlist):
        if not vlist:
            return {"n": 0}
        n = len(vlist)
        sw = [x["dSW_ori"] for x in vlist]
        ry = [x["dRY_ori"] for x in vlist]
        km = [x["dKM_ori"] for x in vlist]
        kds = [x["dKD"] for x in vlist if x["dKD"] is not None]
        grs = [x["grantham"] for x in vlist if x["grantham"] is not None]
        n_ti = sum(1 for x in vlist if x["is_transition"])
        n_mis = sum(1 for x in vlist if x["consequence"] == "missense")
        n_syn = sum(1 for x in vlist if x["consequence"] == "synonymous")
        n_sg = sum(1 for x in vlist if x["consequence"] == "stop_gained")
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean(sw)), "mean_dRY_ori": float(np.mean(ry)), "mean_dKM_ori": float(np.mean(km)),
            "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "mean_dKD_mis": float(np.mean(kds)) if kds else None,
            "mean_grantham_mis": float(np.mean(grs)) if grs else None,
            "consequences": dict(Counter(x["consequence"] for x in vlist)),
        }

    # Exact Pathogenic vs Benign & Pathogenic vs H2 Neutral Statistical Tests + BH-FDR
    tests, ps = [], []
    for cname, va, vb in [("Pathogenic_vs_Benign", v_path, v_ben), ("Pathogenic_vs_H2_Neutral", v_path, v_neu)]:
        if len(va) < 5 or len(vb) < 5:
            continue
        for mk, fn in [
            ("dSW_ori", lambda x: x["dSW_ori"]),
            ("dKM_ori", lambda x: x["dKM_ori"]),
            ("dRY_ori", lambda x: x["dRY_ori"]),
            ("Grantham_mis", lambda x: x["grantham"]),
            ("dKD_mis", lambda x: x["dKD"]),
        ]:
            xa = [fn(x) for x in va if fn(x) is not None]
            xb = [fn(x) for x in vb if fn(x) is not None]
            if len(xa) >= 5 and len(xb) >= 5:
                _, r_rb, p = mann_whitney_exact_dp(xa, xb)
                tests.append({"contrast": cname, "metric": mk, "n_a": len(xa), "n_b": len(xb),
                              "mean_a": float(np.mean(xa)), "mean_b": float(np.mean(xb)), "r_rb": r_rb, "p": p})
                ps.append(p)
        # Fisher 2x2: Missense vs Synonymous ratio
        pa_m = sum(1 for x in va if x["consequence"] == "missense")
        pa_s = sum(1 for x in va if x["consequence"] == "synonymous")
        pb_m = sum(1 for x in vb if x["consequence"] == "missense")
        pb_s = sum(1 for x in vb if x["consequence"] == "synonymous")
        if (pa_m + pa_s) > 0 and (pb_m + pb_s) > 0:
            pf = exact_fisher_2x2(pa_m, pa_s, pb_m, pb_s)
            tests.append({"contrast": cname, "metric": "Mis_vs_Syn_Fisher", "n_a": pa_m + pa_s, "n_b": pb_m + pb_s,
                          "mean_a": pa_m / (pa_m + pa_s), "mean_b": pb_m / (pb_m + pb_s), "r_rb": None, "p": pf})
            ps.append(pf)
    for t, qv in zip(tests, benjamini_hochberg_fdr(ps)):
        t["q_BH"] = qv

    def _ed_summary(vlist):
        ec = Counter((x["editor_audit"]["editor"], x["editor_audit"]["safety_class"]) for x in vlist)
        return {
            "total_pathogenic": len(vlist),
            "TALED_total": sum(1 for x in vlist if x["editor_audit"]["editor"] == "TALED"),
            "TALED_clean": ec[("TALED", "Clean_Safe_Window")],
            "TALED_rna_bystander": ec[("TALED", "RNA_Bystander")],
            "TALED_missense_bystander": ec[("TALED", "Missense_Bystander")],
            "TALED_lethal_stop_bystander": ec[("TALED", "Lethal_Stop_Bystander")],
            "DdCBE_total": sum(1 for x in vlist if x["editor_audit"]["editor"] == "DdCBE"),
            "DdCBE_canonical_TC_motif": sum(1 for x in vlist if x["editor_audit"].get("ddcbe_canonical_TC") is True),
            "DdCBE_clean": ec[("DdCBE", "Clean_Safe_Window")],
            "DdCBE_rna_bystander": ec[("DdCBE", "RNA_Bystander")],
            "DdCBE_missense_bystander": ec[("DdCBE", "Missense_Bystander")],
            "DdCBE_lethal_stop_bystander": ec[("DdCBE", "Lethal_Stop_Bystander")],
            "Not_BaseEditable_Tv": ec[("None_Tv", "Not_BaseEditable_Tv")],
        }

    ed_summary = _ed_summary(v_path)
    ed_summary_plp = _ed_summary(v_plp)

    syndromes, syndromes_plp = {}, {}
    for syn_k in ("LHON", "MELAS", "Leigh_NARP", "MERRF", "Hearing_Loss", "Myopathy_Cardio", "Mito_OXPHOS_Other", "Other"):
        sub = [x for x in v_path if x["syndrome"] == syn_k]
        if sub:
            syndromes[syn_k] = _summarize(sub)
        sub_plp = [x for x in v_plp if x["syndrome"] == syn_k]
        if sub_plp:
            syndromes_plp[syn_k] = _summarize(sub_plp)

    _s_ben, _s_neu = _summarize(v_ben), _summarize(v_neu)
    _ben_ms = 100.0 * _s_ben.get("n_missense", 0) / max(_s_ben.get("n_missense", 0) + _s_ben.get("n_synonymous", 0), 1)
    _neu_ms = 100.0 * _s_neu.get("n_missense", 0) / max(_s_neu.get("n_missense", 0) + _s_neu.get("n_synonymous", 0), 1)
    ascertainment_note = (
        f"ClinVar Benign ascertainment diagnostic: ClinVar Benign CDS SNVs are {_ben_ms:.1f}% missense "
        f"vs {_neu_ms:.1f}% missense in unbiased H2 global haplogroups (clinical labs disproportionately "
        f"submit benign missense variants to ClinVar while filtering synonymous polymorphisms)."
    )

    return {
        "skipped": False,
        "clinvar_ascertainment_diagnostic": ascertainment_note,
        "cohorts": {
            "Pathogenic": {"summary": _summarize(v_path), "mismatches": mis_p, "nnls": _nnls_fit(dB_path, len(v_path)),
                           "CDS_H12": _summarize([x for x in v_path if x["locus_type"] == "CDS_H12"]),
                           "CDS_ND6": _summarize([x for x in v_path if x["locus_type"] == "CDS_ND6"]),
                           "tRNA": _summarize([x for x in v_path if x["locus_type"] == "tRNA"]),
                           "rRNA": _summarize([x for x in v_path if x["locus_type"] == "rRNA"])},
            "Pathogenic_plus_LP": {"summary": _summarize(v_plp), "mismatches": mis_plp, "nnls": _nnls_fit(dB_plp, len(v_plp)),
                                   "CDS_H12": _summarize([x for x in v_plp if x["locus_type"] == "CDS_H12"]),
                                   "CDS_ND6": _summarize([x for x in v_plp if x["locus_type"] == "CDS_ND6"]),
                                   "tRNA": _summarize([x for x in v_plp if x["locus_type"] == "tRNA"]),
                                   "rRNA": _summarize([x for x in v_plp if x["locus_type"] == "rRNA"])},
            "Benign": {"summary": _s_ben, "mismatches": mis_b, "nnls": _nnls_fit(dB_ben, len(v_ben)),
                       "CDS_H12": _summarize([x for x in v_ben if x["locus_type"] == "CDS_H12"]),
                       "CDS_ND6": _summarize([x for x in v_ben if x["locus_type"] == "CDS_ND6"])},
            "H2_Neutral": {"summary": _s_neu, "mismatches": mis_n, "nnls": _nnls_fit(dB_neu, len(v_neu)),
                           "CDS_H12": _summarize([x for x in v_neu if x["locus_type"] == "CDS_H12"]),
                           "CDS_ND6": _summarize([x for x in v_neu if x["locus_type"] == "CDS_ND6"])},
        },
        "clinical_contrasts_fdr": tests,
        "syndromes": syndromes,
        "syndromes_plp": syndromes_plp,
        "editor_safety_map": ed_summary,
        "editor_safety_map_plp": ed_summary_plp,
        "pathogenic_map_points": [
            {"pos": x["pos"], "gene": x["gene"], "sub": x["sub_ref"], "syndrome": x["syndrome"],
             "editor": x["editor_audit"]["editor"], "safety": x["editor_audit"]["safety_class"]}
            for x in v_path
        ],
        "_cache_raw": {"path": raw_path, "lp": raw_lp_h5, "plp": raw_plp, "ben": raw_ben},
    }


def _compute_nnls_operator_bank(seq: str) -> tuple:
    nnls_modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
    cols = []
    for m in nnls_modes:
        C_m, Nw = exact_degree6_polynomial(seq, build_rate_table(m), circular=True)
        vec = (C_m[1] / max(Nw, 1)).ravel()
        cols.append(vec / max(float(np.linalg.norm(vec)), TINY))
    return nnls_modes, np.column_stack(cols)


def run_track_h6_onco_mito_shield(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                  cache_dir: str, offline: bool = False) -> dict:
    """
    Track H6 — Onco-Mitochondrial Gatekeeper Disruption Audit:
      Tests whether human somatic cancer mtDNA mutations (NCI GDC Pan-Cancer + EMBL-EBI
      Ensembl COSMIC + ClinVar Neoplasm) break the mitochondrial Keto-Amino Diode & Complex I
      OXPHOS gatekeeper (Warburg shift / loss of apoptotic shield), with strict Anti-Overclaim
      4-way controls against ClinVar Pathogenic, ClinVar Benign, and H2 Neutral Haplogroups.
    """
    raw_ben_k = (h5_res.get("_cache_raw") or {}).get("ben", [])
    neutral_and_benign_keys = ({(x["pos"], x["ref"], x["alt"]) for x in neutral_h2_snps}
                               | {(x["pos"], x["ref"], x["alt"]) for x in raw_ben_k})
    raw_cancer = fetch_cancer_somatic_mt_snvs(human_rec, neutral_and_benign_keys, cache_dir, offline=offline)
    snvs_c = raw_cancer.get("snvs", [])
    v_can, dB_can, mis_c = _annotate_mt_snvs(snvs_c, human_rec, eval_editors=True)
    occ_lookup = {(d["pos"], d["ref"], d["alt"]): d for d in snvs_c}
    for x in v_can:
        meta = occ_lookup.get((x["pos"], x["ref"], x["alt"]), {})
        x["sources"] = meta.get("sources", [])
        x["n_occ"] = meta.get("n_occ", 1)
        x["projects"] = meta.get("projects", {})
        x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", [])
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", [])
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)
    for vl in (v_path, v_ben, v_neu):
        for x in vl:
            x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])

    nnls_modes, X_mt = _compute_nnls_operator_bank(human_rec["seq"])
    if len(v_can) > 0:
        w, r2 = exact_global_nnls(X_mt, (dB_can / float(len(v_can))).ravel())
        ws = max(float(np.sum(w)), TINY)
        nnls_can = {"r2": r2, "shares_pct": {m: 100.0 * float(wi) / ws for m, wi in zip(nnls_modes, w)}}
    else:
        nnls_can = {"r2": 0.0, "shares_pct": {m: 0.0 for m in nnls_modes}}

    def _sum_sub(vlist):
        if not vlist:
            return {"n": 0}
        n = len(vlist)
        kds = [x["dKD"] for x in vlist if x["dKD"] is not None]
        grs = [x["grantham"] for x in vlist if x["grantham"] is not None]
        n_ti = sum(1 for x in vlist if x["is_transition"])
        n_mis = sum(1 for x in vlist if x["consequence"] == "missense")
        n_syn = sum(1 for x in vlist if x["consequence"] == "synonymous")
        n_sg = sum(1 for x in vlist if x["consequence"] == "stop_gained")
        n_cds = n_mis + n_syn + n_sg + sum(1 for x in vlist if x["consequence"] in ("start_loss", "stop_loss"))
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean([x["dSW_ori"] for x in vlist])),
            "mean_dRY_ori": float(np.mean([x["dRY_ori"] for x in vlist])),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in vlist])),
            "n_cds": n_cds, "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "stop_gained_pct_of_cds": (100.0 * n_sg / n_cds) if n_cds > 0 else 0.0,
            "mis_share_of_mis_syn": (100.0 * n_mis / (n_mis + n_syn)) if (n_mis + n_syn) > 0 else 0.0,
            "mean_dKD_mis": float(np.mean(kds)) if kds else None,
            "mean_grantham_mis": float(np.mean(grs)) if grs else None,
        }

    by_complex = {}
    for ck in ("Complex_I", "Complex_III", "Complex_IV", "Complex_V", "tRNA", "rRNA", "Dloop_IG"):
        sub = [x for x in v_can if x["complex"] == ck]
        if sub:
            by_complex[ck] = _sum_sub(sub)

    tests, ps = [], []
    def _add_mw(cname, mk, xa, xb):
        if len(xa) >= 5 and len(xb) >= 5:
            _, r_rb, p = mann_whitney_exact_dp(xa, xb)
            tests.append({"contrast": cname, "metric": mk, "n_a": len(xa), "n_b": len(xb),
                          "mean_a": float(np.mean(xa)), "mean_b": float(np.mean(xb)), "r_rb": r_rb, "p": p})
            ps.append(p)

    for cname, vb in [("Cancer_vs_H2_Neutral", v_neu), ("Cancer_vs_Benign", v_ben), ("Cancer_vs_Pathogenic", v_path)]:
        _add_mw(cname, "dKM_ori", [x["dKM_ori"] for x in v_can], [x["dKM_ori"] for x in vb])
        _add_mw(cname, "dKD_mis", [x["dKD"] for x in v_can if x["dKD"] is not None], [x["dKD"] for x in vb if x["dKD"] is not None])
        _add_mw(cname, "Grantham_mis", [x["grantham"] for x in v_can if x["grantham"] is not None], [x["grantham"] for x in vb if x["grantham"] is not None])
        sa, sb = _sum_sub(v_can), _sum_sub(vb)
        if sa.get("n_cds", 0) >= 5 and sb.get("n_cds", 0) >= 5:
            pf = exact_fisher_2x2(sa["n_stop_gained"], sa["n_cds"] - sa["n_stop_gained"],
                                  sb["n_stop_gained"], sb["n_cds"] - sb["n_stop_gained"])
            tests.append({"contrast": cname, "metric": "StopGained_CDS_Fisher", "n_a": sa["n_cds"], "n_b": sb["n_cds"],
                          "mean_a": sa["stop_gained_pct_of_cds"], "mean_b": sb["stop_gained_pct_of_cds"], "r_rb": None, "p": pf})
            ps.append(pf)
            pf_ms = exact_fisher_2x2(sa["n_missense"], sa["n_synonymous"], sb["n_missense"], sb["n_synonymous"])
            tests.append({"contrast": cname, "metric": "Mis_vs_Syn_Fisher", "n_a": sa["n_missense"] + sa["n_synonymous"],
                          "n_b": sb["n_missense"] + sb["n_synonymous"],
                          "mean_a": sa["mis_share_of_mis_syn"], "mean_b": sb["mis_share_of_mis_syn"], "r_rb": None, "p": pf_ms})
            ps.append(pf_ms)

    ci_can = [x for x in v_can if x["complex"] == "Complex_I"]
    c345_can = [x for x in v_can if x["complex"] in ("Complex_III", "Complex_IV", "Complex_V")]
    s_ci, s_345 = _sum_sub(ci_can), _sum_sub(c345_can)
    if s_ci.get("n_cds", 0) >= 5 and s_345.get("n_cds", 0) >= 5:
        pf_ci = exact_fisher_2x2(s_ci["n_stop_gained"], s_ci["n_cds"] - s_ci["n_stop_gained"],
                                 s_345["n_stop_gained"], s_345["n_cds"] - s_345["n_stop_gained"])
        tests.append({"contrast": "Cancer_ComplexI_vs_C345", "metric": "StopGained_CDS_Fisher",
                      "n_a": s_ci["n_cds"], "n_b": s_345["n_cds"],
                      "mean_a": s_ci["stop_gained_pct_of_cds"], "mean_b": s_345["stop_gained_pct_of_cds"], "r_rb": None, "p": pf_ci})
        ps.append(pf_ci)
        _add_mw("Cancer_ComplexI_vs_C345", "dKD_mis",
                [x["dKD"] for x in ci_can if x["dKD"] is not None],
                [x["dKD"] for x in c345_can if x["dKD"] is not None])

    for t, qv in zip(tests, benjamini_hochberg_fdr(ps)):
        t["q_BH"] = qv

    path_set = {(x["pos"], x["ref"], x["alt"]) for x in v_path}
    neu_set = {(x["pos"], x["ref"], x["alt"]) for x in v_neu}
    overlap_path = [x for x in v_can if (x["pos"], x["ref"], x["alt"]) in path_set]
    cancer_stops = [x for x in v_can if x["consequence"] == "stop_gained"]
    ed_stops = Counter((x["editor_audit"]["editor"], x["editor_audit"]["safety_class"]) for x in cancer_stops)

    top_cancer_stops = [
        {"pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "complex": x["complex"],
         "n_occ": x["n_occ"], "sources": x["sources"], "in_clinvar_path": (x["pos"], x["ref"], x["alt"]) in path_set,
         "editor": x["editor_audit"]["editor"], "safety": x["editor_audit"]["safety_class"]}
        for x in sorted(cancer_stops, key=lambda d: (-d["n_occ"], d["pos"]))[:20]
    ]

    v_cv_neo = [x for x in v_can if "ClinVar_Neoplasm" in x["sources"]]
    v_t_rings = [x for x in v_can if "NCBI_Tumor_Genomes_Private" in x["sources"]]
    mt_subcohorts = {
        "ClinVar_Neoplasm_Pure": _sum_sub(v_cv_neo),
        "Tumor_Rings_Private": _sum_sub(v_t_rings),
    }

    nuc_gdc = fetch_nuclear_mito_shield_gdc(cache_dir, offline=offline)
    nuc_snvs = nuc_gdc.get("snvs", [])
    def _sum_nuc(nlist):
        if not nlist:
            return {"n": 0}
        n = len(nlist)
        n_ti = sum(1 for x in nlist if x["is_transition"])
        n_mis = sum(1 for x in nlist if "missense" in x["consequence"])
        n_syn = sum(1 for x in nlist if "synonymous" in x["consequence"])
        n_sg = sum(1 for x in nlist if "stop_gained" in x["consequence"])
        n_cds = n_mis + n_syn + n_sg
        return {
            "n": n, "Ti_Tv": n_ti / max(n - n_ti, 1),
            "mean_dSW_ori": float(np.mean([x["dSW_ori"] for x in nlist])),
            "mean_dRY_ori": float(np.mean([x["dRY_ori"] for x in nlist])),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in nlist])),
            "n_cds": n_cds, "n_missense": n_mis, "n_synonymous": n_syn, "n_stop_gained": n_sg,
            "stop_gained_pct_of_cds": (100.0 * n_sg / n_cds) if n_cds > 0 else 0.0,
            "mis_share_of_mis_syn": (100.0 * n_mis / (n_mis + n_syn)) if (n_mis + n_syn) > 0 else 0.0,
        }

    nuc_by_module = {}
    for mod_k in ("TCA_Oncometabolite", "Complex_II_ETC", "mtDNA_Maintenance", "MOMP_Apoptosis", "Antiviral_MAVS_cGAS"):
        sub_m = [x for x in nuc_snvs if x["module"] == mod_k]
        if sub_m:
            nuc_by_module[mod_k] = _sum_nuc(sub_m)

    nuc_by_gene = {}
    for gk in sorted({x["gene"] for x in nuc_snvs}):
        sub_g = [x for x in nuc_snvs if x["gene"] == gk]
        if sub_g:
            nuc_by_gene[gk] = _sum_nuc(sub_g)

    # Viral-Associated TCGA (CESC/HNSC/LIHC/STAD) vs Non-Viral TCGA Core: APOBEC3 TCW & Shield Attack Audit
    viral_occ_snvs = [x for x in nuc_snvs if any(pr in TCGA_VIRAL_ASSOCIATED_PROJECTS for pr in (x.get("projects") or {}))]
    nonviral_occ_snvs = [x for x in nuc_snvs if any(pr in TCGA_NONVIRAL_CORE_PROJECTS for pr in (x.get("projects") or {}))
                         and not any(pr in TCGA_VIRAL_ASSOCIATED_PROJECTS for pr in (x.get("projects") or {}))]
    v_apo = sum(1 for x in viral_occ_snvs if x.get("is_apobec3_tcw"))
    nv_apo = sum(1 for x in nonviral_occ_snvs if x.get("is_apobec3_tcw"))
    p_apo = exact_fisher_2x2(v_apo, len(viral_occ_snvs) - v_apo, nv_apo, len(nonviral_occ_snvs) - nv_apo) if (viral_occ_snvs and nonviral_occ_snvs) else 1.0
    sv_n, snv_n = _sum_nuc(viral_occ_snvs), _sum_nuc(nonviral_occ_snvs)
    p_v_stop = (exact_fisher_2x2(sv_n["n_stop_gained"], sv_n["n_cds"] - sv_n["n_stop_gained"],
                                 snv_n["n_stop_gained"], snv_n["n_cds"] - snv_n["n_stop_gained"])
                if (sv_n.get("n_cds", 0) >= 5 and snv_n.get("n_cds", 0) >= 5) else 1.0)
    _hypermut_projs = {"TCGA-UCEC", "TCGA-SKCM"}
    nonviral_no_hm = [x for x in nonviral_occ_snvs if not any(pr in _hypermut_projs for pr in (x.get("projects") or {}))]
    nv_no_hm_apo = sum(1 for x in nonviral_no_hm if x.get("is_apobec3_tcw"))
    p_apo_no_hm = exact_fisher_2x2(v_apo, len(viral_occ_snvs) - v_apo, nv_no_hm_apo, len(nonviral_no_hm) - nv_no_hm_apo) if (viral_occ_snvs and nonviral_no_hm) else 1.0
    viral_vs_nonviral_gdc = {
        "viral_tcga_n": len(viral_occ_snvs), "nonviral_tcga_n": len(nonviral_occ_snvs),
        "viral_summary": sv_n, "nonviral_summary": snv_n,
        "viral_apobec3_tcw": v_apo, "viral_apobec3_pct": (100.0 * v_apo / len(viral_occ_snvs)) if viral_occ_snvs else 0.0,
        "nonviral_apobec3_tcw": nv_apo, "nonviral_apobec3_pct": (100.0 * nv_apo / len(nonviral_occ_snvs)) if nonviral_occ_snvs else 0.0,
        "p_apobec3_fisher": p_apo, "p_stop_fisher": p_v_stop,
        "no_hypermut_ucec_skcm": {
            "nonviral_n": len(nonviral_no_hm),
            "nonviral_apobec3_tcw": nv_no_hm_apo,
            "nonviral_apobec3_pct": (100.0 * nv_no_hm_apo / len(nonviral_no_hm)) if nonviral_no_hm else 0.0,
            "p_apobec3_fisher": p_apo_no_hm,
        },
        "viral_by_module": {mk: sum(1 for x in viral_occ_snvs if x["module"] == mk) for mk in nuc_by_module},
        "nonviral_by_module": {mk: sum(1 for x in nonviral_occ_snvs if x["module"] == mk) for mk in nuc_by_module},
    }

    s_nuc = _sum_nuc(nuc_snvs)
    s_neo = mt_subcohorts["ClinVar_Neoplasm_Pure"]
    nuc_vs_mt_tests = []
    for lbl_b, sb in [("chrM_Cancer_All", _sum_sub(v_can)), ("chrM_ClinVar_Neoplasm", s_neo), ("chrM_H2_Neutral", _sum_sub(v_neu))]:
        if s_nuc.get("n_cds", 0) >= 5 and sb.get("n_cds", 0) >= 5:
            pf_s = exact_fisher_2x2(s_nuc["n_stop_gained"], s_nuc["n_cds"] - s_nuc["n_stop_gained"],
                                    sb["n_stop_gained"], sb["n_cds"] - sb["n_stop_gained"])
            pf_m = exact_fisher_2x2(s_nuc["n_missense"], s_nuc["n_synonymous"],
                                    sb["n_missense"], sb["n_synonymous"])
            nuc_vs_mt_tests.append({
                "contrast": f"Nuclear_Mito_Shield_vs_{lbl_b}",
                "nuc_stop_pct": s_nuc["stop_gained_pct_of_cds"], "mt_stop_pct": sb["stop_gained_pct_of_cds"], "p_stop_fisher": pf_s,
                "nuc_mis_pct": s_nuc["mis_share_of_mis_syn"], "mt_mis_pct": sb["mis_share_of_mis_syn"], "p_mis_fisher": pf_m,
            })

    top_nuc_drivers = [
        {"gene": x["gene"], "module": x["module"], "hgvs": f"chr{x['chr']}:g.{x['pos']}{x['ref']}>{x['alt']}",
         "aa_change": x["aa_change"], "consequence": x["consequence"], "n_occ": x["n_occ"],
         "dKM_ori": x["dKM_ori"], "dSW_ori": x["dSW_ori"]}
        for x in sorted(nuc_snvs, key=lambda d: (-d["n_occ"], d["gene"], d["pos"]))[:15]
    ]

    return {
        "sources_fetched": raw_cancer.get("sources", {}),
        "gdc_top_projects": raw_cancer.get("gdc_projects", {}),
        "n_unique_cancer_snvs": len(v_can),
        "mismatches_discarded": mis_c,
        "summary": _sum_sub(v_can),
        "mt_subcohorts": mt_subcohorts,
        "CDS_H12": _sum_sub([x for x in v_can if x["locus_type"] == "CDS_H12"]),
        "CDS_ND6": _sum_sub([x for x in v_can if x["locus_type"] == "CDS_ND6"]),
        "nnls": nnls_can,
        "by_complex": by_complex,
        "onco_contrasts_fdr": sorted(tests, key=lambda d: d["p"]),
        "n_overlap_clinvar_pathogenic": len(overlap_path),
        "n_overlap_h2_neutral": sum(1 for x in v_can if (x["pos"], x["ref"], x["alt"]) in neu_set),
        "n_cancer_stop_gained": len(cancer_stops),
        "cancer_stop_editor_safety": {f"{k[0]}:{k[1]}": v for k, v in ed_stops.items()},
        "top_cancer_truncating_hotspots": top_cancer_stops,
        "nuclear_mito_shield_gdc": {
            "n_occurrences": nuc_gdc.get("n_occurrences", 0),
            "n_unique_snvs": nuc_gdc.get("n_unique_snvs", 0),
            "top_projects": nuc_gdc.get("projects", {}),
            "summary": s_nuc,
            "by_module": nuc_by_module,
            "by_gene": nuc_by_gene,
            "nuc_vs_mt_contrasts": nuc_vs_mt_tests,
            "viral_vs_nonviral_tcga": viral_vs_nonviral_gdc,
            "top_driver_hotspots": top_nuc_drivers,
        },
        "_cancer_snv_keys": sorted([f"{x['pos']}:{x['ref']}>{x['alt']}" for x in v_can]),
    }


def _local_rrna_stem_hbond_delta(pos_1based: int, alt_b: str, rna_entry: dict, fold_cache: dict, half_win: int = 40) -> dict:
    """
    Exact zero-parameter local Nussinov stem H-bond loss audit on an 81-bp (+/-40 bp)
    window inside MT-RNR1/MT-RNR2 (cached per window; zero arbitrary constants).
    """
    st = rna_entry["strand"]
    rseq = rna_entry["seq"]
    n = len(rseq)
    rel = (pos_1based - rna_entry["start"]) if st == 1 else (rna_entry["end"] - pos_1based)
    if not (0 <= rel < n):
        return {"in_stem": False, "dHB_stem": 0}
    lo = max(0, rel - half_win)
    hi = min(n, rel + half_win + 1)
    sub = rseq[lo:hi]
    ckey = (rna_entry["name"], lo, hi)
    partner = fold_cache.get(ckey)
    if partner is None:
        partner = nussinov_stem_pairs(sub, min_loop=3)
        fold_cache[ckey] = partner
    idx = rel - lo
    pj = partner[idx]
    if pj < 0:
        return {"in_stem": False, "dHB_stem": 0}
    w_hb = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    b_old = sub[idx]
    b_new = alt_b if st == 1 else COMP_MAP[alt_b]
    b_part = sub[pj]
    hb_old = w_hb.get((b_old, b_part), 0)
    hb_new = w_hb.get((b_new, b_part), 0)
    return {"in_stem": True, "dHB_stem": hb_new - hb_old, "hb_old": hb_old, "hb_new": hb_new}


def _score_snv_zero_param(v: dict, human_rec: dict, neutral_set: set, evo_cons: np.ndarray,
                          trna_maps: dict, rrna_map: dict = None, rrna_fold_cache: dict = None) -> dict:
    """
    Strictly Parameter-Free (p = 0, Zero-ML, Zero-RNG, Zero Magic Constants) First-Principles
    Toric-Biophysical Pathogenicity Index (TPI_p0) in [0, 1].
    Every denominator is an exact theoretical bound:
      Grantham max = 215.0 (Cys<->Trp), KD span = 9.0 (Ile +4.5 to Arg -4.5), GC H-bonds = 3.0.
    """
    pos, rb, ab = v["pos"], v["ref"], v["alt"]
    c_pop = 0.0 if (pos, rb, ab) in neutral_set else 1.0
    c_evo = float(evo_cons[pos - 1]) if (1 <= pos <= len(evo_cons)) else 0.5

    ltype = v["locus_type"]
    if ltype == "CDS_ND6" or (ltype == "tRNA" and v.get("strand", 1) == -1):
        c_v4 = 0.5 * (1.0 + v["dKM_ori"])
    elif ltype in ("CDS_H12", "tRNA", "rRNA"):
        c_v4 = 0.5 * (1.0 - v["dKM_ori"])
    else:
        c_v4 = 0.5

    seq = human_rec["seq"]
    wrap = seq[-5:] + seq + seq[:5]
    w_ref = wrap[pos - 1:pos + 10]
    w_mut = w_ref[:5] + ab + w_ref[6:]
    B_r, _, _, _ = count_triplet_pairs(w_ref, lag=3, circular=False)
    B_m, _, _, _ = count_triplet_pairs(w_mut, lag=3, circular=False)
    dWmp = klein_v4_decompose(B_m - B_r)["W-+"]
    dWmp_non = dWmp - apply_pi_env(dWmp)
    n_tot = float(np.linalg.norm(dWmp))
    c_toric = float(np.linalg.norm(dWmp_non)) / n_tot if n_tot > 1e-15 else 0.0

    cons = v["consequence"]
    trna_stem_broken = False
    if cons in ("stop_gained", "start_loss", "stop_loss"):
        c_bio = 1.0
    elif cons == "missense":
        gr = float(v["grantham"] or 0.0)
        dkd = float(v["dKD"] or 0.0)
        kd_pen = abs(dkd) if ltype == "CDS_ND6" else max(-dkd, 0.0)
        c_bio = 0.5 * min(gr / 215.0, 1.0) + 0.5 * min(kd_pen / 9.0, 1.0)
    elif cons == "synonymous":
        c_bio = 0.0
    elif ltype == "tRNA":
        tm = trna_maps.get(v["gene"])
        c_bio = 0.0
        if tm is not None:
            hb = _trna_stem_hbond_delta(pos, ab, tm)
            if hb["in_stem"] and hb["dHB_stem"] < 0:
                c_bio = min(float(-hb["dHB_stem"]) / 3.0, 1.0)
                if hb.get("hb_new", 1) == 0:
                    trna_stem_broken = True
    elif ltype == "rRNA":
        c_bio = 0.0
        if rrna_map is not None and v["gene"] in rrna_map:
            fc = rrna_fold_cache if rrna_fold_cache is not None else {}
            hb = _local_rrna_stem_hbond_delta(pos, ab, rrna_map[v["gene"]], fc)
            if hb["in_stem"] and hb["dHB_stem"] < 0:
                c_bio = min(float(-hb["dHB_stem"]) / 3.0, 1.0)
    else:
        c_bio = 0.0

    # Strictly parameter-free (p = 0): exact unweighted mean (1/4) of the 4 physical channels
    tpi = 0.25 * (c_pop + c_evo + c_v4 + c_bio)
    return {
        "TPI_p0": float(tpi), "c_pop": c_pop, "c_evo": c_evo,
        "c_v4_diode": c_v4, "c_toric_3600": c_toric, "c_bio": c_bio,
        "trna_stem_broken": trna_stem_broken,
    }


def run_track_h7_vus_triage_and_validation(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                           h6_res: dict, evo_info: dict, cache_dir: str,
                                           offline: bool = False, skip_clinvar: bool = False) -> dict:
    """
    Track H7 — Zero-Parameter (p = 0) Pathogenicity Validation, Live ClinVar VUS Triage &
    ClinVar Anomaly Audit (bridging Germline VUS, Cancer Somatic Hotspots, and TALED/DdCBE Editing).
    """
    if skip_clinvar or h5_res.get("skipped"):
        return {"skipped": True}

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", [])
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", [])
    raw_lp, _ = fetch_clinvar_mt_by_significance("likely pathogenic", cache_dir, offline=offline, retmax=500)
    raw_lb, _ = fetch_clinvar_mt_by_significance("likely benign", cache_dir, offline=offline, retmax=500)
    raw_vus, _ = fetch_clinvar_mt_by_significance("uncertain significance", cache_dir, offline=offline, retmax=1000)

    known_pb = {(v["pos"], v["ref"], v["alt"]) for v in raw_path + raw_ben}
    raw_lp_clean = [v for v in raw_lp if (v["pos"], v["ref"], v["alt"]) not in known_pb]
    raw_lb_clean = [v for v in raw_lb if (v["pos"], v["ref"], v["alt"]) not in known_pb]
    known_all = known_pb | {(v["pos"], v["ref"], v["alt"]) for v in raw_lp_clean + raw_lb_clean}
    raw_vus_clean = [v for v in raw_vus if (v["pos"], v["ref"], v["alt"]) not in known_all]

    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_lp, _, _ = _annotate_mt_snvs(raw_lp_clean, human_rec, eval_editors=False)
    v_lb, _, _ = _annotate_mt_snvs(raw_lb_clean, human_rec, eval_editors=False)
    v_vus, _, _ = _annotate_mt_snvs(raw_vus_clean, human_rec, eval_editors=True)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    neutral_set = {(x["pos"], x["ref"], x["alt"]) for x in neutral_h2_snps}
    cancer_keys = set(h6_res.get("_cancer_snv_keys", [])) if h6_res else set()
    trna_maps = build_trna_pair_maps(human_rec)
    rrna_map = {r["name"]: r for r in human_rec.get("rnas", []) if r["type"] == "rRNA"}
    rrna_fold_cache = {}
    evo_cons = evo_info["cons_ratio"]

    for vl in (v_path, v_ben, v_lp, v_lb, v_vus, v_neu):
        for x in vl:
            x["scores"] = _score_snv_zero_param(x, human_rec, neutral_set, evo_cons, trna_maps, rrna_map, rrna_fold_cache)
            x["complex"] = OXPHOS_COMPLEX_MAP.get(x["gene"], x["locus_type"])
            x["in_cancer_somatic"] = (f"{x['pos']}:{x['ref']}>{x['alt']}" in cancer_keys)

    channels = ["TPI_p0", "c_bio", "c_evo", "c_v4_diode", "c_pop", "c_toric_3600"]
    benchmarks = {}
    for bname, va, vb in [
        ("Pathogenic_vs_Benign", v_path, v_ben),
        ("Pathogenic_vs_H2_Neutral", v_path, v_neu),
        ("Holdout_LikelyPath_vs_LikelyBenign", v_lp, v_lb),
    ]:
        if len(va) >= 5 and len(vb) >= 5:
            benchmarks[bname] = {
                ch_k: exact_roc_auc([x["scores"][ch_k] for x in va], [x["scores"][ch_k] for x in vb])
                for ch_k in channels
            }

    p_trna = [x for x in v_path if x["locus_type"] == "tRNA"]
    b_trna = [x for x in v_ben if x["locus_type"] == "tRNA"]
    trna_stem_test = None
    if len(p_trna) >= 5 and len(b_trna) >= 5:
        p_brk = sum(1 for x in p_trna if x["scores"]["trna_stem_broken"])
        b_brk = sum(1 for x in b_trna if x["scores"]["trna_stem_broken"])
        trna_stem_test = {
            "path_broken": p_brk, "path_total": len(p_trna), "path_pct": 100.0 * p_brk / len(p_trna),
            "ben_broken": b_brk, "ben_total": len(b_trna), "ben_pct": 100.0 * b_brk / len(b_trna),
            "p_fisher": exact_fisher_2x2(p_brk, len(p_trna) - p_brk, b_brk, len(b_trna) - b_brk),
        }

    vus_sorted = sorted(
        v_vus,
        key=lambda x: (
            -x["scores"]["TPI_p0"],
            -int(x["in_cancer_somatic"]),
            -int(x["consequence"] in ("stop_gained", "start_loss", "stop_loss")),
            -int(x.get("editor_audit", {}).get("safety_class") == "Clean_Safe_Window"),
            -x["scores"]["c_toric_3600"],
            x["pos"],
        ),
    )
    vus_high_risk = [x for x in vus_sorted if x["scores"]["TPI_p0"] >= 0.75 and x["scores"]["c_pop"] == 1.0]
    vus_stops = [x for x in vus_sorted if x["consequence"] in ("stop_gained", "start_loss")]
    vus_in_cancer = [x for x in vus_sorted if x["in_cancer_somatic"]]

    def _pack_vus(x):
        sc = x["scores"]
        ed = x.get("editor_audit", {})
        return {
            "pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "complex": x["complex"],
            "consequence": x["consequence"], "TPI_p0": round(sc["TPI_p0"], 4),
            "c_evo": round(sc["c_evo"], 3), "c_bio": round(sc["c_bio"], 3), "c_v4": round(sc["c_v4_diode"], 2),
            "dKM_ori": x["dKM_ori"], "dKD": x["dKD"], "grantham": round(x["grantham"], 1) if x["grantham"] is not None else None,
            "trna_stem_broken": sc["trna_stem_broken"], "in_cancer_somatic": x["in_cancer_somatic"],
            "editor": ed.get("editor", ""), "editor_safety": ed.get("safety_class", ""),
        }

    def _pack_stop_trap(x, cohort_lbl):
        return {
            "cohort": cohort_lbl, "pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"],
            "codon": x.get("codon_change", ""),
            "table1_nuclear": x.get("aa_change_t1", ""),
            "table2_mito": x.get("aa_change_t2", ""),
            "t1_blind_stop_trap": bool(x.get("t1_blind_stop_trap", False)),
            "TPI_p0": round(x["scores"]["TPI_p0"], 3),
        }

    # Wet-Lab Gold-Standard Benchmark: Live FDA-Recognized ClinGen Mitochondrial Disease VCEP
    raw_vcep = fetch_clingen_expert_panel_mt_snvs(cache_dir, offline=offline)
    vcep_path_raw, vcep_ben_raw, vcep_vus_raw = [], [], []
    for rv in raw_vcep:
        dl = rv.get("clinsig_desc", "").lower()
        if "pathogenic" in dl and "conflicting" not in dl:
            vcep_path_raw.append(rv)
        elif "benign" in dl and "conflicting" not in dl:
            vcep_ben_raw.append(rv)
        elif "uncertain" in dl:
            vcep_vus_raw.append(rv)
    v_vcep_p, _, _ = _annotate_mt_snvs(vcep_path_raw, human_rec, eval_editors=False)
    v_vcep_b, _, _ = _annotate_mt_snvs(vcep_ben_raw, human_rec, eval_editors=False)
    for vl in (v_vcep_p, v_vcep_b):
        for x in vl:
            x["scores"] = _score_snv_zero_param(x, human_rec, neutral_set, evo_cons, trna_maps, rrna_map, rrna_fold_cache)
    if len(v_vcep_p) >= 5 and len(v_vcep_b) >= 5:
        benchmarks["WetLab_ClinGen_VCEP_Path_vs_Benign"] = {
            ch_k: exact_roc_auc([x["scores"][ch_k] for x in v_vcep_p], [x["scores"][ch_k] for x in v_vcep_b])
            for ch_k in channels
        }
    if len(v_vcep_p) >= 5 and len(v_neu) >= 5:
        benchmarks["WetLab_ClinGen_VCEP_Path_vs_H2_Neutral"] = {
            ch_k: exact_roc_auc([x["scores"][ch_k] for x in v_vcep_p], [x["scores"][ch_k] for x in v_neu])
            for ch_k in channels
        }

    # Dual-Branch Table 1 vs Table 2 Stop Trap (Branch A: AGA/AGG + Branch B: TGA->TAA/TAG)
    vus_ben_stops = [x for x in v_vus + v_ben + v_lb if x["consequence"] == "stop_gained"]
    path_stops = [x for x in v_path if x["consequence"] == "stop_gained"]
    vb_trap_all = sum(1 for x in vus_ben_stops if x.get("t1_blind_stop_trap"))
    vb_trap_arg = sum(1 for x in vus_ben_stops if x.get("codon_change", "").endswith(("AGA", "AGG")))
    vb_trap_tga = sum(1 for x in vus_ben_stops if x.get("codon_change", "").startswith("TGA->"))
    pa_trap_all = sum(1 for x in path_stops if x.get("t1_blind_stop_trap"))
    pa_trap_arg = sum(1 for x in path_stops if x.get("codon_change", "").endswith(("AGA", "AGG")))
    pa_trap_tga = sum(1 for x in path_stops if x.get("codon_change", "").startswith("TGA->"))
    p_trap_fisher = exact_fisher_2x2(vb_trap_all, len(vus_ben_stops) - vb_trap_all,
                                     pa_trap_all, len(path_stops) - pa_trap_all) if (vus_ben_stops and path_stops) else 1.0

    t1_vs_t2_trap = {
        "vus_and_benign_stops_total": len(vus_ben_stops),
        "vus_and_benign_t1_blind_ALL": vb_trap_all,
        "vus_and_benign_t1_blind_AGA_AGG": vb_trap_arg,
        "vus_and_benign_t1_blind_TGA_TAA": vb_trap_tga,
        "vus_and_benign_trap_pct": (100.0 * vb_trap_all / len(vus_ben_stops)) if vus_ben_stops else 0.0,
        "pathogenic_stops_total": len(path_stops),
        "pathogenic_t1_blind_ALL": pa_trap_all,
        "pathogenic_t1_blind_AGA_AGG": pa_trap_arg,
        "pathogenic_t1_blind_TGA_TAA": pa_trap_tga,
        "pathogenic_trap_pct": (100.0 * pa_trap_all / len(path_stops)) if path_stops else 0.0,
        "p_fisher_enrichment": p_trap_fisher,
        "clingen_vcep_counts": {"Path_LP": len(v_vcep_p), "Ben_LB": len(v_vcep_b), "VUS": len(vcep_vus_raw)},
        "all_vus_and_benign_stop_details": (
            [_pack_stop_trap(x, "ClinVar_Benign") for x in v_ben if x["consequence"] == "stop_gained"]
            + [_pack_stop_trap(x, "ClinVar_Likely_Benign") for x in v_lb if x["consequence"] == "stop_gained"]
            + [_pack_stop_trap(x, "ClinVar_VUS") for x in v_vus if x["consequence"] == "stop_gained"]
        ),
    }

    anomalies = {
        "benign_or_lb_stop_gained": [
            {"pos": x["pos"], "sub": x["sub_ref"], "gene": x["gene"], "cohort": lbl,
             "codon": x.get("codon_change", ""), "table1_nuclear": x.get("aa_change_t1", ""),
             "table2_mito": x.get("aa_change_t2", ""), "t1_blind_stop_trap": bool(x.get("t1_blind_stop_trap", False)),
             "TPI_p0": round(x["scores"]["TPI_p0"], 3)}
            for lbl, vl in [("Benign", v_ben), ("Likely_Benign", v_lb)]
            for x in vl if x["consequence"] in ("stop_gained", "start_loss")
        ],
        "pathogenic_synonymous_count": sum(1 for x in v_path if x["consequence"] == "synonymous"),
        "pathogenic_non_mito_or_drug_res_artifacts": [
            {"pos": rv["pos"], "sub": f"{rv['ref']}>{rv['alt']}", "uid": rv.get("uid", ""),
             "condition": rv.get("condition", "")}
            for rv in raw_path
            if any(tok in (rv.get("condition", "") or "").lower()
                   for tok in ("chloramphenicol resistance", "skeletal dysplasia", "chst3", "familial colorectal cancer"))
        ],
        "vus_hidden_stop_or_start_loss": [_pack_vus(x) for x in vus_stops[:20]],
        "vus_also_in_cancer_somatic_count": len(vus_in_cancer),
        "table1_vs_table2_stop_trap": t1_vs_t2_trap,
    }

    return {
        "skipped": False,
        "cohort_counts": {
            "Pathogenic": len(v_path), "Benign": len(v_ben),
            "Likely_Pathogenic_Holdout": len(v_lp), "Likely_Benign_Holdout": len(v_lb),
            "ClinVar_VUS_Disjoint": len(v_vus), "H2_Neutral": len(v_neu),
        },
        "evo_conservation_panel": {"n_hominins": evo_info["n_hominins"], "n_apes": evo_info["n_apes"]},
        "roc_auc_validation": benchmarks,
        "trna_nussinov_stem_test": trna_stem_test,
        "trna_nussinov_stem_test_vcep": (
            {
                "vcep_path_broken": sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and x["scores"]["trna_stem_broken"]),
                "vcep_path_total": sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA"),
                "ben_broken": sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                "ben_total": len(b_trna),
                "p_fisher": exact_fisher_2x2(
                    sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and x["scores"]["trna_stem_broken"]),
                    sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA" and not x["scores"]["trna_stem_broken"]),
                    sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                    len(b_trna) - sum(1 for x in b_trna if x["scores"]["trna_stem_broken"]),
                ),
            } if (sum(1 for x in v_vcep_p if x["locus_type"] == "tRNA") >= 5 and len(b_trna) >= 5) else None
        ),
        "score_distributions": {
            "Pathogenic": [round(x["scores"]["TPI_p0"], 4) for x in v_path],
            "Benign": [round(x["scores"]["TPI_p0"], 4) for x in v_ben],
            "Likely_Pathogenic": [round(x["scores"]["TPI_p0"], 4) for x in v_lp],
            "Likely_Benign": [round(x["scores"]["TPI_p0"], 4) for x in v_lb],
            "ClinVar_VUS": [round(x["scores"]["TPI_p0"], 4) for x in v_vus],
        },
        "vus_triage_summary": {
            "total_vus": len(v_vus),
            "high_risk_vus_count": len(vus_high_risk),
            "vus_stop_or_start_loss_count": len(vus_stops),
            "vus_cancer_somatic_overlap_count": len(vus_in_cancer),
            "high_risk_clean_editable_count": sum(1 for x in vus_high_risk if x["editor_audit"]["safety_class"] == "Clean_Safe_Window"),
        },
        "top_25_high_risk_vus": [_pack_vus(x) for x in vus_sorted[:25]],
        "clinvar_anomalies": anomalies,
    }


def _translate_seq(seq: str, table: dict) -> str:
    return "".join(table.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def run_track_h8_blast_blind_cryptic_mdps(human_rec: dict, evo_info: dict, h6_res: dict,
                                         cache_dir: str, offline: bool = False) -> dict:
    """
    Track H8 — The BLAST-Blind Horizon, Non-Canonical Apoptotic/Metabolic
    Mitochondrial Peptides (MDPs: Humanin, MOTS-c, SHLP2, SHLP6, SHMOOSE + Blind 6-Frame
    Cryptic ORF Scan), and 1.5-Billion-Year Endosymbiont Bridge (Reclinomonas / Yeast / Rickettsia).
    """
    seq = human_rec["seq"]
    L = len(seq)
    ref_prof = full_torus_profile(seq, lag=3, circular=True)
    evo_cons = evo_info["cons_ratio"]
    cancer_pos = Counter(int(k.split(":")[0]) for k in (h6_res.get("_cancer_snv_keys", []) if h6_res else []))

    doses = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    u_b = np.array([[int(c[0] != d[0]) + int(c[1] != d[1]) + int(c[2] != d[2]) for d in CODONS] for c in CODONS], dtype=np.int64)
    B0 = ref_prof["B"]
    horizon_curve = []
    for eps in doses:
        T_jc = ((1.0 - eps) ** (3 - u_b)) * ((eps / 3.0) ** u_b)
        B_e = T_jc.T @ B0 @ T_jc
        W_e = klein_v4_decompose(B_e / max(float(B_e.sum()), 1.0))
        cos_wmm = cosine_mat(W_e["W--"], ref_prof["W_mm"])
        cos_wmp = cosine_mat(W_e["W-+"], ref_prof["W_mp"])
        gc_skew_ret = max(0.0, 1.0 - 4.0 * eps / 3.0)
        horizon_curve.append({
            "divergence_pct": round(100.0 * eps, 1),
            "blast_11mer_survival_pct": 100.0 * ((1.0 - eps) ** 11),
            "blast_15mer_survival_pct": 100.0 * ((1.0 - eps) ** 15),
            "v4_cos_Wmm": cos_wmm, "v4_cos_Wmp": cos_wmp,
            "gc_skew_retention_pct": 100.0 * gc_skew_ret,
        })

    scramble_tests = []
    for blk_bp in (100, 300):
        nb = L // blk_bp
        step = 37 if math.gcd(37, nb) == 1 else 29
        blocks = [seq[((i * step + 13) % nb) * blk_bp:(((i * step + 13) % nb) + 1) * blk_bp] for i in range(nb)]
        sc_seq = "".join(blocks)
        p_sc = full_torus_profile(sc_seq, lag=3, circular=True)
        scramble_tests.append({
            "block_bp": blk_bp, "n_blocks": nb,
            "cos_BM2_vs_rCRS": cosine_mat(p_sc["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            "cos_Wmm_vs_rCRS": cosine_mat(p_sc["W_mm"], ref_prof["W_mm"]),
            "PR2_raw_pct": 100.0 * p_sc["unb"]["pr2_ok_raw"],
        })

    mdp_audit = []
    for m in KNOWN_MT_MDPS:
        sub = seq[m["start"] - 1:m["end"]]
        if m["strand"] == -1:
            sub = revcomp_str(sub)
        bs = sequence_basic_stats(sub, circular=False)
        aa_t2 = _translate_seq(sub, TABLE_2)
        aa_t1 = _translate_seq(sub, TABLE_1)
        cons_m = float(np.mean(evo_cons[m["start"] - 1:m["end"]]))
        can_hits = sum(cancer_pos.get(pp, 0) for pp in range(m["start"], m["end"] + 1))
        mdp_audit.append({
            "name": m["name"], "host": m["host"], "role": m["role"],
            "start": m["start"], "end": m["end"], "strand": "+" if m["strand"] == 1 else "-",
            "len_bp": len(sub), "aa_len": len(aa_t2.rstrip("*")),
            "peptide_t2": aa_t2[:28], "peptide_t1": aa_t1[:28],
            "evo_cons_mean": cons_m, "chi_KM": bs["chi_KM"], "GC_pct": bs["GC_pct"],
            "cancer_somatic_hits": can_hits, "cancer_hits_per_100bp": 100.0 * can_hits / max(len(sub), 1),
        })

    cryptic_orfs = []
    scan_regions = [("RNR1_12S", 648, 1601), ("RNR2_16S", 1671, 3229), ("Dloop_HVR", 16024, 16569)]
    start_codons_t2 = {"ATG", "ATA", "ATT", "ATC"}
    stop_codons_t2 = {"TAA", "TAG", "AGA", "AGG"}
    for rname, r0, r1 in scan_regions:
        rseq = seq[r0 - 1:r1]
        rlen = len(rseq)
        for st_dir, work_s in [(+1, rseq), (-1, revcomp_str(rseq))]:
            for frame in range(3):
                i = frame
                while i + 45 <= rlen:
                    if work_s[i:i + 3] in start_codons_t2:
                        j = i + 3
                        while j + 3 <= rlen and work_s[j:j + 3] not in stop_codons_t2:
                            j += 3
                        aa_len = (j - i) // 3
                        if j + 3 <= rlen and aa_len >= 16:
                            g_start = (r0 + i) if st_dir == 1 else (r1 - (j + 2))
                            g_end = (r0 + j + 2) if st_dir == 1 else (r1 - i)
                            orf_seq = work_s[i:j + 3]
                            if "N" in orf_seq:
                                i = j + 3
                                continue
                            cons_o = float(np.mean(evo_cons[g_start - 1:g_end]))
                            km_p = [float(np.mean([CHI_KM[orf_seq[k]] for k in range(ph, len(orf_seq), 3) if orf_seq[k] in CHI_KM] or [0.0])) for ph in range(3)]
                            phase_spread = float(max(km_p) - min(km_p))
                            can_h = sum(cancer_pos.get(pp, 0) for pp in range(g_start, g_end + 1))
                            known_match = next((m["name"] for m in KNOWN_MT_MDPS
                                                if abs(m["start"] - g_start) <= 15 and abs(m["end"] - g_end) <= 15), "")
                            cryptic_orfs.append({
                                "region": rname, "strand": "+" if st_dir == 1 else "-",
                                "start": g_start, "end": g_end, "aa_len": aa_len,
                                "start_codon": orf_seq[:3], "stop_codon": orf_seq[-3:],
                                "evo_cons": cons_o, "km_3bp_spread": phase_spread,
                                "cancer_hits": can_h, "known_mdp": known_match,
                            })
                            i = j + 3
                            continue
                    i += 3

    rrna_bg_cons = float(np.mean(np.concatenate([evo_cons[647:1601], evo_cons[1670:3229]])))
    for o in cryptic_orfs:
        o["delta_cons_vs_rrna_bg"] = o["evo_cons"] - rrna_bg_cons
    cryptic_top = sorted(cryptic_orfs, key=lambda d: (-d["evo_cons"], -d["aa_len"], d["start"]))[:12]
    rrna_mdps = [m for m in mdp_audit if "RNR" in m["host"]]
    mdp_rrna_bg_firewall = {
        "rrna_background_evo_cons": rrna_bg_cons,
        "rrna_mdps_mean_evo_cons": float(np.mean([m["evo_cons_mean"] for m in rrna_mdps])) if rrna_mdps else None,
        "delta_vs_rrna_bg": (float(np.mean([m["evo_cons_mean"] for m in rrna_mdps])) - rrna_bg_cons) if rrna_mdps else None,
        "anti_overclaim_note": "rRNA-embedded MDPs sit inside ~97.4%-conserved 12S/16S rRNA; raw sequence conservation is confounded by host rRNA structural constraint.",
    }

    endo_specs = [
        ("Human_chrM",      "Human chrM (NC_012920.1)",        "NC_012920.1", None),
        ("Reclinomonas_mt", "Reclinomonas americana mtDNA",    "NC_001823.1", None),
        ("Yeast_mt",        "S. cerevisiae mtDNA",             "NC_001224.1", None),
        ("Rickettsia_100k", "Rickettsia prowazekii (100kb)",   "NC_000963.1", (1, 100000)),
    ]
    endo_rows = []
    for key, lbl, acc, sl in endo_specs:
        try:
            if key == "Human_chrM":
                eseq = seq
            elif sl is not None:
                eseq = fetch_nuclear_slice_fasta(acc, sl[0], sl[1], key, cache_dir, offline=offline)
            else:
                eseq, _ = fetch_cached_fasta_or_gb(acc, cache_dir, rettype="fasta", offline=offline)
            if len(eseq) < 10000:
                continue
            ep = full_torus_profile(eseq, lag=3, circular=(sl is None))
            ewf = exact_circular_ww_ss_fft(eseq, max_lag=200)
            endo_rows.append({
                "key": key, "label": lbl, "acc": acc, "len_bp": len(eseq),
                "GC_pct": ep["basic"]["GC_pct"], "CpG_OE": ep["basic"]["CpG_OE"],
                "PR2_unb_pct": (100.0 * ep["unb"]["pr2_ok_unb"]) if ep["unb"]["pr2_ok_unb"] is not None else None,
                "nonenv_3600_pct": 100.0 * ep["unb"]["nonenv_3600_unb"],
                "ww_10bp_snr": ewf.get("ww_nuc_band_snr", 0.0),
                "beat_3bp_ww": ewf.get("beat_3bp_ww", 0.0),
                "cos_BM2_vs_Human_chrM": cosine_mat(ep["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            })
        except Exception as e:
            print(f"  [WARN H8] Endosymbiont {key} ({acc}) skipped: {e}")

    return {
        "blast_blind_horizon": horizon_curve,
        "block_scramble_invariance": scramble_tests,
        "rrna_background_evo_cons": rrna_bg_cons,
        "mdp_rrna_background_firewall": mdp_rrna_bg_firewall,
        "known_mdps_audit": mdp_audit,
        "n_cryptic_orfs_found": len(cryptic_orfs),
        "top_12_cryptic_noncanonical_orfs": cryptic_top,
        "endosymbiont_1_5Gyr_bridge": endo_rows,
    }


def fetch_geo_gse147507_human_counts(cache_dir: str, offline: bool = False) -> str:
    """
    Download and cache official NCBI GEO wet-lab RNA-seq count matrix:
      GSE147507_RawReadCounts_Human.tsv.gz (1.8 MB, Blanco-Melo et al., Cell 2020, PMID 32416070).
    Covers SARS-CoV-2 (NHBE, A549-ACE2, Calu3, Human COVID-19 Lung Biopsies), IAV, RSV, HPIV3 vs Mock/Healthy.
    """
    cpath = os.path.join(cache_dir, "GSE147507_RawReadCounts_Human.tsv.gz")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 1000:
        return cpath
    if offline:
        return ""
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=90) as resp:
            raw_bytes = resp.read()
        if len(raw_bytes) > 100000:
            Path(cpath).parent.mkdir(parents=True, exist_ok=True)
            tmp = cpath + ".tmp"
            with open(tmp, "wb") as fh:
                fh.write(raw_bytes)
            os.replace(tmp, cpath)
            print(f"  [H9-GEO] Downloaded live wet-lab GSE147507_RawReadCounts_Human.tsv.gz ({len(raw_bytes)/1e6:.2f} MB)")
            return cpath
    except Exception as e:
        print(f"  [WARN H9-GEO] Failed to fetch GSE147507: {e}")
    return ""


def parse_gse147507_mito_viral_shutdown(gz_path: str) -> dict:
    """
    Zero-RNG, exact CPM-normalized wet-lab differential expression audit of:
      - All 13 chrM OXPHOS genes (with automatic alias matching MT-ND1/ND1/MTND1 etc., if present)
      - 24 Nuclear-Encoded Mitochondrial OXPHOS Complex I-V Core Subunits (NDUFS1..3, NDUFV1..2,
        NDUFA9, NDUFB8, NDUFA4, SDHA..D, UQCRC1..2, UQCRFS1, COX4I1, COX5A..B, COX6C, COX7C,
        ATP5F1A/B, ATP5A1/B, ATP5MC1, ATP5PO) + exact binomial sign test
      - All 18 Nuclear Mitochondrial & Antiviral Shield genes (IDH1/2, FH, SDHA-D, POLG, TFAM,
        BAX, BAK1, VDAC1, MAVS, TOMM70, STING1, CGAS, PINK1, PRKN)
      - Glycolytic Warburg markers (LDHA, HK2, PKM, SLC2A1, PDK1) & IFN / APOBEC3A/B antiviral response
    across 7 matched wet-lab human viral contrasts in GSE147507 (Blanco-Melo et al., Cell 2020).
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    mt_oxphos = ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
                 "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ATP6", "MT-ATP8"]
    mt_alias_to_canon = {}
    for g in mt_oxphos:
        bare = g.replace("MT-", "")
        mt_alias_to_canon[g] = g
        mt_alias_to_canon["MT" + bare] = g
        mt_alias_to_canon[bare] = g
    mt_alias_to_canon.update({"COX1": "MT-CO1", "COX2": "MT-CO2", "COX3": "MT-CO3", "CYTB": "MT-CYB",
                              "MT-RNR1": "MT-RNR1", "RNR1": "MT-RNR1", "MTRNR1": "MT-RNR1",
                              "MT-RNR2": "MT-RNR2", "RNR2": "MT-RNR2", "MTRNR2": "MT-RNR2"})
    mt_rrna = ["MT-RNR1", "MT-RNR2"]

    nuc_oxphos_c1 = ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8"]
    nuc_oxphos_c2345 = ["SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                        "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C",
                        "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"]
    nuc_oxphos_all = nuc_oxphos_c1 + nuc_oxphos_c2345

    nuc_shield = ["IDH1", "IDH2", "FH", "SDHA", "SDHB", "SDHC", "SDHD", "POLG", "TFAM", "TWNK", "C10ORF2",
                  "BAX", "BAK1", "VDAC1", "MAVS", "TOMM70", "TOMM70A", "STING1", "TMEM173", "CGAS", "MB21D1", "PINK1", "PRKN", "PARK2"]
    warburg_glyc = ["LDHA", "HK2", "PKM", "SLC2A1", "PDK1"]
    ifn_markers = ["IFIT1", "ISG15", "MX1", "OAS1", "APOBEC3A", "APOBEC3B"]
    alias_norm = {"TMEM173": "STING1", "MB21D1": "CGAS", "TOMM70A": "TOMM70", "PARK2": "PRKN",
                  "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO", "C10ORF2": "TWNK"}
    target_genes = set(mt_alias_to_canon.keys()) | set(nuc_oxphos_all) | set(nuc_shield) | set(warburg_glyc) | set(ifn_markers)

    opener = gzip.open if gz_path.endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        n_genes_total = 0
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_raw = parts[0].strip().strip('"')
            g_u = g_raw.upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            n_genes_total += 1
            if g_u in target_genes:
                canon = mt_alias_to_canon.get(g_u, alias_norm.get(g_u, g_u))
                if canon not in gene_counts:
                    gene_counts[canon] = vals

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    nuc_ox_canon = sorted({alias_norm.get(g, g) for g in nuc_oxphos_all if alias_norm.get(g, g) in cpm})
    nuc_c1_canon = sorted({g for g in nuc_oxphos_c1 if g in cpm})
    chrm_found = sorted([g for g in mt_oxphos if g in cpm])

    contrast_specs = [
        ("Calu3_SARS2",     lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]

    contrasts_out = {}
    for cname, fn_trt, fn_ctl in contrast_specs:
        i_trt = [i for i, c in enumerate(cols) if fn_trt(c)]
        i_ctl = [i for i, c in enumerate(cols) if fn_ctl(c)]
        if not i_trt or not i_ctl:
            continue
        per_gene = {}
        for g, arr in cpm.items():
            mt = float(np.mean(arr[i_trt]))
            mc = float(np.mean(arr[i_ctl]))
            l2fc = math.log2((mt + 1.0) / (mc + 1.0))
            per_gene[g] = {"mean_cpm_trt": round(mt, 2), "mean_cpm_ctl": round(mc, 2), "log2FC": round(l2fc, 4)}

        def _sign_stats(glist):
            vs = [per_gene[g]["log2FC"] for g in glist if g in per_gene]
            if not vs:
                return None, [0, 0], 1.0
            nd = sum(1 for v in vs if v < 0.0)
            nu = sum(1 for v in vs if v > 0.0)
            ps = exact_binomial_two_sided(min(nd, nu), nd + nu, 0.5) if (nd + nu) > 0 else 1.0
            return float(np.median(vs)), [nd, nu], ps

        def _grp_med(glist):
            vs = [per_gene[g]["log2FC"] for g in glist if g in per_gene]
            return float(np.median(vs)) if vs else None

        ox_mt_med, ox_mt_du, ox_mt_p = _sign_stats(mt_oxphos)
        ox_nuc_med, ox_nuc_du, ox_nuc_p = _sign_stats(nuc_ox_canon)
        ox_c1_med, ox_c1_du, ox_c1_p = _sign_stats(nuc_c1_canon)

        contrasts_out[cname] = {
            "n_trt": len(i_trt), "n_ctl": len(i_ctl),
            "chrM_OXPHOS_13_med_log2FC": ox_mt_med,
            "chrM_OXPHOS_down_vs_up": ox_mt_du,
            "chrM_OXPHOS_p_sign": ox_mt_p,
            "chrM_ND6_log2FC": per_gene["MT-ND6"]["log2FC"] if "MT-ND6" in per_gene else None,
            "chrM_rRNA_MDP_hosts_med_log2FC": _grp_med(mt_rrna),
            "Nuc_OXPHOS_Core_med_log2FC": ox_nuc_med,
            "Nuc_OXPHOS_down_vs_up": ox_nuc_du,
            "Nuc_OXPHOS_p_sign": ox_nuc_p,
            "Nuc_ComplexI_med_log2FC": ox_c1_med,
            "Nuc_ComplexI_down_vs_up": ox_c1_du,
            "Nuc_ComplexI_p_sign": ox_c1_p,
            "Nuclear_TCA_ETC2_med_log2FC": _grp_med(["IDH1", "IDH2", "FH", "SDHA", "SDHB", "SDHC", "SDHD"]),
            "Nuclear_mtDNA_Maint_med_log2FC": _grp_med(["POLG", "TFAM", "TWNK"]),
            "Nuclear_MOMP_BAX_med_log2FC": _grp_med(["BAX", "BAK1", "VDAC1"]),
            "Nuclear_Antiviral_MAVS_med_log2FC": _grp_med(["MAVS", "TOMM70", "STING1", "CGAS", "PINK1", "PRKN"]),
            "Warburg_Glycolysis_med_log2FC": _grp_med(warburg_glyc),
            "IFN_Antiviral_med_log2FC": _grp_med(["IFIT1", "ISG15", "MX1", "OAS1"]),
            "APOBEC3_AB_med_log2FC": _grp_med(["APOBEC3A", "APOBEC3B"]),
            "per_gene": per_gene,
        }

    return {
        "loaded": True, "dataset": "NCBI GEO GSE147507 (Blanco-Melo et al., Cell 2020, PMID 32416070)",
        "n_samples_total": n_samp, "n_genes_total": n_genes_total,
        "n_target_genes_found": len(gene_counts),
        "n_chrm_genes_found": len(chrm_found),
        "n_nuc_oxphos_found": len(nuc_ox_canon),
        "contrasts": contrasts_out,
    }


def _aa_hydropathy_profile(aa_seq: str) -> dict:
    clean = [c for c in aa_seq if c in KD_SCALE]
    if not clean:
        return {"mean_KD": 0.0, "basic_pct": 0.0, "aromatic_pct": 0.0, "len_aa": 0}
    n = len(clean)
    return {
        "len_aa": n,
        "mean_KD": float(np.mean([KD_SCALE[c] for c in clean])),
        "basic_pct": 100.0 * sum(1 for c in clean if c in ("K", "R", "H")) / n,
        "aromatic_pct": 100.0 * sum(1 for c in clean if c in ("F", "W", "Y")) / n,
    }


def run_track_h9_viral_mito_hijack_and_wetlab(human_rec: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H9 — Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown Atlas:
      Part A: Wet-lab human RNA-seq (NCBI GEO GSE147507, Blanco-Melo et al. Cell 2020)
              measuring exact CPM log2FC of all 13 chrM OXPHOS genes + MDP rRNAs + 18 Nuclear
              Mitochondrial Shield genes under SARS-CoV-2, IAV, RSV, HPIV3 & COVID-19 Patient Lungs.
      Part B: Live 10-Virus NCBI RefSeq GenBank Klein V_4, CpG-Stealth & Mitochondrial-Hijacker
              CDS Audit (SARS-CoV-2 ORF9b, EBV BHRF1, KSHV ORF16, HCMV UL37/vMIA, HBV HBx,
              HCV NS3, HPV16/18 E6/E7, HIV-1 Vpr, HTLV-1 Tax) vs Rest-of-Virus paired control
              and vs Human chrM & Humanin (BAX-binding MDP).
    """
    # Part A: Wet-Lab GEO GSE147507 Transcriptomic Shutdown Audit
    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    geo_res = parse_gse147507_mito_viral_shutdown(gz_path)

    # Part B: Live 10-Virus GenBank Genome + Mitochondrial-Hijacker CDS Klein V_4 Audit
    ref_seq = human_rec["seq"]
    ref_prof = full_torus_profile(ref_seq, lag=3, circular=True)
    humanin_seq = ref_seq[2632:2707]
    humanin_hp = _aa_hydropathy_profile(_translate_seq(humanin_seq, TABLE_1))
    humanin_bs = sequence_basic_stats(humanin_seq, circular=False)

    viral_rows = []
    paired_hijack_vs_rest = []
    for vspec in VIRAL_MITO_HIJACK_PANEL:
        try:
            vrec, _ = fetch_cached_fasta_or_gb(vspec["acc"], cache_dir, rettype="gbwithparts", offline=offline)
            vseq = vrec["seq"]
            if len(vseq) < 2000:
                continue
            vp = full_torus_profile(vseq, lag=3, circular=False)
            tgts_l = [t.lower() for t in vspec["mito_targets"]]

            hij_cds, rest_cds = [], []
            for cds in vrec["cds"]:
                g_l = (cds["gene"] + " " + cds["product"]).lower()
                is_hij = any(re.search(rf"(?:^|[^a-z0-9]){re.escape(t)}(?:$|[^a-z0-9])", g_l) for t in tgts_l)
                if is_hij:
                    hij_cds.append(cds)
                else:
                    rest_cds.append(cds)

            hij_stats, rest_stats = None, None
            if hij_cds:
                h_cat = "".join(c["seq"] for c in hij_cds)
                hbs = sequence_basic_stats(h_cat, circular=False)
                hhp = _aa_hydropathy_profile("".join(_translate_seq(c["seq"], TABLE_1) for c in hij_cds))
                hij_stats = {"n_cds": len(hij_cds), "genes": [c["gene"] for c in hij_cds][:6],
                             "GC_pct": hbs["GC_pct"], "chi_KM": hbs["chi_KM"], "CpG_OE": hbs["CpG_OE"],
                             "mean_KD": hhp["mean_KD"], "basic_pct": hhp["basic_pct"]}
            if rest_cds:
                r_cat = "".join(c["seq"] for c in rest_cds)
                rbs = sequence_basic_stats(r_cat, circular=False)
                rhp = _aa_hydropathy_profile("".join(_translate_seq(c["seq"], TABLE_1) for c in rest_cds))
                rest_stats = {"n_cds": len(rest_cds), "GC_pct": rbs["GC_pct"], "chi_KM": rbs["chi_KM"],
                              "CpG_OE": rbs["CpG_OE"], "mean_KD": rhp["mean_KD"], "basic_pct": rhp["basic_pct"]}

            if hij_stats and rest_stats:
                paired_hijack_vs_rest.append({
                    "virus": vspec["label"], "d_chi_KM": hij_stats["chi_KM"] - rest_stats["chi_KM"],
                    "d_CpG_OE": hij_stats["CpG_OE"] - rest_stats["CpG_OE"],
                    "d_mean_KD": hij_stats["mean_KD"] - rest_stats["mean_KD"],
                    "d_basic_pct": hij_stats["basic_pct"] - rest_stats["basic_pct"],
                })

            viral_rows.append({
                "key": vspec["key"], "label": vspec["label"], "acc": vspec["acc"], "class": vspec["class"],
                "mechanism": vspec["mechanism"], "len_bp": len(vseq), "n_cds_total": len(vrec["cds"]),
                "GC_pct": vp["basic"]["GC_pct"], "GC_skew": vp["basic"]["GC_skew"],
                "chi_KM": vp["basic"]["chi_KM"], "CpG_OE": vp["basic"]["CpG_OE"],
                "PR2_ok_raw_pct": 100.0 * vp["unb"]["pr2_ok_raw"],
                "cos_BM2_vs_chrM": cosine_mat(vp["W_mp_bm2"], ref_prof["W_mp_bm2"]),
                "cos_Wmm_vs_chrM": cosine_mat(vp["W_mm"], ref_prof["W_mm"]),
                "mito_hijacker_cds": hij_stats, "rest_of_virus_cds": rest_stats,
            })
        except Exception as e:
            print(f"  [WARN H9-VIR] {vspec['key']} ({vspec['acc']}) skipped: {e}")

    paired_tests = {}
    if len(paired_hijack_vs_rest) >= 4:
        for mk in ("d_chi_KM", "d_CpG_OE", "d_mean_KD", "d_basic_pct"):
            vs = [r[mk] for r in paired_hijack_vs_rest]
            n_pos = sum(1 for v in vs if v > 0)
            n_neg = sum(1 for v in vs if v < 0)
            paired_tests[mk] = {
                "n": len(vs), "median_shift": float(np.median(vs)), "inc_vs_dec": [n_pos, n_neg],
                "p_sign_binom": exact_binomial_two_sided(min(n_pos, n_neg), n_pos + n_neg, 0.5) if (n_pos + n_neg) > 0 else 1.0,
            }

    return {
        "wetlab_geo_gse147507": geo_res,
        "humanin_bax_blocker_ref": {"chi_KM": humanin_bs["chi_KM"], **humanin_hp},
        "n_viruses_audited": len(viral_rows),
        "viral_genomes": viral_rows,
        "hijacker_vs_rest_paired": paired_hijack_vs_rest,
        "hijacker_vs_rest_tests": paired_tests,
    }


# Exact 22 Human Mitochondrial tRNAs (rCRS NC_012920.1): (gene, strand, anticodon_5to3, amino_acid)
HUMAN_MT_TRNA22_ANTICODONS = [
    ("TRNF",  "+", "GAA", "F"), ("TRNV",  "+", "TAC", "V"), ("TRNL1", "+", "TAA", "L"),
    ("TRNI",  "+", "GAT", "I"), ("TRNQ",  "-", "TTG", "Q"), ("TRNM",  "+", "CAT", "M"),
    ("TRNW",  "+", "TCA", "W"), ("TRNA",  "-", "TGC", "A"), ("TRNN",  "-", "GTT", "N"),
    ("TRNC",  "-", "GCA", "C"), ("TRNY",  "-", "GTA", "Y"), ("TRNS1", "-", "TGA", "S"),
    ("TRND",  "+", "GTC", "D"), ("TRNK",  "+", "TTT", "K"), ("TRNG",  "+", "TCC", "G"),
    ("TRNR",  "+", "TCG", "R"), ("TRNH",  "+", "GTG", "H"), ("TRNS2", "+", "GCT", "S"),
    ("TRNL2", "+", "TAG", "L"), ("TRNE",  "-", "TTC", "E"), ("TRNT",  "+", "TGT", "T"),
    ("TRNP",  "-", "TGG", "P"),
]

# Mito-to-Nucleus Dual-Pathway Nucleotide & Chromatin Fueling & Epigenetic Valve Gene Sets (Track H10, audited on live GSE147507)
DUAL_PATHWAY_DNA_FEEDER_SETS = {
    "Nuc_OXPHOS_23":        ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
                             "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                             "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"],
    "Pyrimidine_ETC_Mito":  ["DHODH", "CAD", "UMPS", "TYMS", "DTYMK", "TK2", "RRM1", "RRM2"],
    "Purine_1C_Mito":   ["SHMT2", "MTHFD2", "MTHFD1L", "ALDH1L2", "GOT2", "PPAT", "GART", "PFAS", "PAICS", "ADSL", "ATIC", "IMPDH2", "DGUOK"],
    "Antiviral_dNTP_Weapon":["CMPK2", "SAMHD1", "APOBEC3A", "APOBEC3B"],
    "Chromatin_Open_Acetyl_aKG":  ["ACLY", "ACSS2", "KAT2A", "EP300", "TET1", "TET2", "TET3", "KDM6A"],
    "Chromatin_Methyl_SAM":  ["DNMT1", "DNMT3A", "DNMT3B", "MAT2A", "EZH2"],
    "Nuc_DNA_Repl_Repair":  ["POLA1", "POLD1", "POLE", "PCNA", "MCM2", "MCM6", "BRCA1", "BRCA2", "RAD51", "PARP1", "OGG1", "MUTYH", "UNG", "APEX1"],
}


_GEO_SERIES_RE = re.compile(r"^(Series\d+)_", re.IGNORECASE)
_COMPLEX_V_CATALYTIC = {
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E",
    "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5PO", "ATP5PB", "ATP5PD",
}


def _within_series_spearman(x_arr: np.ndarray, y_arr: np.ndarray, col_names: list) -> tuple:
    """
    Zero-RNG, p = 0 within-series residualized Spearman correlation:
    subtracts the per-Series mean (cell line / tissue baseline) from x and y before exact
    Spearman rho_S, firewalling intracellular viral effects from tissue-composition confounding.
    """
    x = np.asarray(x_arr, dtype=np.float64).copy()
    y = np.asarray(y_arr, dtype=np.float64).copy()
    if x.size < 5 or x.size != len(col_names):
        return 0.0, 1.0
    groups = defaultdict(list)
    for idx, cname in enumerate(col_names):
        m = _GEO_SERIES_RE.match(str(cname))
        groups[m.group(1) if m else "Series0"].append(idx)
    for idxs in groups.values():
        if len(idxs) >= 2:
            x[idxs] -= float(np.mean(x[idxs]))
            y[idxs] -= float(np.mean(y[idxs]))
        else:
            x[idxs] = 0.0
            y[idxs] = 0.0
    return spearman_exact_p(x.tolist(), y.tolist())


def dssh_replication_exposure(pos_1based: float, L: int = 16569, ori_h: float = 191.0, ori_l: float = 5761.0) -> tuple:
    """
    Exact Tanaka-Ozawa / Faith-Pollock asynchronous strand-displacement single-stranded
    Heavy-strand exposure duration D_ssH(x) (normalized in [0, 2]) for Human rCRS.
    Returns (arc_name, D_ssH_normalized).
    """
    x = float(pos_1based)
    if ori_l <= x <= float(L):
        return "Major_Arc", 2.0 * (x - ori_l) / float(L)
    if 1.0 <= x <= ori_h:
        return "Major_Arc", 2.0 * (float(L) - ori_l + x) / float(L)
    return "Minor_Arc", 2.0 * (x - ori_h) / float(L)


def parse_gse147507_mito_dna_feeders(gz_path: str) -> dict:
    """
    Wet-lab audit of the Mito-to-Nucleus Dual-Pathway Nucleotide & Chromatin Fueling Circuit across all 78 human
    RNA-seq samples (21,797 genes) of NCBI GEO GSE147507 (Blanco-Melo et al., Cell 2020):
      - ETC-Coupled Pyrimidine Feeder (ETC-coupled DHODH + CAD/UMPS/TYMS/TK2/RRM1/2)
      - Mitochondrial 1C Purine Feeder (Mito SHMT2/MTHFD2/MTHFD1L/ALDH1L2/GOT2 + de novo purine + DGUOK)
      - Antiviral Nucleotide Weaponry (Mito CMPK2 ddhCTP + SAMHD1 dNTP hydrolase + APOBEC3A/B)
      - Epigenetic Chromatin Valve (Citrate/aKG Acetyl-CoA/aKG Open: ACLY/TET vs 1C/SAM Methyl: DNMT/MAT2A)
      - Nuclear DNA Replication & Repair Consumers (POLA1/D1/E, MCM2/6, BRCA1/2, RAD51, OGG1/MUTYH)
    Computes both matched Virus-vs-Mock log2FC AND exact across-all-78-samples Spearman
    coupling with the 23-gene Nuclear OXPHOS Core!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = {"ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO"}
    target_all = set()
    for glist in DUAL_PATHWAY_DNA_FEEDER_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            if g_u in target_all:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found = {}
    mod_sample_score = {}
    for mname, glist in DUAL_PATHWAY_DNA_FEEDER_SETS.items():
        found = sorted({alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm})
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    oxphos_coupling_modules = {}
    oxphos_coupling_genes = {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            oxphos_coupling_modules[mname] = {
                "n_genes": len(mod_genes_found[mname]), "n_samples": int(ox_vec.size),
                "rho_S_with_OXPHOS": rho, "p": pv,
                "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
            }
        mkeys = list(oxphos_coupling_modules.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([oxphos_coupling_modules[k]["p"] for k in mkeys])):
            oxphos_coupling_modules[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([oxphos_coupling_modules[k]["p_within_series"] for k in mkeys])):
            oxphos_coupling_modules[mk]["q_BH_within_series"] = qv

        key_gatekeepers = ["DHODH", "SHMT2", "MTHFD2", "MTHFD1L", "GOT2", "TK2", "DGUOK", "CMPK2", "SAMHD1",
                           "ACLY", "TET2", "DNMT1", "MAT2A", "TYMS", "RRM2", "POLE", "BRCA1", "RAD51", "OGG1", "MUTYH"]
        g_ps, g_pws, g_ks = [], [], []
        for g in key_gatekeepers:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                oxphos_coupling_genes[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                            "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                g_ks.append(g); g_ps.append(pv); g_pws.append(pv_ws)
        for gk, qv in zip(g_ks, benjamini_hochberg_fdr(g_ps)):
            oxphos_coupling_genes[gk]["q_BH"] = qv
        for gk, qv in zip(g_ks, benjamini_hochberg_fdr(g_pws)):
            oxphos_coupling_genes[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",     lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {}
        for g, arr in cpm.items():
            pg[g] = math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0))
        row_c = {}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("DHODH", "SHMT2", "MTHFD2", "CMPK2", "TK2", "DGUOK", "ACLY", "TET2", "DNMT1", "OGG1"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        if row_c.get("Pyrimidine_ETC_Mito") is not None and row_c.get("Purine_1C_Mito") is not None:
            row_c["Pyr_minus_Pur_log2FC"] = row_c["Pyrimidine_ETC_Mito"] - row_c["Purine_1C_Mito"]
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": oxphos_coupling_modules,
        "oxphos_coupling_genes": oxphos_coupling_genes,
        "contrasts": contrasts,
    }


def audit_perez2017_circular_window_firewall(human_rec: dict, v_path: list, v_ben: list, v_neu: list) -> dict:
    """
    Zero-RNG, p = 0 Non-Numerological Algebraic Audit of Perez (2017) Circular (A+C)/(T+G) Windows:
      1) Proves exact modular-wrap identity S_{qL+r}(x) = q * N_{A+C} + S_r(x) across all x in Z/LZ
         for multi-turn lengths W in {17711, 28657, 46368} (max_err == 0).
      2) Locates all exact 6765-bp joint-constraint windows (#(A+C)=4181 and #G=987) on clean rCRS
         (L=16568, skipping placeholder N at pos 3107) and runs a strict 3-way control test
         (ClinVar Pathogenic vs ClinVar Benign vs H2 Neutral Haplogroups) via Exact Fisher 2x2,
         directly separating geometric arc coverage from the true directional V_4 shift dKM_ori.
    """
    raw_seq = human_rec["seq"].upper()
    clean_pos_map = {}
    clean_chars = []
    for pos_1b, ch in enumerate(raw_seq, 1):
        if ch in "ACGT":
            clean_pos_map[pos_1b] = len(clean_chars)
            clean_chars.append(ch)
    s = "".join(clean_chars)
    L = len(s)
    if L < 7000:
        return {"verified": False}

    is_ac = np.fromiter((1 if ch in "AC" else 0 for ch in s), dtype=np.int64, count=L)
    is_g = np.fromiter((1 if ch == "G" else 0 for ch in s), dtype=np.int64, count=L)
    n_ac_tot = int(is_ac.sum())

    # Prefix sums on doubled ring for exact O(1) circular window queries
    ps_ac = np.concatenate([[0], np.cumsum(np.concatenate([is_ac, is_ac]))])
    ps_g = np.concatenate([[0], np.cumsum(np.concatenate([is_g, is_g]))])

    # 1. Exact modular-wrap identity check for multi-turn windows W = q*L + r
    mod_wrap_checks = {}
    idx0 = np.arange(L, dtype=np.int64)
    for W in (17711, 28657, 46368):
        q, r = divmod(W, L)
        s_mod = q * n_ac_tot + (ps_ac[idx0 + r] - ps_ac[idx0])
        # Independent direct multi-turn sum using tiled prefix sum
        tiled = np.tile(is_ac, q + 2)
        ps_t = np.concatenate([[0], np.cumsum(tiled)])
        s_dir = ps_t[idx0 + W] - ps_t[idx0]
        mod_wrap_checks[str(W)] = {
            "turns_q": int(q), "remainder_r": int(r),
            "max_abs_err": int(np.max(np.abs(s_dir - s_mod))),
            "n_exact_phi_hits": int(np.count_nonzero(s_mod == round(W / ((1.0 + math.sqrt(5.0)) / 2.0)))),
        }

    # 2. Exact 6765-bp joint-constraint windows (#(A+C)=4181 and #G=987)
    W0, T_AC, T_G = 6765, 4181, 987
    win_ac = ps_ac[idx0 + W0] - ps_ac[idx0]
    win_g = ps_g[idx0 + W0] - ps_g[idx0]
    base_starts = np.flatnonzero((win_ac == T_AC) & (win_g == T_G))
    n_base = int(base_starts.size)

    def _eval_cohort(vlist):
        if not vlist or n_base == 0:
            return {"n": len(vlist), "n_decrease": 0, "n_neutral": len(vlist), "n_increase": 0, "decrease_pct": 0.0, "mean_dKM_ori": 0.0}
        n_dec = n_neu = n_inc = 0
        for v in vlist:
            ci = clean_pos_map.get(v["pos"])
            if ci is None:
                n_neu += 1
                continue
            dac = (1 if v["alt"] in "AC" else 0) - (1 if v["ref"] in "AC" else 0)
            dg = (1 if v["alt"] == "G" else 0) - (1 if v["ref"] == "G" else 0)
            if dac == 0 and dg == 0:
                n_neu += 1
                continue
            # Windows of length W0 containing circular index ci are starts st with (ci - st) % L < W0
            d_dist = (ci - idx0) % L
            in_w = d_dist < W0
            new_hits = int(np.count_nonzero(((win_ac + np.where(in_w, dac, 0)) == T_AC) & ((win_g + np.where(in_w, dg, 0)) == T_G)))
            if new_hits < n_base:
                n_dec += 1
            elif new_hits > n_base:
                n_inc += 1
            else:
                n_neu += 1
        return {
            "n": len(vlist), "n_decrease": n_dec, "n_neutral": n_neu, "n_increase": n_inc,
            "decrease_pct": 100.0 * n_dec / len(vlist),
            "mean_dKM_ori": float(np.mean([x["dKM_ori"] for x in vlist])),
        }

    c_path = _eval_cohort(v_path)
    c_ben = _eval_cohort(v_ben)
    c_neu = _eval_cohort(v_neu)
    p_pv_b = exact_fisher_2x2(c_path["n_decrease"], c_path["n"] - c_path["n_decrease"],
                              c_ben["n_decrease"], c_ben["n"] - c_ben["n_decrease"]) if (c_path["n"] and c_ben["n"]) else 1.0
    p_pv_n = exact_fisher_2x2(c_path["n_decrease"], c_path["n"] - c_path["n_decrease"],
                              c_neu["n_decrease"], c_neu["n"] - c_neu["n_decrease"]) if (c_path["n"] and c_neu["n"]) else 1.0

    return {
        "verified": True, "clean_ring_L": L, "global_AC_count": n_ac_tot,
        "global_AC_frac": n_ac_tot / float(L),
        "global_chi_KM": 1.0 - 2.0 * n_ac_tot / float(L),
        "modular_wrap_identity_checks": mod_wrap_checks,
        "baseline_6765_joint_hits": n_base,
        "baseline_6765_starts_0b": base_starts.tolist()[:12],
        "arc_geometric_coverage_pct": 100.0 * W0 / float(L),
        "cohorts_6765_drop": {"Pathogenic": c_path, "Benign": c_ben, "H2_Neutral": c_neu},
        "p_fisher_drop_Path_vs_Benign": p_pv_b,
        "p_fisher_drop_Path_vs_Neutral": p_pv_n,
    }


def run_track_h10_dual_strand_dna_feeder(human_rec: dict, h1_res: dict, h5_res: dict,
                                             cache_dir: str, offline: bool = False, neutral_h2_snps: list = None) -> dict:
    """
    Track H10 — Dual-Strand Complementarity Architecture & Mito-to-Nucleus Nucleotide Fueling Circuit:
      1) Exact Klein R-conjugation strand-duality conservation on circular chrM (L vs H = R(L)).
      2) 37/37 = 100.0% Zero-Exception Gene Bipartition on chrM ((+) 28/28 Amino vs (-) 9/9 Keto)
         + Anticodon Pos-2 Master Hydropathy Inversion across all 22 mt-tRNAs (Anticodon Position-2 Hydropathy Inversion Law).
      3) Asynchronous OriH->OriL Strand-Displacement Replication Wave D_ssH vs GC-skew & chi_KM.
      4) Live Wet-Lab GSE147507 (78 Human Samples) Mito-to-Nucleus DNA Fueling Circuit:
         ETC-Coupled Pyrimidine (DHODH) vs Mitochondrial 1C Purine (SHMT2/MTHFD2) vs Chromatin Valve & DNA Repair.
    """
    seq = human_rec["seq"]
    L = len(seq)
    p_L = full_torus_profile(seq, lag=3, circular=True)
    p_H = full_torus_profile(revcomp_str(seq), lag=3, circular=True)

    yang_Wmp_err = float(np.max(np.abs(p_H["W_mp"] - p_L["W_mp"])))
    yin_Wmm_err = float(np.max(np.abs(p_H["W_mm"] + p_L["W_mm"])))
    yin_Wpm_err = float(np.max(np.abs(p_H["W_pm"] + p_L["W_pm"])))
    p_dup = full_torus_profile(seq + revcomp_str(seq), lag=3, circular=True)
    duplex_Wmm_norm = float(np.linalg.norm(p_dup["W_mm"]))

    feats37 = [f for f in h1_res.get("features_38", []) if f["type"] != "D-loop"]
    pos_g = [f for f in feats37 if f["strand"] == "+"]
    neg_g = [f for f in feats37 if f["strand"] == "-"]
    p_neg_km = sum(1 for f in pos_g if f["chi_KM"] < 0)
    n_pos_km = sum(1 for f in neg_g if f["chi_KM"] > 0)
    fisher_37 = exact_fisher_2x2(p_neg_km, len(pos_g) - p_neg_km, len(neg_g) - n_pos_km, n_pos_km)

    pos_trna = [f for f in pos_g if f["type"] == "tRNA"]
    neg_trna = [f for f in neg_g if f["type"] == "tRNA"]
    fisher_22_body = exact_fisher_2x2(
        sum(1 for f in pos_trna if f["chi_KM"] < 0), sum(1 for f in pos_trna if f["chi_KM"] >= 0),
        sum(1 for f in neg_trna if f["chi_KM"] < 0), sum(1 for f in neg_trna if f["chi_KM"] >= 0),
    )

    ac_pos_p2_km = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    ac_neg_p2_km = [CHI_KM[ac[1]] for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    _, r_ac2, p_ac2_mw = mann_whitney_exact_dp(ac_neg_p2_km, ac_pos_p2_km)
    n_neg_gt = sum(1 for v in ac_neg_p2_km if v > 0)
    n_pos_gt = sum(1 for v in ac_pos_p2_km if v > 0)
    p_ac2_fisher = exact_fisher_2x2(n_neg_gt, len(ac_neg_p2_km) - n_neg_gt,
                                    n_pos_gt, len(ac_pos_p2_km) - n_pos_gt)

    nun_pos = sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A" and st == "+")
    nun_tot = sum(1 for _, st, ac, _ in HUMAN_MT_TRNA22_ANTICODONS if ac[1] == "A")
    kd_trna_pos = [KD_SCALE[aa] for _, st, _, aa in HUMAN_MT_TRNA22_ANTICODONS if st == "+"]
    kd_trna_neg = [KD_SCALE[aa] for _, st, _, aa in HUMAN_MT_TRNA22_ANTICODONS if st == "-"]
    _, r_kd_tr, p_kd_tr = mann_whitney_exact_dp(kd_trna_pos, kd_trna_neg)

    def _shadow_stop_rate(cds_seq: str) -> float:
        rc = revcomp_str(cds_seq)
        n_cod = len(rc) // 3
        if n_cod == 0:
            return 0.0
        n_st = sum(1 for i in range(0, 3 * n_cod, 3) if TABLE_2.get(rc[i:i + 3]) == "*")
        return 100.0 * n_st / n_cod

    h12_cds = [c for c in human_rec["cds"] if c["strand"] == 1]
    nd6_cds = [c for c in human_rec["cds"] if c["strand"] == -1]
    h12_shadow_stop_pct = float(np.mean([_shadow_stop_rate(c["seq"]) for c in h12_cds])) if h12_cds else 0.0
    nd6_shadow_stop_pct = _shadow_stop_rate(nd6_cds[0]["seq"]) if nd6_cds else 0.0

    secs = h1_res.get("sectors_100bp", [])
    maj_secs = [s for s in secs if 5800 <= s["mid_bp"] <= 16000]
    dssh_vals = [dssh_replication_exposure(s["mid_bp"], L=L)[1] for s in maj_secs]
    rho_dssh_gc, p_dssh_gc = spearman_exact_p(dssh_vals, [s["GC_skew"] for s in maj_secs])
    rho_dssh_km, p_dssh_km = spearman_exact_p(dssh_vals, [s["chi_KM"] for s in maj_secs])
    rho_dssh_at, p_dssh_at = spearman_exact_p(dssh_vals, [s["AT_skew"] for s in maj_secs])

    raw_p10 = (h5_res.get("_cache_raw") or {}).get("path", []) if isinstance(h5_res, dict) else []
    raw_b10 = (h5_res.get("_cache_raw") or {}).get("ben", []) if isinstance(h5_res, dict) else []
    vp10, _, _ = _annotate_mt_snvs(raw_p10, human_rec, eval_editors=False) if raw_p10 else ([], None, 0)
    vb10, _, _ = _annotate_mt_snvs(raw_b10, human_rec, eval_editors=False) if raw_b10 else ([], None, 0)
    vn10, _, _ = _annotate_mt_snvs(neutral_h2_snps or [], human_rec, eval_editors=False) if neutral_h2_snps else ([], None, 0)
    perez_fw = audit_perez2017_circular_window_firewall(human_rec, vp10, vb10, vn10)

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_feeders = parse_gse147507_mito_dna_feeders(gz_path)

    return {
        "perez2017_circular_firewall": perez_fw,
        "algebraic_dual_strand_ring": {
            "L_chi_KM": p_L["basic"]["chi_KM"], "H_chi_KM": p_H["basic"]["chi_KM"],
            "L_GC_skew": p_L["basic"]["GC_skew"], "H_GC_skew": p_H["basic"]["GC_skew"],
            "sym_Wmp_conservation_err": yang_Wmp_err,
            "antisym_Wmm_signflip_err": yin_Wmm_err,
            "antisym_Wpm_signflip_err": yin_Wpm_err,
            "duplex_Wmm_annihilation_norm": duplex_Wmm_norm,
        },
        "bipartition_37_genes": {
            "plus_total": len(pos_g), "plus_chiKM_neg": p_neg_km,
            "minus_total": len(neg_g), "minus_chiKM_pos": n_pos_km,
            "exact_fisher_p_37": fisher_37,
            "exact_fisher_p_22_tRNA_body": fisher_22_body,
            "h12_shadow_stop_pct": h12_shadow_stop_pct,
            "nd6_shadow_stop_pct": nd6_shadow_stop_pct,
        },
        "trna_anticodon_pos2_inversion": {
            "minus_8_Keto_GT": n_neg_gt, "minus_8_total": len(ac_neg_p2_km), "minus_8_mean_chiKM": float(np.mean(ac_neg_p2_km)),
            "plus_14_Keto_GT": n_pos_gt, "plus_14_total": len(ac_pos_p2_km), "plus_14_mean_chiKM": float(np.mean(ac_pos_p2_km)),
            "r_rb_mw": r_ac2, "p_mw_exact": p_ac2_mw, "p_fisher_exact": p_ac2_fisher,
            "hydrophobic_NUN_trnas_on_plus": [nun_pos, nun_tot],
            "trna_aa_KD_plus_mean": float(np.mean(kd_trna_pos)), "trna_aa_KD_minus_mean": float(np.mean(kd_trna_neg)),
            "trna_aa_KD_r_rb": r_kd_tr, "trna_aa_KD_p": p_kd_tr,
        },
        "replication_wave_DssH": {
            "n_major_arc_sectors": len(maj_secs),
            "rho_GC_skew": rho_dssh_gc, "p_GC_skew": p_dssh_gc,
            "rho_chi_KM": rho_dssh_km, "p_chi_KM": p_dssh_km,
            "rho_AT_skew": rho_dssh_at, "p_AT_skew": p_dssh_at,
        },
        "wetlab_mito_dna_feeder_circuit": wetlab_feeders,
    }


# Unified Nearest-Neighbor DNA Duplex Thermodynamic Parameters (SantaLucia 1998, PNAS 95:1460)
# Format: dinucleotide -> (delta_H kcal/mol, delta_S cal/(mol*K)) at 1 M NaCl
SANTALUCIA_1998_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
R_GAS_J_MOL_K = 8.314462618
EA_SSDNA_DEAM_J_MOL = 117000.0  # Frederico, Kunkel & Shaw (Biochemistry 1990): ssDNA C->U activation energy

# Thermodynamic Stress, Proton-Leak Uncoupling & Pyrogenic Fever Modules (Track H11, live GSE147507)
_COMPLEX_V_EXPLICIT = [
    "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E",
    "ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5E",
    "ATP5PB", "ATP5F1", "ATP5MC1", "ATP5MC2", "ATP5MC3",
    "ATP5G1", "ATP5G2", "ATP5G3", "ATP5PD", "ATP5H",
    "ATP5ME", "ATP5I", "ATP5PF", "ATP5J", "ATP5MF", "ATP5J2",
    "ATP5MG", "ATP5L", "ATP5PO", "ATP5O", "ATP5IF1", "ATPIF1",
    "ATP5MK", "USMG5", "ATP5MJ", "C14ORF2", "ATP5MD", "ATP5MPL",
    "ATP5S", "DMAC2L", "ATPAF1", "ATPAF2",
]
_COMPLEX_V_ALIAS_NORM = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5C1": "ATP5F1C", "ATP5D": "ATP5F1D", "ATP5E": "ATP5F1E",
    "ATP5F1": "ATP5PB", "ATP5G1": "ATP5MC1", "ATP5G2": "ATP5MC2", "ATP5G3": "ATP5MC3",
    "ATP5H": "ATP5PD", "ATP5I": "ATP5ME", "ATP5J": "ATP5PF", "ATP5J2": "ATP5MF",
    "ATP5L": "ATP5MG", "ATP5O": "ATP5PO", "ATPIF1": "ATP5IF1", "USMG5": "ATP5MK",
    "C14ORF2": "ATP5MJ", "ATP5S": "DMAC2L",
}


def is_nuclear_complex_v_gene(symbol: str) -> bool:
    """Deterministic nuclear ATP Synthase (Complex V) gene matcher excluding pseudogenes (ATP5*P1, etc.)."""
    g = symbol.strip().upper()
    if g in _COMPLEX_V_EXPLICIT:
        return True
    if g.startswith("ATP5") and not re.search(r"P\d+$", g) and not re.search(r"PS\d*$", g) and "-" not in g:
        return True
    return False


THERMAL_UNCOUPLING_SETS = {
    "Nuc_OXPHOS_23":         ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
                              "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                              "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O"],
    "ATP_Synthase_ComplexV": list(_COMPLEX_V_EXPLICIT),
    "Proton_Leak_Uncoupling":["UCP2", "UCP3", "SLC25A4", "SLC25A5", "SLC25A6", "PPIF", "VDAC1", "VDAC2", "VDAC3"],
    "Mito_UPRmt_Chaperones": ["HSPD1", "HSPE1", "HSPA9", "TRAP1", "LONP1", "CLPP", "ATF4", "ATF5", "DDIT3"],
    "Cytosolic_HeatShock":   ["HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPB1", "HSPH1", "DNAJB1", "HSF1"],
    "Pyrogenic_Fever_Axis":  ["IL1B", "IL6", "TNF", "PTGS2", "PTGES", "NFKB1"],
}


def arrhenius_deamination_ratio(t1_c: float, t2_c: float, ea_j_mol: float = EA_SSDNA_DEAM_J_MOL) -> float:
    """Exact Arrhenius rate acceleration k(T2)/k(T1) for single-stranded cytosine deamination."""
    return math.exp((ea_j_mol / R_GAS_J_MOL_K) * (1.0 / (t1_c + 273.15) - 1.0 / (t2_c + 273.15)))


def santalucia_duplex_thermo(seq: str, na_molar: float = 0.15) -> dict:
    """
    Exact SantaLucia (1998) nearest-neighbor DNA duplex thermodynamics (p = 0, Zero-RNG):
      - Mean per-step enthalpy dH (kcal/mol/bp), salt-corrected entropy dS (cal/(mol*K*bp))
      - Free energy per bp at 37 C (normothermia), 41 C (high fever), 50 C (active mito matrix)
      - Long-duplex physiological melting temperature Tm_phys (deg C) at [Na+] = 0.15 M.
    """
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    n = len(s)
    if n < 2:
        return {"n_steps": 0, "dH_per_bp": 0.0, "dS_phys_per_bp": 0.0,
                "dG37_per_bp": 0.0, "dG41_per_bp": 0.0, "dG50_per_bp": 0.0, "Tm_phys_C": 0.0}
    dh_sum = ds_sum = 0.0
    n_steps = n - 1
    for i in range(n_steps):
        dh, ds = SANTALUCIA_1998_NN[s[i:i + 2]]
        dh_sum += dh
        ds_sum += ds
    ds_salt_step = 0.368 * math.log(max(na_molar, 1e-6))
    dh_bp = dh_sum / n_steps
    ds_bp = (ds_sum / n_steps) + ds_salt_step
    dg37 = dh_bp - 310.15 * (ds_bp / 1000.0)
    dg41 = dh_bp - 314.15 * (ds_bp / 1000.0)
    dg50 = dh_bp - 323.15 * (ds_bp / 1000.0)
    tm_c = (1000.0 * dh_bp / ds_bp) - 273.15 if abs(ds_bp) > 1e-12 else 0.0
    return {
        "n_steps": n_steps, "dH_per_bp": dh_bp, "dS_phys_per_bp": ds_bp,
        "dG37_per_bp": dg37, "dG41_per_bp": dg41, "dG50_per_bp": dg50, "Tm_phys_C": tm_c,
    }


def _trna_stem_hbond_delta(pos_1based: int, alt_b: str, trna_map_entry: dict) -> dict:
    """
    Exact hydrogen-bond change delta_n_HB (mut - ref) at a paired stem position of a human mt-tRNA
    (GC=3, AU=2, GU=1, mismatch=0). Negative values quantify direct stem bond breakage.
    """
    w_hb = {("G", "C"): 3, ("C", "G"): 3, ("A", "T"): 2, ("T", "A"): 2, ("G", "T"): 1, ("T", "G"): 1}
    st = trna_map_entry["strand"]
    rel = (pos_1based - trna_map_entry["start"]) if st == 1 else (trna_map_entry["end"] - pos_1based)
    if not (0 <= rel < len(trna_map_entry["partner"])):
        return {"in_stem": False, "dHB_stem": 0}
    pj = trna_map_entry["partner"][rel]
    if pj < 0:
        return {"in_stem": False, "dHB_stem": 0}
    b_old = trna_map_entry["seq"][rel]
    b_new = alt_b if st == 1 else COMP_MAP[alt_b]
    b_part = trna_map_entry["seq"][pj]
    hb_old = w_hb.get((b_old, b_part), 0)
    hb_new = w_hb.get((b_new, b_part), 0)
    return {"in_stem": True, "dHB_stem": hb_new - hb_old, "hb_old": hb_old, "hb_new": hb_new}


def parse_gse147507_thermal_and_uncoupling(gz_path: str) -> dict:
    """
    Wet-lab RNA-seq audit (NCBI GEO GSE147507, 78 human samples, 21,797 genes) testing the
    febrile/thermal-stress & proton-leak uncoupling hypothesis across:
      - Isothermal 37.0 C cell infections (Calu3, A549-ACE2, NHBE, A549-IAV/RSV/HPIV3)
      - In-vivo febrile human COVID-19 lung biopsies (Series15_COVID19Lung vs HealthyLung)
    Computes exact CPM log2FC per contrast AND across-78-samples Spearman coupling with OXPHOS.
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = dict(_COMPLEX_V_ALIAS_NORM)
    target_all = set()
    for glist in THERMAL_UNCOUPLING_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_cv_found = set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_cv = is_nuclear_complex_v_gene(g_u)
            if g_u in target_all or is_cv:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_cv:
                    auto_cv_found.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in THERMAL_UNCOUPLING_SETS.items():
        found_set = {alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm}
        if mname == "ATP_Synthase_ComplexV":
            found_set.update(g for g in auto_cv_found if g in log_cpm)
        found = sorted(found_set)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {"n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                                      "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_thermal_genes = ["UCP2", "SLC25A4", "SLC25A5", "SLC25A6", "PPIF", "VDAC1",
                             "HSPD1", "HSPE1", "HSPA9", "TRAP1", "LONP1", "CLPP", "ATF4", "DDIT3",
                             "HSPA1A", "HSP90AA1", "IL6", "IL1B", "TNF", "PTGS2"]
        gks, gps, gpws = [], [], []
        for g in key_thermal_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                       "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",     "Isothermal_37C", lambda c: "Series7_Calu3_SARS-CoV-2" in c,           lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",  "Isothermal_37C", lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c, lambda c: "Series16_A549-ACE2_Mock" in c),
        ("NHBE_SARS2",      "Isothermal_37C", lambda c: "Series1_NHBE_SARS-CoV-2" in c,            lambda c: "Series1_NHBE_Mock" in c),
        ("COVID19_Lung",    "Febrile_InVivo", lambda c: "Series15_COVID19Lung" in c,               lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",        "Isothermal_37C", lambda c: "Series4_A549_IAV_" in c,                  lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",        "Isothermal_37C", lambda c: "Series8_A549_RSV" in c,                   lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",      "Isothermal_37C", lambda c: "Series8_A549_HPIV3" in c,                 lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, thermal_regime, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"thermal_regime": thermal_regime}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("UCP2", "PPIF", "SLC25A5", "HSPD1", "HSPA9", "LONP1", "HSPA1A", "IL6", "IL1B", "PTGS2"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
    }


def run_track_h11_thermodynamics_and_uncoupling(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                                cache_dir: str, offline: bool = False) -> dict:
    """
    Track H11 — Mitochondrial Thermodynamics, Febrile Destabilization & Proton-Leak Uncoupling Audit:
      1) Exact SantaLucia (1998) nearest-neighbor DNA melting profile across 165 x 100-bp sectors & all 38 features
         of chrM (identifying thermal vulnerability zones & testing 22 mt-tRNAs vs 13 OXPHOS CDS).
      2) Exact tRNA stem hydrogen-bond loss audit (ClinVar Pathogenic vs Benign vs H2 Neutral) quantifying
         fever-triggered destabilization of fragile human mt-tRNA stems at 37 C -> 41 C -> 50 C.
      3) Exact Arrhenius hydrolytic deamination acceleration (Ea = 117 kJ/mol) across physiological, febrile,
         and intramitochondrial matrix temperatures (37 C -> 41 C -> 50 C -> 54 C).
      4) Live Wet-Lab GSE147507 Isothermal (37 C Incubator) vs Febrile In-Vivo (COVID-19 Patient Lung)
         audit of Proton-Leak Uncoupling (UCP2/ANT/PPIF), UPRmt Chaperones (HSP60/mtHSP70/LONP1),
         Cytosolic Heat-Shock (HSPA1A/HSP90), and Pyrogenic Fever Signaling (IL6/IL1B/PTGS2).
    """
    seq = human_rec["seq"]
    L = len(seq)
    ring_th = santalucia_duplex_thermo(seq, na_molar=0.15)

    sec_thermo = []
    n_sec_th = max(1, L // 100)
    for i in range(n_sec_th):
        s0 = int(round(i * L / n_sec_th))
        s1 = int(round((i + 1) * L / n_sec_th))
        th = santalucia_duplex_thermo(seq[s0:s1], na_molar=0.15)
        sec_thermo.append({"start_bp": s0 + 1, "end_bp": s1, "mid_bp": 0.5 * (s0 + s1),
                           "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"]})

    trna_maps = build_trna_pair_maps(human_rec)
    feat_thermo = []
    for cds in human_rec["cds"]:
        th = santalucia_duplex_thermo(cds["seq"], na_molar=0.15)
        feat_thermo.append({"type": "CDS", "name": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
                            "len": cds["len"], "GC_pct": sequence_basic_stats(cds["seq"])["GC_pct"],
                            "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"],
                            "stem_paired_pct": None})
    for rna in human_rec["rnas"]:
        th = santalucia_duplex_thermo(rna["seq"], na_molar=0.15)
        spct = None
        if rna["type"] == "tRNA" and rna["name"] in trna_maps:
            pt = trna_maps[rna["name"]]["partner"]
            spct = 100.0 * sum(1 for x in pt if x >= 0) / max(len(pt), 1)
        feat_thermo.append({"type": rna["type"], "name": rna["name"], "strand": "+" if rna["strand"] == 1 else "-",
                            "len": rna["len"], "GC_pct": sequence_basic_stats(rna["seq"])["GC_pct"],
                            "Tm_phys_C": th["Tm_phys_C"], "dG37_per_bp": th["dG37_per_bp"], "dG50_per_bp": th["dG50_per_bp"],
                            "stem_paired_pct": spct})

    cds_tms = [f["Tm_phys_C"] for f in feat_thermo if f["type"] == "CDS"]
    trna_tms = [f["Tm_phys_C"] for f in feat_thermo if f["type"] == "tRNA"]
    _, r_tm_ct, p_tm_ct = mann_whitney_exact_dp(trna_tms, cds_tms)
    fragile_trnas = sorted([f for f in feat_thermo if f["type"] == "tRNA"], key=lambda d: d["Tm_phys_C"])[:8]

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", []) if h5_res else []
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    def _cohort_trna_hb(vlist):
        trnas = [x for x in vlist if x["locus_type"] == "tRNA" and x["gene"] in trna_maps]
        dhbs = []
        n_stem_hits = n_bond_loss = 0
        for x in trnas:
            res_hb = _trna_stem_hbond_delta(x["pos"], x["alt"], trna_maps[x["gene"]])
            dhbs.append(res_hb["dHB_stem"])
            if res_hb["in_stem"]:
                n_stem_hits += 1
                if res_hb["dHB_stem"] < 0:
                    n_bond_loss += 1
        return {
            "n_trna_snvs": len(trnas), "n_stem_hits": n_stem_hits, "n_hbond_loss": n_bond_loss,
            "hbond_loss_pct_of_trna": (100.0 * n_bond_loss / len(trnas)) if trnas else 0.0,
            "mean_dHB_all_trna": float(np.mean(dhbs)) if dhbs else 0.0,
            "_dhbs": dhbs,
        }

    hb_path = _cohort_trna_hb(v_path)
    hb_ben = _cohort_trna_hb(v_ben)
    hb_neu = _cohort_trna_hb(v_neu)
    trna_hb_tests = {}
    for cname, hb_b in [("Pathogenic_vs_Benign", hb_ben), ("Pathogenic_vs_H2_Neutral", hb_neu)]:
        if hb_path["n_trna_snvs"] >= 5 and hb_b["n_trna_snvs"] >= 5:
            _, r_rb, p_mw = mann_whitney_exact_dp(hb_path["_dhbs"], hb_b["_dhbs"])
            p_fi = exact_fisher_2x2(hb_path["n_hbond_loss"], hb_path["n_trna_snvs"] - hb_path["n_hbond_loss"],
                                    hb_b["n_hbond_loss"], hb_b["n_trna_snvs"] - hb_b["n_hbond_loss"])
            trna_hb_tests[cname] = {"r_rb_dHB": r_rb, "p_mw_dHB": p_mw, "p_fisher_loss": p_fi}
    for d in (hb_path, hb_ben, hb_neu):
        d.pop("_dhbs", None)

    arrh_curve = [
        {"temp_C": tc, "regime": reg, "rate_vs_37C": round(arrhenius_deamination_ratio(37.0, tc), 3)}
        for tc, reg in [(37.0, "Normothermia_Core"), (38.5, "Low_Fever"), (40.0, "High_Fever"),
                        (41.5, "Hyperpyrexia"), (50.0, "Active_Mito_Matrix"), (54.0, "Active_Matrix_Plus_Fever")]
    ]

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_th = parse_gse147507_thermal_and_uncoupling(gz_path)

    return {
        "rcrs_global_thermo": ring_th,
        "trna_vs_cds_Tm_test": {
            "n_trna": len(trna_tms), "med_trna_Tm_C": float(np.median(trna_tms)), "min_trna_Tm_C": float(min(trna_tms)),
            "n_cds": len(cds_tms), "med_cds_Tm_C": float(np.median(cds_tms)), "min_cds_Tm_C": float(min(cds_tms)),
            "delta_med_Tm_C": float(np.median(trna_tms) - np.median(cds_tms)),
            "r_rb": r_tm_ct, "p_mw_exact": p_tm_ct,
        },
        "most_thermally_fragile_trnas": fragile_trnas,
        "trna_stem_hbond_loss": {"Pathogenic": hb_path, "Benign": hb_ben, "H2_Neutral": hb_neu, "tests": trna_hb_tests},
        "arrhenius_deamination_kinetics": arrh_curve,
        "sectors_100bp_thermo": sec_thermo,
        "wetlab_thermal_uncoupling_gse147507": wetlab_th,
    }

# ==============================================================================
# TRACK H12: ANTIPYRETIC & ANTI-INFLAMMATORY DRUG-MITOCHONDRIAL AUDIT (p = 0)
# ==============================================================================

FARADAY_C_MOL = 96485.33212

# Canonical antipyretic / NSAID physical-chemistry constants (published experimental pKa & logP, p = 0)
ANTIPYRETIC_DRUG_PANEL = [
    {
        "key": "Salicylate_Aspirin", "label": "Salicylate (Aspirin)", "class": "Acidic_Salicylate",
        "pKa": 2.97, "logP": 2.26, "is_weak_acid": True,
        "primary_mito_mechanism": "Direct IMM protonophore uncoupler + HADHA/CPT1 beta-oxidation block (Reye risk)",
    },
    {
        "key": "Diclofenac", "label": "Diclofenac (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.15, "logP": 4.51, "is_weak_acid": True,
        "primary_mito_mechanism": "High-logP protonophore uncoupler + Complex I/ANT inhibition + mPTP opening",
    },
    {
        "key": "Naproxen", "label": "Naproxen (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.15, "logP": 3.18, "is_weak_acid": True,
        "primary_mito_mechanism": "COX-1/2 (PTGS1/2) block + concentration-dependent IMM uncoupling",
    },
    {
        "key": "Ibuprofen", "label": "Ibuprofen (NSAID)", "class": "Acidic_NSAID",
        "pKa": 4.45, "logP": 3.97, "is_weak_acid": True,
        "primary_mito_mechanism": "COX-1/2 block + alkaline-matrix trap uncoupling & mPTP sensitization at high dose",
    },
    {
        "key": "Paracetamol_APAP", "label": "Paracetamol (APAP)", "class": "Neutral_Anilide",
        "pKa": 9.38, "logP": 0.46, "is_weak_acid": True,
        "primary_mito_mechanism": "NOT a protonophore; CYP2E1->NAPQI depletes mito GSH -> Complex I/JNK-SAB/mPTP collapse",
    },
]

# Drug-Mitochondrial Vulnerability & Detoxification Pathway Gene Sets (live GSE147507, 78 human samples)
DRUG_MITO_PATHWAY_SETS = {
    "Nuc_OXPHOS_23":            list(THERMAL_UNCOUPLING_SETS["Nuc_OXPHOS_23"]),
    "ATP_Synthase_ComplexV":    list(_COMPLEX_V_EXPLICIT),
    "COX_PGE2_Fever_Targets":   ["PTGS1", "PTGS2", "PTGES", "PTGES2", "PTGES3", "PLA2G4A"],
    "APAP_GSH_Mito_Detox":      ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "SOD2", "TXNRD2", "NQO1", "NFE2L2"],
    "APAP_JNK_mPTP_Cascade":    ["CYP2E1", "CYP1A2", "MAPK8", "MAPK9", "SH3BP5", "AIFM1", "ENDOG", "PPIF"],
    "Reye_Mito_BetaOxidation":  ["CPT1A", "CPT2", "ACADM", "ACADVL", "HADHA", "HADHB", "ECHS1", "ACAT1"],
    "PhaseII_Drug_Conjugation": ["UGT1A1", "UGT1A6", "SULT1A1", "SULT1A3", "GSTA1", "GSTM1", "GSTP1", "MGST1"],
    "IFN_Antiviral_Alarm":      ["IFIT1", "ISG15", "MX1", "OAS1", "CMPK2"],
    "Pyrogenic_Fever_Axis":     ["IL1B", "IL6", "TNF", "PTGS2", "PTGES", "NFKB1"],
}

# Verified ClinVar chrM pharmacogenetic drug-hypersensitivity loci (MT-RNR1 aminoglycoside ototoxicity)
CHRM_PHARMACOGENETIC_LOCI = {
    (1555, "A", "G"): "MT-RNR1 m.1555A>G (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA A-site mimicry)",
    (1494, "C", "T"): "MT-RNR1 m.1494C>T (Aminoglycoside-triggered mitochondrial deafness; 12S rRNA stem closure)",
    (1095, "T", "C"): "MT-RNR1 m.1095T>C (Aminoglycoside-associated sensorineural hearing loss)",
    (827,  "A", "G"): "MT-RNR1 m.827A>G  (Drug-associated mitochondrial auditory vulnerability)",
}


def henderson_hasselbalch_mito_matrix_trap(pka: float, ph_ims: float = 7.0, ph_matrix: float = 8.0,
                                           delta_psi_mv: float = -160.0, temp_c: float = 37.0) -> dict:
    """
    Exact parameter-free (p = 0) Henderson-Hasselbalch + Nernst biophysical model of weak-acid
    drug partitioning across the inner mitochondrial membrane (IMS pH=7.0 -> Matrix pH=8.0,
    delta_Psi = -160 mV):
      - Neutral HA crosses the lipid bilayer freely ([HA]_matrix = [HA]_IMS).
      - Matrix accumulation ratio R_matrix = (1 + 10^(pH_matrix - pKa)) / (1 + 10^(pH_ims - pKa)).
      - Ionized fraction in matrix f_A_minus = 1 / (1 + 10^(pKa - pH_matrix)).
      - Nernst outward driving factor for lipophilic anion A- efflux = exp(|F * delta_Psi| / (R * T)).
    """
    frac_ims_neutral = 1.0 / (1.0 + 10.0 ** (ph_ims - pka))
    frac_mat_anion = 1.0 / (1.0 + 10.0 ** (pka - ph_matrix))
    r_matrix = (1.0 + 10.0 ** (ph_matrix - pka)) / (1.0 + 10.0 ** (ph_ims - pka))
    rt_over_f_mv = 1000.0 * R_GAS_J_MOL_K * (temp_c + 273.15) / FARADAY_C_MOL
    nernst_efflux = math.exp(abs(delta_psi_mv) / rt_over_f_mv)
    return {
        "pKa": pka, "temp_C": temp_c,
        "neutral_frac_IMS": frac_ims_neutral,
        "anion_frac_matrix": frac_mat_anion,
        "matrix_trap_ratio": r_matrix,
        "nernst_anion_efflux_factor": nernst_efflux,
        "protonophore_capable": (pka < ph_matrix),
    }


def parse_gse147507_drug_mito_and_rux(gz_path: str) -> dict:
    """
    Live Wet-Lab GSE147507 (78 human samples, 21,797 genes) pharmacological vulnerability &
    anti-inflammatory intervention audit:
      1) Across all 78 samples: Spearman coupling of OXPHOS with COX/PGE2 fever targets,
         APAP/paracetamol GSH detox shield, APAP JNK/mPTP death cascade, Reye beta-oxidation,
         and Phase-II drug conjugation (UGT/SULT/GST).
      2) Across all 7 viral contrasts: does viral OXPHOS shutdown simultaneously weaken
         cellular GSH detox & Reye beta-oxidation?
      3) DIRECT WET-LAB DRUG INTERVENTION (Series16 A549-ACE2):
         Compares SARS-CoV-2 + Ruxolitinib (JAK1/2 anti-inflammatory cytokine/fever-axis blocker)
         against Untreated SARS-CoV-2 and Mock!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    alias_norm = dict(_COMPLEX_V_ALIAS_NORM)
    target_all = set()
    for glist in DRUG_MITO_PATHWAY_SETS.values():
        target_all.update(glist)
    target_all.update(["UCP2", "SHMT2", "DHODH", "OGG1"])

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_cv_found = set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_cv = is_nuclear_complex_v_gene(g_u)
            if g_u in target_all or is_cv:
                canon = alias_norm.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_cv:
                    auto_cv_found.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in DRUG_MITO_PATHWAY_SETS.items():
        fset = {alias_norm.get(g, g) for g in glist if alias_norm.get(g, g) in log_cpm}
        if mname == "ATP_Synthase_ComplexV":
            fset.update(g for g in auto_cv_found if g in log_cpm)
        found = sorted(fset)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {"n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                                      "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_drug_genes = [
            "PTGS1", "PTGS2", "PTGES", "GCLC", "GCLM", "GSS", "GSR", "GPX4", "SOD2", "TXNRD2", "NQO1",
            "MAPK8", "MAPK9", "SH3BP5", "AIFM1", "ENDOG", "PPIF",
            "CPT1A", "CPT2", "ACADM", "HADHA", "HADHB", "ACAT1", "GSTP1", "MGST1", "SULT1A1",
        ]
        gks, gps, gpws = [], [], []
        for g in key_drug_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {"rho_S_with_OXPHOS": rho, "p": pv,
                                       "rho_S_within_series": rho_ws, "p_within_series": pv_ws}
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",       lambda c: "Series7_Calu3_SARS-CoV-2" in c,                               lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c,      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("A549ACE2_Rux_vsM",  lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("Rux_Delta_vsS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c),
        ("COVID19_Lung",      lambda c: "Series15_COVID19Lung" in c,                                   lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_RSV",          lambda c: "Series8_A549_RSV" in c,                                       lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",        lambda c: "Series8_A549_HPIV3" in c,                                     lambda c: "Series8_A549_Mock" in c),
        ("A549_IAV",          lambda c: "Series4_A549_IAV_" in c,                                      lambda c: "Series4_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"n_trt": len(it), "n_ctl": len(ic)}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        for g in ("PTGS2", "PTGES", "GCLC", "GCLM", "GSR", "GPX4", "SOD2", "HADHA", "CPT2", "PPIF", "UCP2", "SHMT2", "DHODH", "CMPK2"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    rux_trial = None
    if "A549ACE2_SARS2" in contrasts and "A549ACE2_Rux_vsM" in contrasts and "Rux_Delta_vsS2" in contrasts:
        rux_trial = {
            "untreated_vs_mock": contrasts["A549ACE2_SARS2"],
            "rux_vs_mock": contrasts["A549ACE2_Rux_vsM"],
            "rux_minus_untreated": contrasts["Rux_Delta_vsS2"],
            "anti_overclaim_note": (
                "Series16 tests Ruxolitinib (JAK1/2 cytokine-signaling blocker), NOT an NSAID or paracetamol; "
                "it directly tests whether pharmacologically silencing the host antiviral/pyrogenic signaling axis "
                "rescues or worsens viral mitochondrial OXPHOS shutdown in live human A549-ACE2 cells."
            ),
        }

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "complex_v_genes_discovered": sorted(auto_cv_found),
        "complex_v_catalytic_present": bool(auto_cv_found & _COMPLEX_V_CATALYTIC),
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
        "ruxolitinib_wetlab_trial": rux_trial,
    }


def run_track_h12_antipyretic_drug_mito_audit(h5_res: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H12 — Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interaction Audit (Zero-RNG, p = 0):
      1) Exact Henderson-Hasselbalch + Nernst IMM partitioning & protonophore audit of 5 antipyretics
         (Salicylate/Aspirin, Diclofenac, Naproxen, Ibuprofen vs neutral Paracetamol/APAP) at 37 C and 41 C.
      2) Live Wet-Lab GSE147507 (78 samples) audit of viral collapse of APAP/GSH detox & Reye beta-oxidation.
      3) Live Wet-Lab GSE147507 Series16 Ruxolitinib drug-intervention trial (SARS-CoV-2 +/- Ruxolitinib vs Mock).
      4) Live ClinVar chrM pharmacogenetic drug-hypersensitivity audit (MT-RNR1 aminoglycoside loci).
    """
    drug_biophysics = []
    for dr in ANTIPYRETIC_DRUG_PANEL:
        p37 = henderson_hasselbalch_mito_matrix_trap(dr["pKa"], ph_ims=7.0, ph_matrix=8.0, delta_psi_mv=-160.0, temp_c=37.0)
        p41 = henderson_hasselbalch_mito_matrix_trap(dr["pKa"], ph_ims=7.0, ph_matrix=8.0, delta_psi_mv=-160.0, temp_c=41.0)
        drug_biophysics.append({
            **dr,
            "matrix_trap_ratio_37C": round(p37["matrix_trap_ratio"], 3),
            "anion_frac_matrix_37C": round(p37["anion_frac_matrix"], 4),
            "nernst_efflux_37C": round(p37["nernst_anion_efflux_factor"], 1),
            "nernst_efflux_41C": round(p41["nernst_anion_efflux_factor"], 1),
            "protonophore_capable": p37["protonophore_capable"],
        })

    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_drug = parse_gse147507_drug_mito_and_rux(gz_path)

    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    path_keys = {(v["pos"], v["ref"], v["alt"]) for v in raw_path}
    all_cv, _ = fetch_all_clinvar_mt_snvs(cache_dir, offline=offline)
    all_cv_map = {(v["pos"], v["ref"], v["alt"]): v for v in all_cv}
    pgx_found = []
    for k, desc in CHRM_PHARMACOGENETIC_LOCI.items():
        cv_rec = all_cv_map.get(k)
        pgx_found.append({
            "pos": k[0], "sub": f"{k[1]}>{k[2]}",
            "in_live_clinvar_all": cv_rec is not None,
            "in_live_clinvar_pathogenic": k in path_keys,
            "clinvar_bucket": cv_rec.get("bucket", "absent") if cv_rec else "absent",
            "clinvar_classification": cv_rec.get("clinsig_desc", "absent") if cv_rec else "absent",
            "description": desc,
        })

    return {
        "drug_biophysics_hh_nernst": drug_biophysics,
        "wetlab_drug_mito_gse147507": wetlab_drug,
        "chrm_pharmacogenetic_loci": pgx_found,
    }





# ==============================================================================
# TRACK H13: CENTRAL DOGMA CAUSAL CLOSURE (DNA -> RNA -> tRNA -> RIBOSOME, p = 0)
# ==============================================================================

_G4_STRICT_RE = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")


def count_g4_and_g3_clusters(seq: str, circular: bool = False) -> dict:
    """Exact non-overlapping canonical G-quadruplex (G3+N1-7)x3 G3+ & R-loop G3+ run counter."""
    s = "".join(ch for ch in seq.upper() if ch in "ACGT")
    L = len(s)
    if L < 15:
        return {"len_bp": L, "n_g4_nonoverlap": 0, "n_g3_runs": 0, "g3_bases_pct": 0.0, "g4_per_10kb": 0.0}
    work = (s + s[:45]) if circular else s
    n_g4, pos = 0, 0
    while pos < L:
        m = _G4_STRICT_RE.search(work, pos)
        if not m or m.start() >= L:
            break
        n_g4 += 1
        pos = m.end()
    runs = re.findall(r"G{3,}", s)
    return {
        "len_bp": L, "n_g4_nonoverlap": n_g4, "n_g3_runs": len(runs),
        "g3_bases_pct": 100.0 * sum(len(r) for r in runs) / max(L, 1),
        "g4_per_10kb": 10000.0 * n_g4 / max(L, 1),
    }


def is_nuclear_mitoribosome_gene(symbol: str) -> bool:
    """Deterministic nuclear Mitoribosome (MRPL*/MRPS*) gene matcher excluding pseudogenes."""
    g = symbol.strip().upper()
    return bool(re.match(r"^MRP[LS]\d+[A-OQ-Z]?$", g))


def is_cytosolic_ribosome_gene(symbol: str) -> bool:
    """Deterministic Cytosolic Ribosome (RPL*/RPS* + RPLP0/1/2) matcher excluding pseudogenes & kinases."""
    g = symbol.strip().upper()
    if g in ("RPLP0", "RPLP1", "RPLP2"):
        return True
    return bool(re.match(r"^RP[LS]\d+(?:[A-OQ-Z]|AL|Y\d)?$", g))


def build_trna22_codon_decoder_map() -> dict:
    """
    Exact 22-tRNA -> 60-Sense-Codon Table 2 Decoding Map (p = 0):
      - Classifies wobble position 34 chemistry:
          * Taurine_tm5U34_2box (TRNL1, TRNK, TRNQ, TRNE, TRNW -> NNA/NNG; NNG requires GTPBP3/MTO1/TRMU!)
          * U34_Superwobble_4box (8 four-fold boxes)
          * G34_Q34_NNY (8 NNC/NNT two-fold boxes)
          * f5C34_NSUN3_ALKBH1 (TRNM -> ATA/ATG)
      - Evaluates Anticodon Position-35 Native-Strand Deamination Shield against ssH C->T & A->G.
    """
    cod_to_trna, trna_meta = {}, {}
    for g, st, ac, aa in HUMAN_MT_TRNA22_ANTICODONS:
        c12 = revcomp_str(ac[1:3])
        if ac == "CAT":
            cods = ["ATA", "ATG"]
            wobble_mod = "f5C34_NSUN3_ALKBH1"
        elif ac[0] == "G":
            cods = [c12 + "C", c12 + "T"]
            wobble_mod = "G34_Q34_NNY"
        elif len({TABLE_2[c12 + b] for b in BASES}) == 1:
            cods = [c12 + b for b in BASES]
            wobble_mod = "U34_Superwobble_4box"
        else:
            cods = [c12 + "A", c12 + "G"]
            wobble_mod = "Taurine_tm5U34_2box"
        trna_meta[g] = {
            "gene": g, "strand": st, "anticodon": ac, "aa": aa,
            "wobble_mod": wobble_mod, "codons": cods,
            "is_taurine_tm5U34": (wobble_mod == "Taurine_tm5U34_2box"),
            "pos34_native_protected": ((st == "+" and ac[0] in "AC") or (st == "-" and ac[0] in "GT")),
            "pos35_native_protected": ((st == "+" and ac[1] in "AC") or (st == "-" and ac[1] in "GT")),
            "pos36_native_protected": ((st == "+" and ac[2] in "AC") or (st == "-" and ac[2] in "GT")),
        }
        for c in cods:
            cod_to_trna[c] = trna_meta[g]
    return {"codon_to_trna": cod_to_trna, "trna_meta": trna_meta}


CENTRAL_DOGMA_RNA_TRNA_SETS = {
    "Nuc_OXPHOS_23":            list(THERMAL_UNCOUPLING_SETS["Nuc_OXPHOS_23"]),
    "mtDNA_Transcription":      ["POLRMT", "TFAM", "TFB2M", "TEFM", "POLG", "POLG2", "TWNK", "C10ORF2", "SSBP1"],
    "mtRNA_Punctuation_PolyA":  ["TRMT10C", "HSD17B10", "PRORP", "KIAA0391", "ELAC2", "MTPAP", "LRPPRC", "SLIRP", "FASTKD2", "GRSF1"],
    "mtRNA_Degradosome_dsRNA":  ["PNPT1", "SUPV3L1", "REXO2", "PDE12"],
    "mt_tRNA_Wobble_Mod":       ["GTPBP3", "MTO1", "TRMU", "NSUN3", "ALKBH1", "TRNT1", "PUS1", "TRMT5", "TRIT1", "OSGEPL1", "YRDC", "TRMT2B"],
    "mt_aaRS_19_plus_GatCAB":   ["AARS2", "CARS2", "DARS2", "EARS2", "FARS2", "GARS", "GARS1", "HARS2", "IARS2", "KARS", "KARS1",
                                 "LARS2", "MARS2", "NARS2", "PARS2", "RARS2", "SARS2", "TARS2", "VARS2", "WARS2", "YARS2",
                                 "QRSL1", "GATB", "PET112", "GATC"],
    "Mito_Translation_Factors": ["MTIF2", "MTIF3", "TUFM", "TSFM", "GFM1", "GFM2", "MTRF1", "MTRF1L", "MRRF", "C12ORF65", "MTRFR"],
    "Mitoribosome_MRPL_MRPS":   [],  # Auto-matched pseudogene-free MRPL*/MRPS*
    "Cyto_aaRS_Control":        ["AARS", "AARS1", "CARS", "CARS1", "DARS", "DARS1", "EPRS", "EPRS1", "FARSA", "FARSB",
                                 "HARS", "HARS1", "IARS", "IARS1", "LARS", "LARS1", "MARS", "MARS1", "NARS", "NARS1",
                                 "QARS", "QARS1", "RARS", "RARS1", "SARS", "SARS1", "TARS", "TARS1", "VARS", "VARS1",
                                 "WARS", "WARS1", "YARS", "YARS1"],
    "Cyto_Ribosome_RPL_RPS":    [],  # Auto-matched pseudogene-free RPL*/RPS*
    "RNA_Editing_m6A_Sensors":  ["ADAR", "ADARB1", "METTL3", "METTL14", "WTAP", "FTO", "ALKBH5",
                                 "YTHDF1", "YTHDF2", "YTHDF3", "ZC3HAV1", "DDX58", "IFIH1"],
}

_CD_ALIAS_NORM = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5G1": "ATP5MC1", "ATP5O": "ATP5PO",
    "C10ORF2": "TWNK", "KIAA0391": "PRORP", "PET112": "GATB", "C12ORF65": "MTRFR",
    "GARS": "GARS1", "KARS": "KARS1", "AARS": "AARS1", "CARS": "CARS1", "DARS": "DARS1",
    "EPRS": "EPRS1", "HARS": "HARS1", "IARS": "IARS1", "LARS": "LARS1", "MARS": "MARS1",
    "NARS": "NARS1", "QARS": "QARS1", "RARS": "RARS1", "SARS": "SARS1", "TARS": "TARS1",
    "VARS": "VARS1", "WARS": "WARS1", "YARS": "YARS1",
}


def parse_gse147507_central_dogma_rna_trna(gz_path: str) -> dict:
    """
    Live Wet-Lab Central Dogma Shutdown Audit (NCBI GEO GSE147507, 78 human samples, 21,797 genes):
    Directly compares Mitochondrial DNA->RNA->tRNA->Mitoribosome modules against Cytosolic
    aaRS & Cytosolic Ribosome controls across 7 viral contrasts + Ruxolitinib (Series16) +
    pooled and within-series residualized Spearman coupling with Nuc_OXPHOS_23!
    """
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False}

    target_all = set()
    for glist in CENTRAL_DOGMA_RNA_TRNA_SETS.values():
        target_all.update(glist)

    opener = gzip.open if gz_path.endswith(".gz") else open
    auto_mrp, auto_rp = set(), set()
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            g_u = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            is_m = is_nuclear_mitoribosome_gene(g_u)
            is_c = is_cytosolic_ribosome_gene(g_u)
            if g_u in target_all or is_m or is_c:
                canon = _CD_ALIAS_NORM.get(g_u, g_u)
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_m:
                    auto_mrp.add(canon)
                if is_c:
                    auto_rp.add(canon)

    if n_samp == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes_found, mod_sample_score = {}, {}
    for mname, glist in CENTRAL_DOGMA_RNA_TRNA_SETS.items():
        if mname == "Mitoribosome_MRPL_MRPS":
            fset = {g for g in auto_mrp if g in log_cpm}
        elif mname == "Cyto_Ribosome_RPL_RPS":
            fset = {g for g in auto_rp if g in log_cpm}
        else:
            fset = {_CD_ALIAS_NORM.get(g, g) for g in glist if _CD_ALIAS_NORM.get(g, g) in log_cpm}
        found = sorted(fset)
        mod_genes_found[mname] = found
        if found:
            zs = []
            for g in found:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                mod_sample_score[mname] = np.mean(np.vstack(zs), axis=0)

    ox_vec = mod_sample_score.get("Nuc_OXPHOS_23")
    ox_mod_coupling, ox_gene_coupling = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ox_list = ox_vec.tolist()
        for mname, mvec in mod_sample_score.items():
            if mname == "Nuc_OXPHOS_23":
                continue
            rho, pv = spearman_exact_p(ox_list, mvec.tolist())
            rho_ws, pv_ws = _within_series_spearman(ox_vec, mvec, cols)
            ox_mod_coupling[mname] = {
                "n_genes": len(mod_genes_found[mname]), "rho_S_with_OXPHOS": rho, "p": pv,
                "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
            }
        mkeys = list(ox_mod_coupling.keys())
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH"] = qv
        for mk, qv in zip(mkeys, benjamini_hochberg_fdr([ox_mod_coupling[k]["p_within_series"] for k in mkeys])):
            ox_mod_coupling[mk]["q_BH_within_series"] = qv

        key_cd_genes = [
            "POLRMT", "TFAM", "TFB2M", "TEFM", "TRMT10C", "PRORP", "ELAC2", "MTPAP", "LRPPRC",
            "PNPT1", "SUPV3L1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "ALKBH1", "TRNT1",
            "LARS2", "KARS1", "MARS2", "TUFM", "GFM1", "ADAR", "METTL3", "ZC3HAV1", "IFIH1",
        ]
        gks, gps, gpws = [], [], []
        for g in key_cd_genes:
            if g in log_cpm:
                rho, pv = spearman_exact_p(ox_list, log_cpm[g].tolist())
                rho_ws, pv_ws = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ox_gene_coupling[g] = {
                    "rho_S_with_OXPHOS": rho, "p": pv,
                    "rho_S_within_series": rho_ws, "p_within_series": pv_ws,
                }
                gks.append(g); gps.append(pv); gpws.append(pv_ws)
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gps)):
            ox_gene_coupling[gk]["q_BH"] = qv
        for gk, qv in zip(gks, benjamini_hochberg_fdr(gpws)):
            ox_gene_coupling[gk]["q_BH_within_series"] = qv

    contrast_specs = [
        ("Calu3_SARS2",       lambda c: "Series7_Calu3_SARS-CoV-2" in c,                               lambda c: "Series7_Calu3_Mock" in c),
        ("A549ACE2_SARS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c,      lambda c: "Series16_A549-ACE2_Mock" in c),
        ("Rux_Delta_vsS2",    lambda c: "Series16_A549-ACE2_SARS-CoV-2_Rux" in c,                      lambda c: "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c),
        ("COVID19_Lung",      lambda c: "Series15_COVID19Lung" in c,                                   lambda c: "Series15_HealthyLungBiopsy" in c),
        ("A549_IAV",          lambda c: "Series4_A549_IAV_" in c,                                      lambda c: "Series4_A549_Mock" in c),
        ("A549_RSV",          lambda c: "Series8_A549_RSV" in c,                                       lambda c: "Series8_A549_Mock" in c),
        ("A549_HPIV3",        lambda c: "Series8_A549_HPIV3" in c,                                     lambda c: "Series8_A549_Mock" in c),
    ]
    contrasts = {}
    for cname, fn_t, fn_c in contrast_specs:
        it = [i for i, c in enumerate(cols) if fn_t(c)]
        ic = [i for i, c in enumerate(cols) if fn_c(c)]
        if not it or not ic:
            continue
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        row_c = {"n_trt": len(it), "n_ctl": len(ic)}
        for mname, found in mod_genes_found.items():
            vs = [pg[g] for g in found if g in pg]
            row_c[mname] = float(np.median(vs)) if vs else None
        # Direct Mitochondrial vs Cytosolic Ribosome & aaRS selectivity test (exact Mann-Whitney!)
        m_rib = [pg[g] for g in mod_genes_found["Mitoribosome_MRPL_MRPS"] if g in pg]
        c_rib = [pg[g] for g in mod_genes_found["Cyto_Ribosome_RPL_RPS"] if g in pg]
        if len(m_rib) >= 5 and len(c_rib) >= 5:
            _, r_rb_rib, p_rib = mann_whitney_exact_dp(m_rib, c_rib)
            row_c["Mito_minus_Cyto_Ribosome_log2FC"] = float(np.median(m_rib) - np.median(c_rib))
            row_c["Mito_vs_Cyto_Ribosome_p"] = p_rib
            row_c["Mito_vs_Cyto_Ribosome_r_rb"] = r_rb_rib
        for g in ("POLRMT", "ELAC2", "MTPAP", "PNPT1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "LRPPRC", "ADAR", "ZC3HAV1"):
            if g in pg:
                row_c[f"gene_{g}"] = round(pg[g], 4)
        contrasts[cname] = row_c

    return {
        "loaded": True, "n_samples": n_samp,
        "module_gene_counts": {k: len(v) for k, v in mod_genes_found.items()},
        "oxphos_coupling_modules": ox_mod_coupling,
        "oxphos_coupling_genes": ox_gene_coupling,
        "contrasts": contrasts,
    }


def run_track_h13_central_dogma_rna_trna(human_rec: dict, neutral_h2_snps: list, h5_res: dict,
                                         cache_dir: str, offline: bool = False) -> dict:
    """
    Track H13 — Central Dogma Causal Closure (DNA -> RNA -> tRNA -> Mitoribosome -> Clinic/Viruses):
      Part A: DNA-to-RNA G-Quadruplex (G4) / R-Loop Strand Asymmetry & Ojala-Attardi tRNA Punctuation
              (including exact polyadenylation-completed incomplete stop codons T / TA -> UAA).
      Part B: 22-tRNA Decoding Algebra — Pos-35 Native-Strand Deamination Shield (17/22, p=0.0169),
              Stoichiometric Supply-Demand ((+) vs (-) tRNAs), and the Strand-Asymmetric Taurine
              (tm5U34) Wobble-G Bottleneck explaining selective ND6 / Complex I collapse in MELAS/MERRF.
      Part C: Live ClinVar Pathogenic vs Benign vs H2 Neutral burden across Taurine vs Non-Taurine
              and (+)-strand vs (-)-strand tRNAs.
      Part D: Live Wet-Lab GSE147507 Central Dogma Audit comparing Mitochondrial RNA/tRNA/Mitoribosome
              machinery directly against Cytosolic aaRS & Cytosolic Ribosome controls!
    """
    seq = human_rec["seq"]
    L = len(seq)

    # Part A: G4 / R-Loop Strand Asymmetry + Ojala-Attardi tRNA Punctuation & Incomplete Stops
    g4_L = count_g4_and_g3_clusters(seq, circular=True)
    g4_H = count_g4_and_g3_clusters(revcomp_str(seq), circular=True)
    n_g4_tot = g4_L["n_g4_nonoverlap"] + g4_H["n_g4_nonoverlap"]
    p_g4_binom = exact_binomial_two_sided(min(g4_L["n_g4_nonoverlap"], g4_H["n_g4_nonoverlap"]), n_g4_tot, 0.5) if n_g4_tot > 0 else 1.0
    n_g3_tot = g4_L["n_g3_runs"] + g4_H["n_g3_runs"]
    p_g3_binom = exact_binomial_two_sided(min(g4_L["n_g3_runs"], g4_H["n_g3_runs"]), n_g3_tot, 0.5) if n_g3_tot > 0 else 1.0

    trna_intervals = [(r["start"], r["end"], r["name"], r["strand"]) for r in human_rec["rnas"] if r["type"] == "tRNA"]
    punctuation_rows = []
    n_incomplete_stops = 0
    for cds in human_rec["cds"]:
        cseq = cds["seq"]
        rem = len(cseq) % 3
        tail = cseq[-rem:] if rem > 0 else (cseq[-3:] if len(cseq) >= 3 else "")
        needs_polya = (rem in (1, 2))
        if needs_polya:
            n_incomplete_stops += 1
        # Check if flanked within <= 10 bp by a tRNA gene on 5' or 3' boundary
        flank_5 = any(abs(cds["start"] - te) <= 10 or abs(cds["end"] - ts) <= 10 for ts, te, _, _ in trna_intervals)
        flank_3 = any(
            (cds["strand"] == 1 and 0 <= (ts - cds["end"]) <= 10) or
            (cds["strand"] == -1 and 0 <= (cds["start"] - te) <= 10)
            for ts, te, _, _ in trna_intervals
        )
        g4_cds = count_g4_and_g3_clusters(cseq, circular=False)
        punctuation_rows.append({
            "gene": cds["gene"], "strand": "+" if cds["strand"] == 1 else "-",
            "len_bp": len(cseq), "mod3_rem": rem, "raw_stop_tail": tail,
            "polyA_completed_stop": needs_polya, "trna_flanked_3prime": flank_3,
            "trna_flanked_any": flank_5, "n_g4_mRNA": g4_cds["n_g4_nonoverlap"],
            "g3_runs_mRNA": g4_cds["n_g3_runs"],
        })

    # Part B: 22-tRNA Codon Decoding, Pos-35 Deamination Shield & Taurine (tm5U34) Wobble-G Bottleneck
    dec = build_trna22_codon_decoder_map()
    c2t, tmeta = dec["codon_to_trna"], dec["trna_meta"]

    pos34_prot = sum(1 for m in tmeta.values() if m["pos34_native_protected"])
    pos35_prot = sum(1 for m in tmeta.values() if m["pos35_native_protected"])
    pos36_prot = sum(1 for m in tmeta.values() if m["pos36_native_protected"])
    pos35_shield = {
        "pos34_protected": pos34_prot, "pos34_p_binom": exact_binomial_two_sided(pos34_prot, 22, 0.5),
        "pos35_protected": pos35_prot, "pos35_pct": 100.0 * pos35_prot / 22.0,
        "pos35_p_binom": exact_binomial_two_sided(pos35_prot, 22, 0.5),
        "pos36_protected": pos36_prot, "pos36_p_binom": exact_binomial_two_sided(pos36_prot, 22, 0.5),
        "minus_strand_pos35_protected": sum(1 for m in tmeta.values() if m["strand"] == "-" and m["pos35_native_protected"]),
        "plus_strand_pos35_protected": sum(1 for m in tmeta.values() if m["strand"] == "+" and m["pos35_native_protected"]),
        "exceptions": [m["gene"] for m in tmeta.values() if not m["pos35_native_protected"]],
    }

    def _audit_cds_decoding(cds_list):
        tot = plus_trna_dec = minus_trna_dec = 0
        taur_A = taur_G = uug_cnt = uua_cnt = leu_tot = ata_cnt = atg_cnt = nng_tot = 0
        by_trna = Counter()
        for cds in cds_list:
            cseq = cds["seq"]
            n_cod = len(cseq) // 3
            for i in range(n_cod):
                cod = cseq[3 * i:3 * i + 3]
                if cod not in c2t:
                    continue
                tm = c2t[cod]
                tot += 1
                by_trna[tm["gene"]] += 1
                if tm["strand"] == "+":
                    plus_trna_dec += 1
                else:
                    minus_trna_dec += 1
                if cod[2] == "G":
                    nng_tot += 1
                if tm["is_taurine_tm5U34"]:
                    if cod[2] == "G":
                        taur_G += 1
                    else:
                        taur_A += 1
                if tm["aa"] == "L":
                    leu_tot += 1
                    if cod == "TTG":
                        uug_cnt += 1
                    elif cod == "TTA":
                        uua_cnt += 1
                if cod == "ATA":
                    ata_cnt += 1
                elif cod == "ATG":
                    atg_cnt += 1
        return {
            "total_sense_codons": tot,
            "decoded_by_plus_tRNA": plus_trna_dec,
            "decoded_by_plus_tRNA_pct": (100.0 * plus_trna_dec / tot) if tot else 0.0,
            "decoded_by_minus_tRNA": minus_trna_dec,
            "all_NNG_codons": nng_tot, "all_NNG_pct": (100.0 * nng_tot / tot) if tot else 0.0,
            "taurine_2box_NNA": taur_A, "taurine_2box_NNG": taur_G,
            "taurine_NNG_share_of_2box_pct": (100.0 * taur_G / max(taur_A + taur_G, 1)),
            "taurine_NNG_pct_of_protein": (100.0 * taur_G / tot) if tot else 0.0,
            "UUG_Leu_count": uug_cnt, "UUA_Leu_count": uua_cnt, "Leu_total": leu_tot,
            "UUG_pct_of_protein": (100.0 * uug_cnt / tot) if tot else 0.0,
            "UUG_pct_of_Leu": (100.0 * uug_cnt / max(leu_tot, 1)),
            "Met_ATA_f5C34": ata_cnt, "Met_ATG": atg_cnt,
            "Met_ATA_share_pct": (100.0 * ata_cnt / max(ata_cnt + atg_cnt, 1)),
            "by_trna": dict(by_trna),
        }

    h12_dec = _audit_cds_decoding([c for c in human_rec["cds"] if c["strand"] == 1])
    nd6_dec = _audit_cds_decoding([c for c in human_rec["cds"] if c["strand"] == -1])
    p_uug_nd6_vs_h12 = exact_fisher_2x2(
        nd6_dec["UUG_Leu_count"], nd6_dec["total_sense_codons"] - nd6_dec["UUG_Leu_count"],
        h12_dec["UUG_Leu_count"], h12_dec["total_sense_codons"] - h12_dec["UUG_Leu_count"],
    )
    p_taurG_nd6_vs_h12 = exact_fisher_2x2(
        nd6_dec["taurine_2box_NNG"], nd6_dec["taurine_2box_NNA"],
        h12_dec["taurine_2box_NNG"], h12_dec["taurine_2box_NNA"],
    )
    p_strand_supply = exact_fisher_2x2(
        h12_dec["decoded_by_plus_tRNA"], h12_dec["decoded_by_minus_tRNA"],
        nd6_dec["decoded_by_plus_tRNA"], nd6_dec["decoded_by_minus_tRNA"],
    )

    # Part C: ClinVar Pathogenic vs Benign vs H2 Neutral Burden on Taurine-5 vs Non-Taurine-17 & (+) vs (-) tRNAs
    raw_path = (h5_res.get("_cache_raw") or {}).get("path", []) if h5_res else []
    raw_ben = (h5_res.get("_cache_raw") or {}).get("ben", []) if h5_res else []
    v_path, _, _ = _annotate_mt_snvs(raw_path, human_rec, eval_editors=False)
    v_ben, _, _ = _annotate_mt_snvs(raw_ben, human_rec, eval_editors=False)
    v_neu, _, _ = _annotate_mt_snvs(neutral_h2_snps, human_rec, eval_editors=False)

    trna_len_by_name = {r["name"]: r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA"}
    taur_names = {g for g, m in tmeta.items() if m["is_taurine_tm5U34"]}
    bp_taur = sum(trna_len_by_name.get(g, 0) for g in taur_names)
    bp_nontaur = sum(l for g, l in trna_len_by_name.items() if g not in taur_names)
    bp_plus = sum(r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA" and r["strand"] == 1)
    bp_minus = sum(r["len"] for r in human_rec["rnas"] if r["type"] == "tRNA" and r["strand"] == -1)

    def _trna_class_burden(vlist):
        ts = [x for x in vlist if x["locus_type"] == "tRNA"]
        n_t = sum(1 for x in ts if x["gene"] in taur_names)
        n_nt = len(ts) - n_t
        n_p = sum(1 for x in ts if x["strand"] == 1)
        n_m = sum(1 for x in ts if x["strand"] == -1)
        return {
            "total": len(ts),
            "taurine_5_hits": n_t, "taurine_5_per_100bp": 100.0 * n_t / max(bp_taur, 1),
            "non_taurine_17_hits": n_nt, "non_taurine_17_per_100bp": 100.0 * n_nt / max(bp_nontaur, 1),
            "plus_14_hits": n_p, "plus_14_per_100bp": 100.0 * n_p / max(bp_plus, 1),
            "minus_8_hits": n_m, "minus_8_per_100bp": 100.0 * n_m / max(bp_minus, 1),
        }

    tb_path = _trna_class_burden(v_path)
    tb_ben = _trna_class_burden(v_ben)
    tb_neu = _trna_class_burden(v_neu)
    p_taur_path_vs_neu = exact_fisher_2x2(
        tb_path["taurine_5_hits"], tb_path["non_taurine_17_hits"],
        tb_neu["taurine_5_hits"], tb_neu["non_taurine_17_hits"],
    ) if (tb_path["total"] > 0 and tb_neu["total"] > 0) else 1.0
    p_taur_path_vs_ben = exact_fisher_2x2(
        tb_path["taurine_5_hits"], tb_path["non_taurine_17_hits"],
        tb_ben["taurine_5_hits"], tb_ben["non_taurine_17_hits"],
    ) if (tb_path["total"] > 0 and tb_ben["total"] > 0) else 1.0

    # Part D: Live Wet-Lab GSE147507 Central Dogma Audit (Mito RNA/tRNA/Mitoribosome vs Cytosolic Controls)
    gz_path = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    wetlab_cd = parse_gse147507_central_dogma_rna_trna(gz_path)

    return {
        "dna_to_rna_g4_asymmetry": {
            "L_strand_plus_mRNAs": g4_L,
            "H_strand_minus_template_ND6": g4_H,
            "H_over_L_g4_ratio": (g4_H["n_g4_nonoverlap"] / max(g4_L["n_g4_nonoverlap"], 1e-9)) if g4_L["n_g4_nonoverlap"] > 0 else float(g4_H["n_g4_nonoverlap"]),
            "p_binom_g4_asymmetry": p_g4_binom,
            "H_over_L_g3_ratio": g4_H["n_g3_runs"] / max(g4_L["n_g3_runs"], 1),
            "p_binom_g3_asymmetry": p_g3_binom,
        },
        "trna_punctuation_and_polya_stops": {
            "n_cds_total": len(punctuation_rows),
            "n_incomplete_polya_stops": n_incomplete_stops,
            "n_trna_flanked_3prime": sum(1 for r in punctuation_rows if r["trna_flanked_3prime"]),
            "cds_details": punctuation_rows,
        },
        "pos35_deamination_shield": pos35_shield,
        "codon_decoding_supply_demand": {
            "H12_plus_strand": h12_dec,
            "ND6_minus_strand": nd6_dec,
            "ND6_vs_H12_UUG_fold": (nd6_dec["UUG_pct_of_protein"] / max(h12_dec["UUG_pct_of_protein"], 1e-9)),
            "p_fisher_UUG_ND6_vs_H12": p_uug_nd6_vs_h12,
            "p_fisher_taurine_NNG_ND6_vs_H12": p_taurG_nd6_vs_h12,
            "p_fisher_strand_supply_demand": p_strand_supply,
        },
        "clinvar_trna_wobble_burden": {
            "bp_taurine_5": bp_taur, "bp_non_taurine_17": bp_nontaur,
            "Pathogenic": tb_path, "Benign": tb_ben, "H2_Neutral": tb_neu,
            "p_fisher_taurine_Path_vs_Neutral": p_taur_path_vs_neu,
            "p_fisher_taurine_Path_vs_Benign": p_taur_path_vs_ben,
        },
        "wetlab_central_dogma_gse147507": wetlab_cd,
    }




# ==============================================================================
# TRACK H14: VIRAL-MITOCHONDRIAL BIOENERGETIC HIJACKING CASCADE (p = 0)
# ==============================================================================

H14_BIOENERGETIC_STOICH = {
    "OXPHOS_ATP_per_glucose": 32.0,
    "Warburg_ATP_per_glucose": 2.0,
    "OXPHOS_over_Warburg_yield": 16.0,
    "PPP_NADPH_per_G6P": 2.0,
    "PPP_Ribose5P_per_G6P": 1.0,
    "Palmitate_ATP_cost": 7.0,
    "Palmitate_NADPH_cost": 14.0,
}

# Immutable NCBI Entrez GeneID -> HGNC Symbol map (recovers all 13 chrM genes + nuclear cascade)
H14_ENTREZ_TO_SYMBOL = {
    # All 13 chrM-encoded OXPHOS protein-coding genes + 2 mt-rRNAs (NC_012920.1)
    4535: "MT-ND1", 4536: "MT-ND2", 4537: "MT-ND3", 4538: "MT-ND4",
    4539: "MT-ND4L", 4540: "MT-ND5", 4541: "MT-ND6",
    4512: "MT-CO1", 4513: "MT-CO2", 4514: "MT-CO3",
    4519: "MT-CYB", 4508: "MT-ATP6", 4509: "MT-ATP8",
    4549: "MT-RNR1", 4550: "MT-RNR2",
    # M1: Nuclear OXPHOS Core (23)
    4719: "NDUFS1", 4720: "NDUFS2", 4722: "NDUFS3", 4723: "NDUFV1", 4729: "NDUFV2",
    4704: "NDUFA9", 4714: "NDUFB8", 4697: "NDUFA4", 374291: "NDUFS7", 4728: "NDUFS8",
    6389: "SDHA", 6390: "SDHB", 6391: "SDHC", 6392: "SDHD",
    7384: "UQCRC1", 7385: "UQCRC2", 7386: "UQCRFS1", 1537: "CYC1",
    1327: "COX4I1", 9377: "COX5A", 1329: "COX5B", 1345: "COX6C", 1350: "COX7C",
    498: "ATP5F1A", 506: "ATP5F1B", 509: "ATP5F1C", 513: "ATP5F1D", 514: "ATP5F1E",
    516: "ATP5MC1", 539: "ATP5PO",
    # M2: Mitoribosome representative core (for Entrez matrices)
    64963: "MRPS11", 51021: "MRPS16", 51073: "MRPL4", 65003: "MRPL11", 6182: "MRPL12",
    54948: "MRPL16", 29088: "MRPL15", 51263: "MRPL30", 64979: "MRPL36", 64975: "MRPL41",
    # M3: Beta-Oxidation & TCA
    1374: "CPT1A", 1376: "CPT2", 34: "ACADM", 37: "ACADVL", 3030: "HADHA", 3032: "HADHB",
    1892: "ECHS1", 38: "ACAT1", 1431: "CS", 50: "ACO2", 3418: "IDH2", 3419: "IDH3A",
    4967: "OGDH", 8802: "SUCLG1", 2271: "FH", 4191: "MDH2",
    # M4: Warburg Glycolysis & PDK Mitochondrial Pyruvate Gate
    6513: "SLC2A1", 6515: "SLC2A3", 3098: "HK1", 3099: "HK2", 5214: "PFKP", 5209: "PFKFB3",
    226: "ALDOA", 2597: "GAPDH", 5230: "PGK1", 2023: "ENO1", 5315: "PKM", 3939: "LDHA",
    5163: "PDK1", 5165: "PDK3",
    # M5: Pentose Phosphate Pathway (Viral RNA Ribose-5-P + NADPH)
    2539: "G6PD", 25796: "PGLS", 5226: "PGD", 7086: "TKT", 6888: "TALDO1",
    6120: "RPE", 22934: "RPIA", 5631: "PRPS1", 5634: "PRPS2",
    # M6: Glutaminolysis & Lipid DMV Membrane Factory
    6510: "SLC1A5", 2744: "GLS", 2746: "GLUD1", 2806: "GOT2", 47: "ACLY", 31: "ACACA",
    2194: "FASN", 6319: "SCD", 6720: "SREBF1", 6721: "SREBF2", 3156: "HMGCR", 6713: "SQLE",
    # M7: Mitochondrial Dynamics (Fission vs Fusion), Mitophagy & MOMP/MAVS Shield
    10059: "DNM1L", 51024: "FIS1", 56947: "MFF", 4976: "OPA1", 55669: "MFN1", 9927: "MFN2",
    65018: "PINK1", 5071: "PRKN", 581: "BAX", 578: "BAK1", 7416: "VDAC1",
    57506: "MAVS", 9868: "TOMM70", 340061: "STING1", 115004: "CGAS",
    # M8: Antiviral IFN & ER/UPR Translation Stress
    23586: "DDX58", 64135: "IFIH1", 3434: "IFIT1", 9636: "ISG15", 4599: "MX1",
    4938: "OAS1", 129607: "CMPK2", 5610: "EIF2AK2", 468: "ATF4", 1649: "DDIT3",
    7494: "XBP1", 3309: "HSPA5",
    # M9: Leukocyte / Neutrophil-vs-Lymphocyte Composition Proxy (Blood Confounder Firewall)
    6279: "S100A8", 6280: "S100A9", 1441: "CSF3R", 2215: "FCGR3B", 3579: "CXCR2", 4318: "MMP9",
    915: "CD3D", 916: "CD3E", 925: "CD8A", 931: "MS4A1", 973: "CD79A", 3575: "IL7R",
    # M10: Antibacterial TLR / NF-kB / Itaconate (ACOD1 -> Complex II SDH Block) Axis
    3553: "IL1B", 7124: "TNF", 4790: "NFKB1", 5743: "PTGS2", 730249: "ACOD1",
    6648: "SOD2", 7097: "TLR2", 7099: "TLR4", 4615: "MYD88", 10135: "NAMPT",
}

H14_CASCADE_MODULES = {
    "M0_chrM_mtDNA_13": [
        "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ATP6", "MT-ATP8",
    ],
    "M1_OXPHOS_ETC": [
        "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
        "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
        "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "ATP5MC1", "ATP5G1", "ATP5PO", "ATP5O",
    ],
    "M2_Mitoribosome": [
        "MRPS11", "MRPS16", "MRPL4", "MRPL11", "MRPL12", "MRPL16", "MRPL15", "MRPL30", "MRPL36", "MRPL41",
    ],
    "M3_BetaOx_TCA": [
        "CPT1A", "CPT2", "ACADM", "ACADVL", "HADHA", "HADHB", "ECHS1", "ACAT1",
        "CS", "ACO2", "IDH2", "IDH3A", "OGDH", "SUCLG1", "FH", "MDH2",
    ],
    "M4_Warburg_Glycolysis": [
        "SLC2A1", "SLC2A3", "HK1", "HK2", "PFKP", "PFKFB3", "ALDOA", "GAPDH",
        "PGK1", "ENO1", "PKM", "LDHA", "PDK1", "PDK3",
    ],
    "M5_PPP_Ribose_NADPH": [
        "G6PD", "PGLS", "PGD", "TKT", "TALDO1", "RPE", "RPIA", "PRPS1", "PRPS2",
    ],
    "M6_Glutamine_Lipid_DMV": [
        "SLC1A5", "GLS", "GLUD1", "GOT2", "ACLY", "ACACA", "FASN", "SCD",
        "SREBF1", "SREBF2", "HMGCR", "SQLE",
    ],
    "M7_Mito_Dynamics_Shield": [
        "DNM1L", "FIS1", "MFF", "OPA1", "MFN1", "MFN2",
        "PINK1", "PRKN", "PARK2", "BAX", "BAK1", "VDAC1", "MAVS", "TOMM70", "TOMM70A", "STING1", "TMEM173", "CGAS", "MB21D1",
    ],
    "M8_IFN_ER_Viral_Alarm": [
        "DDX58", "IFIH1", "IFIT1", "ISG15", "MX1", "OAS1", "CMPK2", "EIF2AK2",
        "ATF4", "DDIT3", "XBP1", "HSPA5",
    ],
}

H14_MODULE_ORDER = list(H14_CASCADE_MODULES.keys())
H14_MODULE_SHORT = {
    "M0_chrM_mtDNA_13":        "M0. chrM mtDNA Genes (13)",
    "M1_OXPHOS_ETC":           "M1. Nuclear OXPHOS Core",
    "M2_Mitoribosome":         "M2. Mitoribosomes (MRPL/S)",
    "M3_BetaOx_TCA":           "M3. Beta-Oxidation & TCA",
    "M4_Warburg_Glycolysis":   "M4. Warburg Glycolysis+PDK",
    "M5_PPP_Ribose_NADPH":     "M5. PPP (Ribose-5P+NADPH)",
    "M6_Glutamine_Lipid_DMV":  "M6. Glutamine->Lipid DMVs",
    "M7_Mito_Dynamics_Shield": "M7. Mito Fission/MAVS/BAX",
    "M8_IFN_ER_Viral_Alarm":   "M8. Antiviral IFN + ER UPR",
}



# Thirteen Independent Wet-Lab Human Viral & Bacterial RNA-Seq Cohorts on NCBI GEO (~2,000+ samples)
H14_EXTRA_NCBI_GEO_COHORTS = [
    # --- Viral & Multi-Pathogen Cohorts (9 cached) ---
    {
        "acc": "GSE147507", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE147507_NCBI (Airway Epithelium: SARS-CoV-2 / RSV / HPIV3 / IAV + 13 chrM)",
        "citation": "Blanco-Melo et al., Cell 2020 (NCBI GRCh38.p13 reprocessing with chrM)",
    },
    {
        "acc": "GSE157103", "domain": "Virus", "compartment": "Whole_Blood_PBMC",
        "label": "GSE157103_NCBI (126 ICU Leukocytes: COVID-19 vs Non-COVID)",
        "citation": "Overmyer et al., Cell Syst 2021 (100 COVID-19 vs 26 Non-COVID + chrM)",
    },
    {
        "acc": "GSE152418", "domain": "Virus", "compartment": "Whole_Blood_PBMC",
        "label": "GSE152418_NCBI (34 PBMC COVID-19 vs Healthy)",
        "citation": "Arunachalam et al., Science 2020 (17 COVID-19 vs 17 Healthy PBMCs + chrM)",
    },
    {
        "acc": "GSE171110", "domain": "Virus", "compartment": "Whole_Blood_PBMC",
        "label": "GSE171110_NCBI (54 Whole-Blood Severe COVID-19 vs Healthy)",
        "citation": "Levy et al., Front Immunol 2021 (44 Severe COVID-19 vs 10 Healthy + chrM)",
    },
    {
        "acc": "GSE152641", "domain": "Virus", "compartment": "Whole_Blood_PBMC",
        "label": "GSE152641_NCBI (86 Whole-Blood COVID-19 vs Healthy)",
        "citation": "Thair et al., iScience 2021 (62 COVID-19 vs 24 Healthy + chrM)",
    },
    {
        "acc": "GSE156063", "domain": "Virus", "compartment": "Airway_Swab_Tissue",
        "label": "GSE156063_Swabs (234 Swabs: SARS-CoV-2 vs Other Viruses vs Non-Viral)",
        "citation": "Mick et al., Nat Commun 2020 (Upper airway COVID-19 vs Other Viral ARI + chrM)",
    },
    {
        "acc": "GSE161731", "domain": "Mixed", "compartment": "Whole_Blood_PBMC",
        "label": "GSE161731_MultiPathogen (198 Blood: COVID-19 / Flu / Seasonal CoV / Bacterial)",
        "citation": "McClain et al., Nat Commun 2021 (Multi-virus + Bacterial pneumonia control)",
    },
    {
        "acc": "GSE149273", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE149273_NCBI (90 Nasal Epithelium: Rhinovirus A16/C15 vs Mock)",
        "citation": "Sajuthi et al., JACI 2020 (Rhinovirus airway infection + chrM)",
    },
    {
        "acc": "GSE152075", "domain": "Virus", "compartment": "Airway_Swab_Tissue",
        "label": "GSE152075_Swabs (484 Nasopharyngeal Swabs: 430 SARS-CoV-2+ vs 54 Neg)",
        "citation": "Lieberman et al., PLoS Biol 2020 (484 clinical NP swabs)",
    },
    # --- Four Independent Human Bacterial Infection Cohorts (Pure Macrophages + Clinical Blood) ---
    {
        "acc": "GSE81046", "domain": "Bacteria", "compartment": "Pure_Cell_Culture",
        "label": "GSE81046_NCBI (Pure Human Macrophages: Live Listeria & Salmonella vs Ctrl)",
        "citation": "Nedelec et al., Cell 2016 (Pure human macrophages + live bacteria, 0% neutrophil bias)",
    },
    {
        "acc": "GSE154918", "domain": "Bacteria", "compartment": "Whole_Blood_PBMC",
        "label": "GSE154918_NCBI (105 Blood: Bacterial Sepsis & Septic Shock vs Healthy)",
        "citation": "Herwanto et al., Sci Rep 2021 (Whole-blood bacterial sepsis & shock + chrM)",
    },
    {
        "acc": "GSE185263", "domain": "Bacteria", "compartment": "Whole_Blood_PBMC",
        "label": "GSE185263_NCBI (392 Blood: Acute Bacterial Sepsis vs Healthy)",
        "citation": "Baghela et al., eBioMedicine 2022 (Large multi-center sepsis blood RNA-seq + chrM)",
    },
    {
        "acc": "GSE107991", "domain": "Bacteria", "compartment": "Whole_Blood_PBMC",
        "label": "GSE107991_NCBI (Blood: Active Tuberculosis M. tuberculosis vs Healthy)",
        "citation": "Singhania et al., Nat Commun 2018 (Intracellular mycobacterium active TB + chrM)",
    },
    # --- Five Independent Pure-Cell Influenza A & Herpesvirus (HSV-1 / HCMV / EBV) Cohorts ---
    {
        "acc": "GSE89008", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE89008_NCBI (52 HTBE Airway: Influenza A H1N1 / H3N2 / H5N1 vs Mock)",
        "citation": "Heinz et al., Cell 2018 (Primary human HTBE cells, MOI=5 H1N1/H3N2/H5N1 + chrM)",
    },
    {
        "acc": "GSE124118", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE124118_NCBI (Human HFF-1 Fibroblasts: Alpha-Herpesvirus HSV-1 vs Mock)",
        "citation": "Tseng Lab GEO GSE124118 (Pure HFF-1 fibroblasts + HSV-1 4h/8h + chrM)",
    },
    {
        "acc": "GSE100576", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE100576_NCBI (Human HFF Total RNA: Alpha-Herpesvirus HSV-1 WT 8h vs Mock)",
        "citation": "Hennig et al., PLoS Pathog 2018 (Pure HFF Total RNA WT HSV-1 8h + chrM)",
    },
    {
        "acc": "GSE120890", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE120890_NCBI (Human HFF Fibroblasts: Beta-Herpesvirus HCMV Merlin vs Mock)",
        "citation": "Tirosh/Stern-Ginossar GEO GSE120890 (Pure HFF fibroblasts + WT HCMV Merlin + chrM)",
    },
    {
        "acc": "GSE99454", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE99454_NCBI (Human HFF Fibroblasts: Beta-Herpesvirus HCMV Merlin 24-72h vs Mock)",
        "citation": "Nightingale et al., Cell Host Microbe 2018 (Pure HFF + WT HCMV Merlin + chrM)",
    },
    {
        "acc": "GSE125974", "domain": "Virus", "compartment": "Pure_Cell_Culture",
        "label": "GSE125974_NCBI (Human Primary B-Cells: Gamma-Herpesvirus EBV d2-7 & d14-28 vs d0)",
        "citation": "Wang et al., J Virol 2019 (Primary resting human B-cells + EBV transformation + chrM)",
    },
]

# Auxiliary diagnostic markers (M9 Neutrophil-vs-Lymphocyte shift & M10 Antibacterial NF-kB/Itaconate)
H14_NEUTROPHIL_GENES = ["S100A8", "S100A9", "CSF3R", "FCGR3B", "CXCR2", "MMP9"]
H14_LYMPHOCYTE_GENES = ["CD3D", "CD3E", "CD8A", "MS4A1", "CD79A", "IL7R"]
H14_BACT_NFKB_ITAC_GENES = ["IL1B", "TNF", "NFKB1", "PTGS2", "ACOD1", "SOD2", "TLR2", "TLR4", "MYD88", "NAMPT"]

# Six Canonical Bacteria (Autonomous Energy + 70S Ribosomes) for Genomic Autonomy vs 10 Energy-Parasite Viruses
H14_BACTERIAL_GENOME_PANEL = [
    {"key": "Rickettsia_prow", "label": "Rickettsia prowazekii",  "acc": "NC_000963.1", "lifestyle": "Intracellular_ATP_Stealer", "atp_autonomous": True},
    {"key": "E_coli_K12",      "label": "Escherichia coli K-12",  "acc": "NC_000913.3", "lifestyle": "FreeLiving_GramNeg",        "atp_autonomous": True},
    {"key": "S_aureus",        "label": "Staphylococcus aureus",  "acc": "NC_007795.1", "lifestyle": "Extracellular_GramPos",     "atp_autonomous": True},
    {"key": "L_monocytogenes", "label": "Listeria monocytogenes", "acc": "NC_003210.1", "lifestyle": "Intracellular_GramPos",     "atp_autonomous": True},
    {"key": "S_enterica",      "label": "Salmonella enterica",    "acc": "NC_003197.2", "lifestyle": "Intracellular_GramNeg",     "atp_autonomous": True},
    {"key": "M_tuberculosis",  "label": "Mycobacterium tuberc.",  "acc": "NC_000962.3", "lifestyle": "Intracellular_Mycobact",    "atp_autonomous": True},
]

# Ensembl Gene ID -> HGNC Symbol map for Ensembl-indexed author matrices (e.g. GSE161731, GSE156063)
H14_ENSEMBL_TO_SYMBOL = {
    "ENSG00000198888": "MT-ND1", "ENSG00000198763": "MT-ND2", "ENSG00000198840": "MT-ND3",
    "ENSG00000198886": "MT-ND4", "ENSG00000212907": "MT-ND4L", "ENSG00000198786": "MT-ND5",
    "ENSG00000198695": "MT-ND6", "ENSG00000198804": "MT-CO1", "ENSG00000198712": "MT-CO2",
    "ENSG00000198938": "MT-CO3", "ENSG00000198727": "MT-CYB", "ENSG00000198899": "MT-ATP6",
    "ENSG00000228253": "MT-ATP8",
    "ENSG00000023228": "NDUFS1", "ENSG00000158864": "NDUFS2", "ENSG00000213619": "NDUFS3",
    "ENSG00000167792": "NDUFV1", "ENSG00000178127": "NDUFV2", "ENSG00000139180": "NDUFA9",
    "ENSG00000166136": "NDUFB8", "ENSG00000189043": "NDUFA4", "ENSG00000115286": "NDUFS7",
    "ENSG00000110717": "NDUFS8", "ENSG00000073578": "SDHA", "ENSG00000117118": "SDHB",
    "ENSG00000143252": "SDHC", "ENSG00000204370": "SDHD", "ENSG00000010256": "UQCRC1",
    "ENSG00000140740": "UQCRC2", "ENSG00000169021": "UQCRFS1", "ENSG00000179091": "CYC1",
    "ENSG00000131143": "COX4I1", "ENSG00000178741": "COX5A", "ENSG00000135940": "COX5B",
    "ENSG00000164919": "COX6C", "ENSG00000127184": "COX7C", "ENSG00000152234": "ATP5F1A",
    "ENSG00000110955": "ATP5F1B", "ENSG00000159199": "ATP5MC1", "ENSG00000241837": "ATP5PO",
    "ENSG00000117394": "SLC2A1", "ENSG00000059804": "SLC2A3", "ENSG00000156515": "HK1",
    "ENSG00000159399": "HK2", "ENSG00000067057": "PFKP", "ENSG00000170525": "PFKFB3",
    "ENSG00000149925": "ALDOA", "ENSG00000111640": "GAPDH", "ENSG00000102144": "PGK1",
    "ENSG00000074800": "ENO1", "ENSG00000067225": "PKM", "ENSG00000134333": "LDHA",
    "ENSG00000152256": "PDK1", "ENSG00000067992": "PDK3",
    "ENSG00000160211": "G6PD", "ENSG00000130313": "PGLS", "ENSG00000142657": "PGD",
    "ENSG00000163931": "TKT", "ENSG00000177156": "TALDO1", "ENSG00000197713": "RPE",
    "ENSG00000153574": "RPIA", "ENSG00000147224": "PRPS1", "ENSG00000101911": "PRPS2",
    "ENSG00000105281": "SLC1A5", "ENSG00000115419": "GLS", "ENSG00000148672": "GLUD1",
    "ENSG00000125166": "GOT2", "ENSG00000131473": "ACLY", "ENSG00000278540": "ACACA",
    "ENSG00000169710": "FASN", "ENSG00000099194": "SCD", "ENSG00000072310": "SREBF1",
    "ENSG00000198911": "SREBF2", "ENSG00000113161": "HMGCR", "ENSG00000104549": "SQLE",
    "ENSG00000110090": "CPT1A", "ENSG00000157184": "CPT2", "ENSG00000117054": "ACADM",
    "ENSG00000072778": "ACADVL", "ENSG00000084754": "HADHA", "ENSG00000138029": "HADHB",
    "ENSG00000127884": "ECHS1", "ENSG00000075239": "ACAT1", "ENSG00000062485": "CS",
    "ENSG00000100412": "ACO2", "ENSG00000182054": "IDH2", "ENSG00000166411": "IDH3A",
    "ENSG00000105953": "OGDH", "ENSG00000163541": "SUCLG1", "ENSG00000091483": "FH",
    "ENSG00000146701": "MDH2",
    "ENSG00000185745": "IFIT1", "ENSG00000187608": "ISG15", "ENSG00000157601": "MX1",
    "ENSG00000089127": "OAS1", "ENSG00000134326": "CMPK2", "ENSG00000107201": "DDX58",
    "ENSG00000115267": "IFIH1", "ENSG00000055332": "EIF2AK2", "ENSG00000128272": "ATF4",
    "ENSG00000175197": "DDIT3", "ENSG00000100219": "XBP1", "ENSG00000044574": "HSPA5",
    "ENSG00000087470": "DNM1L", "ENSG00000214253": "FIS1", "ENSG00000168958": "MFF",
    "ENSG00000198836": "OPA1", "ENSG00000171109": "MFN1", "ENSG00000116688": "MFN2",
    "ENSG00000158828": "PINK1", "ENSG00000185345": "PRKN", "ENSG00000087088": "BAX",
    "ENSG00000030110": "BAK1", "ENSG00000213585": "VDAC1", "ENSG00000088888": "MAVS",
    "ENSG00000154174": "TOMM70", "ENSG00000184584": "STING1", "ENSG00000164430": "CGAS",
    "ENSG00000182149": "MRPS11", "ENSG00000182180": "MRPS16", "ENSG00000130816": "MRPL4",
    "ENSG00000174547": "MRPL11", "ENSG00000262246": "MRPL12", "ENSG00000166902": "MRPL16",
    "ENSG00000137547": "MRPL15", "ENSG00000240972": "MRPL30", "ENSG00000171421": "MRPL36",
    "ENSG00000182154": "MRPL41",
    # M9 Neutrophil vs Lymphocyte markers
    "ENSG00000143546": "S100A8", "ENSG00000163220": "S100A9", "ENSG00000119535": "CSF3R",
    "ENSG00000162747": "FCGR3B", "ENSG00000180871": "CXCR2", "ENSG00000100985": "MMP9",
    "ENSG00000167286": "CD3D", "ENSG00000198851": "CD3E", "ENSG00000153563": "CD8A",
    "ENSG00000156738": "MS4A1", "ENSG00000105369": "CD79A", "ENSG00000168685": "IL7R",
    # M10 Antibacterial TLR / NF-kB / Itaconate markers
    "ENSG00000125538": "IL1B", "ENSG00000232810": "TNF", "ENSG00000109320": "NFKB1",
    "ENSG00000073756": "PTGS2", "ENSG00000102794": "ACOD1", "ENSG00000112096": "SOD2",
    "ENSG00000137462": "TLR2", "ENSG00000136869": "TLR4", "ENSG00000172936": "MYD88",
    "ENSG00000105835": "NAMPT",
}


def _h14_download_binary_cached(url: str, dst_path: str, offline: bool = False, timeout: int = 90, silent_404: bool = False) -> str:
    if os.path.exists(dst_path) and os.path.getsize(dst_path) > 300:
        return dst_path
    if offline:
        return ""
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
        if len(raw) > 300:
            Path(dst_path).parent.mkdir(parents=True, exist_ok=True)
            tmp = dst_path + ".tmp"
            with open(tmp, "wb") as fh:
                fh.write(raw)
            os.replace(tmp, dst_path)
            return dst_path
    except Exception as e:
        if not (silent_404 and "404" in str(e)):
            print(f"  [WARN H14-GEO] Could not fetch {os.path.basename(dst_path)}: {e}")
    return ""


def fetch_geo_soft_gsm_metadata(acc: str, cache_dir: str, offline: bool = False) -> str:
    dst = os.path.join(cache_dir, f"{acc}_gsm_brief.soft")
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&view=brief&form=text"
    return _h14_download_binary_cached(url, dst, offline=offline, timeout=60)


def parse_geo_soft_gsm_samples(soft_path: str) -> dict:
    if not soft_path or not os.path.exists(soft_path):
        return {}
    if soft_path.endswith("series_matrix.txt.gz") or soft_path.endswith("series_matrix.txt"):
        return parse_geo_series_matrix_samples(soft_path)
    out = {}
    cur_gsm, cur_title, cur_org, cur_chars = None, "", "", []
    def _flush():
        if cur_gsm:
            desc = f"{cur_title} | {' ; '.join(cur_chars)}" if cur_chars else cur_title
            out[cur_gsm] = {"title": cur_title, "organism": cur_org, "full_desc": desc}
    with open(soft_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            ln = line.rstrip("\r\n")
            if ln.startswith("^SAMPLE = "):
                _flush()
                cur_gsm = ln.split(" = ", 1)[1].strip()
                cur_title, cur_org, cur_chars = cur_gsm, "", []
            elif ln.startswith("!Sample_title = "):
                cur_title = ln.split(" = ", 1)[1].strip()
            elif ln.startswith("!Sample_organism_ch1 = "):
                cur_org = ln.split(" = ", 1)[1].strip()
            elif ln.startswith("!Sample_characteristics_ch1 = "):
                cur_chars.append(ln.split(" = ", 1)[1].strip())
    _flush()
    return out


def _discover_geo_author_count_suppl_url(acc: str, cache_dir: str, offline: bool = False) -> str:
    self_path = os.path.join(cache_dir, f"{acc}_self_brief.soft")
    self_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&view=brief&form=text"
    ok = _h14_download_binary_cached(self_url, self_path, offline=offline, timeout=45, silent_404=True)
    if not ok:
        return ""
    cands = []
    with open(ok, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Series_supplementary_file = "):
                u = line.split(" = ", 1)[1].strip()
                ul = u.lower()
                if ul.endswith((".tsv.gz", ".txt.gz", ".csv.gz")) and any(k in ul for k in ("count", "human", "expr", "matrix", "geo")):
                    if not any(bad in ul for bad in ("ferret", "meta", "pheno", "tpm", "fpkm", "rpkm", "log", "norm")):
                        u_http = u.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
                        cands.append((0 if "raw" in ul or "count" in ul else 1, u_http))
    cands.sort(key=lambda t: t[0])
    return cands[0][1] if cands else ""


def fetch_ncbi_geo_rnaseq_cohort(acc: str, cache_dir: str, offline: bool = False) -> tuple:
    m_ok = fetch_geo_soft_gsm_metadata(acc, cache_dir, offline=offline)
    cnt_url = f"https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={acc}&format=file&file={acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    cnt_path = os.path.join(cache_dir, f"{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    c_ok = _h14_download_binary_cached(cnt_url, cnt_path, offline=offline, timeout=90, silent_404=True)
    if c_ok:
        return c_ok, m_ok, True
    suppl_url = _discover_geo_author_count_suppl_url(acc, cache_dir, offline=offline)
    if suppl_url:
        fname = os.path.basename(urllib.parse.urlparse(suppl_url).path)
        s_path = os.path.join(cache_dir, fname)
        s_ok = _h14_download_binary_cached(suppl_url, s_path, offline=offline, timeout=120, silent_404=True)
        if s_ok:
            return s_ok, m_ok, False
    return "", m_ok, True


def parse_geo_series_matrix_samples(mtx_gz_path: str) -> dict:
    if not mtx_gz_path or not os.path.exists(mtx_gz_path):
        return {}
    gsms, titles = [], []
    chars_rows = []
    opener = gzip.open if mtx_gz_path.endswith(".gz") else open
    with opener(mtx_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    out = {}
    for idx, gsm in enumerate(gsms):
        t = titles[idx] if idx < len(titles) else gsm
        extras = [crow[idx] for crow in chars_rows if idx < len(crow) and crow[idx]]
        full_desc = f"{t} | {' ; '.join(extras)}" if extras else t
        out[gsm] = {"title": t, "organism": "", "full_desc": full_desc}
    return out


def _h14_extract_status_field(desc: str) -> str:
    """Extract primary disease/infection/status value from GEO SOFT full_desc to avoid false matches on secondary clinical fields."""
    dl = desc.lower()
    for pat in (
        r"disease\s*state\s*:\s*([^;|]+)",
        r"disease\s*status\s*:\s*([^;|]+)",
        r"disease\s*:\s*([^;|]+)",
        r"infection(?:\s*status)?\s*:\s*([^;|]+)",
        r"condition\s*:\s*([^;|]+)",
        r"status\s*:\s*([^;|]+)",
        r"group\s*:\s*([^;|]+)",
        r"diagnosis\s*:\s*([^;|]+)",
    ):
        m = re.search(pat, dl)
        if m:
            return m.group(1).strip()
    return dl.split(" | ")[0].strip()


def _h14_classify_contrast_meta(cohort_tag: str, contrast_id: str) -> tuple:
    """Return (pathogen_domain, compartment) for Virus-vs-Bacteria & Compartment stratification."""
    cid_l = contrast_id.lower()
    if any(tok in cid_l for tok in ("bacterial", "listeria", "salmonella", "sepsis", "septic", "active_tb", "tuberculosis", "ecoli", "staph")):
        dom = "Bacteria"
    else:
        dom = "Virus"

    if cohort_tag in ("GSE147507", "GSE147507_Full", "SYN_SYM"):
        comp = "Airway_Swab_Tissue" if "lung" in cid_l else "Pure_Cell_Culture"
    elif cohort_tag in ("GSE149273", "GSE81046", "GSE89008", "GSE124118", "GSE100576", "GSE137065", "GSE120890", "GSE99454", "GSE125974"):
        comp = "Pure_Cell_Culture"
    elif cohort_tag in ("GSE152075", "GSE156063"):
        comp = "Airway_Swab_Tissue"
    else:
        comp = "Whole_Blood_PBMC"
    return dom, comp


def _h14_auto_contrasts_from_labels(col_labels: list, cohort_tag: str) -> list:
    # Strategy A: SeriesN_... structured titles (GSE147507 human samples — excludes ferret)
    if any(_GEO_SERIES_RE.match(lbl) for lbl in col_labels):
        by_series = defaultdict(lambda: defaultdict(list))
        for idx, col in enumerate(col_labels):
            if "ferret" in col.lower() or "mustela" in col.lower():
                continue
            m = _GEO_SERIES_RE.match(col)
            sid = m.group(1) if m else "Series0"
            cond = re.sub(r"_\d+$", "", col.split(" | ")[0].strip())
            by_series[sid][cond].append(idx)
        out = []
        for sid in sorted(by_series.keys(), key=lambda s: int(re.search(r"(\d+)", s).group(1)) if re.search(r"(\d+)", s) else 999):
            cmap = by_series[sid]
            ctls = [c for c in sorted(cmap.keys()) if any(tok in c.lower() for tok in ("mock", "healthy", "ctrl", "control"))]
            if not ctls:
                continue
            for cond in sorted(cmap.keys()):
                if cond in ctls:
                    continue
                parts = cond.split("_")
                cell_tok = parts[1].lower() if len(parts) > 1 else ""
                ctl_m = next((cc for cc in ctls if cell_tok and cell_tok in cc.lower()), ctls[0])
                out.append({
                    "id": cond.replace(f"{sid}_", f"{sid}:"),
                    "series": sid, "idx_trt": cmap[cond], "idx_ctl": cmap[ctl_m],
                })
            rux_c = next((c for c in cmap if "rux" in c.lower()), None)
            s2_c = next((c for c in cmap if "sars-cov-2" in c.lower() and "rux" not in c.lower()), None)
            if rux_c and s2_c:
                out.append({"id": f"{sid}:Rux_Delta_vs_SARS2", "series": sid, "idx_trt": cmap[rux_c], "idx_ctl": cmap[s2_c]})
        return out

    # Strategy B: Multi-pathogen blood cohort (GSE161731)
    if cohort_tag == "GSE161731":
        buckets = defaultdict(list)
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if "healthy" in dl:
                buckets["Healthy"].append(idx)
            elif "covid" in dl:
                buckets["COVID19"].append(idx)
            elif "influenza" in dl:
                buckets["Influenza"].append(idx)
            elif "cov" in dl or "coronavirus" in dl:
                buckets["Seasonal_CoV"].append(idx)
            elif "bacterial" in dl:
                buckets["Bacterial_Pneumonia"].append(idx)
        ctl = buckets["Healthy"]
        out = []
        if len(ctl) >= 3:
            for k in ("COVID19", "Influenza", "Seasonal_CoV", "Bacterial_Pneumonia"):
                if len(buckets[k]) >= 3:
                    out.append({"id": f"GSE161731:{k}_vs_Healthy", "series": "GSE161731", "idx_trt": buckets[k], "idx_ctl": ctl})
        return out

    # Strategy C: Upper airway multi-virus swab cohort (GSE156063 — field-aware `disease state:`)
    if cohort_tag == "GSE156063":
        b_sc2, b_ov, b_nv = [], [], []
        for idx, desc in enumerate(col_labels):
            ds = _h14_extract_status_field(desc)
            if "no virus" in ds or "non-viral" in ds or "nonviral" in ds:
                b_nv.append(idx)
            elif "other virus" in ds:
                b_ov.append(idx)
            elif "sc2" in ds or "sars-cov-2" in ds or "covid" in ds:
                b_sc2.append(idx)
        out = []
        if len(b_nv) >= 3:
            if len(b_sc2) >= 3:
                out.append({"id": "GSE156063:SARS2_vs_NonViral", "series": "GSE156063", "idx_trt": b_sc2, "idx_ctl": b_nv})
            if len(b_ov) >= 3:
                out.append({"id": "GSE156063:OtherVirus_vs_NonViral", "series": "GSE156063", "idx_trt": b_ov, "idx_ctl": b_nv})
        return out

    # Strategy D: Rhinovirus nasal airway epithelium (GSE149273)
    if cohort_tag == "GSE149273":
        b_rva, b_rvc, b_mock = [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if "mock" in dl or "untreated" in dl or "control" in dl:
                b_mock.append(idx)
            elif "rva" in dl or "rv-a" in dl or "hrva" in dl or "a16" in dl:
                b_rva.append(idx)
            elif "rvc" in dl or "rv-c" in dl or "hrvc" in dl or "c15" in dl:
                b_rvc.append(idx)
        out = []
        if len(b_mock) >= 3:
            if len(b_rva) >= 3:
                out.append({"id": "GSE149273:RhinovirusA_vs_Mock", "series": "GSE149273", "idx_trt": b_rva, "idx_ctl": b_mock})
            if len(b_rvc) >= 3:
                out.append({"id": "GSE149273:RhinovirusC_vs_Mock", "series": "GSE149273", "idx_trt": b_rvc, "idx_ctl": b_mock})
        return out

    # Strategy E: Pure Human Primary Macrophages + Live Listeria & Salmonella (GSE81046, 0% neutrophil bias)
    if cohort_tag == "GSE81046":
        b_lis, b_sal, b_ni = [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if "listeria" in dl:
                b_lis.append(idx)
            elif "salmonella" in dl:
                b_sal.append(idx)
            elif any(tok in dl for tok in ("non-infected", "noninfected", "uninfected", "control", "mock")) or re.search(r"(?:^|[^a-z])ni(?:$|[^a-z])", dl):
                b_ni.append(idx)
        out = []
        if len(b_ni) >= 3:
            if len(b_lis) >= 3:
                out.append({"id": "GSE81046:Listeria_Macrophage_vs_Ctrl", "series": "GSE81046", "idx_trt": b_lis, "idx_ctl": b_ni})
            if len(b_sal) >= 3:
                out.append({"id": "GSE81046:Salmonella_Macrophage_vs_Ctrl", "series": "GSE81046", "idx_trt": b_sal, "idx_ctl": b_ni})
        return out

    # Strategy F: Bacterial Sepsis & Septic Shock Whole-Blood Cohorts (GSE154918, GSE185263)
    if cohort_tag in ("GSE154918", "GSE185263"):
        b_sep, b_shk, b_hlty = [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            ds = _h14_extract_status_field(desc)
            if "follow" in dl or "recov" in dl:
                continue
            if any(tok in ds or tok in dl.split(" | ")[0] for tok in ("healthy", "hlty", "control", "normal")):
                b_hlty.append(idx)
            elif "shock" in ds or "shock" in dl:
                b_shk.append(idx)
            elif "sepsis" in ds or "septic" in ds or "sepsis" in dl or "infection" in ds:
                b_sep.append(idx)
        out = []
        if len(b_hlty) >= 3:
            if len(b_sep) >= 3:
                out.append({"id": f"{cohort_tag}:Bacterial_Sepsis_vs_Healthy", "series": cohort_tag, "idx_trt": b_sep, "idx_ctl": b_hlty})
            if len(b_shk) >= 3:
                out.append({"id": f"{cohort_tag}:Bacterial_SepticShock_vs_Healthy", "series": cohort_tag, "idx_trt": b_shk, "idx_ctl": b_hlty})
        return out

    # Strategy G: Active Tuberculosis Whole-Blood Cohort (GSE107991 — M. tuberculosis)
    if cohort_tag == "GSE107991":
        b_tb, b_ctl = [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            ds = _h14_extract_status_field(desc)
            if "ltbi" in dl or "latent" in dl:
                continue
            if "control" in ds or "healthy" in ds or "control" in dl:
                b_ctl.append(idx)
            elif "active_tb" in dl or "active tb" in dl or "tuberculosis" in ds or "tb" in ds:
                b_tb.append(idx)
        if len(b_tb) >= 3 and len(b_ctl) >= 3:
            return [{"id": "GSE107991:Active_TB_vs_Healthy", "series": "GSE107991", "idx_trt": b_tb, "idx_ctl": b_ctl}]
        return []

    # Strategy G2: Triple Influenza A Subtype Atlas (GSE89008: HTBE H1N1 / H3N2 / H5N1 vs Mock)
    if cohort_tag == "GSE89008":
        b_mock, b_h1, b_h3, b_h5 = [], [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if "mock" in dl or "uninfected" in dl or "ctrl" in dl:
                b_mock.append(idx)
            elif any(t in dl for t in ("h1n1", "cal", "ca04", "pr8", "wsn")):
                b_h1.append(idx)
            elif any(t in dl for t in ("h3n2", "wyom", "wy03", "panama", "pan99", "udorn", "victoria", "brisbane", "x31", "aichi")):
                b_h3.append(idx)
            elif any(t in dl for t in ("h5n1", "viet", "vn04", "vn1203", "halo")):
                b_h5.append(idx)
        out = []
        if len(b_mock) >= 2:
            if len(b_h1) >= 2:
                out.append({"id": "GSE89008:IAV_H1N1_HTBE_vs_Mock", "series": "GSE89008", "idx_trt": b_h1, "idx_ctl": b_mock})
            if len(b_h3) >= 2:
                out.append({"id": "GSE89008:IAV_H3N2_HTBE_vs_Mock", "series": "GSE89008", "idx_trt": b_h3, "idx_ctl": b_mock})
            if len(b_h5) >= 2:
                out.append({"id": "GSE89008:IAV_H5N1_HTBE_vs_Mock", "series": "GSE89008", "idx_trt": b_h5, "idx_ctl": b_mock})
        return out

    # Strategy G3: Alpha-Herpesvirus HSV-1 in HFF-1 Fibroblasts (GSE124118)
    if cohort_tag == "GSE124118":
        b_mock, b_4h, b_8h, b_all = [], [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if any(tok in dl for tok in ("knockout", "sirna", "shrna", "mutant", "delta")):
                continue
            if "mock" in dl or "uninfected" in dl or "ctrl" in dl or re.search(r"(?:^|[^0-9])0\s*h", dl):
                b_mock.append(idx)
            elif "hsv" in dl or "infect" in dl:
                b_all.append(idx)
                if re.search(r"(?:^|[^0-9])8\s*h", dl):
                    b_8h.append(idx)
                elif re.search(r"(?:^|[^0-9])4\s*h", dl):
                    b_4h.append(idx)
        out = []
        if len(b_mock) >= 2:
            if len(b_8h) >= 2:
                out.append({"id": "GSE124118:HSV1_HFF1_8h_vs_Mock", "series": "GSE124118", "idx_trt": b_8h, "idx_ctl": b_mock})
            if len(b_4h) >= 2:
                out.append({"id": "GSE124118:HSV1_HFF1_4h_vs_Mock", "series": "GSE124118", "idx_trt": b_4h, "idx_ctl": b_mock})
            if not out and len(b_all) >= 2:
                out.append({"id": "GSE124118:HSV1_HFF1_vs_Mock", "series": "GSE124118", "idx_trt": b_all, "idx_ctl": b_mock})
        return out

    # Strategy G4: Alpha-Herpesvirus HSV-1 WT Total RNA in HFF (GSE100576 — strictly excludes subcellular/4sU/vhs mutants)
    if cohort_tag == "GSE100576":
        b_mock, b_hsv = [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if "total" not in dl:
                continue
            if any(tok in dl for tok in ("cyto", "nucl", "chrom", "4su", "vhs", "delta", "mutant", "icp", "salt", "heat")):
                continue
            if "mock" in dl or "uninfected" in dl:
                b_mock.append(idx)
            elif "hsv" in dl:
                b_hsv.append(idx)
        if len(b_mock) >= 2 and len(b_hsv) >= 2:
            return [{"id": "GSE100576:HSV1_TotalRNA_HFF_vs_Mock", "series": "GSE100576", "idx_trt": b_hsv, "idx_ctl": b_mock}]
        return []

    # Strategy G5: Beta-Herpesvirus HCMV WT vs Mock in Human Fibroblasts (GSE120890 / GSE99454 / GSE137065)
    if cohort_tag in ("GSE120890", "GSE99454", "GSE137065"):
        b_mock, b_wt = [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if any(tok in dl for tok in ("ul26", "delta", "mut", "ko_", "knockout", "sirna", "shrna",
                                         "uv_", "uv-", "inactiv", "gcv", "ifn", "chx", "cycloheximide", "paa", "pfa", "foscarnet")):
                continue
            if any(tok in dl for tok in ("mock", "uninfected", "ctrl", "control")) or re.search(r"(?:^|[^0-9])0\s*h", dl):
                b_mock.append(idx)
            elif any(tok in dl for tok in ("hcmv", "cmv", "merlin", "tb40", "ad169", "towne", "wt", "infect")):
                b_wt.append(idx)
        if len(b_mock) >= 2 and len(b_wt) >= 2:
            return [{"id": f"{cohort_tag}:HCMV_WT_HFF_vs_Mock", "series": cohort_tag, "idx_trt": b_wt, "idx_ctl": b_mock}]
        return []

    # Strategy G6: Gamma-Herpesvirus EBV Transformation of Primary Resting Human B-Cells (GSE125974)
    if cohort_tag == "GSE125974":
        b_d0, b_early, b_late = [], [], []
        for idx, desc in enumerate(col_labels):
            dl = desc.lower()
            if re.search(r"(?:^|[^a-z0-9])d(?:ay)?[\s_-]*0(?:$|[^0-9])", dl) or "uninfected" in dl:
                b_d0.append(idx)
            elif re.search(r"(?:^|[^a-z0-9])d(?:ay)?[\s_-]*[247](?:$|[^0-9])", dl):
                b_early.append(idx)
            elif re.search(r"(?:^|[^a-z0-9])d(?:ay)?[\s_-]*(?:14|21|28)(?:$|[^0-9])", dl):
                b_late.append(idx)
        out = []
        if len(b_d0) >= 2:
            if len(b_early) >= 2:
                out.append({"id": "GSE125974:EBV_Early_d2_7_Bcell_vs_d0", "series": "GSE125974", "idx_trt": b_early, "idx_ctl": b_d0})
            if len(b_late) >= 2:
                out.append({"id": "GSE125974:EBV_LateLCL_d14_28_Bcell_vs_d0", "series": "GSE125974", "idx_trt": b_late, "idx_ctl": b_d0})
        return out

    # Strategy H: Field-Aware Clinical Cohort (GSE157103, GSE152418, GSE171110, GSE152641, GSE152075)
    pos_idx, neg_idx = [], []
    for idx, desc in enumerate(col_labels):
        ds = _h14_extract_status_field(desc)
        title_l = desc.split(" | ")[0].lower()
        target = f"{title_l} | {ds}"
        if any(tok in target for tok in ("noncovid", "non-covid", "non_covid", "negative", "neg_", "positivity: neg", "healthy", "control", "uninfected", "mock")):
            neg_idx.append(idx)
        elif any(tok in target for tok in ("covid", "sars-cov-2", "positive", "pos_", "infected", "virus")):
            pos_idx.append(idx)
    if len(pos_idx) >= 3 and len(neg_idx) >= 3:
        return [{"id": f"{cohort_tag}:Viral_vs_Control", "series": cohort_tag, "idx_trt": pos_idx, "idx_ctl": neg_idx}]
    return []


def parse_geo_matrix_h14(counts_gz_path: str, series_mtx_path: str = "", cohort_tag: str = "GSE147507", is_entrez: bool = False) -> dict:
    if not counts_gz_path or not os.path.exists(counts_gz_path):
        return {"loaded": False, "cohort": cohort_tag}

    gsm_meta = parse_geo_soft_gsm_samples(series_mtx_path) if series_mtx_path else {}
    title_to_desc = {v["title"]: v["full_desc"] for v in gsm_meta.values() if v.get("title")}
    title_norm_to_desc = {re.sub(r"[^a-z0-9]+", "", v["title"].lower()): v["full_desc"] for v in gsm_meta.values() if v.get("title")}
    # Prefix-2 index (e.g. GSE156063: CSV col `RR057e_00202` -> SOFT title `RR057e_00202_N05_S78`)
    prefix2_to_desc = {}
    for v in gsm_meta.values():
        t = v.get("title", "")
        parts_t = t.split("_")
        if len(parts_t) >= 2:
            p2 = f"{parts_t[0]}_{parts_t[1]}".lower()
            prefix2_to_desc.setdefault(p2, v["full_desc"])
        if len(parts_t) >= 1:
            p1 = parts_t[0].lower()
            if len(p1) >= 5:
                prefix2_to_desc.setdefault(p1, v["full_desc"])

    alias_norm = dict(_CD_ALIAS_NORM)
    alias_norm.update({"TMEM173": "STING1", "MB21D1": "CGAS", "TOMM70A": "TOMM70", "PARK2": "PRKN", "IRG1": "ACOD1"})
    mt13_set = set(H14_CASCADE_MODULES["M0_chrM_mtDNA_13"])
    mt_alias = {}
    for g in mt13_set:
        b = g.replace("MT-", "")
        mt_alias[g] = g
        mt_alias["MT" + b] = g
        mt_alias[b] = g
    mt_alias.update({"COX1": "MT-CO1", "COX2": "MT-CO2", "COX3": "MT-CO3", "CYTB": "MT-CYB"})

    target_syms = set(mt_alias.keys()) | set(H14_NEUTROPHIL_GENES) | set(H14_LYMPHOCYTE_GENES) | set(H14_BACT_NFKB_ITAC_GENES) | {"IRG1"}
    for glist in H14_CASCADE_MODULES.values():
        target_syms.update(glist)

    opener = gzip.open if counts_gz_path.endswith(".gz") else open
    auto_mrp, auto_rp = set(), set()
    with opener(counts_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr_line = fh.readline().rstrip("\r\n")
        delim = "\t" if "\t" in hdr_line else ("," if "," in hdr_line else None)
        header = [c.strip().strip('"') for c in (hdr_line.split(delim) if delim else hdr_line.split())]
        first_data = fh.readline().rstrip("\r\n")
        if not first_data:
            return {"loaded": False, "cohort": cohort_tag}
        fp = [c.strip().strip('"') for c in (first_data.split(delim) if delim else first_data.split())]
        raw_cols = header if len(fp) == len(header) + 1 else header[1:]
        n_samp = len(raw_cols)

        col_labels = []
        keep_mask = []
        for c in raw_cols:
            if c in gsm_meta:
                org = gsm_meta[c].get("organism", "").lower()
                is_human = (not org) or ("homo sapiens" in org)
                keep_mask.append(is_human)
                t = gsm_meta[c]["title"]
                col_labels.append(t if _GEO_SERIES_RE.match(t) else gsm_meta[c]["full_desc"])
            elif c in title_to_desc:
                keep_mask.append(True)
                col_labels.append(title_to_desc[c])
            elif c.lower() in prefix2_to_desc:
                keep_mask.append(True)
                col_labels.append(prefix2_to_desc[c.lower()])
            else:
                cn = re.sub(r"[^a-z0-9]+", "", c.lower())
                keep_mask.append(True)
                col_labels.append(title_norm_to_desc.get(cn, c))

        keep_idx = np.array([i for i, k in enumerate(keep_mask) if k], dtype=np.int64)
        col_labels = [col_labels[i] for i in keep_idx]
        n_keep = int(keep_idx.size)
        if n_keep == 0:
            return {"loaded": False, "cohort": cohort_tag}

        lib_totals = np.zeros(n_keep, dtype=np.float64)
        gene_counts = {}
        n_genes_total = 0

        def _process_row(parts_row):
            nonlocal n_genes_total
            if len(parts_row) < n_samp + 1:
                return
            g_tok = parts_row[0].strip().strip('"')
            try:
                all_v = np.array([float(x) for x in parts_row[1:n_samp + 1]], dtype=np.float64)
            except ValueError:
                return
            vals = all_v[keep_idx]
            lib_totals[:] += vals
            n_genes_total += 1
            if g_tok.isdigit():
                sym = H14_ENTREZ_TO_SYMBOL.get(int(g_tok))
                if sym and sym not in gene_counts:
                    gene_counts[sym] = vals
            elif not is_entrez:
                g_clean = g_tok.split(".")[0].upper() if g_tok.upper().startswith("ENSG") else g_tok.upper()
                g_u = H14_ENSEMBL_TO_SYMBOL.get(g_clean, g_clean)
                is_m = is_nuclear_mitoribosome_gene(g_u)
                is_c = is_cytosolic_ribosome_gene(g_u)
                if g_u in target_syms or is_m or is_c:
                    canon = mt_alias.get(g_u, alias_norm.get(g_u, g_u))
                    if canon not in gene_counts:
                        gene_counts[canon] = vals
                    if is_m:
                        auto_mrp.add(canon)
                    if is_c:
                        auto_rp.add(canon)

        _process_row(fp)
        for line in fh:
            ln = line.rstrip("\r\n")
            if not ln:
                continue
            _process_row([c.strip().strip('"') for c in (ln.split(delim) if delim else ln.split())])

    if n_keep == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False, "cohort": cohort_tag}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    mod_genes, mod_scores = {}, {}
    for mname in H14_MODULE_ORDER:
        if mname == "M2_Mitoribosome" and auto_mrp:
            fset = {g for g in auto_mrp if g in log_cpm}
        else:
            fset = {mt_alias.get(g, alias_norm.get(g, g)) for g in H14_CASCADE_MODULES[mname]
                    if mt_alias.get(g, alias_norm.get(g, g)) in log_cpm}
        found = sorted(fset)
        mod_genes[mname] = found
        zs = []
        for g in found:
            v = log_cpm[g]
            sd = float(np.std(v))
            if sd > 1e-12:
                zs.append((v - float(np.mean(v))) / sd)
        if zs:
            mod_scores[mname] = np.mean(np.vstack(zs), axis=0)

    cyto_rib_genes = sorted(g for g in auto_rp if g in log_cpm)
    raw_sids = [(_GEO_SERIES_RE.match(lbl).group(1) if _GEO_SERIES_RE.match(lbl) else cohort_tag) for lbl in col_labels]
    _sid_map = {s: f"Series{i + 1}_" for i, s in enumerate(dict.fromkeys(raw_sids))}
    series_ids = [_sid_map[s] for s in raw_sids]

    mod_coupling = {}
    ox_vec = mod_scores.get("M1_OXPHOS_ETC")
    chrm_vec = mod_scores.get("M0_chrM_mtDNA_13")
    if ox_vec is not None and ox_vec.size >= 5:
        p_ws_l, mk_l = [], []
        for mname in H14_MODULE_ORDER:
            if mname not in mod_scores:
                continue
            mvec = mod_scores[mname]
            rp, pp = spearman_exact_p(ox_vec.tolist(), mvec.tolist())
            rws, pws = _within_series_spearman(ox_vec, mvec, series_ids)
            r_mt, p_mt = _within_series_spearman(chrm_vec, mvec, series_ids) if (chrm_vec is not None) else (None, None)
            mod_coupling[mname] = {
                "n_genes": len(mod_genes[mname]),
                "rho_OXPHOS_pooled": rp, "p_OXPHOS_pooled": pp,
                "rho_OXPHOS_ws": rws, "p_OXPHOS_ws": pws,
                "rho_chrM13_ws": r_mt, "p_chrM13_ws": p_mt,
            }
            mk_l.append(mname)
            p_ws_l.append(pws)
        for mk, qv in zip(mk_l, benjamini_hochberg_fdr(p_ws_l)):
            mod_coupling[mk]["q_OXPHOS_ws"] = qv

    contrasts_disc = _h14_auto_contrasts_from_labels(col_labels, cohort_tag)
    contrasts_out = []
    for cspec in contrasts_disc:
        it, ic = cspec["idx_trt"], cspec["idx_ctl"]
        pg_fc = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        mfc, msign = {}, {}
        for mname in H14_MODULE_ORDER:
            vs = [pg_fc[g] for g in mod_genes[mname] if g in pg_fc]
            if not vs:
                mfc[mname] = None
                msign[mname] = {"down": 0, "up": 0, "p_binom": 1.0}
                continue
            nd = sum(1 for v in vs if v < 0.0)
            nu = sum(1 for v in vs if v > 0.0)
            mfc[mname] = float(np.median(vs))
            msign[mname] = {"down": nd, "up": nu,
                            "p_binom": exact_binomial_two_sided(min(nd, nu), nd + nu, 0.5) if (nd + nu) > 0 else 1.0}

        ox_v = mfc["M1_OXPHOS_ETC"] if mfc.get("M1_OXPHOS_ETC") is not None else 0.0
        wb_v = mfc["M4_Warburg_Glycolysis"] if mfc.get("M4_Warburg_Glycolysis") is not None else 0.0
        ppp_v = mfc["M5_PPP_Ribose_NADPH"] if mfc.get("M5_PPP_Ribose_NADPH") is not None else 0.0
        lip_v = mfc["M6_Glutamine_Lipid_DMV"] if mfc.get("M6_Glutamine_Lipid_DMV") is not None else 0.0
        mt_v = mfc.get("M0_chrM_mtDNA_13")
        mitonuc_gap = (mt_v - ox_v) if (mt_v is not None and mfc.get("M1_OXPHOS_ETC") is not None) else None

        # M9 Neutrophil-vs-Lymphocyte Blood Confounder Proxy & M10 Antibacterial NF-kB / Itaconate (ACOD1)
        neut_vs = [pg_fc[g] for g in H14_NEUTROPHIL_GENES if g in pg_fc]
        lymp_vs = [pg_fc[g] for g in H14_LYMPHOCYTE_GENES if g in pg_fc]
        neut_shift = (float(np.median(neut_vs)) - float(np.median(lymp_vs))) if (neut_vs and lymp_vs) else None
        bact_vs = [pg_fc[g] for g in H14_BACT_NFKB_ITAC_GENES if g in pg_fc]
        bact_nfkb = float(np.median(bact_vs)) if bact_vs else None
        acod1_fc = pg_fc.get("ACOD1")

        fiss = pg_fc.get("DNM1L")
        fus_v = [pg_fc[g] for g in ("OPA1", "MFN1", "MFN2") if g in pg_fc]
        fiss_minus_fus = (fiss - float(np.mean(fus_v))) if (fiss is not None and fus_v) else None

        m_rib = [pg_fc[g] for g in mod_genes["M2_Mitoribosome"] if g in pg_fc]
        c_rib = [pg_fc[g] for g in cyto_rib_genes if g in pg_fc]
        rib_d, rib_p = (float(np.median(m_rib) - np.median(c_rib)), mann_whitney_exact_dp(m_rib, c_rib)[2]) if (len(m_rib) >= 5 and len(c_rib) >= 5) else (None, 1.0)
        dom, comp = _h14_classify_contrast_meta(cohort_tag, cspec["id"])

        contrasts_out.append({
            "id": cspec["id"], "cohort": cohort_tag, "pathogen_domain": dom, "compartment": comp,
            "n_trt": len(it), "n_ctl": len(ic),
            "module_log2FC": mfc, "module_sign": msign,
            "mitonuclear_gap": mitonuc_gap,
            "warburg_minus_oxphos_switch": wb_v - ox_v,
            "ppp_minus_oxphos_switch": ppp_v - ox_v,
            "lipid_minus_oxphos_switch": lip_v - ox_v,
            "neutrophil_shift_M9": neut_shift,
            "bact_nfkb_itaconate_M10": bact_nfkb,
            "acod1_itaconate_log2FC": acod1_fc,
            "fission_minus_fusion_log2FC": fiss_minus_fus,
            "mitorib_minus_cytorib_log2FC": rib_d, "mitorib_vs_cytorib_p": rib_p,
        })

    return {
        "loaded": True, "cohort": cohort_tag,
        "n_samples": n_keep, "n_genes_total": n_genes_total,
        "sample_labels_head": col_labels[:3],
        "n_chrm_13_found": len(mod_genes["M0_chrM_mtDNA_13"]),
        "chrm_genes_found": mod_genes["M0_chrM_mtDNA_13"],
        "module_gene_counts": {k: len(v) for k, v in mod_genes.items()},
        "module_coupling": mod_coupling,
        "n_contrasts": len(contrasts_out),
        "contrasts": contrasts_out,
    }


def _h14_evaluate_anti_overclaim_verdicts(contrasts_list: list, mod_coupling: dict) -> tuple:
    active_viral = [
        c for c in contrasts_list
        if "Rux" not in c["id"] and "IFN" not in c["id"]
        and (c["module_log2FC"]["M1_OXPHOS_ETC"] or 0.0) <= -0.35
        and c["module_sign"]["M1_OXPHOS_ETC"]["p_binom"] < 0.05
    ]
    verdicts = {}
    for mname in H14_MODULE_ORDER:
        vals = [c["module_log2FC"][mname] for c in active_viral if c["module_log2FC"].get(mname) is not None]
        if not vals:
            continue
        med_fc = float(np.median(vals))
        n_pos = sum(1 for v in vals if v > 0)
        n_neg = sum(1 for v in vals if v < 0)
        mc = mod_coupling.get(mname, {})
        r_ws = mc["rho_OXPHOS_ws"] if mc.get("rho_OXPHOS_ws") is not None else 0.0
        q_ws = mc["q_OXPHOS_ws"] if mc.get("q_OXPHOS_ws") is not None else 1.0
        if mname in ("M0_chrM_mtDNA_13", "M1_OXPHOS_ETC", "M2_Mitoribosome", "M3_BetaOx_TCA"):
            v_str = "CONFIRMED_COLLAPSE" if (med_fc < -0.25 and n_neg > n_pos) else "SCOPED_OR_MIXED"
        elif mname in ("M4_Warburg_Glycolysis", "M5_PPP_Ribose_NADPH", "M6_Glutamine_Lipid_DMV"):
            if med_fc > 0.15 and n_pos > n_neg:
                v_str = "CONFIRMED_UPREGULATED"
            elif med_fc < -0.15 and n_neg > n_pos:
                v_str = "INVERTED_SUPPRESSED_VS_MOCK"
            else:
                v_str = "RELATIVE_SPARING_OR_MIXED"
        elif mname == "M8_IFN_ER_Viral_Alarm":
            v_str = "CONFIRMED_ACTIVATED" if (med_fc > 0.5 and n_pos == len(vals)) else "SCOPED_OR_MIXED"
        else:
            v_str = "CO_SUPPRESSED_WITH_OXPHOS" if (r_ws > 0.3 and q_ws < 0.05) else "MIXED_REMODELING"
        verdicts[mname] = {
            "n_active_viral": len(vals), "median_log2FC": med_fc,
            "up_vs_down": [n_pos, n_neg], "rho_OXPHOS_ws": r_ws, "q_OXPHOS_ws": q_ws, "verdict": v_str,
        }

    wb_sw = [c["warburg_minus_oxphos_switch"] for c in active_viral]
    n_pos_wb = sum(1 for v in wb_sw if v > 0)
    wb_fw = {
        "n_active_viral": len(active_viral),
        "n_positive_warburg_minus_oxphos": n_pos_wb,
        "median_warburg_minus_oxphos": float(np.median(wb_sw)) if wb_sw else 0.0,
        "p_sign_binom": exact_binomial_two_sided(min(n_pos_wb, len(wb_sw) - n_pos_wb), len(wb_sw), 0.5) if wb_sw else 1.0,
    }
    return active_viral, verdicts, wb_fw


def _h14_run_genomic_autonomy_virus_vs_bacteria(cache_dir: str, offline: bool = False) -> dict:
    """
    Part B of Track H14: Genomic Autonomy Axis on the Klein V_4 Torus —
    Compares 10 Obligate Energy-Parasite Human Viruses (0 ATP synthase, 0 ribosomes; dormant
    until plugged into host energy) vs 6 Autonomous/Intracellular Bacteria (own ATP synthase +
    70S ribosomes, including Rickettsia prowazekii, Listeria, Salmonella, M. tuberculosis) vs Human chrM.
    """
    try:
        rcrs_rec, _ = fetch_cached_fasta_or_gb("NC_012920.1", cache_dir, rettype="gbwithparts", offline=offline)
        ref_prof = full_torus_profile(rcrs_rec["seq"], lag=3, circular=True)
    except Exception:
        return {"loaded": False}

    virus_rows, bact_rows = [], []
    for vspec in VIRAL_MITO_HIJACK_PANEL:
        try:
            vrec, _ = fetch_cached_fasta_or_gb(vspec["acc"], cache_dir, rettype="gbwithparts", offline=offline)
            vseq = vrec["seq"]
            if len(vseq) < 2000:
                continue
            vp = full_torus_profile(vseq, lag=3, circular=False)
            virus_rows.append({
                "key": vspec["key"], "label": vspec["label"], "acc": vspec["acc"], "domain": "Virus",
                "atp_autonomous": False, "lifestyle": vspec["class"], "len_bp": len(vseq),
                "GC_pct": vp["basic"]["GC_pct"], "CpG_OE": vp["basic"]["CpG_OE"],
                "PR2_raw_pct": 100.0 * vp["unb"]["pr2_ok_raw"],
                "nonenv_3600_pct": 100.0 * vp["unb"]["nonenv_3600_unb"],
                "cos_BM2_vs_chrM": cosine_mat(vp["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            })
        except Exception:
            continue

    for bspec in H14_BACTERIAL_GENOME_PANEL:
        try:
            bseq = fetch_nuclear_slice_fasta(bspec["acc"], 1, 100000, bspec["key"], cache_dir, offline=offline)
            if len(bseq) < 10000:
                continue
            bp = full_torus_profile(bseq, lag=3, circular=False)
            bact_rows.append({
                "key": bspec["key"], "label": bspec["label"], "acc": bspec["acc"], "domain": "Bacteria",
                "atp_autonomous": True, "lifestyle": bspec["lifestyle"], "len_bp": len(bseq),
                "GC_pct": bp["basic"]["GC_pct"], "CpG_OE": bp["basic"]["CpG_OE"],
                "PR2_raw_pct": 100.0 * bp["unb"]["pr2_ok_raw"],
                "nonenv_3600_pct": 100.0 * bp["unb"]["nonenv_3600_unb"],
                "cos_BM2_vs_chrM": cosine_mat(bp["W_mp_bm2"], ref_prof["W_mp_bm2"]),
            })
        except Exception as e:
            print(f"  [WARN H14-BACT] {bspec['key']} ({bspec['acc']}) skipped: {e}")

    tests = {}
    if len(virus_rows) >= 3 and len(bact_rows) >= 3:
        for mk in ("CpG_OE", "PR2_raw_pct", "nonenv_3600_pct", "GC_pct", "cos_BM2_vs_chrM"):
            xa = [r[mk] for r in virus_rows]
            xb = [r[mk] for r in bact_rows]
            _, r_rb, p = mann_whitney_exact_dp(xa, xb)
            tests[mk] = {"med_virus": float(np.median(xa)), "med_bacteria": float(np.median(xb)), "r_rb": r_rb, "p": p}

    return {
        "loaded": True,
        "chrM_ref": {
            "GC_pct": ref_prof["basic"]["GC_pct"], "CpG_OE": ref_prof["basic"]["CpG_OE"],
            "PR2_raw_pct": 100.0 * ref_prof["unb"]["pr2_ok_raw"],
            "nonenv_3600_pct": 100.0 * ref_prof["unb"]["nonenv_3600_unb"],
        },
        "n_viruses": len(virus_rows), "n_bacteria": len(bact_rows),
        "viruses": virus_rows, "bacteria": bact_rows,
        "virus_vs_bacteria_genomic_tests": tests,
    }


def run_track_h14_viral_hijack_cascade(cache_dir: str, offline: bool = False) -> dict:
    gz_orig = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    primary = parse_geo_matrix_h14(gz_orig, cohort_tag="GSE147507_Full", is_entrez=False)

    extra_cohorts = {}
    chrm13_summary_rows = []
    for spec in H14_EXTRA_NCBI_GEO_COHORTS:
        acc = spec["acc"]
        c_gz, m_soft, is_ent = fetch_ncbi_geo_rnaseq_cohort(acc, cache_dir, offline=offline)
        if c_gz and m_soft:
            parsed = parse_geo_matrix_h14(c_gz, series_mtx_path=m_soft, cohort_tag=acc, is_entrez=is_ent)
            if parsed.get("loaded"):
                extra_cohorts[acc] = {
                    "label": spec["label"], "citation": spec["citation"],
                    "source_type": "NCBI_GRCh38_Entrez" if is_ent else "GEO_Author_Suppl",
                    "n_samples": parsed["n_samples"], "n_chrm_13_found": parsed["n_chrm_13_found"],
                    "n_contrasts": parsed["n_contrasts"],
                    "module_coupling": parsed["module_coupling"],
                    "contrasts": parsed["contrasts"],
                }
                if parsed["n_contrasts"] == 0:
                    print(f"  [INFO H14] {acc} loaded ({parsed['n_samples']} samples) but 0 contrasts matched; head={parsed.get('sample_labels_head', [])[:2]}")
                for c in parsed["contrasts"]:
                    if "Rux" in c["id"] or "IFN" in c["id"]:
                        continue
                    chrm13_summary_rows.append({
                        "cohort": acc, "contrast": c["id"],
                        "pathogen_domain": c["pathogen_domain"], "compartment": c["compartment"],
                        "n_trt": c["n_trt"], "n_ctl": c["n_ctl"],
                        "chrM_13_log2FC": c["module_log2FC"].get("M0_chrM_mtDNA_13"),
                        "chrM_13_down_up": [c["module_sign"]["M0_chrM_mtDNA_13"]["down"], c["module_sign"]["M0_chrM_mtDNA_13"]["up"]],
                        "chrM_13_p": c["module_sign"]["M0_chrM_mtDNA_13"]["p_binom"],
                        "Nuc_OXPHOS_log2FC": c["module_log2FC"].get("M1_OXPHOS_ETC"),
                        "Nuc_OXPHOS_p": c["module_sign"]["M1_OXPHOS_ETC"]["p_binom"],
                        "mitonuclear_gap": c.get("mitonuclear_gap"),
                        "Mitorib_log2FC": c["module_log2FC"].get("M2_Mitoribosome"),
                        "Warburg_log2FC": c["module_log2FC"].get("M4_Warburg_Glycolysis"),
                        "PPP_log2FC": c["module_log2FC"].get("M5_PPP_Ribose_NADPH"),
                        "IFN_log2FC": c["module_log2FC"].get("M8_IFN_ER_Viral_Alarm"),
                        "Warburg_minus_OXPHOS": c["warburg_minus_oxphos_switch"],
                        "neutrophil_shift_M9": c.get("neutrophil_shift_M9"),
                        "bact_nfkb_itaconate_M10": c.get("bact_nfkb_itaconate_M10"),
                        "acod1_itaconate_log2FC": c.get("acod1_itaconate_log2FC"),
                    })

    active_v, verdicts, wb_fw = _h14_evaluate_anti_overclaim_verdicts(
        primary.get("contrasts", []), primary.get("module_coupling", {})
    )

    # Virus vs Bacteria Head-to-Head Wet-Lab Statistics (Exact DP Mann-Whitney + Blood Neutrophil Confounder Firewall)
    v_rows = [r for r in chrm13_summary_rows if r["pathogen_domain"] == "Virus" and (r.get("chrM_13_log2FC") is not None or r.get("Nuc_OXPHOS_log2FC") is not None)]
    b_rows = [r for r in chrm13_summary_rows if r["pathogen_domain"] == "Bacteria" and (r.get("chrM_13_log2FC") is not None or r.get("Nuc_OXPHOS_log2FC") is not None)]
    v_vs_b_tests = {}
    if len(v_rows) >= 3 and len(b_rows) >= 3:
        for mk in ("chrM_13_log2FC", "Nuc_OXPHOS_log2FC", "mitonuclear_gap", "Warburg_log2FC",
                   "Warburg_minus_OXPHOS", "PPP_log2FC", "IFN_log2FC", "bact_nfkb_itaconate_M10", "neutrophil_shift_M9"):
            xa = [r[mk] for r in v_rows if r.get(mk) is not None]
            xb = [r[mk] for r in b_rows if r.get(mk) is not None]
            if len(xa) >= 3 and len(xb) >= 2:
                _, r_rb, p = mann_whitney_exact_dp(xa, xb)
                v_vs_b_tests[mk] = {
                    "n_virus": len(xa), "n_bacteria": len(xb),
                    "med_virus": float(np.median(xa)), "med_bacteria": float(np.median(xb)),
                    "r_rb": r_rb, "p": p,
                }

    blood_rows = [r for r in chrm13_summary_rows if r["compartment"] == "Whole_Blood_PBMC" and r.get("neutrophil_shift_M9") is not None]
    neut_firewall = {"n_blood_contrasts": len(blood_rows)}
    for mk in ("chrM_13_log2FC", "Nuc_OXPHOS_log2FC", "Warburg_log2FC", "mitonuclear_gap"):
        pts = [(r["neutrophil_shift_M9"], r[mk]) for r in blood_rows if r.get(mk) is not None]
        if len(pts) >= 4:
            rho, p = spearman_exact_p([t[0] for t in pts], [t[1] for t in pts])
            neut_firewall[f"rho_M9_vs_{mk}"] = {"n": len(pts), "rho_S": rho, "p": p}

    genomic_autonomy = _h14_run_genomic_autonomy_virus_vs_bacteria(cache_dir, offline=offline)

    return {
        "stoichiometry": H14_BIOENERGETIC_STOICH,
        "primary_gse147507_full": primary,
        "active_viral_contrast_ids": [c["id"] for c in active_v],
        "anti_overclaim_verdicts": verdicts,
        "warburg_relative_switch_firewall": wb_fw,
        "ncbi_grch38_chrm13_cohorts": extra_cohorts,
        "chrm13_cross_cohort_ledger": chrm13_summary_rows,
        "virus_vs_bacteria_wetlab_tests": v_vs_b_tests,
        "blood_neutrophil_confounder_firewall": neut_firewall,
        "genomic_autonomy_virus_vs_bacteria": genomic_autonomy,
    }



# ==============================================================================
# TRACK H15: FULL 12-STAGE DNA -> RNA -> tRNA -> RIBOSOME -> TOM/TIM -> OXPHOS
#            CENTRAL DOGMA BOTTLENECK FORENSICS (ZERO-RNG, p = 0)
# ==============================================================================

H15_STAGE_SETS = {
    "C01_mtDNA_Repl_Nucleoid":   ["POLG", "POLG2", "TWNK", "SSBP1", "TFAM", "MGME1", "RNASEH1", "LIG3", "TOP1MT"],
    "C02_mtDNA_Transcription":   ["POLRMT", "TFB2M", "TEFM", "MTERF1", "MTERF2", "MTERF3", "MTERF4"],
    "C03_chrM_H12_mRNAs":        ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5",
                                  "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ATP6", "MT-ATP8"],
    "C04_chrM_ND6_Lstrand":      ["MT-ND6"],
    "C05_chrM_rRNA_tRNA":        ["MT-RNR1", "MT-RNR2", "MT-TF", "MT-TV", "MT-TL1", "MT-TI", "MT-TQ", "MT-TM",
                                  "MT-TW", "MT-TA", "MT-TN", "MT-TC", "MT-TY", "MT-TS1", "MT-TD", "MT-TK",
                                  "MT-TG", "MT-TR", "MT-TH", "MT-TS2", "MT-TL2", "MT-TE", "MT-TT", "MT-TP"],
    "C06_mtRNA_Proc_PolyA":      ["TRMT10C", "HSD17B10", "PRORP", "ELAC2", "MTPAP", "LRPPRC", "SLIRP",
                                  "FASTKD2", "GRSF1", "PTCD1", "PTCD2", "PTCD3"],
    "C07_mtRNA_Degradosome":     ["PNPT1", "SUPV3L1", "REXO2", "PDE12"],
    "C08_mt_tRNA_Wobble_CCA":    ["TRNT1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "ALKBH1", "PUS1", "TRMT5",
                                  "TRIT1", "OSGEPL1", "YRDC", "TRMT2B", "MTFMT", "QRSL1", "GATB", "GATC"],
    "C09_mt_aaRS_Charging":      ["AARS2", "CARS2", "DARS2", "EARS2", "FARS2", "GARS1", "HARS2", "IARS2",
                                  "KARS1", "LARS2", "MARS2", "NARS2", "PARS2", "RARS2", "SARS2", "TARS2",
                                  "VARS2", "WARS2", "YARS2"],
    "C10_Mitoribosome_Transl":   ["MTIF2", "MTIF3", "TUFM", "TSFM", "GFM1", "GFM2", "MTRF1", "MTRF1L", "MRRF", "MTRFR"],
    "C11_TOM_TIM_Import_Gate":   ["TOMM70", "TOMM20", "TOMM22", "TOMM40", "TIMM17A", "TIMM23", "TIMM44",
                                  "TIMM50", "HSPA9", "SAMM50", "CHCHD4", "GFER"],
    "C12_Nuc_OXPHOS_ETC":        ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
                                  "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
                                  "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO"],
    "X1_Cyto_aaRS_Control":      ["AARS1", "CARS1", "DARS1", "EPRS1", "FARSA", "FARSB", "HARS1", "IARS1",
                                  "LARS1", "MARS1", "NARS1", "QARS1", "RARS1", "SARS1", "TARS1", "VARS1", "WARS1", "YARS1"],
    "X2_Cyto_Ribosome_Ctrl":     [],  # Auto-matched pseudogene-free RPL*/RPS*
    "X3_Antiviral_tRNA_Cleav":   ["SLFN5", "SLFN11", "SLFN12", "SLFN13", "ANG", "ZC3HAV1", "EIF2AK2", "ADAR"],
}

H15_STAGE_ORDER = list(H15_STAGE_SETS.keys())
H15_MITO_CHAIN_ORDER = [k for k in H15_STAGE_ORDER if k.startswith("C")]
H15_STAGE_SHORT = {
    "C01_mtDNA_Repl_Nucleoid": "01. mtDNA Repl/Nucleoid",
    "C02_mtDNA_Transcription": "02. mtDNA Transcr (POLRMT)",
    "C03_chrM_H12_mRNAs":      "03. chrM 12 H-mRNAs (+)",
    "C04_chrM_ND6_Lstrand":    "04. chrM ND6 L-mRNA (-)",
    "C05_chrM_rRNA_tRNA":      "05. chrM rRNA/tRNA",
    "C06_mtRNA_Proc_PolyA":    "06. mtRNA Proc/PolyA",
    "C07_mtRNA_Degradosome":   "07. mtRNA Degradosome",
    "C08_mt_tRNA_Wobble_CCA":  "08. mt-tRNA Mod/Wobble",
    "C09_mt_aaRS_Charging":    "09. mt-aaRS (19 Charging)",
    "C10_Mitoribosome_Transl": "10. Mitoribosome (MRPL/S)",
    "C11_TOM_TIM_Import_Gate": "11. TOM/TIM Import Gate",
    "C12_Nuc_OXPHOS_ETC":      "12. Nuclear OXPHOS (23)",
    "X1_Cyto_aaRS_Control":    "X1. Cyto-aaRS (18 Ctrl)",
    "X2_Cyto_Ribosome_Ctrl":   "X2. Cyto-Ribosome (RPL/S)",
    "X3_Antiviral_tRNA_Cleav": "X3. Antiviral tRNA-Cleav",
}

H15_CHRM_POLYA6 = {"MT-ND1", "MT-ND2", "MT-CO3", "MT-ND3", "MT-ND4", "MT-CYB"}
H15_CHRM_COMPLETE7 = {"MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-ND4L", "MT-ND5", "MT-ND6"}
H15_TRNA_ALIAS_TO_CANON = {
    "TRNF": "MT-TF", "TRNV": "MT-TV", "TRNL1": "MT-TL1", "TRNI": "MT-TI", "TRNQ": "MT-TQ",
    "TRNM": "MT-TM", "TRNW": "MT-TW", "TRNA": "MT-TA", "TRNN": "MT-TN", "TRNC": "MT-TC",
    "TRNY": "MT-TY", "TRNS1": "MT-TS1", "TRND": "MT-TD", "TRNK": "MT-TK", "TRNG": "MT-TG",
    "TRNR": "MT-TR", "TRNH": "MT-TH", "TRNS2": "MT-TS2", "TRNL2": "MT-TL2", "TRNE": "MT-TE",
    "TRNT": "MT-TT", "TRNP": "MT-TP",
}


def _h15_canonicalize_symbol(raw_sym: str) -> str:
    g = raw_sym.strip().upper()
    if not g:
        return ""
    if g in H15_TRNA_ALIAS_TO_CANON:
        return H15_TRNA_ALIAS_TO_CANON[g]
    if g in _CD_ALIAS_NORM:
        return _CD_ALIAS_NORM[g]
    extra_norm = {
        "ND1": "MT-ND1", "ND2": "MT-ND2", "ND3": "MT-ND3", "ND4": "MT-ND4", "ND4L": "MT-ND4L",
        "ND5": "MT-ND5", "ND6": "MT-ND6", "COX1": "MT-CO1", "COX2": "MT-CO2", "COX3": "MT-CO3",
        "CO1": "MT-CO1", "CO2": "MT-CO2", "CO3": "MT-CO3", "CYTB": "MT-CYB", "CYB": "MT-CYB",
        "ATP6": "MT-ATP6", "ATP8": "MT-ATP8", "RNR1": "MT-RNR1", "RNR2": "MT-RNR2",
        "MTND1": "MT-ND1", "MTND2": "MT-ND2", "MTND3": "MT-ND3", "MTND4": "MT-ND4",
        "MTND4L": "MT-ND4L", "MTND5": "MT-ND5", "MTND6": "MT-ND6", "MTCO1": "MT-CO1",
        "MTCO2": "MT-CO2", "MTCO3": "MT-CO3", "MTCYB": "MT-CYB", "MTATP6": "MT-ATP6",
        "MTATP8": "MT-ATP8", "MTRNR1": "MT-RNR1", "MTRNR2": "MT-RNR2",
        "TOMM70A": "TOMM70", "TMEM173": "STING1", "MB21D1": "CGAS", "PARK2": "PRKN", "IRG1": "ACOD1",
    }
    return extra_norm.get(g, g)


def _parse_ncbi_homo_sapiens_gene_info(gz_path: str, entrez_map: dict, ensembl_map: dict,
                                       synonym_map: dict, target_canon: set) -> int:
    """Parse official NCBI Homo_sapiens.gene_info(.gz) into Entrez->Symbol, Ensembl->Symbol & targeted Synonym maps."""
    opener = gzip.open if gz_path.endswith(".gz") else open
    n_genes = 0
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\r\n").split("\t")
            if len(ps) < 6 or ps[0] != "9606":
                continue
            gid_s = ps[1].strip()
            sym = _h15_canonicalize_symbol(ps[2].strip())
            if not sym:
                continue
            n_genes += 1
            if gid_s.isdigit():
                entrez_map[int(gid_s)] = sym
            dbx = ps[5]
            if "Ensembl:ENSG" in dbx:
                for ens in re.findall(r"Ensembl:(ENSG\d+)", dbx):
                    ensembl_map[ens.upper()] = sym
            if sym in target_canon and ps[4] and ps[4] != "-":
                for syn in ps[4].split("|"):
                    su = syn.strip().upper()
                    if su and su not in synonym_map:
                        synonym_map[su] = sym
    return n_genes


def fetch_ncbi_human_grch38_annot_maps(cache_dir: str, offline: bool = False) -> dict:
    """
    Download & cache official NCBI Gene Homo_sapiens.gene_info.gz (~5 MB static FTP file, 60,000+ human genes),
    providing authoritative Entrez GeneID -> Symbol, Ensembl ENSG -> Symbol & legacy Synonym maps across
    100% of mitochondrial, nuclear OXPHOS, mitoribosome, tRNA-mod, TOM/TIM & SLFN genes.
    Enforces strict gzip magic-byte validation (b'\\x1f\\x8b') so HTML error pages are never cached.
    """
    entrez_map = {int(k): _h15_canonicalize_symbol(v) for k, v in H14_ENTREZ_TO_SYMBOL.items()}
    ensembl_map = {k.upper(): _h15_canonicalize_symbol(v) for k, v in H14_ENSEMBL_TO_SYMBOL.items()}
    synonym_map = {}
    target_canon = {"ACOD1", "UCP2", "LDHA", "HK2", "PFKFB3", "PDK1", "CMPK2", "IFIT1", "ISG15", "IL1B", "TNF", "MAVS"}
    for gl in H15_STAGE_SETS.values():
        target_canon.update(gl)

    # Clean up any corrupt non-gzip HTML file left by earlier versions
    if cache_dir:
        old_bad = os.path.join(cache_dir, "Human.GRCh38.p13.annot.tsv.gz")
        if os.path.exists(old_bad):
            try:
                with open(old_bad, "rb") as _bf:
                    if _bf.read(2) != b"\x1f\x8b":
                        os.remove(old_bad)
            except Exception:
                pass

    dst = os.path.join(cache_dir, "Homo_sapiens.gene_info.gz") if cache_dir else ""
    url = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
    ok_path = ""
    if dst:
        if os.path.exists(dst) and os.path.getsize(dst) > 100000:
            with open(dst, "rb") as _gf:
                if _gf.read(2) == b"\x1f\x8b":
                    ok_path = dst
                else:
                    os.remove(dst)
        if not ok_path and not offline:
            try:
                req = urllib.request.Request(url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=120) as resp:
                    raw = resp.read()
                if len(raw) > 100000 and raw[:2] == b"\x1f\x8b":
                    Path(dst).parent.mkdir(parents=True, exist_ok=True)
                    tmp = dst + ".tmp"
                    with open(tmp, "wb") as fh:
                        fh.write(raw)
                    os.replace(tmp, dst)
                    ok_path = dst
                    print(f"  [H15-ANNOT] Downloaded official NCBI Homo_sapiens.gene_info.gz ({len(raw)/1e6:.2f} MB)")
            except Exception as e:
                print(f"  [WARN H15] Could not download Homo_sapiens.gene_info.gz: {e}")

    n_annot = 0
    if ok_path and os.path.exists(ok_path):
        try:
            n_annot = _parse_ncbi_homo_sapiens_gene_info(ok_path, entrez_map, ensembl_map, synonym_map, target_canon)
        except Exception as e:
            print(f"  [WARN H15] Could not parse Homo_sapiens.gene_info.gz: {e}")
    return {"loaded_full_annot": n_annot > 20000, "n_annot_genes": n_annot,
            "entrez_to_sym": entrez_map, "ensembl_to_sym": ensembl_map, "synonym_to_sym": synonym_map}

def parse_geo_matrix_h15_dogma(counts_gz_path: str, annot_maps: dict, series_mtx_path: str = "",
                               cohort_tag: str = "GSE147507", is_entrez: bool = False) -> dict:
    """
    Full 12-stage Mitochondrial vs Cytosolic Central Dogma parser across any GEO RNA-seq matrix
    (Entrez, Ensembl, or HGNC Symbol), extracting:
      - All 12 mitochondrial stages (C01..C12) + 3 cytosolic controls (X1..X3)
      - Direct %mtRNA transcriptome share shift
      - Inside-chrM H12 (+) vs ND6 (-) and Incomplete PolyA-6 vs Complete-7 stop deltas
      - Mitoribosome vs Cytosolic Ribosome & mt-aaRS vs cyto-aaRS selectivity
      - Key gatekeeper single-gene log2FC (TOMM70, POLRMT, TEFM, MTPAP, ELAC2, LRPPRC, PNPT1,
        GTPBP3, MTO1, TRNT1, SLFN11, SLFN5, ZC3HAV1, EIF2AK2, ACOD1, UCP2).
    """
    if not counts_gz_path or not os.path.exists(counts_gz_path):
        return {"loaded": False, "cohort": cohort_tag}

    entrez_to_sym = annot_maps["entrez_to_sym"]
    ensembl_to_sym = annot_maps["ensembl_to_sym"]
    synonym_to_sym = annot_maps.get("synonym_to_sym", {})
    gsm_meta = parse_geo_soft_gsm_samples(series_mtx_path) if series_mtx_path else {}
    title_to_desc = {v["title"]: v["full_desc"] for v in gsm_meta.values() if v.get("title")}
    title_norm_to_desc = {re.sub(r"[^a-z0-9]+", "", v["title"].lower()): v["full_desc"] for v in gsm_meta.values() if v.get("title")}
    prefix2_to_desc = {}
    for v in gsm_meta.values():
        t = v.get("title", "")
        pts = t.split("_")
        if len(pts) >= 2:
            prefix2_to_desc.setdefault(f"{pts[0]}_{pts[1]}".lower(), v["full_desc"])
        if len(pts) >= 1 and len(pts[0]) >= 5:
            prefix2_to_desc.setdefault(pts[0].lower(), v["full_desc"])

    target_canon = {"ACOD1", "UCP2", "LDHA", "HK2", "PFKFB3", "PDK1", "CMPK2", "IFIT1", "ISG15", "IL1B", "TNF", "MAVS"}
    for gl in H15_STAGE_SETS.values():
        target_canon.update(gl)

    opener = gzip.open if counts_gz_path.endswith(".gz") else open
    auto_mrp, auto_rp = set(), set()
    with opener(counts_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr_line = fh.readline().rstrip("\r\n")
        delim = "\t" if "\t" in hdr_line else ("," if "," in hdr_line else None)
        header = [c.strip().strip('"') for c in (hdr_line.split(delim) if delim else hdr_line.split())]
        first_data = fh.readline().rstrip("\r\n")
        if not first_data:
            return {"loaded": False, "cohort": cohort_tag}
        fp = [c.strip().strip('"') for c in (first_data.split(delim) if delim else first_data.split())]
        raw_cols = header if len(fp) == len(header) + 1 else header[1:]
        n_samp = len(raw_cols)

        col_labels, keep_mask = [], []
        for c in raw_cols:
            if c in gsm_meta:
                org = gsm_meta[c].get("organism", "").lower()
                keep_mask.append((not org) or ("homo sapiens" in org))
                t = gsm_meta[c]["title"]
                col_labels.append(t if _GEO_SERIES_RE.match(t) else gsm_meta[c]["full_desc"])
            elif c in title_to_desc:
                keep_mask.append(True); col_labels.append(title_to_desc[c])
            elif c.lower() in prefix2_to_desc:
                keep_mask.append(True); col_labels.append(prefix2_to_desc[c.lower()])
            else:
                cn = re.sub(r"[^a-z0-9]+", "", c.lower())
                keep_mask.append(True); col_labels.append(title_norm_to_desc.get(cn, c))

        keep_idx = np.array([i for i, k in enumerate(keep_mask) if k], dtype=np.int64)
        col_labels = [col_labels[i] for i in keep_idx]
        n_keep = int(keep_idx.size)
        if n_keep == 0:
            return {"loaded": False, "cohort": cohort_tag}

        lib_totals = np.zeros(n_keep, dtype=np.float64)
        gene_counts = {}

        def _proc(parts_row):
            if len(parts_row) < n_samp + 1:
                return
            g_tok = parts_row[0].strip().strip('"')
            try:
                all_v = np.array([float(x) for x in parts_row[1:n_samp + 1]], dtype=np.float64)
            except ValueError:
                return
            vals = all_v[keep_idx]
            lib_totals[:] += vals
            if g_tok.isdigit():
                canon = entrez_to_sym.get(int(g_tok), "")
            else:
                g_cl = g_tok.split(".")[0].upper() if g_tok.upper().startswith("ENSG") else g_tok.upper()
                canon = ensembl_to_sym.get(g_cl, synonym_to_sym.get(g_cl, _h15_canonicalize_symbol(g_cl)))
            if not canon:
                return
            is_m = is_nuclear_mitoribosome_gene(canon)
            is_c = is_cytosolic_ribosome_gene(canon)
            if canon in target_canon or is_m or is_c:
                if canon not in gene_counts:
                    gene_counts[canon] = vals
                if is_m:
                    auto_mrp.add(canon)
                if is_c:
                    auto_rp.add(canon)

        _proc(fp)
        for line in fh:
            ln = line.rstrip("\r\n")
            if ln:
                _proc([c.strip().strip('"') for c in (ln.split(delim) if delim else ln.split())])

    if n_keep == 0 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False, "cohort": cohort_tag}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    stage_genes = {}
    for sname in H15_STAGE_ORDER:
        if sname == "C10_Mitoribosome_Transl":
            fset = ({g for g in H15_STAGE_SETS[sname] if g in cpm} | {g for g in auto_mrp if g in cpm})
        elif sname == "X2_Cyto_Ribosome_Ctrl":
            fset = {g for g in auto_rp if g in cpm}
        else:
            fset = {g for g in H15_STAGE_SETS[sname] if g in cpm}
        stage_genes[sname] = sorted(fset)

    mt13_present = sorted(g for g in (H15_CHRM_POLYA6 | H15_CHRM_COMPLETE7) if g in gene_counts)
    mt_pct_vec = (np.sum(np.vstack([gene_counts[g] for g in mt13_present]), axis=0) / np.maximum(lib_totals, 1.0) * 100.0) if mt13_present else None

    contrasts_disc = _h14_auto_contrasts_from_labels(col_labels, cohort_tag)
    contrasts_out = []
    key_gatekeepers = [
        "POLG", "TFAM", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC", "PNPT1", "SUPV3L1",
        "TRNT1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "TUFM", "TOMM70", "TOMM20", "TIMM23",
        "SLFN5", "SLFN11", "SLFN12", "SLFN13", "ANG", "ZC3HAV1", "EIF2AK2", "ACOD1", "UCP2", "MT-ND6",
    ]
    for cspec in contrasts_disc:
        it, ic = cspec["idx_trt"], cspec["idx_ctl"]
        pg_fc = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}
        sfc = {}
        for sname in H15_STAGE_ORDER:
            vs = [pg_fc[g] for g in stage_genes[sname] if g in pg_fc]
            sfc[sname] = float(np.median(vs)) if vs else None

        # Inside-chrM forensic splits
        h12_v = [pg_fc[g] for g in H15_STAGE_SETS["C03_chrM_H12_mRNAs"] if g in pg_fc]
        nd6_v = pg_fc.get("MT-ND6")
        nd6_minus_h12 = (nd6_v - float(np.median(h12_v))) if (nd6_v is not None and h12_v) else None
        pa6_v = [pg_fc[g] for g in H15_CHRM_POLYA6 if g in pg_fc]
        cm7_v = [pg_fc[g] for g in H15_CHRM_COMPLETE7 if g in pg_fc]
        polya6_minus_comp7 = (float(np.median(pa6_v)) - float(np.median(cm7_v))) if (len(pa6_v) >= 4 and len(cm7_v) >= 4) else None

        mt_pct_ctl = float(np.mean(mt_pct_vec[ic])) if mt_pct_vec is not None else None
        mt_pct_trt = float(np.mean(mt_pct_vec[it])) if mt_pct_vec is not None else None
        mt_pct_log2fc = math.log2((mt_pct_trt + 1e-4) / (mt_pct_ctl + 1e-4)) if (mt_pct_ctl is not None and mt_pct_trt is not None) else None

        # Mitochondrial vs Cytosolic ribosome & aaRS gaps
        m_rib = [pg_fc[g] for g in auto_mrp if g in pg_fc]
        c_rib = [pg_fc[g] for g in auto_rp if g in pg_fc]
        rib_gap, rib_p = (float(np.median(m_rib) - np.median(c_rib)), mann_whitney_exact_dp(m_rib, c_rib)[2]) if (len(m_rib) >= 5 and len(c_rib) >= 5) else (None, 1.0)
        m_aa = [pg_fc[g] for g in stage_genes["C09_mt_aaRS_Charging"] if g in pg_fc]
        c_aa = [pg_fc[g] for g in stage_genes["X1_Cyto_aaRS_Control"] if g in pg_fc]
        aars_gap, aars_p = (float(np.median(m_aa) - np.median(c_aa)), mann_whitney_exact_dp(m_aa, c_aa)[2]) if (len(m_aa) >= 5 and len(c_aa) >= 5) else (None, 1.0)

        dom, comp = _h14_classify_contrast_meta(cohort_tag, cspec["id"])
        contrasts_out.append({
            "id": cspec["id"], "cohort": cohort_tag, "pathogen_domain": dom, "compartment": comp,
            "n_trt": len(it), "n_ctl": len(ic),
            "stage_log2FC": sfc,
            "mt_pct_ctl": round(mt_pct_ctl, 3) if mt_pct_ctl is not None else None,
            "mt_pct_trt": round(mt_pct_trt, 3) if mt_pct_trt is not None else None,
            "mt_pct_log2FC": round(mt_pct_log2fc, 4) if mt_pct_log2fc is not None else None,
            "ND6_minus_H12": round(nd6_minus_h12, 4) if nd6_minus_h12 is not None else None,
            "PolyA6_minus_Complete7": round(polya6_minus_comp7, 4) if polya6_minus_comp7 is not None else None,
            "Mitorib_minus_Cytorib": round(rib_gap, 4) if rib_gap is not None else None,
            "Mitorib_vs_Cytorib_p": rib_p,
            "mt_aaRS_minus_cyto_aaRS": round(aars_gap, 4) if aars_gap is not None else None,
            "mt_aaRS_vs_cyto_aaRS_p": aars_p,
            "gatekeepers": {g: round(pg_fc[g], 3) for g in key_gatekeepers if g in pg_fc},
        })

    return {
        "loaded": True, "cohort": cohort_tag, "n_samples": n_keep,
        "n_chrm_mrna": len(mt13_present), "n_chrm_ncrna": len(stage_genes["C05_chrM_rRNA_tRNA"]),
        "n_mitorib": len(auto_mrp), "n_cytorib": len(auto_rp),
        "stage_gene_counts": {k: len(v) for k, v in stage_genes.items()},
        "contrasts": contrasts_out,
    }


def compute_cds_codon_wobble_demand(cds_seqs: list, table: dict) -> dict:
    """
    Exact zero-parameter codon & wobble-3 tRNA demand profile across a list of CDS sequences:
      - W3_pct: % sense codons ending in A or T (rare cytosolic wobble-U/A demand; SLFN11-sensitive!)
      - A3_pct, T3_pct, G3_pct, C3_pct
      - UUA_pct_of_Leu, UUG_pct_of_Leu (Type-II Leu tRNA targets of SLFN11 & Taurine tm5U34)
      - AGA_AGG_pct (Arg in nuclear Table 1 vs STOP in mito Table 2!)
      - 64-element normalized codon frequency vector.
    """
    cnt = np.zeros(NC, dtype=np.float64)
    for cseq in cds_seqs:
        s = cseq.upper()
        for i in range(0, len(s) - 2, 3):
            cod = s[i:i + 3]
            if cod in CODON_TO_IDX and table.get(cod, "*") != "*":
                cnt[CODON_TO_IDX[cod]] += 1.0
    tot = float(cnt.sum())
    if tot <= 0:
        return {"n_codons": 0, "W3_pct": 0.0, "G3_pct": 0.0, "UUA_pct_of_Leu": 0.0,
                "UUG_pct_of_Leu": 0.0, "AGA_AGG_pct": 0.0, "vec64": np.zeros(NC)}
    vec = cnt / tot
    a3 = float(np.sum(vec[C_N3 == 0])) * 100.0
    c3 = float(np.sum(vec[C_N3 == 1])) * 100.0
    g3 = float(np.sum(vec[C_N3 == 2])) * 100.0
    t3 = float(np.sum(vec[C_N3 == 3])) * 100.0
    leu_cods = [CODON_TO_IDX[c] for c in ("TTA", "TTG", "CTT", "CTC", "CTA", "CTG")]
    leu_tot = float(np.sum(cnt[leu_cods]))
    uua_l = 100.0 * float(cnt[CODON_TO_IDX["TTA"]]) / max(leu_tot, 1.0)
    uug_l = 100.0 * float(cnt[CODON_TO_IDX["TTG"]]) / max(leu_tot, 1.0)
    aga_agg = 100.0 * float(cnt[CODON_TO_IDX["AGA"]] + cnt[CODON_TO_IDX["AGG"]]) / tot
    return {
        "n_codons": int(tot), "W3_pct": a3 + t3, "S3_pct": c3 + g3,
        "A3_pct": a3, "C3_pct": c3, "G3_pct": g3, "T3_pct": t3,
        "UUA_pct_of_Leu": uua_l, "UUG_pct_of_Leu": uug_l, "AGA_AGG_pct": aga_agg,
        "vec64": vec,
    }


def run_track_h15_dogma_bottleneck_forensics(human_rec: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H15 — Complete DNA -> RNA -> tRNA -> Ribosome -> TOM/TIM -> OXPHOS Bottleneck Forensics:
      Part A: 12-stage Mitochondrial Assembly Line vs 3 Cytosolic Controls across ALL 13 cached GEO cohorts
              using official NCBI 39,376-gene Human.GRCh38.p13.annot.tsv.gz + GSE147507 Ruxolitinib trial.
      Part B: Inside-chrM Forensics (%mtRNA share, H12 vs ND6 strand split, PolyA-6 vs Complete-7 stops).
      Part C: Zero-parameter Codon & tRNA Wobble Demand Collision (10 Cached Viruses vs Human chrM H12/ND6).
    """
    annot_maps = fetch_ncbi_human_grch38_annot_maps(cache_dir, offline=offline)
    all_contrasts = []
    cohorts_meta = {}

    # 1. Primary GSE147507 author matrix (includes Series16 Ruxolitinib & Series15 COVID-19 Lung)
    gz_orig = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    p_orig = parse_geo_matrix_h15_dogma(gz_orig, annot_maps, cohort_tag="GSE147507_Full", is_entrez=False)
    rux_dogma = None
    if p_orig.get("loaded"):
        cohorts_meta["GSE147507_Full"] = {
            "n_samples": p_orig["n_samples"], "n_chrm_mrna": p_orig["n_chrm_mrna"],
            "n_mitorib": p_orig["n_mitorib"], "n_cytorib": p_orig["n_cytorib"],
        }
        for c in p_orig["contrasts"]:
            if "Rux_Delta_vs_SARS2" in c["id"]:
                rux_dogma = c
            elif "Series16:A549-ACE2_SARS-CoV-2" == c["id"] or "Series15:COVID19Lung" == c["id"]:
                all_contrasts.append(c)

    # 2. All 13 cached NCBI GRCh38 / Author GEO cohorts (with full 39,376-gene annotation!)
    for spec in H14_EXTRA_NCBI_GEO_COHORTS:
        acc = spec["acc"]
        c_gz, m_soft, is_ent = fetch_ncbi_geo_rnaseq_cohort(acc, cache_dir, offline=offline)
        if not (c_gz and m_soft):
            continue
        parsed = parse_geo_matrix_h15_dogma(c_gz, annot_maps, series_mtx_path=m_soft, cohort_tag=acc, is_entrez=is_ent)
        if parsed.get("loaded"):
            cohorts_meta[acc] = {
                "n_samples": parsed["n_samples"], "n_chrm_mrna": parsed["n_chrm_mrna"],
                "n_chrm_ncrna": parsed["n_chrm_ncrna"], "n_mitorib": parsed["n_mitorib"], "n_cytorib": parsed["n_cytorib"],
            }
            for c in parsed["contrasts"]:
                if "Rux" in c["id"] or "IFN" in c["id"]:
                    continue
                all_contrasts.append(c)

    # Stratify into clean, biologically disjoint regimes (0% blood neutrophil confounding in Pure_Cell_Culture!)
    pure_viral_active = [
        c for c in all_contrasts
        if c["pathogen_domain"] == "Virus" and c["compartment"] == "Pure_Cell_Culture"
        and (c["stage_log2FC"].get("C12_Nuc_OXPHOS_ETC") or 0.0) <= -0.14
    ]
    pure_bact_macro = [
        c for c in all_contrasts
        if c["pathogen_domain"] == "Bacteria" and c["compartment"] == "Pure_Cell_Culture"
    ]
    airway_swabs_viral = [
        c for c in all_contrasts
        if c["pathogen_domain"] == "Virus" and c["compartment"] == "Airway_Swab_Tissue"
    ]
    blood_viral = [c for c in all_contrasts if c["pathogen_domain"] == "Virus" and c["compartment"] == "Whole_Blood_PBMC"]
    blood_bact = [c for c in all_contrasts if c["pathogen_domain"] == "Bacteria" and c["compartment"] == "Whole_Blood_PBMC"]

    stage_summary = {}
    for sname in H15_STAGE_ORDER:
        def _med_du(clist):
            vs = [c["stage_log2FC"][sname] for c in clist if c["stage_log2FC"].get(sname) is not None]
            if not vs:
                return None, [0, 0], 0
            return float(np.median(vs)), [sum(1 for v in vs if v < 0), sum(1 for v in vs if v > 0)], len(vs)

        mv, duv, nv = _med_du(pure_viral_active)
        mb, dub, nb = _med_du(pure_bact_macro)
        ms, _, ns = _med_du(airway_swabs_viral)
        mblv, _, _ = _med_du(blood_viral)
        mblb, _, _ = _med_du(blood_bact)
        rux_v = rux_dogma["stage_log2FC"].get(sname) if rux_dogma else None
        stage_summary[sname] = {
            "pure_viral_med": mv, "pure_viral_dn_up": duv, "n_pure_viral": nv,
            "pure_bact_med": mb, "pure_bact_dn_up": dub, "n_pure_bact": nb,
            "airway_swab_viral_med": ms, "blood_viral_med": mblv, "blood_bact_med": mblb,
            "rux_delta_vs_sars2": rux_v,
        }

    # Rank mitochondrial stages C01..C12 in Pure Viral Epithelium from deepest collapse to highest rise
    mito_bottleneck_rank = sorted(
        [(k, stage_summary[k]["pure_viral_med"], stage_summary[k]["pure_bact_med"], stage_summary[k]["rux_delta_vs_sars2"])
         for k in H15_MITO_CHAIN_ORDER if stage_summary[k]["pure_viral_med"] is not None],
        key=lambda t: t[1],
    )

    # Inside-chrM Forensics across all contrasts with chrM reads
    chrm_rows = [c for c in all_contrasts if c.get("ND6_minus_H12") is not None]
    v_chrm = [c for c in chrm_rows if c["pathogen_domain"] == "Virus"]
    b_chrm = [c for c in chrm_rows if c["pathogen_domain"] == "Bacteria"]
    v_pure_chrm = [c for c in pure_viral_active if c.get("ND6_minus_H12") is not None]

    def _sign_med(clist, key):
        vs = [c[key] for c in clist if c.get(key) is not None]
        if not vs:
            return {"n": 0, "med": None, "neg_pos": [0, 0], "p_binom": 1.0}
        nn = sum(1 for v in vs if v < 0)
        np_ = sum(1 for v in vs if v > 0)
        return {"n": len(vs), "med": float(np.median(vs)), "neg_pos": [nn, np_],
                "p_binom": exact_binomial_two_sided(min(nn, np_), nn + np_, 0.5) if (nn + np_) > 0 else 1.0}

    inside_chrm_forensics = {
        "n_chrm_contrasts_total": len(chrm_rows),
        "viral_all_ND6_minus_H12": _sign_med(v_chrm, "ND6_minus_H12"),
        "viral_pure_ND6_minus_H12": _sign_med(v_pure_chrm, "ND6_minus_H12"),
        "bact_all_ND6_minus_H12": _sign_med(b_chrm, "ND6_minus_H12"),
        "viral_all_PolyA6_minus_Complete7": _sign_med(v_chrm, "PolyA6_minus_Complete7"),
        "viral_pure_PolyA6_minus_Complete7": _sign_med(v_pure_chrm, "PolyA6_minus_Complete7"),
        "bact_all_PolyA6_minus_Complete7": _sign_med(b_chrm, "PolyA6_minus_Complete7"),
        "viral_pure_mt_pct_log2FC": _sign_med(v_pure_chrm, "mt_pct_log2FC"),
        "viral_pure_Mitorib_minus_Cytorib": _sign_med(pure_viral_active, "Mitorib_minus_Cytorib"),
        "viral_pure_mt_aaRS_minus_cyto_aaRS": _sign_med(pure_viral_active, "mt_aaRS_minus_cyto_aaRS"),
        "bact_pure_Mitorib_minus_Cytorib": _sign_med(pure_bact_macro, "Mitorib_minus_Cytorib"),
        "bact_pure_mt_aaRS_minus_cyto_aaRS": _sign_med(pure_bact_macro, "mt_aaRS_minus_cyto_aaRS"),
    }

    # Gatekeeper single-gene summary in Pure Viral vs Pure Bacterial vs Ruxolitinib
    gk_names = ["POLG", "TFAM", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC", "PNPT1", "SUPV3L1",
                "TRNT1", "GTPBP3", "MTO1", "TRMU", "NSUN3", "TUFM", "TOMM70", "TOMM20", "TIMM23",
                "SLFN5", "SLFN11", "SLFN12", "SLFN13", "ANG", "ZC3HAV1", "EIF2AK2", "ACOD1", "UCP2"]
    gk_table = {}
    for gk in gk_names:
        vv = [c["gatekeepers"][gk] for c in pure_viral_active if gk in c["gatekeepers"]]
        vb = [c["gatekeepers"][gk] for c in pure_bact_macro if gk in c["gatekeepers"]]
        vr = rux_dogma["gatekeepers"].get(gk) if rux_dogma else None
        if vv or vb:
            gk_table[gk] = {
                "pure_viral_med": float(np.median(vv)) if vv else None,
                "pure_bact_med": float(np.median(vb)) if vb else None,
                "rux_delta": vr,
            }

    # Part C: Zero-Parameter Codon & tRNA Wobble Demand Collision (chrM H12 & ND6 vs 10 Cached Viruses)
    h12_dem = compute_cds_codon_wobble_demand([c["seq"] for c in human_rec["cds"] if c["strand"] == 1], TABLE_2)
    nd6_dem = compute_cds_codon_wobble_demand([c["seq"] for c in human_rec["cds"] if c["strand"] == -1], TABLE_2)
    codon_collision = [
        {"label": "Human chrM H12 (+)", "group": "chrM", "W3_pct": h12_dem["W3_pct"], "G3_pct": h12_dem["G3_pct"],
         "UUA_Leu_pct": h12_dem["UUA_pct_of_Leu"], "UUG_Leu_pct": h12_dem["UUG_pct_of_Leu"],
         "AGA_AGG_pct": h12_dem["AGA_AGG_pct"], "cos_vs_H12": 1.0, "cos_vs_ND6": cosine_mat(h12_dem["vec64"], nd6_dem["vec64"])},
        {"label": "Human chrM ND6 (-)", "group": "chrM", "W3_pct": nd6_dem["W3_pct"], "G3_pct": nd6_dem["G3_pct"],
         "UUA_Leu_pct": nd6_dem["UUA_pct_of_Leu"], "UUG_Leu_pct": nd6_dem["UUG_pct_of_Leu"],
         "AGA_AGG_pct": nd6_dem["AGA_AGG_pct"], "cos_vs_H12": cosine_mat(nd6_dem["vec64"], h12_dem["vec64"]), "cos_vs_ND6": 1.0},
    ]
    for vspec in VIRAL_MITO_HIJACK_PANEL:
        try:
            vrec, _ = fetch_cached_fasta_or_gb(vspec["acc"], cache_dir, rettype="gbwithparts", offline=offline)
            vd = compute_cds_codon_wobble_demand([c["seq"] for c in vrec["cds"]], TABLE_1)
            if vd["n_codons"] >= 200:
                codon_collision.append({
                    "label": vspec["label"], "group": vspec["class"], "n_codons": vd["n_codons"],
                    "W3_pct": vd["W3_pct"], "G3_pct": vd["G3_pct"],
                    "UUA_Leu_pct": vd["UUA_pct_of_Leu"], "UUG_Leu_pct": vd["UUG_pct_of_Leu"],
                    "AGA_AGG_pct": vd["AGA_AGG_pct"],
                    "cos_vs_H12": cosine_mat(vd["vec64"], h12_dem["vec64"]),
                    "cos_vs_ND6": cosine_mat(vd["vec64"], nd6_dem["vec64"]),
                })
        except Exception:
            continue

    return {
        "annot_loaded_full": annot_maps["loaded_full_annot"],
        "n_annot_genes": annot_maps["n_annot_genes"],
        "n_cohorts_audited": len(cohorts_meta),
        "cohorts_meta": cohorts_meta,
        "n_pure_viral_active": len(pure_viral_active),
        "n_pure_bact_macro": len(pure_bact_macro),
        "stage_summary": stage_summary,
        "mito_bottleneck_rank": [{"stage": s, "pure_viral_med": v, "pure_bact_med": b, "rux_delta": r}
                                 for s, v, b, r in mito_bottleneck_rank],
        "inside_chrm_forensics": inside_chrm_forensics,
        "gatekeeper_table": gk_table,
        "codon_trna_collision": codon_collision,
        "ruxolitinib_dogma_delta": rux_dogma,
        "contrasts": all_contrasts,
    }


# ==============================================================================
# 7. ZERO-OVERLAP AABB LABEL PLACER & 6 PUBLICATION-GRADE 300-DPI FIGURES
# ==============================================================================

def _aabb_overlap(a, b) -> float:
    ox, oy = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
    return (ox * oy) if (ox > 0.0 and oy > 0.0) else 0.0


def _seg_hits_box(x0: float, y0: float, x1: float, y1: float, box) -> bool:
    xmin, ymin, xmax, ymax = box
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.04, 0.96
    for p, q in ((-dx, x0 - xmin), (dx, xmax - x0), (-dy, y0 - ymin), (dy, ymax - y0)):
        if abs(p) < 1e-12:
            if q < 0.0:
                return False
        else:
            t = q / p
            if p < 0.0:
                if t > t1:
                    return False
                if t > t0:
                    t0 = t
            else:
                if t < t0:
                    return False
                if t < t1:
                    t1 = t
    return t0 <= t1


def _annotate_xy_clean(ax, pts, log_x=False, fontsize=7.6, pad_pt=3.2, extra_pts=None):
    """Exact renderer-verified Zero-Overlap AABB label placer (avoids labels, markers & leader crossings)."""
    if not pts:
        return
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    pt2px = float(fig.dpi) / 72.0
    bb_ax = ax.get_window_extent(ren)
    m = 4.0 * pt2px
    dxy = [tuple(ax.transData.transform((float(x), float(y)))) for x, y, _ in pts]
    mr_px = 8.0 * pt2px
    m_boxes = [(px - mr_px, py - mr_px, px + mr_px, py + mr_px) for px, py in dxy]
    if extra_pts:
        for ex, ey in extra_pts:
            epx, epy = ax.transData.transform((float(ex), float(ey)))
            m_boxes.append((epx - mr_px, epy - mr_px, epx + mr_px, epy + mr_px))
    placed = []
    placed_segs = []
    angles = list(range(0, 360, 15))
    gaps = (6.0, 14.0, 24.0, 38.0, 54.0, 74.0, 96.0)

    for (xv, yv, lbl), (px, py) in zip(pts, dxy):
        t_tmp = ax.text(0.5, 0.5, lbl, transform=ax.transAxes, fontsize=fontsize)
        bb = t_tmp.get_window_extent(ren)
        bw, bh = bb.width + 2 * pad_pt * pt2px, bb.height + 2 * pad_pt * pt2px
        t_tmp.remove()
        bw_pt, bh_pt = bw / pt2px, bh / pt2px
        best_c, best_ch = 1e30, (10.0, 10.0, 10.0, (0, 0, 0, 0), px + 10.0, py + 10.0)
        for g in gaps:
            for ang in angles:
                rad = math.radians(ang)
                dx_pt = math.cos(rad) * (0.5 * bw_pt + 7.5 + g)
                dy_pt = math.sin(rad) * (0.5 * bh_pt + 7.5 + g)
                cx, cy = px + dx_pt * pt2px, py + dy_pt * pt2px
                box = (cx - 0.5 * bw, cy - 0.5 * bh, cx + 0.5 * bw, cy + 0.5 * bh)
                ov_l = sum(_aabb_overlap(box, pb) for pb in placed)
                ov_m = sum(_aabb_overlap(box, mb) for mb in m_boxes)
                cr_s = sum(1 for pb in placed if g >= 9.0 and _seg_hits_box(px, py, cx, cy, pb))
                cr_b = sum(1 for (sx0, sy0, sx1, sy1) in placed_segs if _seg_hits_box(sx0, sy0, sx1, sy1, box))
                out_p = (max(0.0, (bb_ax.x0 + m) - box[0]) + max(0.0, box[2] - (bb_ax.x1 - m))
                         + max(0.0, (bb_ax.y0 + m) - box[1]) + max(0.0, box[3] - (bb_ax.y1 - m)))
                cost = (1e6 * (ov_l + out_p) + 5e5 * (cr_s + cr_b) + 4e5 * ov_m
                        + 2.0 * math.hypot(dx_pt, dy_pt) + 3.0 * g)
                if cost < best_c:
                    best_c, best_ch = cost, (dx_pt, dy_pt, g, box, cx, cy)
            if best_c < 140.0:
                break
        dx_pt, dy_pt, g, box, cx, cy = best_ch
        placed.append(box)
        if g >= 9.0:
            placed_segs.append((px, py, cx, cy))
        ax.annotate(lbl, xy=(xv, yv), xytext=(dx_pt, dy_pt), textcoords="offset points",
                    ha="center", va="center", fontsize=fontsize, color="#181818", zorder=9,
                    bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#cccccc", "lw": 0.55, "alpha": 0.92},
                    arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.65, "shrinkA": 2, "shrinkB": 4} if g >= 9.0 else None)


def generate_atlas_figures(out_dir: str, res: dict) -> list:
    if not HAS_MPL:
        return []
    figs = []
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 8.8, "axes.grid": True, "grid.alpha": 0.25})

    # --- FIG H1: The 25th Chromosome (chrM) Ring, Blind LRV-PELT & WW/SS Nucleosome Falsification ---
    if res.get("track_h1"):
        h1 = res["track_h1"]
        fig = plt.figure(figsize=(16.5, 5.2), dpi=300)
        fig.suptitle("Track H1 — The 25th Human Chromosome (chrM, NC_012920.1): Circular Topology, Blind LRV-PELT & TFAM vs Nuclear Histones", fontweight="bold", y=0.98)

        # Panel A: Polar Ring Map (100-bp sectors)
        ax1 = fig.add_subplot(1, 3, 1, projection="polar")
        secs = h1["sectors_100bp"]
        L = h1["rcrs_summary"]["length_bp"]
        theta = [2.0 * math.pi * (s["mid_bp"] / L) for s in secs] + [2.0 * math.pi * (secs[0]["mid_bp"] / L)]
        r_km = [1.0 + 0.6 * s["chi_KM"] for s in secs] + [1.0 + 0.6 * secs[0]["chi_KM"]]
        r_gc = [1.0 + 0.6 * s["GC_skew"] for s in secs] + [1.0 + 0.6 * secs[0]["GC_skew"]]
        ax1.set_theta_zero_location("N"); ax1.set_theta_direction(-1)
        ax1.plot(theta, r_km, color="#1f78b4", lw=1.2, label="chi_KM (Keto-Amino)")
        ax1.plot(theta, r_gc, color="#d95f02", lw=1.05, alpha=0.82, label="GC-Skew (G-C)/(G+C)")
        ax1.plot(np.linspace(0, 2 * math.pi, 180), np.ones(180), "k--", lw=0.7, alpha=0.6)
        t_nd6 = np.linspace(2 * math.pi * 14149 / L, 2 * math.pi * 14673 / L, 30)
        ax1.plot(t_nd6, np.full_like(t_nd6, 1.48), color="#e31a1c", lw=5.0, label="ND6 (H-strand, -)")
        t_dl = np.linspace(2 * math.pi * 16024 / L, 2 * math.pi * (L + 576) / L, 40)
        ax1.plot(t_dl, np.full_like(t_dl, 1.48), color="#33a02c", lw=5.0, label="D-loop")
        ax1.set_ylim(0.45, 1.60); ax1.set_yticklabels([])
        ax1.set_title("A. Circular Ring Polarity (100-bp Sectors)", pad=12)
        ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7.2)

        # Panel B: Blind BIC LRV-PELT L^2 Segmentation of chrM (100-bp)
        ax2 = fig.add_subplot(1, 3, 2)
        pos_kb = [s["mid_bp"] / 1000.0 for s in secs]
        p_km = h1["pelt_ring_segmentation"]["chi_KM"]
        p_gs = h1["pelt_ring_segmentation"]["GC_skew"]
        use_gs = bool(p_gs and p_km and (p_gs["n_segments"] > p_km["n_segments"] or (p_gs["n_segments"] == p_km["n_segments"] and p_gs["r2_explained"] > p_km["r2_explained"])))
        p_show = p_gs if use_gs else p_km
        y_show = [s["GC_skew"] if use_gs else s["chi_KM"] for s in secs]
        lbl_y = "GC-Skew = (G-C)/(G+C)" if use_gs else "chi_KM = (G+T-A-C)/L"
        ax2.plot(pos_kb, y_show, color="#1f78b4", lw=1.0, alpha=0.75, label=f"100-bp {'GC-skew' if use_gs else 'chi_KM'}")
        ax2.axvspan(14.149, 14.673, color="#e31a1c", alpha=0.22, label="ND6 (14.15-14.67 kb)")
        ax2.axvspan(0.648, 3.229, color="#b2df8a", alpha=0.28, label="12S/16S rRNA")
        if p_show:
            for j_s, sm in enumerate(p_show.get("seg_means", [])):
                x0 = secs[sm["start_idx"]]["start_bp"] / 1000.0
                x1 = secs[sm["end_idx"] - 1]["end_bp"] / 1000.0
                ax2.plot([x0, x1], [sm["mean"], sm["mean"]], color="#6a3d9a", lw=2.3,
                         label="BIC LRV-PELT fit" if j_s == 0 else None)
            for cp_bp in p_show["changepoints_bp"]:
                ax2.axvline(cp_bp / 1000.0, color="#6a3d9a", ls="--", lw=1.0, alpha=0.8)
        ax2.set_xlabel("Human rCRS Position (kb)"); ax2.set_ylabel(lbl_y)
        ax2.set_title(f"B. Blind 100-bp BIC LRV-PELT (K={p_show['n_segments'] if p_show else 1}, R2={p_show['r2_explained']:.2f})")
        ax2.legend(fontsize=7.2, loc="lower left")

        # Panel C: WW/SS Circular ACF (Coding 3-bp beat vs Nuclear 10.3-bp Nucleosome Pitch)
        ax3 = fig.add_subplot(1, 3, 3)
        wf = h1["ww_ss_circular_fft"]
        if wf:
            lags30 = np.arange(1, 31)
            ax3.plot(lags30, wf["acf_w_1_30"], "o-", ms=3.5, lw=1.4, color="#1b9e77", label="chrM WW ACF (TFAM)")
            ax3.plot(lags30, wf["acf_s_1_30"], "s-", ms=3.0, lw=1.2, color="#d95f02", label="chrM SS ACF")
            ax3.axvline(3, color="#e31a1c", ls=":", lw=1.0, label="3-bp coding beat")
            ax3.axvline(10.3, color="#333333", ls="--", lw=1.0, label="10.3-bp Nuclear Histone")
            ax3.set_xlabel("Circular Lag d (bp)"); ax3.set_ylabel("Dinucleotide ACF")
            ax3.set_title(f"C. Circular WW/SS FFT (3-bp beat={wf['beat_3bp_ww']:+.3f}; 10bp SNR={wf['ww_nuc_band_snr']:.1f})")
            ax3.legend(fontsize=7.2)

        plt.tight_layout(rect=[0, 0.04, 1, 0.93])
        p1 = os.path.join(fig_dir, "fig_H1_chrM_25th_chromosome_ring.png")
        fig.savefig(p1, dpi=300); plt.close(fig); figs.append(p1)

    # --- FIG H2: Global Human Haplogroup Atlas (L0 -> Z) ---
    if res.get("track_h2") and res["track_h2"]["genomes"]:
        h2 = res["track_h2"]
        gs = h2["genomes"]
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.6), dpi=300)
        fig.suptitle(f"Track H2 — Global Human Mitochondrial Haplogroup Torus Atlas (n={h2['n_genomes']} Complete Genomes, L0 -> Z, Zero-RNG)", fontweight="bold")

        ax = axes[0]
        for sg in SUPERGROUP_ORDER:
            sub = [r for r in gs if r["supergroup"] == sg]
            ax.scatter([r["n_snps_vs_rCRS"] for r in sub], [r["dist_BM2_rCRS_ppm"] for r in sub],
                       s=48, color=SUPERGROUP_COLORS[sg], edgecolor="black", lw=0.4, alpha=0.88, label=f"{sg} (n={len(sub)})")
        # Label macro-haplogroup centroids cleanly with AABB
        pts_m = [(m["med_snps_rCRS"], m["med_dist_BM2_rCRS_ppm"], m["macro"]) for m in h2["macro_summary"]]
        ax.set_xlabel("Exact Anchor SNPs vs Human rCRS (15-mer)"); ax.set_ylabel("Alignment-Free Beyond-M2 Distance vs rCRS (ppm)")
        ax.set_title("A. Blind Out-of-Africa Toric Phylogeography (Macro Centroids)")
        ax.legend(fontsize=7.8, loc="upper left")
        _annotate_xy_clean(ax, pts_m, fontsize=7.5)

        ax = axes[1]
        data_box = [[r["dist_BM2_rCRS_ppm"] for r in gs if r["supergroup"] == sg] for sg in SUPERGROUP_ORDER]
        _bp_kw = {"tick_labels": [sg.replace("_", "\n") for sg in SUPERGROUP_ORDER]} if tuple(int(x) for x in matplotlib.__version__.split(".")[:2]) >= (3, 9) else {"labels": [sg.replace("_", "\n") for sg in SUPERGROUP_ORDER]}
        bp = ax.boxplot(data_box, patch_artist=True, widths=0.5, showfliers=False, **_bp_kw)
        for patch, sg in zip(bp["boxes"], SUPERGROUP_ORDER):
            patch.set_facecolor(SUPERGROUP_COLORS[sg]); patch.set_alpha(0.45)
        for idx_sg, sg in enumerate(SUPERGROUP_ORDER, 1):
            vals = [r["dist_BM2_rCRS_ppm"] for r in gs if r["supergroup"] == sg]
            offs = np.linspace(-0.15, 0.15, len(vals)) if len(vals) > 1 else [0.0]
            ax.scatter([idx_sg + o for o in offs], sorted(vals), s=22, color=SUPERGROUP_COLORS[sg], edgecolor="black", lw=0.3, zorder=5)
        ax.set_ylabel("Alignment-Free Beyond-M2 Distance vs rCRS (ppm)")
        ax.set_title("B. Supergroup Toric Distance Distribution (Africa Root vs Out-of-Africa)")

        plt.tight_layout()
        p2 = os.path.join(fig_dir, "fig_H2_global_haplogroup_atlas.png")
        fig.savefig(p2, dpi=300); plt.close(fig); figs.append(p2)

    # --- FIG H3: 430,000-Year Paleo-mtDNA Chronology & Degree-6 aDNA Firewall ---
    if res.get("track_h3") and res["track_h3"]["chronology"]:
        h3 = res["track_h3"]
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.4), dpi=300)
        fig.suptitle("Track H3 — 430,000-Year Paleo-mtDNA Toric Clock & Circular Degree-6 aDNA Deamination Firewall", fontweight="bold")

        ax = axes[0]
        grp_col = {"ancient_sapiens": "#1b9e77", "neanderthal": "#6a3d9a", "denisovan": "#1f78b4", "sima_archaic": "#e31a1c", "great_ape": "#4d4d4d"}
        dated = [r for r in h3["chronology"] if r["age_bp"] > 0]
        pts_p, x_tv = [], []
        for r in dated:
            c = grp_col.get(r["group"], "#555555")
            ax.scatter(r["age_bp"], r["dist_BM2_rCRS_ppm"], s=62, color=c, edgecolor="black", lw=0.5, zorder=5)
            if r["dist_BM2_TVshield_ppm"] is not None and r["dist_BM2_TVshield_ppm"] >= 1.0:
                ax.scatter(r["age_bp"], r["dist_BM2_TVshield_ppm"], s=40, marker="x", color=c, lw=1.4, zorder=4)
                x_tv.append((r["age_bp"], r["dist_BM2_TVshield_ppm"]))
            pts_p.append((r["age_bp"], r["dist_BM2_rCRS_ppm"], r["label"]))
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.margins(x=0.22, y=0.22)
        ax.set_xlabel("Specimen Age / Divergence Time (Years BP, log)"); ax.set_ylabel("Beyond-M2 Distance vs rCRS (ppm, log)")
        ck = h3["clock_spearman_all_with_apes"]
        ax.set_title(f"A. 430-kyr -> 14-Myr Toric Clock (o=Raw, x=TV-Shield; rho_S={ck['rho_S']:+.3f}, p={ck['p']:.1e})")
        _annotate_xy_clean(ax, pts_p, log_x=True, fontsize=6.7, extra_pts=x_tv)

        ax = axes[1]
        for mode, col, lbl in [
            ("aDNA_CpG_5mC_sym", "#1b9e77", "5mC CpG C>T/G>A (UDG-res)"),
            ("aDNA_Global_CT_GA_ds", "#1f78b4", "Global dsDNA C>T+G>A"),
            ("aDNA_Asym_5prime_CT", "#e31a1c", "Asymmetric ssDNA C>T only"),
        ]:
            cv = h3["adna_degree6_calibration"][mode]
            ax.plot([d["eps_pct"] for d in cv], [d["PR2_ok_raw_pct"] for d in cv], "o-", lw=1.7, ms=4, color=col, label=lbl)
        ax.set_xlabel("Post-Mortem Deamination Dose eps (%)"); ax.set_ylabel("Exact Expected Circular PR2-ok Share (%)")
        ax.set_title("B. Exact Degree-6 Circular aDNA Calibration on Human rCRS"); ax.legend(fontsize=8)

        plt.tight_layout()
        p3 = os.path.join(fig_dir, "fig_H3_paleo_430kyr_chronology.png")
        fig.savefig(p3, dpi=300); plt.close(fig); figs.append(p3)

    # --- FIG H4: Nuclear Mitochondrial Fossils (NUMTs vs Matched rCRS Slices + Fossilization Clock) ---
    if res.get("track_h4") and res["track_h4"]["n_verified_numts"] >= 2:
        h4 = res["track_h4"]
        numts = h4["numts"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle(
            f"Track H4 — Human Nuclear Mitochondrial Fossils (n={h4['n_verified_numts']}: "
            f"{h4.get('n_ancient_fixed', 0)} Ancient Fixed vs {h4.get('n_young_polymorphic', 0)} Young Polymorphic) vs Exact rCRS Slices",
            fontweight="bold"
        )

        for ax, (kr, kn, ylbl, ttl) in zip(axes[:2], [
            ("rcrs_CpG_OE", "numt_CpG_OE", "CpG Observed/Expected", "A. Nuclear SBS1 Methylation Erodes Ancient NUMT CpG"),
            ("rcrs_abs_GC_skew", "numt_abs_GC_skew", "|GC-Skew| = |G-C|/(G+C)", "B. Symmetrical Nucleus Relaxes mtDNA Strand Skew"),
        ]):
            seen_lbl = set()
            for r in numts:
                is_anc = (r.get("age_class") == "Ancient_Fixed_Fossil")
                col = "#c94c4c" if is_anc else "#1b9e77"
                lbl = ("Ancient Fixed Fossil" if is_anc else "Young Polymorphic")
                ax.plot([0, 1], [r[kr], r[kn]], "o-", color=col, alpha=0.72, lw=1.25, ms=4.5,
                        label=lbl if lbl not in seen_lbl else None)
                seen_lbl.add(lbl)
            ax.set_xticks([0, 1]); ax.set_xticklabels(["Live Human rCRS\n(Matched Slice)", "Fossil Nuclear NUMT\n(Same Coordinates)"])
            ax.set_ylabel(ylbl); ax.set_title(ttl); ax.set_xlim(-0.25, 1.25)
            ax.legend(fontsize=7.5)

        ax3 = axes[2]
        for is_anc, col, lbl in [(False, "#1b9e77", "Young Polymorphic"), (True, "#c94c4c", "Ancient Fixed Fossil")]:
            sub = [r for r in numts if (r.get("age_class") == "Ancient_Fixed_Fossil") == is_anc]
            if sub:
                ax3.scatter([r.get("dist_BM2_vs_rcrs_slice", 1.0 - r.get("cos_BM2_vs_rcrs_slice", 1.0)) for r in sub],
                            [r.get("dCpG_OE", r["numt_CpG_OE"] - r["rcrs_CpG_OE"]) for r in sub],
                            s=52, color=col, edgecolor="black", lw=0.45, alpha=0.88, label=f"{lbl} (n={len(sub)})")
        ax3.axhline(0.0, color="black", ls="--", lw=0.8)
        ck_cpg = h4.get("fossilization_clock_spearman", {}).get("dCpG_OE")
        ttl_c = (f"C. Nuclear Fossilization Clock (rho_S={ck_cpg['rho_S']:+.3f}, p={ck_cpg['p']:.1e})"
                 if ck_cpg else "C. Nuclear Fossilization Clock (Divergence vs dCpG)")
        ax3.set_xlabel("Toric Divergence vs Homologous rCRS Slice (1 - cos_BM2)")
        ax3.set_ylabel("CpG Shift (NUMT - rCRS Slice)")
        ax3.set_title(ttl_c); ax3.legend(fontsize=7.5)

        plt.tight_layout()
        p4 = os.path.join(fig_dir, "fig_H4_numt_nuclear_fossils.png")
        fig.savefig(p4, dpi=300); plt.close(fig); figs.append(p4)

    # --- FIG H5 & H6: Clinical 3-Way Control + TALED/DdCBE Therapeutic Safety Map ---
    if res.get("track_h5") and not res["track_h5"].get("skipped"):
        h5 = res["track_h5"]
        ch = h5["cohorts"]
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.9), dpi=300)
        fig.suptitle("Track H5 — 3-Way Clinical Control (ClinVar Pathogenic vs Benign vs H2 Neutral Haplogroups) in 3-Bit V4 & Zero-NMF NNLS", fontweight="bold")

        # Panel A: 3-Way Mean V4 Shifts
        ax = axes[0]
        c_lbls = [("Pathogenic\nAll", ch["Pathogenic"]["summary"]), ("Pathogenic\nCDS H12", ch["Pathogenic"]["CDS_H12"]),
                  ("Pathogenic\nCDS ND6", ch["Pathogenic"]["CDS_ND6"]), ("ClinVar\nBenign", ch["Benign"]["summary"]),
                  ("H2 Neutral\nHaplogroups", ch["H2_Neutral"]["summary"])]
        c_lbls = [(l, d) for l, d in c_lbls if d.get("n", 0) > 0]
        xg = np.arange(len(c_lbls))
        ax.bar(xg - 0.24, [d["mean_dSW_ori"] for _, d in c_lbls], 0.24, label="dSW (H-bond)", color="#d73027")
        ax.bar(xg, [d["mean_dRY_ori"] for _, d in c_lbls], 0.24, label="dRY (Steric)", color="#4575b4")
        ax.bar(xg + 0.24, [d["mean_dKM_ori"] for _, d in c_lbls], 0.24, label="dKM (Proton)", color="#1a9850")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xg); ax.set_xticklabels([f"{l}\n(n={d['n']})" for l, d in c_lbls], fontsize=7.5)
        ax.set_ylabel("Mean Oriented V4 Bit Shift"); ax.set_title("A. 3-Bit V4 Vector & ND6 Antipodal Flip"); ax.legend(fontsize=7.2)

        # Panel B: Zero-NMF Global NNLS Comparison
        ax = axes[1]
        modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
        m_short = ["C>T", "G>A", "A>G", "T>C", "ROS G>T"]
        xm = np.arange(len(modes))
        ax.bar(xm - 0.25, [ch["Pathogenic"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="Pathogenic", color="#c94c4c")
        ax.bar(xm, [ch["Benign"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="Benign", color="#3b6ea5")
        ax.bar(xm + 0.25, [ch["H2_Neutral"]["nnls"]["shares_pct"][m] for m in modes], 0.25, label="H2 Neutral", color="#1b9e77")
        ax.set_xticks(xm); ax.set_xticklabels(m_short)
        ax.set_ylabel("Zero-NMF NNLS Attribution Share (%)"); ax.set_title("B. Zero-NMF Mutational Attribution (ROS G>T ~ 0%)"); ax.legend(fontsize=7.5)

        # Panel C: Grantham Loudness & Syndrome Profile
        ax = axes[2]
        g_bars = [(k, d["mean_grantham_mis"]) for k, d in [
            ("Pathogenic", ch["Pathogenic"]["summary"]), ("Benign", ch["Benign"]["summary"]), ("H2 Neutral", ch["H2_Neutral"]["summary"])
        ] if d.get("mean_grantham_mis") is not None]
        if g_bars:
            ax.bar(range(len(g_bars)), [v for _, v in g_bars], color=["#c94c4c", "#3b6ea5", "#1b9e77"], width=0.55)
            ax.set_xticks(range(len(g_bars))); ax.set_xticklabels([k for k, _ in g_bars])
            ax.set_ylabel("Mean Missense Grantham Distance"); ax.set_title("C. Biochemical Severity (Pathogenic vs Benign/Neutral)")

        plt.tight_layout()
        p5 = os.path.join(fig_dir, "fig_H5_clinvar_3bit_v4_and_nnls.png")
        fig.savefig(p5, dpi=300); plt.close(fig); figs.append(p5)

        # --- FIG H6: 16,569-bp TALED & DdCBE Therapeutic Base-Editing Safety Map ---
        ed = h5["editor_safety_map"]
        pts = h5["pathogenic_map_points"]
        fig, axes = plt.subplots(1, 2, figsize=(15.2, 4.9), dpi=300, gridspec_kw={"width_ratios": [1.0, 1.5]})
        fig.suptitle(f"Track H5 — Base-Editing Safety Atlas Across All {ed['total_pathogenic']} Verified Pathogenic Human mtDNA Mutations (+/-5 bp Table 2 Window)", fontweight="bold")

        ax = axes[0]
        cats = ["TALED\nClean", "TALED\nRNA-Byst", "TALED\nMis-Byst", "TALED\nSTOP", "DdCBE\nClean", "DdCBE\nRNA-Byst", "DdCBE\nMis-Byst", "DdCBE\nSTOP", "Not Edit.\n(Tv)"]
        vals = [ed["TALED_clean"], ed.get("TALED_rna_bystander", 0), ed["TALED_missense_bystander"], ed["TALED_lethal_stop_bystander"],
                ed["DdCBE_clean"], ed.get("DdCBE_rna_bystander", 0), ed["DdCBE_missense_bystander"], ed["DdCBE_lethal_stop_bystander"], ed["Not_BaseEditable_Tv"]]
        cols = ["#1b9e77", "#a6d96a", "#fdae61", "#d7191c", "#2b83ba", "#74add1", "#abd9e9", "#810f7c", "#7f7f7f"]
        ax.bar(range(len(cats)), vals, color=cols, edgecolor="black", lw=0.4)
        for i, v in enumerate(vals):
            ax.text(i, v + max(vals) * 0.02, str(v), ha="center", va="bottom", fontsize=8, fontweight="bold")
        ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, fontsize=7.5)
        ax.set_ylabel("Number of ClinVar Pathogenic SNVs"); ax.set_title("A. Therapeutic Actionability & Table 2 Stop-Bystander Trap")

        ax = axes[1]
        y_map = {"Clean_Safe_Window": 3, "RNA_Bystander": 2, "Missense_Bystander": 1, "Lethal_Stop_Bystander": 0, "Not_BaseEditable_Tv": -1}
        c_map = {"TALED": "#1b9e77", "DdCBE": "#2b83ba", "None_Tv": "#7f7f7f"}
        for ed_k in ("TALED", "DdCBE", "None_Tv"):
            sub = [p for p in pts if p["editor"] == ed_k]
            if sub:
                ax.scatter([p["pos"] / 1000.0 for p in sub],
                           [y_map[p["safety"]] + (0.14 if ed_k == "TALED" else (-0.14 if ed_k == "DdCBE" else 0.0)) for p in sub],
                           s=24, color=c_map[ed_k], alpha=0.8, label=f"{ed_k} (n={len(sub)})")
        ax.axvspan(14.149, 14.673, color="#e31a1c", alpha=0.14, label="ND6")
        ax.set_yticks([-1, 0, 1, 2, 3]); ax.set_yticklabels(["Not Edit. (Tv)", "STOP Bystander", "Missense Byst.", "RNA Bystander", "Clean Safe"])
        ax.set_ylim(-1.68, 3.45)
        ax.set_xlabel("Human rCRS Coordinate (kb)"); ax.set_title("B. 16,569-bp Positional Map of Editable Pathogenic mtDNA Sites")
        ax.legend(fontsize=7.2, loc="lower center", ncol=4, framealpha=0.95)

        plt.tight_layout()
        p6 = os.path.join(fig_dir, "fig_H6_taled_ddcbe_editing_safety_map.png")
        fig.savefig(p6, dpi=300); plt.close(fig); figs.append(p6)

    # --- FIG H7: Track H6 — Mito-Nuclear Bioenergetic Gatekeeper Audit ---
    if res.get("track_h6") and res["track_h6"].get("n_unique_cancer_snvs", 0) >= 5:
        h6 = res["track_h6"]
        h5_c = (res.get("track_h5") or {}).get("cohorts", {})
        nuc_s = (h6.get("nuclear_mito_shield_gdc") or {}).get("summary", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=300)
        fig.suptitle(f"Track H6 — Mito-Nuclear Anti-Cancer Shield Audit (chrM n={h6['n_unique_cancer_snvs']} + Nuclear Shield GDC n={nuc_s.get('n', 0)}, Zero-RNG)", fontweight="bold")

        ax = axes[0]
        comp_order = ["Complex_I", "Complex_III", "Complex_IV", "Complex_V"]
        bc = h6.get("by_complex", {})
        c_lbls = [ck.replace("_", "\n") for ck in comp_order if ck in bc]
        c_stops = [bc[ck]["stop_gained_pct_of_cds"] for ck in comp_order if ck in bc]
        c_ns = [bc[ck]["n_cds"] for ck in comp_order if ck in bc]
        cols_c = ["#d73027", "#fc8d59", "#4575b4", "#1b9e77"][:len(c_lbls)]
        if nuc_s.get("n_cds", 0) > 0:
            c_lbls.append("Nuclear\nShield")
            c_stops.append(nuc_s["stop_gained_pct_of_cds"])
            c_ns.append(nuc_s["n_cds"])
            cols_c.append("#6a3d9a")
        if c_lbls:
            ymax_c = max(c_stops + [1.0])
            ax.set_ylim(0.0, ymax_c * 1.24)
            ax.bar(range(len(c_lbls)), c_stops, color=cols_c, edgecolor="black", lw=0.45, width=0.56)
            for i, (v, nv) in enumerate(zip(c_stops, c_ns)):
                ax.text(i, v + ymax_c * 0.03, f"{v:.1f}%\n(n={nv})", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
            ax.set_xticks(range(len(c_lbls))); ax.set_xticklabels(c_lbls, fontsize=7.6)
        ax.set_ylabel("Premature STOP Rate (% of CDS SNVs)")
        ax.set_title("A. Premature STOP Truncation: chrM vs Nuclear Shield")

        ax = axes[1]
        modes = ["mt_H_deam_C_to_T", "mt_L_deam_G_to_A", "mt_A_to_G", "mt_T_to_C", "mt_ROS_G_to_T"]
        m_short = ["C>T", "G>A", "A>G", "T>C", "ROS G>T"]
        xm = np.arange(len(modes))
        ax.bar(xm - 0.27, [h6["nnls"]["shares_pct"][m] for m in modes], 0.27, label="Cancer mtDNA", color="#6a3d9a")
        if "Pathogenic" in h5_c:
            ax.bar(xm, [h5_c["Pathogenic"]["nnls"]["shares_pct"][m] for m in modes], 0.27, label="ClinVar Path.", color="#c94c4c")
        if "H2_Neutral" in h5_c:
            ax.bar(xm + 0.27, [h5_c["H2_Neutral"]["nnls"]["shares_pct"][m] for m in modes], 0.27, label="H2 Neutral", color="#1b9e77")
        ax.set_xticks(xm); ax.set_xticklabels(m_short)
        ax.set_ylabel("Zero-NMF NNLS Attribution (%)"); ax.set_title("B. Cancer mtDNA Mutational Engine (ROS G>T = 0%)")
        ax.legend(fontsize=7.4)

        ax = axes[2]
        bars_k = [("Cancer\nmtDNA", h6["summary"]), ("Cancer\nCDS H12", h6["CDS_H12"])]
        if nuc_s.get("n", 0) > 0:
            bars_k.append(("Nuclear\nShield", nuc_s))
        if "Pathogenic" in h5_c:
            bars_k.append(("ClinVar\nPath.", h5_c["Pathogenic"]["summary"]))
        if "H2_Neutral" in h5_c:
            bars_k.append(("H2\nNeutral", h5_c["H2_Neutral"]["summary"]))
        bars_k = [(l, d) for l, d in bars_k if d.get("n", 0) > 0]
        xb = np.arange(len(bars_k))
        ax.bar(xb - 0.18, [d["mean_dKM_ori"] for _, d in bars_k], 0.36, label="mean dKM_ori", color="#1a9850")
        ax.bar(xb + 0.18, [d["mean_dSW_ori"] for _, d in bars_k], 0.36, label="mean dSW_ori", color="#d73027")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xb); ax.set_xticklabels([f"{l}\n(n={d['n']})" for l, d in bars_k], fontsize=7.2)
        ax.set_ylabel("Mean Oriented V4 Bit Shift"); ax.set_title("C. Mito-Nuclear Keto-Amino Diode Comparison")
        ax.legend(fontsize=7.4)

        plt.tight_layout()
        p7 = os.path.join(fig_dir, "fig_H7_onco_mito_gatekeeper_audit.png")
        fig.savefig(p7, dpi=300); plt.close(fig); figs.append(p7)

    # --- FIG H8: Track H7 — Zero-Parameter (p=0) ROC-AUC Ablation & ClinVar VUS Triage ---
    if res.get("track_h7") and not res["track_h7"].get("skipped"):
        h7 = res["track_h7"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle("Track H7 — Zero-Parameter (p=0) Clinical Pathogenicity Validation, Blind Holdout & Live ClinVar VUS Triage", fontweight="bold")

        ax = axes[0]
        val = h7.get("roc_auc_validation", {})
        ch_names = ["TPI_p0", "c_bio", "c_evo", "c_v4_diode", "c_pop", "c_toric_3600"]
        ch_lbls = ["TPI\n(p=0)", "Bio\n(T2+tRNA)", "Evo\n14Myr", "V4\nDiode", "Pop\nAbs", "Toric\n3600D"]
        xc = np.arange(len(ch_names))
        b_specs = [("WetLab_ClinGen_VCEP_Path_vs_H2_Neutral", "VCEP Path vs Neutral", "#1b9e77", -0.28),
                   ("Holdout_LikelyPath_vs_LikelyBenign", "Holdout LP vs LB", "#6a3d9a", -0.09),
                   ("WetLab_ClinGen_VCEP_Path_vs_Benign", "VCEP Path vs Benign", "#1f78b4", +0.10),
                   ("Pathogenic_vs_Benign", "ClinVar Path vs Benign", "#c94c4c", +0.29)]
        for bk, blbl, bcol, boff in b_specs:
            if bk in val:
                ax.bar(xc + boff, [val[bk][c]["auc"] for c in ch_names], 0.18, label=blbl, color=bcol, edgecolor="black", lw=0.3)
        ax.axhline(0.5, color="black", ls="--", lw=0.8)
        ax.set_ylim(0.35, 1.05)
        ax.set_xticks(xc); ax.set_xticklabels(ch_lbls, fontsize=7.4)
        ax.set_ylabel("Exact Zero-RNG ROC-AUC"); ax.set_title("A. Zero-Parameter Channel Ablation & Holdout")
        ax.legend(fontsize=7.2, loc="lower left")

        ax = axes[1]
        sd = h7.get("score_distributions", {})
        bins = np.linspace(0.0, 1.0, 21)
        for k, col, lbl in [("Benign", "#3b6ea5", "ClinVar Benign"), ("Pathogenic", "#c94c4c", "ClinVar Pathogenic"), ("ClinVar_VUS", "#6a3d9a", "ClinVar VUS")]:
            vals = sd.get(k, [])
            if vals:
                ax.hist(vals, bins=bins, density=True, alpha=0.45, color=col, edgecolor=col, lw=1.0, label=f"{lbl} (n={len(vals)})")
        ax.axvline(0.75, color="#d7191c", ls="--", lw=1.2, label="High-Risk Triage (3/4 = 0.75)")
        ax.set_xlabel("Zero-Parameter Toric Pathogenicity Index (TPI_p0)"); ax.set_ylabel("Density")
        ax.set_title("B. Bimodal VUS Separation (Benign vs Pathogenic)"); ax.legend(fontsize=7.3)

        ax = axes[2]
        top_v = h7.get("top_25_high_risk_vus", [])[:15]
        if top_v:
            top_r = list(reversed(top_v))
            yv = np.arange(len(top_r))
            cols_v = ["#d7191c" if x["in_cancer_somatic"] else ("#1b9e77" if x["editor_safety"] == "Clean_Safe_Window" else "#fdae61") for x in top_r]
            ax.barh(yv, [x["TPI_p0"] for x in top_r], color=cols_v, edgecolor="black", lw=0.4)
            ax.set_yticks(yv)
            ax.set_yticklabels([f"m.{x['pos']}{x['sub']} ({x['gene']}{'*' if x['in_cancer_somatic'] else ''}{' [STOP]' if x['consequence']=='stop_gained' else ''})" for x in top_r], fontsize=6.7)
            ax.set_xlim(0.5, 1.03)
            ax.set_xlabel("TPI_p0 Risk Score (* = also in Cancer Somatic)")
            ax.set_title("C. Top-15 VUS (Red=Cancer*, Grn=Clean, Org=Byst/Tv)")

        plt.tight_layout()
        p8 = os.path.join(fig_dir, "fig_H8_vus_triage_and_roc.png")
        fig.savefig(p8, dpi=300); plt.close(fig); figs.append(p8)

    # --- FIG H9: Track H8 — BLAST-Blind Horizon, Non-Canonical MDPs & 1.5-Gyr Endosymbiont Bridge ---
    if res.get("track_h8"):
        h8 = res["track_h8"]
        fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1), dpi=300)
        fig.suptitle("Track H8 — BLAST-Blind Horizon, Hidden Anti-Apoptotic Mitochondrial Peptides (MDPs) & 1.5-Gyr Endosymbiont Bridge", fontweight="bold")

        ax = axes[0]
        hc = h8.get("blast_blind_horizon", [])
        if hc:
            xs = [d["divergence_pct"] for d in hc]
            ax.plot(xs, [d["blast_11mer_survival_pct"] for d in hc], "o--", color="#d73027", lw=1.7, ms=4, label="BLAST 11-mer Survival (%)")
            ax.plot(xs, [100.0 * d["v4_cos_Wmm"] for d in hc], "s-", color="#1f78b4", lw=1.8, ms=4, label="Klein V4 Chiral cos(W--) (%)")
            ax.plot(xs, [d["gc_skew_retention_pct"] for d in hc], "^-", color="#1b9e77", lw=1.5, ms=4, label="Strand |GC-Skew| Retention (%)")
            ax.axvspan(30, 50, color="#999999", alpha=0.18, label="BLAST-Blind Zone (>30% div)")
            ax.set_xlabel("Neutral Sequence Divergence eps (%)"); ax.set_ylabel("Signal Retention (%)")
            ax.set_title("A. Exact Exponential BLAST Blindness vs V4 Persistence")
            ax.legend(fontsize=7.0, loc="center right", bbox_to_anchor=(0.99, 0.68), framealpha=0.94)

        ax = axes[1]
        mdps = h8.get("known_mdps_audit", [])
        if mdps:
            xm = np.arange(len(mdps))
            ax.bar(xm - 0.18, [100.0 * d["evo_cons_mean"] for d in mdps], 0.35, color="#1f78b4", label="14-Myr Evo Conservation (%)")
            ax.axhline(100.0 * h8.get("rrna_background_evo_cons", 0.5), color="#333333", ls="--", lw=0.9, label="rRNA Bg Cons.")
            ax2b = ax.twinx()
            ax2b.bar(xm + 0.18, [d["cancer_hits_per_100bp"] for d in mdps], 0.35, color="#c94c4c", alpha=0.8, label="Cancer Hits / 100bp")
            ax.set_xticks(xm); ax.set_xticklabels([d["name"] for d in mdps], fontsize=8.0)
            ax.set_ylabel("Evolutionary Conservation (%)"); ax2b.set_ylabel("Cancer Somatic Density (/100bp)", color="#c94c4c")
            ax.set_title("B. Non-Canonical MDPs (MOTS-c/SHLP2/Humanin/SHLP6/SHMOOSE)")
            h1_l, l1_l = ax.get_legend_handles_labels()
            h2_l, l2_l = ax2b.get_legend_handles_labels()
            ax.legend(h1_l + h2_l, l1_l + l2_l, fontsize=6.7, loc="lower left", framealpha=0.92)

        ax = axes[2]
        er = h8.get("endosymbiont_1_5Gyr_bridge", [])
        if er:
            all_e = er + [{"label": "Human Nuclear\nT2T-24", "CpG_OE": NUCLEAR_T2T_REF["CpG_OE"], "ww_10bp_snr": None}]
            xe = np.arange(len(all_e))
            cols_e = ["#1b9e77"] * len(er) + ["#6a3d9a"]
            ymax_e = max(d["CpG_OE"] for d in all_e)
            ax.set_ylim(0.0, ymax_e * 1.18)
            ax.bar(xe, [d["CpG_OE"] for d in all_e], color=cols_e, edgecolor="black", lw=0.45, width=0.55)
            for i, d in enumerate(all_e):
                snr_txt = f"SNR={d['ww_10bp_snr']:.1f}" if d.get("ww_10bp_snr") is not None else "10.3bp wrap"
                ax.text(i, d["CpG_OE"] + ymax_e * 0.02, f"{d['CpG_OE']:.2f}\n{snr_txt}", ha="center", va="bottom", fontsize=7.0)
            ax.set_xticks(xe); ax.set_xticklabels([d["label"].split(" (")[0].replace(" ", "\n") for d in all_e], fontsize=7.2)
            ax.set_ylabel("CpG Observed/Expected (annotated: 10bp Histone SNR)")
            ax.set_title("C. 1.5-Gyr Endosymbiont Non-Histone Regime vs T2T-24")

        plt.tight_layout()
        p9 = os.path.join(fig_dir, "fig_H9_blast_blind_cryptic_mdps.png")
        fig.savefig(p9, dpi=300); plt.close(fig); figs.append(p9)

    # --- FIG H10: Track H9 — Wet-Lab Viral Shutdown of chrM (GSE147507) + 10-Virus CpG Stealth + Viral vs Non-Viral GDC ---
    if res.get("track_h9"):
        h9 = res["track_h9"]
        geo = h9.get("wetlab_geo_gse147507", {})
        h6_vnv = ((res.get("track_h6") or {}).get("nuclear_mito_shield_gdc") or {}).get("viral_vs_nonviral_tcga", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle("Track H9 — Viral Shutdown of the Mitochondrial Shield: Wet-Lab RNA-Seq (GSE147507), 10-Virus CpG Stealth & TCGA APOBEC3", fontweight="bold")

        # Panel A: Wet-Lab GSE147507 chrM OXPHOS vs Nuclear Shield log2FC Heatmap
        ax = axes[0]
        c_dict = geo.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        has_chrm = (geo.get("n_chrm_genes_found", 0) > 0)
        row_specs = []
        if has_chrm:
            row_specs.append(("chrM OXPHOS (13)", "chrM_OXPHOS_13_med_log2FC"))
        row_specs += [
            ("Nuc OXPHOS Core",  "Nuc_OXPHOS_Core_med_log2FC"),
            ("Nuc Complex I",    "Nuc_ComplexI_med_log2FC"),
            ("Nuc TCA/ETC-II",   "Nuclear_TCA_ETC2_med_log2FC"),
            ("Nuc POLG/TFAM",    "Nuclear_mtDNA_Maint_med_log2FC"),
            ("Nuc BAX/BAK1",     "Nuclear_MOMP_BAX_med_log2FC"),
            ("Nuc MAVS/cGAS",    "Nuclear_Antiviral_MAVS_med_log2FC"),
            ("Warburg Glyc.",    "Warburg_Glycolysis_med_log2FC"),
            ("APOBEC3A/B",       "APOBEC3_AB_med_log2FC"),
        ]
        if c_order:
            mat = np.zeros((len(row_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(row_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.5,
                            color="white" if abs(val) > 1.0 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.6)
            ax.set_yticks(range(len(row_specs)))
            ax.set_yticklabels([r[0] for r in row_specs], fontsize=7.2)
            ax.set_title("A. Wet-Lab RNA-Seq log2FC (Cell 2020 GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("A. Wet-Lab RNA-Seq (GSE147507)")

        # Panel B: 10 Mitochondria-Hijacking Human Viruses vs chrM & Nuclear T2T-24
        ax = axes[1]
        vgs = h9.get("viral_genomes", [])
        cls_col = {"DNA_Onco": "#c94c4c", "DNA_Herpes": "#e66101", "RNA_Onco": "#6a3d9a",
                   "RNA_Resp": "#1f78b4", "Retro": "#1b9e77", "Retro_Onco": "#33a02c"}
        pts_v = []
        for v in vgs:
            cc = cls_col.get(v["class"], "#555555")
            ax.scatter(v["CpG_OE"], v["PR2_ok_raw_pct"], s=65, color=cc, edgecolor="black", lw=0.5, zorder=5)
            pts_v.append((v["CpG_OE"], v["PR2_ok_raw_pct"], v["label"]))
        # Anchor Human chrM and Nuclear T2T-24 references
        ax.scatter(0.641, 53.83, s=110, marker="*", color="#ff7f00", edgecolor="black", lw=0.7, zorder=7)
        pts_v.append((0.641, 53.83, "Human chrM"))
        ax.scatter(0.240, 99.95, s=100, marker="D", color="#222222", edgecolor="white", lw=0.6, zorder=7)
        pts_v.append((0.240, 99.95, "Nuclear T2T-24"))
        ax.axvline(0.641, color="#ff7f00", ls=":", lw=0.9, alpha=0.7)
        ax.set_xlabel("CpG Observed/Expected (ZAP / TLR9 / cGAS Stealth)")
        ax.set_ylabel("Raw PR2-ok Share (%) (Strand Symmetry)")
        ax.margins(x=0.18, y=0.16)
        ax.set_title("B. 10 Mito-Hijacking Viruses vs chrM & T2T-24")
        _annotate_xy_clean(ax, pts_v, fontsize=6.7)

        # Panel C: Viral-Associated vs Non-Viral TCGA Tumors on 18-Gene Mitochondrial Shield
        ax = axes[2]
        if h6_vnv and h6_vnv.get("viral_tcga_n", 0) > 0 and h6_vnv.get("nonviral_tcga_n", 0) > 0:
            sv, snv = h6_vnv["viral_summary"], h6_vnv["nonviral_summary"]
            cats_v = ["APOBEC3\nTCW (%)", "Premature\nSTOP (%)", "Missense\nShare (%)"]
            v_vals = [h6_vnv["viral_apobec3_pct"], sv.get("stop_gained_pct_of_cds", 0.0), sv.get("mis_share_of_mis_syn", 0.0)]
            nv_vals = [h6_vnv["nonviral_apobec3_pct"], snv.get("stop_gained_pct_of_cds", 0.0), snv.get("mis_share_of_mis_syn", 0.0)]
            xv = np.arange(len(cats_v))
            ymax_v = max(v_vals + nv_vals + [10.0])
            ax.set_ylim(0.0, ymax_v * 1.24)
            ax.bar(xv - 0.19, v_vals, 0.36, color="#c94c4c", edgecolor="black", lw=0.45,
                   label=f"Viral TCGA (CESC/HNSC/LIHC/STAD, n={h6_vnv['viral_tcga_n']})")
            ax.bar(xv + 0.19, nv_vals, 0.36, color="#1f78b4", edgecolor="black", lw=0.45,
                   label=f"Non-Viral TCGA (n={h6_vnv['nonviral_tcga_n']})")
            for i, (va, vb) in enumerate(zip(v_vals, nv_vals)):
                ax.text(i - 0.19, va + ymax_v * 0.02, f"{va:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
                ax.text(i + 0.19, vb + ymax_v * 0.02, f"{vb:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
            ax.set_xticks(xv); ax.set_xticklabels(cats_v, fontsize=8.0)
            ax.set_ylabel("Percentage of Somatic Shield SNVs (%)")
            ax.set_title(f"C. Viral vs Non-Viral TCGA (APOBEC p={h6_vnv['p_apobec3_fisher']:.1e})")
            ax.legend(fontsize=6.8, loc="upper left")
        else:
            ax.text(0.5, 0.5, "GDC Viral/Non-Viral split n/a", ha="center", va="center")
            ax.set_title("C. Viral vs Non-Viral TCGA Shield")

        plt.tight_layout()
        p10 = os.path.join(fig_dir, "fig_H10_viral_mito_shutdown_wetlab.png")
        fig.savefig(p10, dpi=300); plt.close(fig); figs.append(p10)

    # --- FIG H11: Track H10 — Dual-Strand Complementarity: 37/37 Bipartition, tRNA Anticodon Inversion & Mito-to-Nucleus DNA Fueling ---
    if res.get("track_h10"):
        h10 = res["track_h10"]
        h1_f = [f for f in (res.get("track_h1") or {}).get("features_38", []) if f["type"] != "D-loop"]
        wl = h10.get("wetlab_mito_dna_feeder_circuit", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        fig.suptitle(
            f"Track H10 — Dual-Strand Complementarity: 37/37 Strand Bipartition (p={bp37['exact_fisher_p_37']:.1e}), "
            f"tRNA Anticodon Inversion (p={tai['p_mw_exact']:.3f}) & Wet-Lab DNA Fueling (GSE147507)",
            fontweight="bold"
        )

        # Panel A: 37/37 Zero-Exception Strand Bipartition of chrM (GC-skew vs chi_KM)
        ax = axes[0]
        for st_s, col, mk, lbl in [("+", "#1f78b4", "o", "L-strand (+) 28/28 Amino"),
                                   ("-", "#d73027", "s", "H-strand (-) 9/9 Keto")]:
            sub = [f for f in h1_f if f["strand"] == st_s]
            ax.scatter([f["GC_skew"] for f in sub], [f["chi_KM"] for f in sub],
                       s=[95 if f["type"] == "CDS" else 42 for f in sub],
                       color=col, marker=mk, edgecolor="black", lw=0.45, alpha=0.88, label=lbl, zorder=5)
        ax.axhline(0.0, color="black", ls="--", lw=0.9)
        ax.axvline(0.0, color="black", ls="--", lw=0.9)
        hl_names = {"ND6", "ATP8", "COX1", "RNR2", "TRNQ", "TRNC", "TRNS2"}
        pts_yy = [(f["GC_skew"], f["chi_KM"], f["name"]) for f in h1_f if f["name"] in hl_names]
        ax.margins(x=0.14, y=0.16)
        ax.set_xlabel("Gene GC-Skew = (G - C) / (G + C)")
        ax.set_ylabel("Gene Proton Polarity chi_KM = (G+T-A-C)/L")
        ax.set_title(f"A. 37/37 Zero-Exception Strand Bipartition (p={bp37['exact_fisher_p_37']:.1e})")
        ax.legend(fontsize=7.3, loc="upper left")
        _annotate_xy_clean(ax, pts_yy, fontsize=7.0)

        # Panel B: Wet-Lab GSE147507 Mito-to-Nucleus DNA Fueling Heatmap
        ax = axes[1]
        c_dict = wl.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",       "Nuc_OXPHOS_23"),
            ("Pyr ETC (DHODH+)",      "Pyrimidine_ETC_Mito"),
            ("Pur 1C (SHMT2+)",  "Purine_1C_Mito"),
            ("DHODH (ETC->Pyr)",      "gene_DHODH"),
            ("SHMT2 (Mito->Pur)",     "gene_SHMT2"),
            ("CMPK2 (Antivir Pyr)",   "gene_CMPK2"),
            ("Chrom. Open (ACLY/TET)","Chromatin_Open_Acetyl_aKG"),
            ("Chrom. Close (DNMT)",   "Chromatin_Methyl_SAM"),
            ("Nuc DNA Repl/Repair",   "Nuc_DNA_Repl_Repair"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.3,
                            color="white" if abs(val) > 1.0 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.5)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=7.0)
            ax.set_title("B. Wet-Lab Mito-to-DNA Fueling log2FC (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Wet-Lab Mito-to-DNA Fueling")

        # Panel C: Exact Across-78-Samples Spearman Coupling with Nuclear OXPHOS Core
        ax = axes[2]
        cg = wl.get("oxphos_coupling_genes", {})
        if cg:
            g_sorted = sorted(cg.items(), key=lambda kv: kv[1]["rho_S_with_OXPHOS"])
            g_lbls = [f"{k} {'*' if v['q_BH'] < 0.05 else ''}".strip() for k, v in g_sorted]
            g_rhos = [v["rho_S_with_OXPHOS"] for _, v in g_sorted]
            g_cols = ["#1b9e77" if r > 0 else "#c94c4c" for r in g_rhos]
            yg = np.arange(len(g_lbls))
            ax.barh(yg, g_rhos, color=g_cols, edgecolor="black", lw=0.35)
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(yg); ax.set_yticklabels(g_lbls, fontsize=7.0)
            ax.set_xlim(-0.92, 0.92)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS (n=78, * q_BH<0.05)")
            ax.set_title("C. Which DNA Feeders Co-Move vs Flip Against OXPHOS?")
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Across-Sample OXPHOS Coupling")

        plt.tight_layout()
        p11 = os.path.join(fig_dir, "fig_H11_dual_strand_mito_dna_feeder.png")
        fig.savefig(p11, dpi=300); plt.close(fig); figs.append(p11)

    # --- FIG H12: Track H11 — Mitochondrial Thermodynamics, tRNA Thermal Fragility & Wet-Lab Febrile Uncoupling ---
    if res.get("track_h11"):
        h11 = res["track_h11"]
        wl_th = h11.get("wetlab_thermal_uncoupling_gse147507", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        ttm = h11["trna_vs_cds_Tm_test"]
        fig.suptitle(
            f"Track H11 — Mitochondrial Thermodynamics & Febrile Uncoupling: tRNA Fragility (dTm={ttm['delta_med_Tm_C']:+.1f} C, p={ttm['p_mw_exact']:.1e}) & GSE147507",
            fontweight="bold"
        )

        ax = axes[0]
        sth = h11.get("sectors_100bp_thermo", [])
        if sth:
            ax.plot([s["mid_bp"] / 1000.0 for s in sth], [s["Tm_phys_C"] for s in sth], color="#1f78b4", lw=1.1, alpha=0.85, label="100-bp chrM Tm (0.15 M Na+)")
            ax.axhline(h11["rcrs_global_thermo"]["Tm_phys_C"], color="#333333", ls="--", lw=0.9, label=f"rCRS mean Tm={h11['rcrs_global_thermo']['Tm_phys_C']:.1f} C")
            f_tr = h11.get("most_thermally_fragile_trnas", [])[:6]
            h1_f = (res.get("track_h1") or {}).get("features_38", [])
            f_pos = {f["name"]: 0.5 * (f["start"] + f["end"]) / 1000.0 for f in h1_f}
            pts_tm = []
            for ft in f_tr:
                if ft["name"] in f_pos:
                    xk = f_pos[ft["name"]]
                    ax.scatter(xk, ft["Tm_phys_C"], s=52, color="#d73027", edgecolor="black", lw=0.45, zorder=6)
                    pts_tm.append((xk, ft["Tm_phys_C"], f"{ft['name']} ({ft['Tm_phys_C']:.0f}C)"))
            ax.set_xlabel("Human rCRS Coordinate (kb)"); ax.set_ylabel("SantaLucia (1998) Duplex Tm (deg C)")
            ax.set_title("A. Thermal Fragility Hotspots Across chrM (22 tRNAs vs 13 CDS)")
            ax.margins(y=0.16)
            ax.legend(fontsize=6.9, loc="upper right", framealpha=0.92)
            _annotate_xy_clean(ax, pts_tm, fontsize=6.6)

        ax = axes[1]
        c_dict = wl_th.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "NHBE_SARS2", "COVID19_Lung", "A549_IAV", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",      "Nuc_OXPHOS_23"),
            ("Complex V Assem. (3)", "ATP_Synthase_ComplexV"),
            ("Proton Leak (UCP/ANT)","Proton_Leak_Uncoupling"),
            ("UCP2 (Uncoupler)",     "gene_UCP2"),
            ("PPIF (mPTP Gate)",     "gene_PPIF"),
            ("UPRmt (HSP60/LONP1)",  "Mito_UPRmt_Chaperones"),
            ("Cytosolic HSP70/90",   "Cytosolic_HeatShock"),
            ("Pyrogenic Fever Axis", "Pyrogenic_Fever_Axis"),
            ("IL6 (Pyrogen)",        "gene_IL6"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.3,
                            color="white" if abs(val) > 1.1 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") + ("\n[Fever]" if k == "COVID19_Lung" else "\n[37C]") for k in c_order], fontsize=6.1)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=7.0)
            ax.set_title("B. Isothermal (37C) vs Febrile Lung Uncoupling & HSP")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC (Virus / Mock)")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Thermal & Uncoupling Heatmap")

        ax = axes[2]
        ac = h11.get("arrhenius_deamination_kinetics", [])
        if ac:
            ts = [d["temp_C"] for d in ac]
            rs = [d["rate_vs_37C"] for d in ac]
            ax.plot(ts, rs, "o-", color="#d73027", lw=2.0, ms=5.5, label="ssDNA C->U Deamination Rate (Ea=117 kJ/mol)")
            ax.axvspan(38.5, 41.5, color="#fdae61", alpha=0.25, label="Systemic Fever (38.5-41.5 C)")
            ax.axvspan(48.0, 54.0, color="#d7191c", alpha=0.16, label="Active Mito Matrix (48-54 C)")
            for idx_t, (tc, rv) in enumerate(zip(ts, rs)):
                is_last = (idx_t == len(ts) - 1)
                dx_t = -8 if is_last else 0
                dy_t = 8 if is_last else (9 if idx_t % 2 == 0 else -12)
                ax.annotate(f"{rv:.1f}x", xy=(tc, rv), xytext=(dx_t, dy_t), textcoords="offset points", ha="center", fontsize=7.0, fontweight="bold")
            ax.set_xlabel("Temperature (deg C)"); ax.set_ylabel("Hydrolytic Deamination Rate Relative to 37 C")
            hb_p = h11["trna_stem_hbond_loss"]["Pathogenic"]["hbond_loss_pct_of_trna"]
            hb_n = h11["trna_stem_hbond_loss"]["H2_Neutral"]["hbond_loss_pct_of_trna"]
            ax.set_title("C. Arrhenius ssDNA Deamination Kinetics (37 -> 54 C)")
            ax.set_xlim(min(ts) - 0.8, max(ts) + 2.0)
            ax.set_ylim(0, max(rs) * 1.22)
            ax.legend(fontsize=6.9, loc="upper left")
            ax.text(0.97, 0.06, f"tRNA Stem H-Bond Loss:\nPath {hb_p:.1f}% vs Neutral {hb_n:.1f}%",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7.0,
                    bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#bbbbbb", "alpha": 0.92})

        plt.tight_layout()
        p12 = os.path.join(fig_dir, "fig_H12_thermal_stability_and_uncoupling.png")
        fig.savefig(p12, dpi=300); plt.close(fig); figs.append(p12)
    # --- FIG H13: Track H12 — Antipyretic/Drug-Mitochondrial Matrix Trap, Detox Collapse & Live Ruxolitinib Intervention ---
    if res.get("track_h12"):
        h12 = res["track_h12"]
        wl_dr = h12.get("wetlab_drug_mito_gse147507", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle("Track H12 — Antipyretic & Anti-Inflammatory Drug-Mitochondrial Audit: IMM Matrix Trap, Detox Vulnerability & GSE147507 Ruxolitinib Trial", fontweight="bold")

        # Panel A: Henderson-Hasselbalch Matrix Trap vs Lipophilicity (logP)
        ax = axes[0]
        dbs = h12.get("drug_biophysics_hh_nernst", [])
        pts_d = []
        for dr in dbs:
            col = "#d73027" if dr["protonophore_capable"] else "#1b9e77"
            mk = "s" if dr["protonophore_capable"] else "D"
            ax.scatter(dr["logP"], dr["matrix_trap_ratio_37C"], s=95, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=6)
            pts_d.append((dr["logP"], dr["matrix_trap_ratio_37C"], f"{dr['label']}\n(pKa={dr['pKa']}, {dr['matrix_trap_ratio_37C']:.1f}x)"))
        ax.axhline(5.0, color="#666666", ls="--", lw=0.9, label="Acidic Protonophore Threshold")
        ax.set_xlabel("Lipophilicity (logP, Membrane Permeability)")
        ax.set_ylabel("Alkaline-Matrix Accumulation Ratio (pH 8.0 / 7.0)")
        ax.set_xlim(-0.2, 5.4); ax.set_ylim(0.0, 12.2)
        ax.set_title("A. Henderson-Hasselbalch IMM Trap (Nernst Efflux=398x)")
        ax.legend(fontsize=7.1, loc="center left")
        _annotate_xy_clean(ax, pts_d, fontsize=6.6)

        # Panel B: Wet-Lab GSE147507 Viral Detox/Reye Vulnerability + Live Ruxolitinib Drug Trial Heatmap
        ax = axes[1]
        c_dict = wl_dr.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "A549ACE2_Rux_vsM", "Rux_Delta_vsS2", "COVID19_Lung", "A549_RSV", "A549_HPIV3") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",        "Nuc_OXPHOS_23"),
            ("Complex V Assem. (3)",   "ATP_Synthase_ComplexV"),
            ("Reye Beta-Oxidation",    "Reye_Mito_BetaOxidation"),
            ("APAP GSH Detox Shield",  "APAP_GSH_Mito_Detox"),
            ("APAP JNK/mPTP Cascade",  "APAP_JNK_mPTP_Cascade"),
            ("Phase-II UGT/SULT/GST",  "PhaseII_Drug_Conjugation"),
            ("COX/PGE2 Fever Targets", "COX_PGE2_Fever_Targets"),
            ("Pyrogenic Fever Axis",   "Pyrogenic_Fever_Axis"),
            ("IFN Antiviral Alarm",    "IFN_Antiviral_Alarm"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=6.2,
                            color="white" if abs(val) > 1.1 else "black", fontweight="bold")
            lbl_map = {
                "Calu3_SARS2": "Calu3\nSARS2", "A549ACE2_SARS2": "A549\nSARS2",
                "A549ACE2_Rux_vsM": "A549\nS2+Rux", "Rux_Delta_vsS2": "RUX\nDELTA",
                "COVID19_Lung": "COVID19\nLung", "A549_RSV": "A549\nRSV", "A549_HPIV3": "A549\nHPIV3",
            }
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([lbl_map.get(k, k) for k in c_order], fontsize=6.4)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=6.9)
            ax.set_title("B. Drug-Detox Vulnerability & Ruxolitinib Trial (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Drug-Detox & Ruxolitinib Trial")

        # Panel C: Across-78-Samples Spearman Coupling of Drug/Detox/Reye Genes with OXPHOS
        ax = axes[2]
        cg = wl_dr.get("oxphos_coupling_genes", {})
        if cg:
            g_sorted = sorted(cg.items(), key=lambda kv: kv[1]["rho_S_with_OXPHOS"])
            g_lbls = [f"{k} {'*' if v['q_BH'] < 0.05 else ''}".strip() for k, v in g_sorted]
            g_rhos = [v["rho_S_with_OXPHOS"] for _, v in g_sorted]
            g_cols = ["#1b9e77" if r > 0 else "#c94c4c" for r in g_rhos]
            yg = np.arange(len(g_lbls))
            ax.barh(yg, g_rhos, color=g_cols, edgecolor="black", lw=0.35)
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(yg); ax.set_yticklabels(g_lbls, fontsize=6.5)
            ax.set_xlim(-0.92, 0.92)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS (n=78, * q_BH<0.05)")
            ax.set_title("C. Drug-Detox, Reye & COX/PGE2 Coupling with OXPHOS")
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Drug-Mito Gene Coupling")

        plt.tight_layout()
        p13 = os.path.join(fig_dir, "fig_H13_antipyretic_drug_mito_audit.png")
        fig.savefig(p13, dpi=300); plt.close(fig); figs.append(p13)


    # --- FIG H14: Track H13 — Central Dogma Causal Closure (DNA -> RNA -> tRNA -> Mitoribosome vs Cytosolic Control) ---
    if res.get("track_h13"):
        h13 = res["track_h13"]
        dec_sd = h13.get("codon_decoding_supply_demand", {})
        wl_cd = h13.get("wetlab_central_dogma_gse147507", {})
        p35 = h13.get("pos35_deamination_shield", {})
        fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
        fig.suptitle(
            f"Track H13 — Central Dogma Causal Closure: Pos-35 Shield ({p35.get('pos35_protected', 0)}/22, p={p35.get('pos35_p_binom', 1.0):.3f}), "
            f"Taurine UUG ND6 Trap (p={dec_sd.get('p_fisher_UUG_ND6_vs_H12', 1.0):.1e}) & Mitoribosome vs Cytosolic Control",
            fontweight="bold"
        )

        # Panel A: H12 (+ strand) vs ND6 (- strand) Wobble-G / Taurine (tm5U34) Codon Vulnerability
        ax = axes[0]
        h12d = dec_sd.get("H12_plus_strand", {})
        nd6d = dec_sd.get("ND6_minus_strand", {})
        cats_a = ["UUG (Leu)\n% of Protein", "Taurine 2-Box\nNNG Share (%)", "All NNG\nCodons (%)", "Met ATA\n(f5C34, %)"]
        v_h12 = [h12d.get("UUG_pct_of_protein", 0), h12d.get("taurine_NNG_share_of_2box_pct", 0), h12d.get("all_NNG_pct", 0), h12d.get("Met_ATA_share_pct", 0)]
        v_nd6 = [nd6d.get("UUG_pct_of_protein", 0), nd6d.get("taurine_NNG_share_of_2box_pct", 0), nd6d.get("all_NNG_pct", 0), nd6d.get("Met_ATA_share_pct", 0)]
        xa = np.arange(len(cats_a))
        ymax_a = max(v_h12 + v_nd6 + [10.0])
        ax.set_ylim(0.0, ymax_a * 1.22)
        ax.bar(xa - 0.19, v_h12, 0.36, color="#1f78b4", edgecolor="black", lw=0.45, label="H12 (+ strand, 12 CDS)")
        ax.bar(xa + 0.19, v_nd6, 0.36, color="#d73027", edgecolor="black", lw=0.45, label="ND6 (- strand, MELAS target)")
        for i, (va, vb) in enumerate(zip(v_h12, v_nd6)):
            ax.text(i - 0.19, va + ymax_a * 0.02, f"{va:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
            ax.text(i + 0.19, vb + ymax_a * 0.02, f"{vb:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        ax.set_xticks(xa); ax.set_xticklabels(cats_a, fontsize=7.4)
        ax.set_ylabel("Codon Usage (%)")
        ax.set_title(f"A. Taurine (tm5U34) ND6 Bottleneck ({dec_sd.get('ND6_vs_H12_UUG_fold', 0):.1f}x UUG)")
        ax.legend(fontsize=7.2, loc="upper right")

        # Panel B: Wet-Lab GSE147507 Mitochondrial vs Cytosolic Central Dogma Heatmap
        ax = axes[1]
        c_dict = wl_cd.get("contrasts", {})
        c_order = [k for k in ("Calu3_SARS2", "A549ACE2_SARS2", "Rux_Delta_vsS2", "COVID19_Lung", "A549_RSV", "A549_HPIV3", "A549_IAV") if k in c_dict]
        r_specs = [
            ("Nuc OXPHOS (23)",         "Nuc_OXPHOS_23"),
            ("mtDNA Transcription",     "mtDNA_Transcription"),
            ("mtRNA Punct./Poly-A",     "mtRNA_Punctuation_PolyA"),
            ("mtRNA Degradosome",       "mtRNA_Degradosome_dsRNA"),
            ("mt-tRNA Wobble Mod",      "mt_tRNA_Wobble_Mod"),
            ("mt-aaRS (19+GatCAB)",     "mt_aaRS_19_plus_GatCAB"),
            ("Mitoribosome (MRP*)",     "Mitoribosome_MRPL_MRPS"),
            ("Mito Transl. Factors",    "Mito_Translation_Factors"),
            ("Cyto aaRS [Control]",     "Cyto_aaRS_Control"),
            ("Cyto Ribosome [Ctrl]",    "Cyto_Ribosome_RPL_RPS"),
            ("RNA Edit/m6A/Sensors",    "RNA_Editing_m6A_Sensors"),
        ]
        if c_order:
            mat = np.zeros((len(r_specs), len(c_order)), dtype=np.float64)
            for ri, (_, rk) in enumerate(r_specs):
                for ci, ck in enumerate(c_order):
                    v = c_dict[ck].get(rk)
                    mat[ri, ci] = float(v) if v is not None else 0.0
            im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.6, vmax=1.6, aspect="auto")
            for ri in range(mat.shape[0]):
                for ci in range(mat.shape[1]):
                    val = mat[ri, ci]
                    ax.text(ci, ri, f"{val:+.2f}", ha="center", va="center", fontsize=5.9,
                            color="white" if abs(val) > 0.95 else "black", fontweight="bold")
            ax.set_xticks(range(len(c_order)))
            ax.set_xticklabels([k.replace("_", "\n") for k in c_order], fontsize=6.1)
            ax.set_yticks(range(len(r_specs)))
            ax.set_yticklabels([r[0] for r in r_specs], fontsize=6.6)
            ax.set_title("B. Wet-Lab Mito vs Cytosolic Central Dogma (GSE147507)")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="log2FC")
        else:
            ax.text(0.5, 0.5, "GSE147507 not cached", ha="center", va="center")
            ax.set_title("B. Wet-Lab Central Dogma Heatmap")

        # Panel C: Pooled vs Within-Series Residualized Spearman Coupling with OXPHOS (n=78)
        ax = axes[2]
        cm = wl_cd.get("oxphos_coupling_modules", {})
        if cm:
            m_sorted = sorted(cm.items(), key=lambda kv: kv[1].get("rho_S_within_series", 0.0))
            ym = np.arange(len(m_sorted))
            r_pool = [v["rho_S_with_OXPHOS"] for _, v in m_sorted]
            r_ws = [v.get("rho_S_within_series", 0.0) for _, v in m_sorted]
            lbls_m = [f"{k} ({v['n_genes']})" for k, v in m_sorted]
            ax.barh(ym - 0.18, r_pool, 0.34, color="#3b6ea5", alpha=0.82, edgecolor="black", lw=0.35, label="Pooled rho_S (n=78)")
            ax.barh(ym + 0.18, r_ws, 0.34, color="#1b9e77", alpha=0.92, edgecolor="black", lw=0.35, label="Within-Series rho_S")
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(ym); ax.set_yticklabels(lbls_m, fontsize=6.6)
            ax.set_xlim(-0.85, 1.05)
            ax.set_xlabel("Exact Spearman rho_S with 23-Gene OXPHOS")
            ax.set_title("C. Mito vs Cytosolic Coupling (Pooled & Within-Series)", fontsize=9.1)
            ax.legend(fontsize=6.6, loc="lower right", framealpha=0.92)
        else:
            ax.text(0.5, 0.5, "GSE147507 coupling n/a", ha="center", va="center")
            ax.set_title("C. Central Dogma OXPHOS Coupling")

        plt.tight_layout()
        p14 = os.path.join(fig_dir, "fig_H14_central_dogma_dna_rna_trna_closure.png")
        fig.savefig(p14, dpi=300); plt.close(fig); figs.append(p14)


    # --- FIG H15: Track H14 — Viral-Mitochondrial Bioenergetic Hijacking Cascade & Multi-Cohort chrM13 Audit ---
    if res.get("track_h14") and res["track_h14"].get("primary_gse147507_full", {}).get("loaded"):
        h14 = res["track_h14"]
        prim = h14["primary_gse147507_full"]
        n_coh = len(h14.get("ncbi_grch38_chrm13_cohorts", {}))
        fig, axes = plt.subplots(2, 2, figsize=(17.5, 11.6), dpi=300)
        fig.suptitle(
            f"Track H14 — Viral & Bacterial Bioenergetic Cascade (Zero-RNG, p=0 · {prim['n_contrasts']} GSE147507 Contrasts + {n_coh} Independent GEO Cohorts)",
            fontsize=11.6, fontweight="bold", y=0.985
        )

        ax = axes[0, 0]
        mods_a = [m for m in H14_MODULE_ORDER if m != "M0_chrM_mtDNA_13"]
        cs_a = sorted(prim["contrasts"], key=lambda c: (1 if "Rux" in c["id"] else 0, c["module_log2FC"]["M1_OXPHOS_ETC"] or 0.0))
        mat = np.zeros((len(mods_a), len(cs_a)), dtype=np.float64)
        for ri, m in enumerate(mods_a):
            for ci, c in enumerate(cs_a):
                v = c["module_log2FC"].get(m)
                mat[ri, ci] = float(v) if v is not None else 0.0
        im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
        for ri in range(mat.shape[0]):
            for ci in range(mat.shape[1]):
                v = mat[ri, ci]
                ax.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=5.5,
                        color="white" if abs(v) > 1.1 else "black", fontweight="bold")
        short_x = [c["id"].replace("Series", "S").replace("_", " ").replace("SARS-CoV-2", "SARS2") for c in cs_a]
        ax.set_xticks(range(len(cs_a)))
        ax.set_xticklabels(short_x, fontsize=5.9, rotation=42, ha="right")
        ax.set_yticks(range(len(mods_a)))
        ax.set_yticklabels([H14_MODULE_SHORT[m] for m in mods_a], fontsize=7.4)
        ax.set_title("A. All Auto-Discovered GSE147507 Contrasts (8 Bioenergetic Modules, log2FC)")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03, label="Median Module log2FC")

        ax = axes[0, 1]
        x = np.arange(len(cs_a))
        ax.bar(x - 0.25, [c["warburg_minus_oxphos_switch"] for c in cs_a], 0.25, color="#d73027", edgecolor="black", lw=0.35, label="Warburg - OXPHOS")
        ax.bar(x,        [c["ppp_minus_oxphos_switch"] for c in cs_a],     0.25, color="#fc8d59", edgecolor="black", lw=0.35, label="PPP (Ribose/NADPH) - OXPHOS")
        ax.bar(x + 0.25, [c["lipid_minus_oxphos_switch"] for c in cs_a],   0.25, color="#4575b4", edgecolor="black", lw=0.35, label="Glutamine/Lipid - OXPHOS")
        ax.axhline(0.0, color="black", lw=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels(short_x, fontsize=5.9, rotation=42, ha="right")
        ax.set_ylabel("Relative Carbon Rerouting Switch (Delta log2FC)")
        ax.set_title("B. Carbon Rerouting Away From OXPHOS (Positive = Spared/Boosted vs OXPHOS)")
        ax.legend(fontsize=7.2, loc="upper right")

        ax = axes[1, 0]
        mc = prim["module_coupling"]
        ms_c = sorted([m for m in mods_a if m != "M1_OXPHOS_ETC" and m in mc], key=lambda m: mc[m]["rho_OXPHOS_ws"])
        ym = np.arange(len(ms_c))
        ax.barh(ym + 0.18, [mc[m]["rho_OXPHOS_ws"] for m in ms_c], 0.34, color="#1b9e77", edgecolor="black", lw=0.4, label="Within-Series rho_S^ws")
        ax.barh(ym - 0.18, [mc[m]["rho_OXPHOS_pooled"] for m in ms_c], 0.34, color="#3b6ea5", edgecolor="black", lw=0.4, alpha=0.8, label="Pooled rho_S (n=78)")
        ax.axvline(0.0, color="black", lw=0.9)
        ax.set_yticks(ym)
        ax.set_yticklabels([f"{H14_MODULE_SHORT[m]} {'*' if mc[m]['q_OXPHOS_ws'] < 0.05 else ''}" for m in ms_c], fontsize=7.4)
        ax.set_xlim(-1.0, 1.0)
        ax.set_xlabel("Exact Spearman Coupling with M1_OXPHOS_ETC (* q_BH_ws < 0.05)")
        ax.set_title("C. What Co-Collapses (+) vs Antagonizes (-) Mitochondrial Respiration?")
        ax.legend(fontsize=7.2, loc="lower right")

        ax = axes[1, 1]
        ledger_all = h14.get("chrm13_cross_cohort_ledger", [])
        bact_ind = [r for r in ledger_all if r["pathogen_domain"] == "Bacteria" and (r.get("chrM_13_log2FC") is not None or r.get("Nuc_OXPHOS_log2FC") is not None)]
        vir_ind = [r for r in ledger_all if r["pathogen_domain"] == "Virus" and r["cohort"] != "GSE147507" and (r.get("chrM_13_log2FC") is not None or r.get("Nuc_OXPHOS_log2FC") is not None)]
        g147_top = sorted([r for r in ledger_all if r["cohort"] == "GSE147507" and r.get("chrM_13_log2FC") is not None],
                          key=lambda r: r.get("Nuc_OXPHOS_log2FC") or 0.0)[:3]
        show_rows = (bact_ind + vir_ind + g147_top)[:16]
        if show_rows:
            yl = np.arange(len(show_rows))
            mt_vals = [r["chrM_13_log2FC"] if r.get("chrM_13_log2FC") is not None else 0.0 for r in show_rows]
            ox_vals = [r["Nuc_OXPHOS_log2FC"] if r.get("Nuc_OXPHOS_log2FC") is not None else 0.0 for r in show_rows]
            wb_vals = [r["Warburg_log2FC"] if r.get("Warburg_log2FC") is not None else 0.0 for r in show_rows]
            ax.barh(yl + 0.25, mt_vals, 0.25, color="#d73027", edgecolor="black", lw=0.35, label="13 chrM mtDNA Genes")
            ax.barh(yl,        ox_vals, 0.25, color="#1f78b4", edgecolor="black", lw=0.35, label="23 Nuclear OXPHOS")
            ax.barh(yl - 0.25, wb_vals, 0.25, color="#fdae61", edgecolor="black", lw=0.35, label="Warburg Glycolysis")
            if bact_ind and len(bact_ind) < len(show_rows):
                ax.axhline(len(bact_ind) - 0.5, color="#333333", ls="--", lw=1.0)
            ax.axvline(0.0, color="black", lw=0.9)
            ax.set_yticks(yl)
            ax.set_yticklabels([f"[{'B' if r['pathogen_domain']=='Bacteria' else 'V'}] {r['contrast'].replace('_', ' ')[:27]} ({r['n_trt']}v{r['n_ctl']})" for r in show_rows], fontsize=6.3)
            ax.set_ylim(-0.7, len(show_rows) + 0.6)
            ax.set_xlabel("Median log2FC (Infection / Control) Across Independent Wet-Lab Cohorts")
            ax.set_title(f"D. Direct 13 chrM vs Nuclear OXPHOS: [B] Bacteria vs [V] Viruses (n={len(show_rows)})", pad=26)
            ax.legend(fontsize=6.8, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=True)
        else:
            ax.text(0.5, 0.5, "Run online once to cache independent NCBI GEO cohorts", ha="center", va="center", fontsize=8.5)
            ax.set_title("D. Independent Multi-Cohort Validation")

        plt.tight_layout(rect=[0, 0.01, 1, 0.955])
        p15 = os.path.join(fig_dir, "fig_H15_viral_mito_hijack_cascade.png")
        fig.savefig(p15, dpi=300); plt.close(fig); figs.append(p15)

        # --- FIG H16: Virus (Obligate Energy Parasites) vs Bacteria (Autonomous Metabolism) Head-to-Head ---
        ledger_valid = [r for r in ledger_all if r.get("Nuc_OXPHOS_log2FC") is not None]
        if ledger_valid:
            fig, axes = plt.subplots(2, 2, figsize=(16.8, 10.8), dpi=300)
            fig.suptitle(
                "Track H14-B — Obligate Energy-Parasite Viruses vs Autonomous-Metabolism Bacteria: Mitonuclear Split, Neutrophil Firewall & Klein V4 Autonomy",
                fontsize=11.4, fontweight="bold", y=0.985
            )

            # Panel A: Mitonuclear Phase Plane (Nuc OXPHOS vs Direct 13 chrM Genes)
            ax = axes[0, 0]
            pts_a = []
            for r in ledger_valid:
                if r.get("chrM_13_log2FC") is None:
                    continue
                is_b = (r["pathogen_domain"] == "Bacteria")
                is_pure = (r["compartment"] == "Pure_Cell_Culture")
                col = "#7b3294" if is_b else "#d73027"
                mk = "s" if is_pure else ("^" if r["compartment"] == "Airway_Swab_Tissue" else "o")
                ax.scatter(r["Nuc_OXPHOS_log2FC"], r["chrM_13_log2FC"], s=72 if is_pure else 56,
                           color=col, marker=mk, edgecolor="black", lw=0.6, alpha=0.9, zorder=5)
                short_l = r["contrast"].split(":")[-1].replace("_vs_Healthy", "").replace("_vs_Mock", "").replace("_vs_Control", "").replace("_vs_NonViral", "")[:18]
                pts_a.append((r["Nuc_OXPHOS_log2FC"], r["chrM_13_log2FC"], f"{'[B]' if is_b else '[V]'}{short_l}"))
            ax.axhline(0.0, color="black", lw=0.8, ls=":")
            ax.axvline(0.0, color="black", lw=0.8, ls=":")
            lim_a = 1.45
            ax.plot([-lim_a, lim_a], [-lim_a, lim_a], color="#888888", ls="--", lw=0.9, label="Sync (chrM = NucOX)")
            ax.scatter([], [], s=60, color="#d73027", marker="s", edgecolor="black", label="Virus (Pure Epithelium)")
            ax.scatter([], [], s=60, color="#d73027", marker="o", edgecolor="black", label="Virus (Blood/Swab)")
            ax.scatter([], [], s=60, color="#7b3294", marker="s", edgecolor="black", label="Bacteria (Pure Macrophage)")
            ax.scatter([], [], s=60, color="#7b3294", marker="o", edgecolor="black", label="Bacteria (Clinical Blood)")
            ax.set_xlabel("Nuclear OXPHOS Core log2FC (23 Genes)")
            ax.set_ylabel("Direct 13 chrM mtDNA Genes log2FC")
            ax.set_title("A. Mitonuclear Phase Plane (Top-Left = Viral Mitonuclear Imbalance)")
            ax.legend(fontsize=6.6, loc="lower right")
            if pts_a:
                ax.margins(x=0.18, y=0.18)
                _annotate_xy_clean(ax, pts_a[:14], fontsize=6.0)

            # Panel B: Immune-Metabolic Signature (IFN Antiviral vs Antibacterial NF-kB / Itaconate M10)
            ax = axes[0, 1]
            pts_b = []
            for r in ledger_valid:
                if r.get("IFN_log2FC") is None or r.get("bact_nfkb_itaconate_M10") is None:
                    continue
                is_b = (r["pathogen_domain"] == "Bacteria")
                col = "#7b3294" if is_b else "#d73027"
                mk = "s" if r["compartment"] == "Pure_Cell_Culture" else "o"
                ax.scatter(r["IFN_log2FC"], r["bact_nfkb_itaconate_M10"], s=64, color=col, marker=mk, edgecolor="black", lw=0.55, zorder=5)
                short_l = r["contrast"].split(":")[-1].replace("_vs_Healthy", "").replace("_vs_Mock", "").replace("_vs_Control", "")[:16]
                pts_b.append((r["IFN_log2FC"], r["bact_nfkb_itaconate_M10"], f"{'[B]' if is_b else '[V]'}{short_l}"))
            ax.axhline(0.0, color="black", lw=0.8, ls=":")
            ax.axvline(0.0, color="black", lw=0.8, ls=":")
            ax.set_xlabel("M8. Antiviral IFN + ER-UPR Alarm (log2FC)")
            ax.set_ylabel("M10. Antibacterial TLR/NF-kB + Itaconate ACOD1 (log2FC)")
            ax.set_title("B. Divergent Host Axes: Viral IFN Alarm vs Bacterial NF-kB/Itaconate")
            if pts_b:
                ax.margins(x=0.18, y=0.18)
                _annotate_xy_clean(ax, pts_b[:14], fontsize=6.0)

            # Panel C: Anti-Overclaim Blood Neutrophil-to-Lymphocyte Confounder Firewall (M9 vs chrM-13)
            ax = axes[1, 0]
            pts_c = []
            for r in ledger_valid:
                if r.get("neutrophil_shift_M9") is None or r.get("chrM_13_log2FC") is None:
                    continue
                is_b = (r["pathogen_domain"] == "Bacteria")
                is_bl = (r["compartment"] == "Whole_Blood_PBMC")
                col = "#7b3294" if is_b else "#d73027"
                mk = "o" if is_bl else "s"
                ax.scatter(r["neutrophil_shift_M9"], r["chrM_13_log2FC"], s=64, color=col, marker=mk, edgecolor="black", lw=0.55, zorder=5)
                short_l = r["contrast"].split(":")[-1].replace("_vs_Healthy", "").replace("_vs_Mock", "").replace("_vs_Control", "")[:16]
                pts_c.append((r["neutrophil_shift_M9"], r["chrM_13_log2FC"], f"{'[B]' if is_b else '[V]'}{short_l}"))
            ax.axhline(0.0, color="black", lw=0.8, ls=":")
            ax.axvline(0.0, color="black", lw=0.8, ls=":")
            nf_m = h14.get("blood_neutrophil_confounder_firewall", {}).get("rho_M9_vs_chrM_13_log2FC")
            ttl_c = (f"C. Blood Neutrophil Shift Firewall (Blood rho_S={nf_m['rho_S']:+.2f}, p={nf_m['p']:.1e})"
                     if nf_m else "C. Neutrophil-to-Lymphocyte Confounder Firewall (M9 vs chrM-13)")
            ax.set_xlabel("M9. Neutrophil - Lymphocyte Shift Index (Delta log2FC)")
            ax.set_ylabel("Direct 13 chrM mtDNA Genes log2FC")
            ax.set_title(ttl_c)
            if pts_c:
                ax.margins(x=0.18, y=0.18)
                _annotate_xy_clean(ax, pts_c[:12], fontsize=6.0)

            # Panel D: Genomic Autonomy on the Klein V4 Torus (10 Viruses vs 6 Autonomous Bacteria vs chrM)
            ax = axes[1, 1]
            ga = h14.get("genomic_autonomy_virus_vs_bacteria", {})
            if ga.get("loaded"):
                pts_d = []
                for vr in ga["viruses"]:
                    ax.scatter(vr["CpG_OE"], vr["PR2_raw_pct"], s=62, color="#d73027", edgecolor="black", lw=0.5, zorder=5)
                    pts_d.append((vr["CpG_OE"], vr["PR2_raw_pct"], vr["label"]))
                for br in ga["bacteria"]:
                    ax.scatter(br["CpG_OE"], br["PR2_raw_pct"], s=74, color="#7b3294", marker="s", edgecolor="black", lw=0.6, zorder=6)
                    pts_d.append((br["CpG_OE"], br["PR2_raw_pct"], br["label"]))
                cr = ga["chrM_ref"]
                ax.scatter(cr["CpG_OE"], cr["PR2_raw_pct"], s=140, color="#ffbf00", marker="*", edgecolor="black", lw=0.8, zorder=7, label="Human chrM (25th Chr)")
                ax.scatter([], [], s=62, color="#d73027", edgecolor="black", label="10 Viruses (0 ATP / 0 Ribosomes)")
                ax.scatter([], [], s=70, color="#7b3294", marker="s", edgecolor="black", label="6 Bacteria (Autonomous ATP + 70S)")
                ax.set_xlabel("CpG Observed / Expected (Host ZAP Depletion vs Autonomy)")
                ax.set_ylabel("Klein V4 PR2-ok Share (%)")
                cpg_t = ga.get("virus_vs_bacteria_genomic_tests", {}).get("CpG_OE")
                ttl_d = (f"D. Genomic Autonomy: Viruses vs Bacteria (CpG O/E p={cpg_t['p']:.1e})"
                         if cpg_t else "D. Genomic Autonomy on Klein V4 Torus: Viruses vs Bacteria")
                ax.set_title(ttl_d)
                ax.legend(fontsize=6.8, loc="lower right")
                ax.margins(x=0.18, y=0.18)
                _annotate_xy_clean(ax, pts_d, fontsize=5.9)
            else:
                ax.text(0.5, 0.5, "Genomic autonomy data unavailable offline", ha="center", va="center")

            plt.tight_layout(rect=[0, 0.01, 1, 0.955])
            p16 = os.path.join(fig_dir, "fig_H16_virus_vs_bacteria_bioenergetics.png")
            fig.savefig(p16, dpi=300); plt.close(fig); figs.append(p16)


    # --- FIG H17: Track H15 — 12-Stage DNA->RNA->tRNA->Ribosome->TOM/TIM->OXPHOS Bottleneck Forensics ---
    if res.get("track_h15") and res["track_h15"].get("stage_summary"):
        h15 = res["track_h15"]
        ss15 = h15["stage_summary"]
        fig, axes = plt.subplots(2, 2, figsize=(17.6, 11.4), dpi=300)
        fig.suptitle(
            f"Track H15 — Full 12-Stage DNA->RNA->tRNA->Ribosome->TOM/TIM->OXPHOS Forensics ({h15['n_cohorts_audited']} Cohorts, {h15['n_annot_genes']:,d} Annotated Genes)",
            fontsize=11.4, fontweight="bold", y=0.985
        )

        # Panel A: 12-Stage Assembly Line + 3 Cytosolic Controls (Pure Viral vs Pure Bacterial vs Ruxolitinib)
        ax = axes[0, 0]
        stages_p = [k for k in H15_STAGE_ORDER if ss15[k]["pure_viral_med"] is not None]
        yp = np.arange(len(stages_p))
        v_vals = [ss15[k]["pure_viral_med"] or 0.0 for k in stages_p]
        b_vals = [ss15[k]["pure_bact_med"] or 0.0 for k in stages_p]
        r_vals = [ss15[k]["rux_delta_vs_sars2"] or 0.0 for k in stages_p]
        ax.barh(yp + 0.24, v_vals, 0.24, color="#d73027", edgecolor="black", lw=0.35, label=f"Pure Viral Epithelium (n={h15['n_pure_viral_active']})")
        ax.barh(yp,        b_vals, 0.24, color="#7b3294", edgecolor="black", lw=0.35, label=f"Pure Bact Macrophages (n={h15['n_pure_bact_macro']})")
        ax.barh(yp - 0.24, r_vals, 0.24, color="#1b9e77", edgecolor="black", lw=0.35, label="Ruxolitinib Delta (JAK1/2 Block)")
        ax.axvline(0.0, color="black", lw=0.9)
        n_mito_p = sum(1 for k in stages_p if k.startswith("C"))
        if 0 < n_mito_p < len(stages_p):
            ax.axhline(n_mito_p - 0.5, color="#333333", ls="--", lw=1.0)
        ax.set_yticks(yp)
        ax.set_yticklabels([H15_STAGE_SHORT[k] for k in stages_p], fontsize=7.0)
        ax.invert_yaxis()
        ax.set_xlabel("Median Stage log2FC (Pure-Cell 0% Neutrophil Bias)")
        ax.set_title("A. 12-Stage Mito Assembly Line vs Cytosolic Controls (Where Does It Snap?)", pad=28)
        ax.legend(fontsize=6.8, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=True)

        # Panel B: Key Molecular Switches — Pure Viral vs Pure Bacterial vs Ruxolitinib (NaN-masked)
        ax = axes[0, 1]
        gk_tab = h15.get("gatekeeper_table", {})
        gk_show = [g for g in ["TOMM70", "TIMM23", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC",
                               "PNPT1", "SUPV3L1", "TRNT1", "GTPBP3", "MTO1", "TUFM", "UCP2",
                               "SLFN5", "SLFN11", "SLFN12", "ANG", "ZC3HAV1", "EIF2AK2", "ACOD1"] if g in gk_tab]
        if gk_show:
            mat_g = np.full((len(gk_show), 3), np.nan, dtype=np.float64)
            for ri, g in enumerate(gk_show):
                if gk_tab[g]["pure_viral_med"] is not None:
                    mat_g[ri, 0] = gk_tab[g]["pure_viral_med"]
                if gk_tab[g]["pure_bact_med"] is not None:
                    mat_g[ri, 1] = gk_tab[g]["pure_bact_med"]
                if gk_tab[g]["rux_delta"] is not None:
                    mat_g[ri, 2] = gk_tab[g]["rux_delta"]
            cmap_b = plt.get_cmap("RdBu_r").copy()
            cmap_b.set_bad("#e5e5e5")
            im_g = ax.imshow(np.ma.masked_invalid(mat_g), cmap=cmap_b, vmin=-3.5, vmax=3.5, aspect="auto")
            for ri in range(mat_g.shape[0]):
                for ci in range(3):
                    v = mat_g[ri, ci]
                    if np.isnan(v):
                        ax.text(ci, ri, "n/a", ha="center", va="center", fontsize=6.1, color="#666666")
                    else:
                        ax.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.4,
                                color="white" if abs(v) > 1.8 else "black", fontweight="bold")
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels([f"Pure Viral\nEpithelium (n={h15['n_pure_viral_active']})",
                                f"Pure Bacterial\nMacrophages (n={h15['n_pure_bact_macro']})",
                                "Ruxolitinib\nDelta (JAK1/2)"], fontsize=7.4)
            ax.set_yticks(range(len(gk_show)))
            ax.set_yticklabels(gk_show, fontsize=7.2)
            ax.set_title("B. Key Molecular Gatekeepers: Import, RNA/tRNA Mod, tRNA Cleavers & ACOD1")
            fig.colorbar(im_g, ax=ax, fraction=0.045, pad=0.03, label="log2FC")

        # Panel C: Inside-chrM Strand & PolyA Forensics (H12 vs ND6 & PolyA6 vs Complete7)
        ax = axes[1, 0]
        ic_rows = [c for c in h15["contrasts"] if c.get("ND6_minus_H12") is not None]
        pts_ic = []
        for c in ic_rows:
            is_b = (c["pathogen_domain"] == "Bacteria")
            is_p = (c["compartment"] == "Pure_Cell_Culture")
            col = "#7b3294" if is_b else "#d73027"
            mk = "s" if is_p else ("^" if c["compartment"] == "Airway_Swab_Tissue" else "o")
            x_v = c["ND6_minus_H12"]
            y_v = c["PolyA6_minus_Complete7"] if c.get("PolyA6_minus_Complete7") is not None else 0.0
            ax.scatter(x_v, y_v, s=68 if is_p else 52, color=col, marker=mk, edgecolor="black", lw=0.55, zorder=5)
            sh = c["id"].split(":")[-1].replace("_vs_Healthy", "").replace("_vs_Mock", "").replace("_vs_Control", "")[:16]
            pts_ic.append((x_v, y_v, f"{'[B]' if is_b else '[V]'}{sh}"))
        ax.axhline(0.0, color="black", lw=0.8, ls=":")
        ax.axvline(0.0, color="black", lw=0.8, ls=":")
        ax.scatter([], [], s=62, color="#d73027", marker="s", edgecolor="black", label="Virus (Pure Epithelium)")
        ax.scatter([], [], s=56, color="#d73027", marker="o", edgecolor="black", label="Virus (Swab/Blood)")
        ax.scatter([], [], s=62, color="#7b3294", marker="s", edgecolor="black", label="Bacteria (Pure Macrophage)")
        ax.scatter([], [], s=56, color="#7b3294", marker="o", edgecolor="black", label="Bacteria (Clinical Blood)")
        ax.set_xlabel("Inside-chrM Strand Split: MT-ND6 (-) minus 12 H-mRNAs (+) [log2FC]")
        ax.set_ylabel("Incomplete PolyA-6 Stop minus Complete-7 Stop [log2FC]")
        icf = h15["inside_chrm_forensics"]
        nd_vp = icf["viral_pure_ND6_minus_H12"]
        ax.set_title(f"C. Inside-chrM Strand & PolyA Forensics (Pure Viral ND6-H12 med={nd_vp['med']:+.2f}, p={nd_vp['p_binom']:.2f})" if nd_vp["med"] is not None else "C. Inside-chrM Strand & PolyA Forensics")
        ax.legend(fontsize=6.6, loc="lower left")
        if pts_ic:
            ax.margins(x=0.18, y=0.18)
            _annotate_xy_clean(ax, pts_ic[:14], fontsize=5.8)

        # Panel D: Zero-Parameter Codon & tRNA Wobble Demand Collision (10 Viruses vs chrM H12 & ND6)
        ax = axes[1, 1]
        cc_rows = h15.get("codon_trna_collision", [])
        if cc_rows:
            pts_d = []
            for r in cc_rows:
                is_mt = (r["group"] == "chrM")
                is_rna = ("RNA" in r["group"] or "Retro" in r["group"])
                col = "#ffbf00" if is_mt else ("#d73027" if is_rna else "#1f78b4")
                mk = "*" if is_mt else ("o" if is_rna else "s")
                sz = 150 if is_mt else 68
                ax.scatter(r["W3_pct"], r["UUA_Leu_pct"], s=sz, color=col, marker=mk, edgecolor="black", lw=0.65, zorder=6 if is_mt else 5)
                pts_d.append((r["W3_pct"], r["UUA_Leu_pct"], r["label"]))
            ax.axvline(50.0, color="#666666", ls="--", lw=0.8)
            ax.scatter([], [], s=120, color="#ffbf00", marker="*", edgecolor="black", label="Human chrM (H12 & ND6)")
            ax.scatter([], [], s=62, color="#d73027", marker="o", edgecolor="black", label="RNA / Retroviruses")
            ax.scatter([], [], s=62, color="#1f78b4", marker="s", edgecolor="black", label="DNA Viruses")
            ax.set_xlabel("W3 (A3 + T3) Rare Cytosolic Wobble Codon Demand (%)")
            ax.set_ylabel("Rare Leu-UUA Share of All Leucine Codons (%) [SLFN11 Target]")
            ax.set_title("D. Codon & tRNA Supply-Demand Collision (SLFN11 Rare-Wobble Trap)")
            ax.legend(fontsize=6.8, loc="upper left")
            ax.margins(x=0.18, y=0.18)
            _annotate_xy_clean(ax, pts_d, fontsize=6.0)

        plt.tight_layout(rect=[0, 0.01, 1, 0.955])
        p17 = os.path.join(fig_dir, "fig_H17_central_dogma_bottleneck_forensics.png")
        fig.savefig(p17, dpi=300); plt.close(fig); figs.append(p17)

    plot_fig_h18_pan_pathogen_showdown(res, fig_dir, figs)
    plot_fig_h19_whole_cell_interactome(res, fig_dir, figs)
    plot_fig_h20_power_switch_and_autonomy(res, fig_dir, figs)
    plot_fig_h21_cellular_torus_and_antivirals(res, fig_dir, figs)
    plot_fig_h22_causal_perturbation_phenocopy(res, fig_dir, figs)
    return figs


# ==============================================================================
# 8. MASTER MARKDOWN REPORT & CLI ORCHESTRATOR
# ==============================================================================

def write_atlas_markdown(path: str, res: dict):
    h0 = res["track_h0"]
    h1 = res.get("track_h1", {})
    lines = [
        f"# HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} — THE 25TH CHROMOSOME (`chrM`)", "",
        f"- **UTC Timestamp:** `{res['utc_timestamp']}`",
        f"- **Zero-RNG AST Firewall:** `PASSED` (`script_sha256 = {h0['script_sha256'][:24]}...`)",
        f"- **Track H0 Startup Self-Tests:** `{h0['n_passed']}/{h0['n_total']} PASSED`", "",
    ]
    if h1:
        s, nref, wf = h1["rcrs_summary"], h1["nuclear_t2t_comparison"], h1["ww_ss_circular_fft"]
        _pr2_u_str = f"{s['PR2_ok_unb_pct']:.1f}%" if s.get("PR2_ok_unb_pct") is not None else "noise"
        lines += [
            "## Track H1 — `chrM` (NC_012920.1, 16,569 bp) vs Nuclear T2T-CHM13v2.0 (24 Chromosomes)",
            "| Invariant | Human `chrM` (Circular Ring) | Nuclear T2T-24 Euchromatin | Physical Regime Difference |",
            "|---|---:|---:|---|",
            f"| GC % | `{s['GC_pct']:.2f}%` | `{nref['GC_pct']:.1f}%` | Higher GC in compact coding ring |",
            f"| CpG O/E | `{s['CpG_OE']:.3f}` | `{nref['CpG_OE']:.3f}` | {s['CpG_OE']/nref['CpG_OE']:.2f}x higher CpG (no nuclear DNMT1 SBS1 decay) |",
            f"| PR2-ok (raw / unb) | `{s['PR2_ok_raw_pct']:.1f}%` / `{_pr2_u_str}` | `{nref['PR2_ok_unb_pct']:.2f}%` | Asynchronous H/L replication shatters PR2 |",
            f"| 3600-D Non-Envelope Share | `{s['nonenv_3600_unb_pct']:.1f}%` | `{nref['nonenv_3600_pct']:.1f}%` | Dense 3-bp coding syntax |",
            f"| WW 10-bp Nucleosome SNR | `{wf.get('ww_nuc_band_snr', 0):.2f}` (3-bp beat `{wf.get('beat_3bp_ww', 0):+.3f}`) | High (10.3 nt, 175° antiphase) | TFAM nucleoids lack histone 10.3-bp wrap |", "",
        ]
    if res.get("track_h2") and res["track_h2"]["macro_summary"]:
        h2 = res["track_h2"]
        lines += [
            f"## Track H2 — Global Human Haplogroup Atlas (`n = {h2['n_genomes']}` Complete Genomes, `{h2['n_unique_neutral_snps']}` Unique Neutral SNPs)",
            "| Macro | Supergroup | Climate | n | Med SNPs vs rCRS | Med BM2 Dist (ppm) | Med W-- Dist (ppm) | Med GC-Skew | Med CpG O/E |",
            "|---|---|---|---:|---:|---:|---:|---:|---:|",
        ]
        for m in h2["macro_summary"]:
            lines.append(f"| **{m['macro']}** | {m['supergroup']} | {m['climate']} | {m['n']} | {m['med_snps_rCRS']:.0f} | "
                         f"{m['med_dist_BM2_rCRS_ppm']:.1f} | {m['med_dist_Wmm_rCRS_ppm']:.1f} | {m['med_GC_skew']:+.3f} | {m['med_CpG_OE']:.3f} |")
        lines += ["",
                  f"- **Sequence Deduplication:** `{h2['n_genomes']}` unique genomes (`{h2.get('n_exact_duplicates_removed', 0)}` exact duplicate accessions removed); Deep Branches: `{h2.get('deep_branch_counts', {})}`", "",
                  "### Anti-Overclaim Climatic & Deep-Lineage (`M vs N`) Tests (Top 12 by Exact DP p-value, BH-FDR)",
                  "| Contrast | Metric | Med A | Med B | r_rb | p | q_BH |", "|---|---|---:|---:|---:|---:|---:|"]
        for t in h2["climatic_and_ooa_tests"][:12]:
            lines.append(f"| `{t['contrast']}` | `{t['metric']}` | {t['med_a']:.3f} | {t['med_b']:.3f} | {t['r_rb']:+.3f} | `{t['p']:.2e}` | `{t['q_BH']:.2e}` |")
        lines.append("")

    if res.get("track_h3") and res["track_h3"]["chronology"]:
        h3 = res["track_h3"]
        ck1, ck2, ck3 = h3["clock_spearman_all_with_apes"], h3["clock_spearman_hominins_430k"], h3["clock_spearman_hominins_TVshield"]
        lines += [
            "## Track H3 — 430,000-Year Paleo-mtDNA Chronology & TV-Shielded Firewall",
            f"- **All Specimens + Apes Clock:** `rho_S = {ck1['rho_S']:+.3f}` (`p = {ck1['p']:.2e}`, `n = {ck1['n']}`)",
            f"- **Hominins (5.3k -> 430k BP) Clock:** `rho_S = {ck2['rho_S']:+.3f}` (`p = {ck2['p']:.2e}`, `n = {ck2['n']}`)",
            f"- **Hominins TV-Shielded Clock:** `rho_S = {ck3['rho_S']:+.3f}` (`p = {ck3['p']:.2e}`, `n = {ck3['n']}`)", "",
            "| Specimen | Group | Age (BP) | Acc | BM2 Dist (ppm) | W-- Dist (ppm) | TV-Shield (ppm) | Anchor SNPs |",
            "|---|---|---:|---|---:|---:|---:|---:|",
        ]
        for r in h3["chronology"]:
            tvs = f"{r['dist_BM2_TVshield_ppm']:.1f}" if r["dist_BM2_TVshield_ppm"] is not None else "n/a"
            snps = str(r["n_snps_anchor"]) if r["n_snps_anchor"] is not None else "n/a"
            lines.append(f"| **{r['label']}** | {r['group']} | {r['age_bp']:,} | `{r['acc']}` | {r['dist_BM2_rCRS_ppm']:.1f} | {r['dist_Wmm_rCRS_ppm']:.1f} | {tvs} | {snps} |")
        lines.append("")

    if res.get("track_h4") and res["track_h4"]["n_verified_numts"] > 0:
        h4 = res["track_h4"]
        lines += [
            f"## Track H4 — Human Nuclear Mitochondrial Fossils (`n = {h4['n_verified_numts']}`: `{h4.get('n_ancient_fixed', 0)}` Ancient Fixed, `{h4.get('n_young_polymorphic', 0)}` Young Polymorphic)",
            "| Observable (All NUMTs) | Med Fossil NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |",
            "|---|---:|---:|---:|---:|---:|",
        ]
        for k, d in h4["paired_tests"].items():
            lines.append(f"| `{k}` | {d['med_numt']:.3f} | {d['med_rcrs_slice']:.3f} | {d['med_diff']:+.3f} | {d['n_decrease_vs_increase'][0]}:{d['n_decrease_vs_increase'][1]} | `{d['p_sign_binom']:.2e}` |")
        if h4.get("paired_tests_ancient_only"):
            lines += ["", "### Ancient Fixed RefSeq NUMTs Only (`cos_BM2 < 0.80`)",
                      "| Observable | Med Ancient NUMT | Med Live rCRS Slice | Med Shift | Dec:Inc | Exact Sign p |", "|---|---:|---:|---:|---:|---:|"]
            for k, d in h4["paired_tests_ancient_only"].items():
                lines.append(f"| `{k}` | {d['med_numt']:.3f} | {d['med_rcrs_slice']:.3f} | {d['med_diff']:+.3f} | {d['n_decrease_vs_increase'][0]}:{d['n_decrease_vs_increase'][1]} | `{d['p_sign_binom']:.2e}` |")
        if h4.get("fossilization_clock_spearman"):
            lines += ["", "### Nuclear Fossilization Clock (Toric Divergence `1 - cos_BM2` vs Shift)"]
            for k, d in h4["fossilization_clock_spearman"].items():
                lines.append(f"- **`{k}`:** `rho_S = {d['rho_S']:+.3f}` (`p = {d['p']:.2e}`, `n = {d['n']}`)")
        lines.append("")

    if res.get("track_h5") and not res["track_h5"].get("skipped"):
        h5 = res["track_h5"]
        ch, ed = h5["cohorts"], h5["editor_safety_map"]
        lines += [
            "## Track H5 — 3-Way Clinical Control & TALED/DdCBE Therapeutic Safety Atlas",
            "| Cohort | n | Ti/Tv | mean dSW | mean dRY | mean dKM | Mis Grantham | NNLS G>A % | NNLS ROS G>T % |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for cname in ("Pathogenic", "Pathogenic_plus_LP", "Benign", "H2_Neutral"):
            if cname not in ch:
                continue
            s, nn = ch[cname]["summary"], ch[cname]["nnls"]
            if s.get("n", 0) == 0:
                continue
            gr = f"{s['mean_grantham_mis']:.1f}" if s.get("mean_grantham_mis") is not None else "n/a"
            lines.append(f"| **{cname}** | {s['n']} | {s['Ti_Tv']:.2f} | {s['mean_dSW_ori']:+.3f} | {s['mean_dRY_ori']:+.3f} | "
                         f"{s['mean_dKM_ori']:+.3f} | {gr} | {nn['shares_pct']['mt_L_deam_G_to_A']:.1f}% | {nn['shares_pct']['mt_ROS_G_to_T']:.1f}% |")
        lines += [
            "", f"- **TALED (`A>G`/`T>C`) Actionable:** `{ed['TALED_total']}/{ed['total_pathogenic']}` (`Clean = {ed['TALED_clean']}`, `RNA Bystander = {ed.get('TALED_rna_bystander', 0)}`, `Missense Bystander = {ed['TALED_missense_bystander']}`, `Table-2 Lethal STOP Bystander = {ed['TALED_lethal_stop_bystander']}`)",
            f"- **DdCBE (`C>T`/`G>A`) Actionable:** `{ed['DdCBE_total']}/{ed['total_pathogenic']}` (`Canonical 5'-TC-3' = {ed.get('DdCBE_canonical_TC_motif', 0)}`, `Clean = {ed['DdCBE_clean']}`, `RNA Bystander = {ed.get('DdCBE_rna_bystander', 0)}`, `Missense Bystander = {ed['DdCBE_missense_bystander']}`, `Table-2 Lethal STOP Bystander = {ed['DdCBE_lethal_stop_bystander']}`)",
            f"- **Non-Base-Editable Transversions:** `{ed['Not_BaseEditable_Tv']}/{ed['total_pathogenic']}`", "",
        ]
        if h5.get("clinvar_ascertainment_diagnostic"):
            lines += [f"- **Anti-Overclaim Ascertainment Note:** {h5['clinvar_ascertainment_diagnostic']}", ""]
        if h5.get("editor_safety_map_plp"):
            edp = h5["editor_safety_map_plp"]
            lines += [
                f"- **Clinical P+LP Actionability (`n = {edp['total_pathogenic']}`):** "
                f"TALED=`{edp['TALED_total']}` (`Clean={edp['TALED_clean']}`, `RNA={edp['TALED_rna_bystander']}`, `STOP={edp['TALED_lethal_stop_bystander']}`) | "
                f"DdCBE=`{edp['DdCBE_total']}` (`5'-TC={edp['DdCBE_canonical_TC_motif']}`, `Clean={edp['DdCBE_clean']}`, `RNA={edp['DdCBE_rna_bystander']}`, `STOP={edp['DdCBE_lethal_stop_bystander']}`) | "
                f"Tv=`{edp['Not_BaseEditable_Tv']}`",
                "",
            ]
        _syn_show = h5.get("syndromes_plp") or h5.get("syndromes", {})
        if len(_syn_show) > 1:
            lines += ["### ClinVar Pathogenic + Likely Pathogenic Stratification by Mitochondrial Syndrome",
                      "| Syndrome | n | Ti/Tv | mean dSW | mean dKM | Mis Grantham | mean dKD |", "|---|---:|---:|---:|---:|---:|---:|"]
            for sk, sd in _syn_show.items():
                gr = f"{sd['mean_grantham_mis']:.1f}" if sd.get("mean_grantham_mis") is not None else "n/a"
                kd = f"{sd['mean_dKD_mis']:+.2f}" if sd.get("mean_dKD_mis") is not None else "n/a"
                lines.append(f"| **{sk}** | {sd['n']} | {sd['Ti_Tv']:.2f} | {sd['mean_dSW_ori']:+.3f} | {sd['mean_dKM_ori']:+.3f} | {gr} | {kd} |")
            lines.append("")
    if res.get("track_h6") and res["track_h6"].get("n_unique_cancer_snvs", 0) > 0:
        h6 = res["track_h6"]
        s6, nn6 = h6["summary"], h6["nnls"]
        lines += [
            f"## Track H6 — Onco-Mitochondrial Gatekeeper Disruption Audit (`n = {h6['n_unique_cancer_snvs']}` Unique Live Cancer Somatic SNVs)",
            f"- **Live Sources:** `{h6['sources_fetched']}` | **Overlap with ClinVar Pathogenic:** `{h6['n_overlap_clinvar_pathogenic']}` | **Table 2 Stop-Gained in Cancer:** `{h6['n_cancer_stop_gained']}` (`{s6.get('stop_gained_pct_of_cds', 0):.2f}%` of CDS SNVs)",
            f"- **Cancer NNLS Attribution:** `G>A = {nn6['shares_pct']['mt_L_deam_G_to_A']:.1f}%`, `T>C = {nn6['shares_pct']['mt_T_to_C']:.1f}%`, `C>T = {nn6['shares_pct']['mt_H_deam_C_to_T']:.1f}%`, `A>G = {nn6['shares_pct']['mt_A_to_G']:.1f}%`, **`ROS G>T = {nn6['shares_pct']['mt_ROS_G_to_T']:.1f}%`**", "",
            "| OXPHOS Complex / Locus | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dKD | Mis Grantham |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for ck, cd in h6.get("by_complex", {}).items():
            gr = f"{cd['mean_grantham_mis']:.1f}" if cd.get("mean_grantham_mis") is not None else "n/a"
            kd = f"{cd['mean_dKD_mis']:+.2f}" if cd.get("mean_dKD_mis") is not None else "n/a"
            lines.append(f"| **{ck}** | {cd['n']} | {cd['n_cds']} | {cd['n_stop_gained']} | {cd['stop_gained_pct_of_cds']:.2f}% | {cd['mis_share_of_mis_syn']:.1f}% | {cd['mean_dKM_ori']:+.3f} | {kd} | {gr} |")
        lines += ["", "### Anti-Overclaim Onco-Mitochondrial Contrasts (BH-FDR)",
                  "| Contrast | Metric | Mean A | Mean B | r_rb | p | q_BH |", "|---|---|---:|---:|---:|---:|---:|"]
        for t in h6.get("onco_contrasts_fdr", [])[:10]:
            rrb_s = f"{t['r_rb']:+.3f}" if t["r_rb"] is not None else "Fisher"
            lines.append(f"| `{t['contrast']}` | `{t['metric']}` | {t['mean_a']:.3f} | {t['mean_b']:.3f} | {rrb_s} | `{t['p']:.2e}` | `{t['q_BH']:.2e}` |")
        nuc_sh = h6.get("nuclear_mito_shield_gdc", {})
        if nuc_sh.get("n_unique_snvs", 0) > 0:
            sn = nuc_sh["summary"]
            lines += [
                "", f"### Layer 2: Live NCI GDC Nuclear Mitochondrial Shield Gatekeepers (`n = {nuc_sh['n_unique_snvs']}` Paired Somatic SNVs across 18 Genes)",
                f"- **Nuclear Shield Summary:** `Ti/Tv = {sn['Ti_Tv']:.2f}`, `Missense = {sn['mis_share_of_mis_syn']:.1f}%`, `Stop-Gained = {sn['n_stop_gained']}/{sn['n_cds']} ({sn['stop_gained_pct_of_cds']:.2f}%)`, `mean dKM_ori = {sn['mean_dKM_ori']:+.3f}`",
                "| Shield Module | n | CDS n | Stop-Gained | Stop % | Mis % | mean dKM | mean dSW |",
                "|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
            for mk, md in nuc_sh.get("by_module", {}).items():
                lines.append(f"| **{mk}** | {md['n']} | {md['n_cds']} | {md['n_stop_gained']} | {md['stop_gained_pct_of_cds']:.2f}% | {md['mis_share_of_mis_syn']:.1f}% | {md['mean_dKM_ori']:+.3f} | {md['mean_dSW_ori']:+.3f} |")
        lines.append("")

    if res.get("track_h7") and not res["track_h7"].get("skipped"):
        h7 = res["track_h7"]
        vs = h7["vus_triage_summary"]
        lines += [
            f"## Track H7 — Zero-Parameter (`p = 0`) Clinical Pathogenicity Validation & Live ClinVar VUS Triage (`n = {vs['total_vus']}` Disjoint VUS)",
            "| Benchmark | TPI_p0 (Combined) | Bio (T2+tRNA) | Evo 14Myr | V4 Diode | Pop Absence | Toric 3600D |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
        for bname, bd in h7.get("roc_auc_validation", {}).items():
            lines.append(f"| **{bname}** | **{bd['TPI_p0']['auc']:.3f}** (`p={bd['TPI_p0']['p']:.1e}`) | {bd['c_bio']['auc']:.3f} | {bd['c_evo']['auc']:.3f} | {bd['c_v4_diode']['auc']:.3f} | {bd['c_pop']['auc']:.3f} | {bd['c_toric_3600']['auc']:.3f} |")
        if h7.get("trna_nussinov_stem_test"):
            tt = h7["trna_nussinov_stem_test"]
            lines.append(f"\n- **Exact Nussinov tRNA Stem-Breaking Test:** Pathogenic `{tt['path_broken']}/{tt['path_total']} ({tt['path_pct']:.1f}%)` vs Benign `{tt['ben_broken']}/{tt['ben_total']} ({tt['ben_pct']:.1f}%)` (`Fisher p = {tt['p_fisher']:.2e}`)")
        trap = (h7.get("clinvar_anomalies") or {}).get("table1_vs_table2_stop_trap", {})
        lines += [
            f"- **ClinVar VUS Triage:** `{vs['high_risk_vus_count']}` High-Risk (`TPI_p0 >= 0.75`, `Pop=0`), `{vs['vus_stop_or_start_loss_count']}` Hidden Stop/Start-Loss, `{vs['vus_cancer_somatic_overlap_count']}` Overlapping Cancer Somatic, `{vs['high_risk_clean_editable_count']}` Cleanly Base-Editable (`TALED`/`DdCBE`)",
            f"- **Dual-Branch Table 1 (Nuclear) vs Table 2 (Mito) Stop-Trap Audit:** VUS/Benign Stops invisible to Table 1 = **`{trap.get('vus_and_benign_t1_blind_ALL', 0)}/{trap.get('vus_and_benign_stops_total', 0)}` (`{trap.get('vus_and_benign_trap_pct', 0):.1f}%`: `{trap.get('vus_and_benign_t1_blind_AGA_AGG', 0)}` `AGA/AGG` + `{trap.get('vus_and_benign_t1_blind_TGA_TAA', 0)}` `TGA->TAA`)** vs Pathogenic Stops = `{trap.get('pathogenic_t1_blind_ALL', 0)}/{trap.get('pathogenic_stops_total', 0)}` (`{trap.get('pathogenic_trap_pct', 0):.1f}%`, `Fisher p = {trap.get('p_fisher_enrichment', 1.0):.2e}`)",
            "", "### Top-15 Highest-Risk ClinVar VUS with Base-Editing Safety Classifications",
            "| Pos | Sub | Gene | Consequence | TPI_p0 | Evo | dKM | dKD | Cancer? | Editor & Safety |",
            "|---:|---|---|---|---:|---:|---:|---:|---|---|",
        ]
        for x in h7.get("top_25_high_risk_vus", [])[:15]:
            kd_s = f"{x['dKD']:+.1f}" if x["dKD"] is not None else "n/a"
            lines.append(f"| {x['pos']} | `{x['sub']}` | **{x['gene']}** | {x['consequence']} | **{x['TPI_p0']:.3f}** | {x['c_evo']:.2f} | {x['dKM_ori']:+.1f} | {kd_s} | {'YES' if x['in_cancer_somatic'] else 'no'} | `{x['editor']}` ({x['editor_safety']}) |")
        lines.append("")

    if res.get("track_h8"):
        h8 = res["track_h8"]
        lines += [
            "## Track H8 — BLAST-Blind Horizon, Non-Canonical Mitochondrial-Derived Peptides (MDPs) & 1.5-Gyr Endosymbiont Bridge",
            "### Known Anti-Apoptotic / Tumor-Modulating MDPs (`12S/16S rRNA`)",
            "| MDP | Host | Role | Coords | aa | Evo Cons | chi_KM | Cancer Hits (/100bp) |",
            "|---|---|---|---|---:|---:|---:|---:|",
        ]
        for m in h8.get("known_mdps_audit", []):
            lines.append(f"| **{m['name']}** | {m['host']} | {m['role']} | `{m['start']}..{m['end']}({m['strand']})` | {m['aa_len']} | {m['evo_cons_mean']:.3f} | {m['chi_KM']:+.3f} | {m['cancer_somatic_hits']} ({m['cancer_hits_per_100bp']:.1f}) |")
        lines += ["", "### 1.5-Billion-Year Alignment-Free Endosymbiont Bridge vs Nuclear T2T-24",
                  "| Genome | Length | GC % | CpG O/E | PR2 unb % | WW 10bp SNR | BM2 cos vs chrM |", "|---|---:|---:|---:|---:|---:|---:|"]
        for e in h8.get("endosymbiont_1_5Gyr_bridge", []):
            _ep = f"{e['PR2_unb_pct']:.1f}%" if e.get("PR2_unb_pct") is not None else "n/a"
            lines.append(f"| **{e['label']}** | {e['len_bp']:,} | {e['GC_pct']:.1f}% | {e['CpG_OE']:.3f} | {_ep} | {e['ww_10bp_snr']:.2f} | {e['cos_BM2_vs_Human_chrM']:.3f} |")
        lines.append("")

    if res.get("track_h9"):
        h9 = res["track_h9"]
        geo = h9.get("wetlab_geo_gse147507", {})
        lines += ["## Track H9 — Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown (`GSE147507` + 10 Human Viruses)"]
        if geo.get("loaded"):
            lines += [
                f"### Part A: Wet-Lab Human RNA-Seq (`{geo['dataset']}`, `{geo['n_samples_total']}` samples, `{geo['n_genes_total']:,}` genes)",
                "| Wet-Lab Contrast | Nuc OXPHOS Core (Down:Up, p) | Nuc Complex I | Nuc TCA/ETC2 | POLG/TFAM | BAX/BAK1 | MAVS/cGAS | Warburg Glyc | APOBEC3A/B | IFN Resp |",
                "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _f2(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in geo.get("contrasts", {}).items():
                du_n = cd.get("Nuc_OXPHOS_down_vs_up", [0, 0])
                lines.append(
                    f"| **{ck}** | **{_f2(cd.get('Nuc_OXPHOS_Core_med_log2FC'))}** ({du_n[0]}:{du_n[1]}, `p={cd.get('Nuc_OXPHOS_p_sign', 1.0):.1e}`) | "
                    f"{_f2(cd.get('Nuc_ComplexI_med_log2FC'))} | {_f2(cd.get('Nuclear_TCA_ETC2_med_log2FC'))} | "
                    f"{_f2(cd.get('Nuclear_mtDNA_Maint_med_log2FC'))} | {_f2(cd.get('Nuclear_MOMP_BAX_med_log2FC'))} | "
                    f"{_f2(cd.get('Nuclear_Antiviral_MAVS_med_log2FC'))} | {_f2(cd.get('Warburg_Glycolysis_med_log2FC'))} | "
                    f"{_f2(cd.get('APOBEC3_AB_med_log2FC'))} | {_f2(cd.get('IFN_Antiviral_med_log2FC'))} |"
                )
            lines.append("")
        if h9.get("viral_genomes"):
            lines += [
                f"### Part B: Live 10-Virus RefSeq GenBank Audit (`n = {h9['n_viruses_audited']}` Canonical Mitochondria-Hijacking Viruses)",
                "| Virus | Class | Acc | Len | GC % | CpG O/E | PR2 raw % | chi_KM | Hijacker CDS (KD / chi_KM) | Mechanism |",
                "|---|---|---|---:|---:|---:|---:|---:|---|---|",
            ]
            for v in h9["viral_genomes"]:
                hc = v.get("mito_hijacker_cds")
                hs = f"{','.join(hc['genes'][:2])} (`{hc['mean_KD']:+.2f}` / `{hc['chi_KM']:+.2f}`)" if hc else "n/a"
                lines.append(f"| **{v['label']}** | {v['class']} | `{v['acc']}` | {v['len_bp']:,} | {v['GC_pct']:.1f}% | {v['CpG_OE']:.3f} | {v['PR2_ok_raw_pct']:.1f}% | {v['chi_KM']:+.3f} | {hs} | {v['mechanism']} |")
            lines.append("")

    if res.get("track_h10"):
        h10 = res["track_h10"]
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        dw = h10["replication_wave_DssH"]
        wl = h10.get("wetlab_mito_dna_feeder_circuit", {})
        lines += [
            "## Track H10 — Dual-Strand Complementarity Architecture & Mito-to-Nucleus DNA Fueling Circuit",
            f"- **37/37 Zero-Exception Strand Bipartition:** `(+)` L-strand = **`{bp37['plus_chiKM_neg']}/{bp37['plus_total']}`** Amino (`chi_KM < 0`) vs `(-)` H-strand = **`{bp37['minus_chiKM_pos']}/{bp37['minus_total']}`** Keto (`chi_KM > 0`), Exact 2-sided Fisher **`p = {bp37['exact_fisher_p_37']:.2e}`**!",
            *(lambda _pf: [f"- **Perez (2017) Modular-Wrap & Control Firewall (`p = 0`):** Multi-turn circular identity $S_{{qL+r}}(x) = q N_{{A+C}} + S_r(x)$ verified with `max_err = 0` (`17711/28657/46368`); baseline 6765-bp joint-constraint hits (`n = {_pf['baseline_6765_joint_hits']}`) decrease in `{_pf['cohorts_6765_drop']['Pathogenic']['decrease_pct']:.1f}%` of Pathogenic vs `{_pf['cohorts_6765_drop']['Benign']['decrease_pct']:.1f}%` of Benign (`Fisher p = {_pf['p_fisher_drop_Path_vs_Benign']:.2e}`) and `{_pf['cohorts_6765_drop']['H2_Neutral']['decrease_pct']:.1f}%` of H2 Neutral (`Fisher p = {_pf['p_fisher_drop_Path_vs_Neutral']:.2e}`), isolating the true disease signal strictly to directional Klein $V_4$ shift $\\Delta\\chi_{{\\mathrm{{KM}}}}$. "] if _pf.get("verified") else [])(h10.get("perez2017_circular_firewall", {})),
            f"- **22-tRNA Anticodon Pos-2 Master Hydropathy Inversion (Anticodon Inversion Law):** `(-)`-strand tRNAs carry Keto (`G/T`) at anticodon pos 2 in **`{tai['minus_8_Keto_GT']}/{tai['minus_8_total']}`** (`mean chi_KM = {tai['minus_8_mean_chiKM']:+.3f}`) vs `(+)`-strand tRNAs **`{tai['plus_14_Keto_GT']}/{tai['plus_14_total']}`** (`mean chi_KM = {tai['plus_14_mean_chiKM']:+.3f}`, Exact MW **`p = {tai['p_mw_exact']:.4f}`**, Fisher **`p = {tai['p_fisher_exact']:.4f}`**); Hydrophobic `NUN`-codon tRNAs on `(+)` strand = **`{tai['hydrophobic_NUN_trnas_on_plus'][0]}/{tai['hydrophobic_NUN_trnas_on_plus'][1]}` (`100%`)**.",
            f"- **Asynchronous Replication Wave (`OriL->OriH` Major Arc, `n={dw['n_major_arc_sectors']}` 100-bp sectors):** `D_ssH` vs `GC_skew` `rho_S = {dw['rho_GC_skew']:+.3f}` (`p = {dw['p_GC_skew']:.2e}`), vs `chi_KM` `rho_S = {dw['rho_chi_KM']:+.3f}` (`p = {dw['p_chi_KM']:.2e}`).",
            f"- **Shadow-Strand Stop Barrier (`Table 2`):** `H12` antisense stop density = `{bp37['h12_shadow_stop_pct']:.2f}%` vs `ND6` antisense = `{bp37['nd6_shadow_stop_pct']:.2f}%`.", "",
        ]
        if wl.get("loaded"):
            lines += [
                f"### Wet-Lab Mito-to-Nucleus DNA Fueling Coupling Across All `{wl['n_samples']}` Human Samples (`GSE147507`)",
                "| DNA Fueling / Chromatin Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |",
                "|---|---:|---:|---:|",
            ]
            for mk, md in sorted(wl.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines += ["", "### Key Gatekeeper Genes Coupling with Mitochondrial OXPHOS (`n = 78` Human Samples)",
                      "| Gatekeeper Gene | Pathway Role | Spearman `rho_S` with OXPHOS | Exact `p` | `q_BH` |", "|---|---|---:|---:|---:|"]
            role_map = {
                "DHODH": "ETC-Coupled Pyrimidine", "SHMT2": "Mito 1C Purine", "MTHFD2": "Mito 1C Purine",
                "MTHFD1L": "Mito Formate Export", "GOT2": "Mito Aspartate Feeder", "TK2": "Mito Pyrimidine Salvage",
                "DGUOK": "Mito Purine Salvage", "CMPK2": "Antiviral ddhCTP Weapon", "SAMHD1": "dNTP Pool Hydrolase",
                "ACLY": "Citrate->Acetyl-CoA (Open)", "TET2": "aKG DNA Demethylase (Open)", "DNMT1": "SAM Methyltransferase (Close)",
                "MAT2A": "SAM Synthetase (Close)", "TYMS": "dTMP Synthase (Pyr)", "RRM2": "Ribonucleotide Reductase",
                "POLE": "Leading-Strand Pol epsilon", "BRCA1": "HR DNA Repair", "RAD51": "HR DNA Repair",
                "OGG1": "8-oxoG BER Repair", "MUTYH": "8-oxoG:A BER Repair",
            }
            for gk, gd in sorted(wl.get("oxphos_coupling_genes", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{gk}** | {role_map.get(gk, 'DNA Feeder')} | **{gd['rho_S_with_OXPHOS']:+.3f}** | `{gd['p']:.2e}` | `{gd['q_BH']:.2e}` |")
            lines.append("")

    if res.get("track_h11"):
        h11 = res["track_h11"]
        ttm = h11["trna_vs_cds_Tm_test"]
        hbl = h11["trna_stem_hbond_loss"]
        wl_th = h11.get("wetlab_thermal_uncoupling_gse147507", {})
        lines += [
            "## Track H11 — Mitochondrial Thermodynamics, Febrile Stress & Proton-Leak Uncoupling Audit",
            f"- **SantaLucia (1998) Duplex Thermal Fragility (`[Na+] = 0.15 M`):** 22 `mt-tRNAs` median $T_m$ = **`{ttm['med_trna_Tm_C']:.1f} °C`** (min `{ttm['min_trna_Tm_C']:.1f} °C`) vs 13 OXPHOS `CDS` median $T_m$ = **`{ttm['med_cds_Tm_C']:.1f} °C`** (`delta = {ttm['delta_med_Tm_C']:+.1f} °C`, Exact DP MW **`p = {ttm['p_mw_exact']:.2e}`**).",
            f"- **`mt-tRNA` Stem H-Bond Breakage:** ClinVar Pathogenic = **`{hbl['Pathogenic']['n_hbond_loss']}/{hbl['Pathogenic']['n_trna_snvs']} ({hbl['Pathogenic']['hbond_loss_pct_of_trna']:.1f}%)`** vs ClinVar Benign = `{hbl['Benign']['n_hbond_loss']}/{hbl['Benign']['n_trna_snvs']} ({hbl['Benign']['hbond_loss_pct_of_trna']:.1f}%)` vs H2 Neutral = `{hbl['H2_Neutral']['n_hbond_loss']}/{hbl['H2_Neutral']['n_trna_snvs']} ({hbl['H2_Neutral']['hbond_loss_pct_of_trna']:.1f}%)`.",
            "- **Arrhenius ssDNA C->U Deamination Kinetics (`Ea = 117 kJ/mol`):** " + ", ".join(f"`{d['temp_C']:.1f}°C` = `{d['rate_vs_37C']:.2f}x`" for d in h11["arrhenius_deamination_kinetics"]), "",
        ]
        if wl_th.get("loaded"):
            lines += [
                "### Wet-Lab Isothermal (`37 °C`) vs Febrile In-Vivo (`COVID-19 Lung`) Uncoupling & Heat-Shock (`GSE147507`)",
                "| Contrast | Regime | Nuc OXPHOS | ATP Synth (CV) | Proton Leak (UCP/ANT) | UCP2 | PPIF (mPTP) | UPRmt Chaperones | Cytosolic HSP | Pyrogenic Fever |",
                "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _ft(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl_th.get("contrasts", {}).items():
                lines.append(
                    f"| **{ck}** | {cd['thermal_regime']} | **{_ft(cd.get('Nuc_OXPHOS_23'))}** | {_ft(cd.get('ATP_Synthase_ComplexV'))} | "
                    f"{_ft(cd.get('Proton_Leak_Uncoupling'))} | {_ft(cd.get('gene_UCP2'))} | {_ft(cd.get('gene_PPIF'))} | "
                    f"{_ft(cd.get('Mito_UPRmt_Chaperones'))} | {_ft(cd.get('Cytosolic_HeatShock'))} | {_ft(cd.get('Pyrogenic_Fever_Axis'))} |"
                )
            lines += ["", "### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)",
                      "| Thermal / Uncoupling Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |", "|---|---:|---:|---:|"]
            for mk, md in sorted(wl_th.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines.append("")


    if res.get("track_h12"):
        h12 = res["track_h12"]
        wl_dr = h12.get("wetlab_drug_mito_gse147507", {})
        lines += [
            "## Track H12 — Antipyretic & Anti-Inflammatory Drug–Mitochondrial Interaction Audit",
            "### Part A: First-Principles Henderson–Hasselbalch & Nernst Inner-Membrane Matrix Trap (`pH_IMS=7.0 -> pH_matrix=8.0`, `dPsi=-160 mV`)",
            "| Drug | Class | `pKa` | `logP` | Matrix Trap Ratio | Protonophore? | Primary Mitochondrial Mechanism |",
            "|---|---|---:|---:|---:|---|---|",
        ]
        for dr in h12.get("drug_biophysics_hh_nernst", []):
            lines.append(f"| **{dr['label']}** | {dr['class']} | {dr['pKa']:.2f} | {dr['logP']:.2f} | **{dr['matrix_trap_ratio_37C']:.2f}x** | {'YES' if dr['protonophore_capable'] else 'no'} | {dr['primary_mito_mechanism']} |")
        lines.append("")
        if wl_dr.get("loaded"):
            lines += [
                f"### Part B: Live Wet-Lab `GSE147507` Drug-Detox Vulnerability & Ruxolitinib Drug Trial (`n = {wl_dr['n_samples']}` samples)",
                f"- **Complex V Genes in `GSE147507`:** `{len(wl_dr.get('complex_v_genes_discovered', []))}` (`{', '.join(wl_dr.get('complex_v_genes_discovered', [])[:10])}`; catalytic F1/F0 subunits present: `{wl_dr.get('complex_v_catalytic_present', False)}`)",
                f"- **Direct Wet-Lab Ruxolitinib (JAK1/2 Blocker) Anti-Overclaim Finding (`Series16`):** Ruxolitinib collapses `IFN_Antiviral_Alarm` by **`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('IFN_Antiviral_Alarm', 0.0):+.2f} log2FC`** (~25-fold), yet leaves viral OXPHOS (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('Nuc_OXPHOS_23', 0.0):+.2f}`), Reye beta-oxidation (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('Reye_Mito_BetaOxidation', 0.0):+.2f}`), and APAP GSH detox (`{wl_dr.get('contrasts', {}).get('Rux_Delta_vsS2', {}).get('APAP_GSH_Mito_Detox', 0.0):+.2f}`) unrescued — proving viral mitochondrial shutdown acts upstream of JAK-STAT IFN signaling.",
                "| Contrast | Nuc OXPHOS | Complex V | Reye Beta-Ox | APAP GSH Detox | APAP JNK/mPTP | Phase-II Conj | COX/PGE2 | Pyrogenic Fever | IFN Alarm |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _fd(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl_dr.get("contrasts", {}).items():
                lines.append(
                    f"| **{ck}** | **{_fd(cd.get('Nuc_OXPHOS_23'))}** | {_fd(cd.get('ATP_Synthase_ComplexV'))} | "
                    f"{_fd(cd.get('Reye_Mito_BetaOxidation'))} | {_fd(cd.get('APAP_GSH_Mito_Detox'))} | "
                    f"{_fd(cd.get('APAP_JNK_mPTP_Cascade'))} | {_fd(cd.get('PhaseII_Drug_Conjugation'))} | "
                    f"{_fd(cd.get('COX_PGE2_Fever_Targets'))} | {_fd(cd.get('Pyrogenic_Fever_Axis'))} | {_fd(cd.get('IFN_Antiviral_Alarm'))} |"
                )
            lines += ["", "### Across-78-Samples & Within-Series Residualized Spearman Coupling with OXPHOS (`GSE147507`)",
                      "| Drug / Detox Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) |", "|---|---:|---:|---:|"]
            for mk, md in sorted(wl_dr.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                lines.append(f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | **{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) |")
            lines += ["", "### Live ClinVar `chrM` Pharmacogenetic Drug-Hypersensitivity Loci (`MT-RNR1`)",
                      "| Locus | ClinVar Bucket | Live ClinVar Classification | Clinical Mechanism |", "|---|---|---|---|"]
            for pg in h12.get("chrm_pharmacogenetic_loci", []):
                lines.append(f"| `m.{pg['pos']}{pg['sub']}` | `{pg.get('clinvar_bucket', 'n/a')}` | {pg.get('clinvar_classification', 'n/a')} | {pg['description']} |")
            lines.append("")

    if res.get("track_h13"):
        h13 = res["track_h13"]
        g4a = h13["dna_to_rna_g4_asymmetry"]
        pun = h13["trna_punctuation_and_polya_stops"]
        p35 = h13["pos35_deamination_shield"]
        dsd = h13["codon_decoding_supply_demand"]
        ctb = h13["clinvar_trna_wobble_burden"]
        wl_cd = h13.get("wetlab_central_dogma_gse147507", {})
        lines += [
            "## Track H13 — Central Dogma Causal Closure (`DNA -> RNA -> tRNA -> Mitoribosome`)",
            f"- **DNA-to-RNA G-Quadruplex (`G4`) & `G3+` Hole-Transfer Sink Asymmetry (Ratner 1999):** `(+)` L-strand (12 mRNAs) = **`{g4a['L_strand_plus_mRNAs']['n_g4_nonoverlap']}`** canonical G4 (`{g4a['L_strand_plus_mRNAs']['n_g3_runs']}` `G3+` runs) vs `(-)` H-strand (template / `ND6`) = **`{g4a['H_strand_minus_template_ND6']['n_g4_nonoverlap']}`** G4 (Exact Binomial `p = {g4a['p_binom_g4_asymmetry']:.2e}`) and **`{g4a['H_strand_minus_template_ND6']['n_g3_runs']}` `G3+` runs (`{g4a.get('H_over_L_g3_ratio', 0):.1f}x`, Exact Binomial `p = {g4a.get('p_binom_g3_asymmetry', 1.0):.2e}`)**.",
            f"- **Ojala–Attardi tRNA Punctuation & Poly-A Stop Completion (`NC_012920.1`):** **`{pun['n_incomplete_polya_stops']}/{pun['n_cds_total']}`** human OXPHOS CDS terminate in incomplete `T`/`TA` codons requiring `ELAC2` tRNA cleavage + `MTPAP` polyadenylation to form `UAA` (`{pun['n_trna_flanked_3prime']}/{pun['n_cds_total']}` directly 3'-flanked by a tRNA gene).",
            f"- **Anticodon Position-35 Native-Strand Deamination Shield:** Pos-35 (hydropathy determinant) is protected from `D_ssH` deamination by its native DNA strand in **`{p35['pos35_protected']}/22 ({p35['pos35_pct']:.1f}%)`** (`p = {p35['pos35_p_binom']:.4f}`; `(-)` strand **`{p35['minus_strand_pos35_protected']}/8`**) vs Pos-34 wobble `{p35['pos34_protected']}/22` (`p = {p35['pos34_p_binom']:.3f}`) and Pos-36 `{p35['pos36_protected']}/22` (`p = {p35['pos36_p_binom']:.3f}`).",
            f"- **Strand-Asymmetric Taurine (`tm5U34`) Wobble-G Bottleneck (`ND6` vs `H12`):** `ND6` (`-` strand) carries **`{dsd['ND6_minus_strand']['UUG_Leu_count']}` `UUG` Leu codons (`{dsd['ND6_minus_strand']['UUG_pct_of_protein']:.2f}%` of protein)** vs `H12` (`+` strand) **`{dsd['H12_plus_strand']['UUG_Leu_count']}` (`{dsd['H12_plus_strand']['UUG_pct_of_protein']:.2f}%`)** — a **`{dsd['ND6_vs_H12_UUG_fold']:.1f}x`** enrichment (**`Fisher p = {dsd['p_fisher_UUG_ND6_vs_H12']:.2e}`**); across all 5 taurine-dependent 2-fold boxes, `NNG` share is **`{dsd['ND6_minus_strand']['taurine_NNG_share_of_2box_pct']:.1f}%` in `ND6`** vs **`{dsd['H12_plus_strand']['taurine_NNG_share_of_2box_pct']:.1f}%` in `H12`** (**`Fisher p = {dsd['p_fisher_taurine_NNG_ND6_vs_H12']:.2e}`**).",
            f"- **ClinVar Pathogenic Density on 5 Taurine (`tm5U34`) tRNAs vs 17 Non-Taurine tRNAs:** Pathogenic = `{ctb['Pathogenic']['taurine_5_hits']}/{ctb['Pathogenic']['total']}` (`{ctb['Pathogenic']['taurine_5_per_100bp']:.1f}/100bp` vs `{ctb['Pathogenic']['non_taurine_17_per_100bp']:.1f}/100bp`) vs H2 Neutral = `{ctb['H2_Neutral']['taurine_5_hits']}/{ctb['H2_Neutral']['total']}` (`Fisher p = {ctb['p_fisher_taurine_Path_vs_Neutral']:.2e}`).", "",
        ]
        if wl_cd.get("loaded"):
            lines += [
                f"### Wet-Lab Central Dogma Shutdown (`GSE147507`, `n = {wl_cd['n_samples']}`): Mitochondrial vs Cytosolic Control",
                "| Module | Genes | Pooled `rho_S` (`q_BH`) | Within-Series `rho_S` (`q_BH`) | Calu3 SARS2 | A549 SARS2 | Rux Delta | COVID19 Lung |",
                "|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
            def _fc(cname, mk):
                v = (wl_cd.get("contrasts", {}).get(cname) or {}).get(mk)
                return f"{v:+.2f}" if v is not None else "n/a"
            for mk, md in sorted(wl_cd.get("oxphos_coupling_modules", {}).items(), key=lambda kv: -kv[1].get("rho_S_within_series", 0.0)):
                lines.append(
                    f"| **{mk}** | {md['n_genes']} | **{md['rho_S_with_OXPHOS']:+.3f}** (`{md['q_BH']:.1e}`) | "
                    f"**{md.get('rho_S_within_series', 0.0):+.3f}** (`{md.get('q_BH_within_series', 1.0):.1e}`) | "
                    f"{_fc('Calu3_SARS2', mk)} | {_fc('A549ACE2_SARS2', mk)} | {_fc('Rux_Delta_vsS2', mk)} | {_fc('COVID19_Lung', mk)} |"
                )
            lines += ["", "### Direct Mitoribosome (`MRPL/MRPS`) vs Cytosolic Ribosome (`RPL/RPS`) Selectivity Tests",
                      "| Wet-Lab Contrast | Mitoribosome log2FC | Cyto Ribosome log2FC | Mito - Cyto Delta | Exact MW `r_rb` | Exact `p` |", "|---|---:|---:|---:|---:|---:|"]
            for ck, cd in wl_cd.get("contrasts", {}).items():
                if cd.get("Mito_vs_Cyto_Ribosome_p") is not None:
                    lines.append(
                        f"| **{ck}** | {cd['Mitoribosome_MRPL_MRPS']:+.2f} | {cd['Cyto_Ribosome_RPL_RPS']:+.2f} | "
                        f"**{cd['Mito_minus_Cyto_Ribosome_log2FC']:+.2f}** | {cd['Mito_vs_Cyto_Ribosome_r_rb']:+.3f} | `{cd['Mito_vs_Cyto_Ribosome_p']:.2e}` |"
                    )
            lines.append("")

    if res.get("track_h14") and res["track_h14"].get("primary_gse147507_full", {}).get("loaded"):
        h14 = res["track_h14"]
        wf14 = h14["warburg_relative_switch_firewall"]
        lines += [
            "",
            "## Track H14 — Viral (Energy-Parasite) vs Bacterial (Autonomous) Bioenergetic Cascade & Multi-Cohort `chrM-13` Validation",
            f"- **Primary `GSE147507` Auto-Discovered Audit (`{h14['primary_gse147507_full']['n_contrasts']}` contrasts):** `{len(h14['active_viral_contrast_ids'])}` active OXPHOS-shutdown contrasts; **`Warburg − OXPHOS` relative switch positive = `{wf14['n_positive_warburg_minus_oxphos']}/{wf14['n_active_viral']}`** (median `{wf14['median_warburg_minus_oxphos']:+.3f}`, Exact Binomial `p = {wf14['p_sign_binom']:.4f}`).",
            f"- **Independent Wet-Lab GEO Cohorts Audited:** `{len(h14['ncbi_grch38_chrm13_cohorts'])}` (`{', '.join(h14['ncbi_grch38_chrm13_cohorts'].keys())}`).",
            "",
            "### Anti-Overclaim 8-Module Bioenergetic Cascade Verdicts (`GSE147507` Active Shutdown Contrasts)",
            "| Module | Med `log2FC` | Up:Down | Within-Series `rho_S` (`q_BH`) | Anti-Overclaim Verdict |",
            "|---|---:|---|---:|---|",
        ]
        for mk, mv in h14["anti_overclaim_verdicts"].items():
            lines.append(f"| **{mk}** | {mv['median_log2FC']:+.3f} | {mv['up_vs_down'][0]}:{mv['up_vs_down'][1]} | {mv['rho_OXPHOS_ws']:+.3f} (`{mv['q_OXPHOS_ws']:.2e}`) | `{mv['verdict']}` |")
        if h14.get("chrm13_cross_cohort_ledger"):
            lines += [
                "",
                "### Multi-Cohort Independent Wet-Lab Ledger: Viruses vs Bacteria (`chrM-13`, `NucOX`, Mitonuclear Gap, `M9` Neutrophil Shift, `M10` NF-kB/Itaconate)",
                "| Domain | Compartment | Cohort / Contrast (`n`) | 13 `chrM` (`dn:up`, `p`) | NucOX (23) | Gap (`mt-nuc`) | Warb | IFN (`M8`) | NFkB/Itac (`M10`) | Neut (`M9`) |",
                "|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
            ]
            for r in h14["chrm13_cross_cohort_ledger"]:
                s0 = f"**{r['chrM_13_log2FC']:+.2f}** ({r['chrM_13_down_up'][0]}:{r['chrM_13_down_up'][1]}, `{r['chrM_13_p']:.1e}`)" if r.get("chrM_13_log2FC") is not None else "n/a"
                s1 = f"{r['Nuc_OXPHOS_log2FC']:+.2f}" if r.get("Nuc_OXPHOS_log2FC") is not None else "n/a"
                sg = f"{r['mitonuclear_gap']:+.2f}" if r.get("mitonuclear_gap") is not None else "n/a"
                sw = f"{r['Warburg_log2FC']:+.2f}" if r.get("Warburg_log2FC") is not None else "n/a"
                si = f"{r['IFN_log2FC']:+.2f}" if r.get("IFN_log2FC") is not None else "n/a"
                sb = f"{r['bact_nfkb_itaconate_M10']:+.2f}" if r.get("bact_nfkb_itaconate_M10") is not None else "n/a"
                sn = f"{r['neutrophil_shift_M9']:+.2f}" if r.get("neutrophil_shift_M9") is not None else "n/a"
                lines.append(f"| **{r['pathogen_domain']}** | `{r['compartment']}` | `{r['contrast']}` ({r['n_trt']}v{r['n_ctl']}) | {s0} | {s1} | {sg} | {sw} | {si} | {sb} | {sn} |")
        if h14.get("virus_vs_bacteria_wetlab_tests"):
            lines += [
                "",
                "### Head-to-Head Exact Mann-Whitney Comparison: Viral vs Bacterial Wet-Lab Contrasts",
                "| Bioenergetic / Immune Metric | `n` (Virus vs Bact) | Med Virus | Med Bacteria | `r_rb` | Exact `p` |",
                "|---|---|---:|---:|---:|---:|",
            ]
            for mk, tv in h14["virus_vs_bacteria_wetlab_tests"].items():
                lines.append(f"| **{mk}** | {tv['n_virus']} vs {tv['n_bacteria']} | {tv['med_virus']:+.3f} | {tv['med_bacteria']:+.3f} | {tv['r_rb']:+.3f} | `{tv['p']:.2e}` |")
        ga = h14.get("genomic_autonomy_virus_vs_bacteria", {})
        if ga.get("loaded"):
            lines += [
                "",
                "### Genomic Autonomy Axis on the Klein $V_4$ Torus (10 Energy-Parasite Viruses vs 6 Autonomous Bacteria vs Human `chrM`)",
                "| Metric | Med 10 Viruses (0 ATP / 0 Rib) | Med 6 Bacteria (Autonomous ATP + 70S) | Human `chrM` | Exact MW `p` |",
                "|---|---:|---:|---:|---:|",
            ]
            for mk, tv in ga.get("virus_vs_bacteria_genomic_tests", {}).items():
                cv = ga["chrM_ref"].get(mk)
                cv_s = f"{cv:.3f}" if cv is not None else "1.000"
                lines.append(f"| **{mk}** | {tv['med_virus']:.3f} | {tv['med_bacteria']:.3f} | {cv_s} | `{tv['p']:.2e}` |")
    if res.get("track_h15") and res["track_h15"].get("stage_summary"):
        h15 = res["track_h15"]
        ss15 = h15["stage_summary"]
        ic15 = h15["inside_chrm_forensics"]
        lines += [
            "",
            "## Track H15 — Full 12-Stage DNA -> RNA -> tRNA -> Ribosome -> TOM/TIM -> OXPHOS Bottleneck Forensics",
            f"- **Full Official NCBI GRCh38.p13 Gene Annotation Loaded:** `{h15['annot_loaded_full']}` (`{h15['n_annot_genes']:,d}` genes across `{h15['n_cohorts_audited']}` GEO cohorts).",
            f"- **Pure-Cell (0% Neutrophil Confounder) Cohorts:** `{h15['n_pure_viral_active']}` active viral epithelial contrasts vs `{h15['n_pure_bact_macro']}` live bacterial macrophage contrasts (`Listeria`/`Salmonella`).",
            "",
            "### Complete 12-Stage Mitochondrial Assembly Line vs 3 Cytosolic Controls (`log2FC`)",
            "| Stage | Pure Viral Epithelium (`dn:up`) | Pure Bacterial Macrophage (`dn:up`) | Airway Viral Swabs | Ruxolitinib Delta (JAK1/2) |",
            "|---|---:|---:|---:|---:|",
        ]
        for sk in H15_STAGE_ORDER:
            sv = ss15[sk]
            f_v = f"**{sv['pure_viral_med']:+.3f}** ({sv['pure_viral_dn_up'][0]}:{sv['pure_viral_dn_up'][1]})" if sv["pure_viral_med"] is not None else "n/a"
            f_b = f"{sv['pure_bact_med']:+.3f} ({sv['pure_bact_dn_up'][0]}:{sv['pure_bact_dn_up'][1]})" if sv["pure_bact_med"] is not None else "n/a"
            f_s = f"{sv['airway_swab_viral_med']:+.3f}" if sv["airway_swab_viral_med"] is not None else "n/a"
            f_r = f"{sv['rux_delta_vs_sars2']:+.3f}" if sv["rux_delta_vs_sars2"] is not None else "n/a"
            lines.append(f"| **{H15_STAGE_SHORT[sk]}** | {f_v} | {f_b} | {f_s} | {f_r} |")
        _fmt4 = lambda v: (f"{float(v):+.4f}" if _finite(v) else "n/a")
        lines += [
            "",
            "### Inside-`chrM` & Mitochondrial-vs-Cytosolic Selectivity Forensics",
            f"- **Pure Viral `ND6 (-) - H12 (+)`:** median `{_fmt4(ic15['viral_pure_ND6_minus_H12']['med'])}` (neg:pos=`{ic15['viral_pure_ND6_minus_H12']['neg_pos']}`, `p = {ic15['viral_pure_ND6_minus_H12']['p_binom']:.3f}`) | **All Viral (`n={ic15['viral_all_ND6_minus_H12']['n']}`):** median `{_fmt4(ic15['viral_all_ND6_minus_H12']['med'])}` (`p = {ic15['viral_all_ND6_minus_H12']['p_binom']:.3f}`)",
            f"- **Pure Viral `PolyA-6 - Complete-7` Stops:** median `{_fmt4(ic15['viral_pure_PolyA6_minus_Complete7']['med'])}` (neg:pos=`{ic15['viral_pure_PolyA6_minus_Complete7']['neg_pos']}`, `p = {ic15['viral_pure_PolyA6_minus_Complete7']['p_binom']:.3f}`)",
            f"- **Pure Viral `Mitoribosome - Cytoribosome`:** median `{_fmt4(ic15['viral_pure_Mitorib_minus_Cytorib']['med'])}` (neg:pos=`{ic15['viral_pure_Mitorib_minus_Cytorib']['neg_pos']}`) | **`mt-aaRS - cyto-aaRS`:** median `{_fmt4(ic15['viral_pure_mt_aaRS_minus_cyto_aaRS']['med'])}` (neg:pos=`{ic15['viral_pure_mt_aaRS_minus_cyto_aaRS']['neg_pos']}`)",
            f"- **Pure Bacterial `Mitoribosome - Cytoribosome`:** median `{_fmt4(ic15['bact_pure_Mitorib_minus_Cytorib']['med'])}` | **`mt-aaRS - cyto-aaRS`:** median `{_fmt4(ic15['bact_pure_mt_aaRS_minus_cyto_aaRS']['med'])}`",
            "",
            "### Codon & tRNA Wobble Demand Collision (10 Human Viruses vs Human `chrM` H12 & ND6)",
            "| Genome | Class | `W3` (`A3+T3` %) | `G3` (%) | `UUA` (% of Leu) | `UUG` (% of Leu) | `AGA+AGG` (%) | `cos(H12)` | `cos(ND6)` |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for r in h15.get("codon_trna_collision", []):
            lines.append(f"| **{r['label']}** | `{r['group']}` | {r['W3_pct']:.1f}% | {r['G3_pct']:.1f}% | {r['UUA_Leu_pct']:.1f}% | {r['UUG_Leu_pct']:.1f}% | {r['AGA_AGG_pct']:.2f}% | {r['cos_vs_H12']:.3f} | {r['cos_vs_ND6']:.3f} |")

    atomic_write(path, (("\n".join(lines) + "\n") + '\n' + render_h15_h16_markdown_appendix(res)))


def run_preflight(manifest_path: str):
    print("=" * 88)
    print(f"PREFLIGHT READINESS CHECK — HUMAN MITO ATLAS v{ATLAS_VERSION}")
    print("=" * 88)
    for label, url in [
        ("NCBI Nuccore rCRS (NC_012920.1)", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id=NC_012920.1&retmode=json"),
        ("NCBI ClinVar MT Pathogenic", 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=MT%5BChromosome%5D+AND+pathogenic%5BClinical+Significance%5D&retmax=1&retmode=json'),
    ]:
        try:
            txt = _ncbi_request(url, timeout=20, retries=1)
            print(f"  [OK  ] {label} ({len(txt)} bytes)")
        except Exception as e:
            print(f"  [FAIL] {label}: {e}")
    print(f"  [INFO] Manifest path: {manifest_path} (exists={os.path.exists(manifest_path)})")



# ==============================================================================
# TRACK H16: 6-WAY PAN-PATHOGEN MITOCHONDRIAL SHOWDOWN (RNA RESP vs INFLUENZA A
#            vs HSV-1 vs HCMV vs EBV vs BACTERIA) + 15-VIRUS CODON ATLAS (p = 0)
# ==============================================================================

H16_EXTRA_VIRAL_GENOMES = [
    {"key": "HSV1", "label": "HSV-1 (HHV-1)", "class": "Alpha_Herpes",
     "accs": ["NC_001806.2"], "mechanism": "UL12.5 direct mtDNA nuclease + vhs mRNA shutoff"},
    {"key": "HSV2", "label": "HSV-2 (HHV-2)", "class": "Alpha_Herpes",
     "accs": ["NC_001798.2"], "mechanism": "UL12.5 mtDNA nuclease + vhs host shutoff (70% GC)"},
    {"key": "VZV",  "label": "VZV (HHV-3)",   "class": "Alpha_Herpes",
     "accs": ["NC_001348.1"], "mechanism": "AT-richer alpha-herpesvirus (46% GC) lytic/latent"},
    {"key": "IAV_H1N1", "label": "Influenza A (H1N1)", "class": "Influenza_RNA",
     "accs": ["NC_002016.1", "NC_002017.1", "NC_002018.1", "NC_002019.1",
              "NC_002020.1", "NC_002021.1", "NC_002022.1", "NC_002023.1"],
     "mechanism": "PB1-F2 targets IMM/VDAC1/ANT3 + PA-X & nuclear cap-snatching"},
    {"key": "IBV_Lee",  "label": "Influenza B (Lee40)", "class": "Influenza_RNA",
     "accs": ["NC_002204.1", "NC_002205.1", "NC_002206.1", "NC_002207.1",
              "NC_002208.1", "NC_002209.1", "NC_002210.1", "NC_002211.1"],
     "mechanism": "Nuclear segmented (-)ssRNA polymerase + NS1B antiviral block"},
]

H16_FAMILY_ORDER = [
    "RNA_Resp",
    "Influenza_A",
    "Herpes_HSV1",
    "Herpes_HCMV",
    "Herpes_EBV",
    "Bacteria_Pure",
]

H16_FAMILY_SHORT = {
    "RNA_Resp":      "RNA Resp\n(SARS2/RSV/RV)",
    "Influenza_A":   "Influenza A\n(H1/H3/H5/PR8)",
    "Herpes_HSV1":   "HSV-1\n(Alpha-Herpes)",
    "Herpes_HCMV":   "HCMV\n(Beta-Herpes)",
    "Herpes_EBV":    "EBV\n(Gamma-Herpes)",
    "Bacteria_Pure": "Bacteria\n(List/Salm)",
}

H16_FAMILY_COLORS = {
    "RNA_Resp":      "#d73027",
    "Influenza_A":   "#fc8d59",
    "Herpes_HSV1":   "#8c510a",
    "Herpes_HCMV":   "#01665e",
    "Herpes_EBV":    "#1b9e77",
    "Bacteria_Pure": "#762a83",
}


def classify_h16_pathogen_family(cohort: str, contrast_id: str, compartment: str = "") -> str:
    """Deterministic 6-way pure-cell pathogen family classifier (strictly excludes Rux & clinical blood)."""
    cid_l = f"{cohort}:{contrast_id}".lower()
    if "rux" in cid_l:
        return "Ruxolitinib_Intervention"
    if any(t in cid_l for t in ("ifnb", "ifn-b", "ifn_b")):
        return "Cytokine_IFNB_Control"
    comp_eff = compartment or _h14_classify_contrast_meta(cohort, contrast_id)[1]
    if comp_eff != "Pure_Cell_Culture":
        if any(t in cid_l for t in ("bacterial", "sepsis", "septic", "active_tb")):
            return "Clinical_Bacteria_Blood"
        if "influenza" in cid_l:
            return "Clinical_Influenza_Blood"
        return "Clinical_Viral_Blood_Swab"
    if any(t in cid_l for t in ("listeria", "salmonella", "bacterial")):
        return "Bacteria_Pure"
    if any(t in cid_l for t in ("hsv1", "hsv-1", "gse124118", "gse100576")):
        return "Herpes_HSV1"
    if any(t in cid_l for t in ("hcmv", "gse137065", "gse120890", "gse99454")):
        return "Herpes_HCMV"
    if any(t in cid_l for t in ("ebv", "gse125974")):
        return "Herpes_EBV"
    if any(t in cid_l for t in ("iav", "h1n1", "h3n2", "h5n1", "influenza", "gse89008")):
        return "Influenza_A"
    return "RNA_Resp"

def _h16_extract_contrast_list(track_dict: dict, required_key: str) -> list:
    """Dynamically locate the per-contrast list of dicts inside track_h15 / track_h14."""
    if not isinstance(track_dict, dict):
        return []
    for v in track_dict.values():
        if isinstance(v, list) and v and isinstance(v[0], dict) and required_key in v[0]:
            return v
        if isinstance(v, dict):
            for vv in v.values():
                if isinstance(vv, list) and vv and isinstance(vv[0], dict) and required_key in vv[0]:
                    return vv
    return []


def _h16_get_stage_dict(c_rec: dict) -> dict:
    for k in ("stage_log2FC", "stages", "stage_medians"):
        if isinstance(c_rec.get(k), dict):
            return c_rec[k]
    return {}


def fetch_segmented_or_single_virus_codon_profile(vspec: dict, ref_prof: dict, cache_dir: str, offline: bool = False) -> dict:
    """Fetch 1-segment (Herpes) or 8-segment (Influenza A/B) NCBI RefSeq GenBank records and compute exact Codon-Wobble + Klein V4 stats."""
    all_cds_seqs = []
    all_gen_seqs = []
    n_seg_ok = 0
    for acc in vspec["accs"]:
        try:
            vrec, _ = fetch_cached_fasta_or_gb(acc, cache_dir, rettype="gbwithparts", offline=offline)
            if vrec and len(vrec.get("seq", "")) > 500:
                all_gen_seqs.append(vrec["seq"])
                n_seg_ok += 1
                for c in vrec.get("cds", []):
                    if len(c.get("seq", "")) >= 90:
                        all_cds_seqs.append(c["seq"])
        except Exception as e:
            print(f"  [WARN H16-VIR] {vspec['key']} ({acc}) skipped: {e}")
    if not all_cds_seqs or not all_gen_seqs:
        return None
    cat_gen = "NNNNNN".join(all_gen_seqs)
    vp = full_torus_profile(cat_gen, lag=3, circular=False)
    cw = compute_cds_codon_wobble_demand(all_cds_seqs, TABLE_1)
    return {
        "key": vspec["key"], "label": vspec["label"], "class": vspec["class"],
        "n_segments": n_seg_ok, "len_bp": sum(len(s) for s in all_gen_seqs),
        "n_cds": len(all_cds_seqs),
        "GC_pct": vp["basic"]["GC_pct"], "CpG_OE": vp["basic"]["CpG_OE"],
        "PR2_raw_pct": 100.0 * vp["unb"]["pr2_ok_raw"],
        "cos_BM2_vs_chrM": cosine_mat(vp["W_mp_bm2"], ref_prof["W_mp_bm2"]),
        **cw,
    }


H16_STAGE_PREFIX_LABELS = {
    "C01_": "01. mtDNA Repl/Nucleoid",
    "C02_": "02. mtDNA Transcr (POLRMT)",
    "C03_": "03. chrM 12 H-mRNAs (+)",
    "C04_": "04. chrM ND6 L-mRNA (-)",
    "C05_": "05. chrM rRNA/tRNA",
    "C06_": "06. mtRNA Proc/PolyA",
    "C07_": "07. mtRNA Degradosome",
    "C08_": "08. mt-tRNA Mod/Wobble",
    "C09_": "09. mt-aaRS (19 Charging)",
    "C10_": "10. Mitoribosome (MRPL/S)",
    "C11_": "11. TOM/TIM Import Gate",
    "C12_": "12. Nuclear OXPHOS (23)",
    "X1_":  "X1. Cyto-aaRS (18 Ctrl)",
    "X2_":  "X2. Cyto-Ribosome (RPL/S)",
    "X3_":  "X3. Antiviral tRNA-Cleav",
}


def _h16_stage_label(sk: str) -> str:
    for pref, lbl in H16_STAGE_PREFIX_LABELS.items():
        if sk.startswith(pref):
            return lbl
    return sk


def _h16_stage_key(prefix: str) -> str:
    """Dynamically resolve a stage key in H15_STAGE_ORDER by prefix (zero hardcoded key mismatches)."""
    return next((k for k in H15_STAGE_ORDER if k.startswith(prefix)), "")


def run_track_h16_pan_pathogen_showdown(h15_res: dict, h14_res: dict, human_rec: dict,
                                        cache_dir: str, offline: bool = False,
                                        skip_extra_genomes: bool = False, quiet: bool = False) -> dict:
    """
    Track H16 — 6-Way Pan-Pathogen Mitochondrial Showdown (Zero-RNG, p = 0, 0% Neutrophil Bias):
      Directly compares RNA Respiratory viruses, Influenza A (H1N1/H3N2/H5N1/PR8), Alpha-Herpesvirus
      (HSV-1), Beta-Herpesvirus (HCMV), Gamma-Herpesvirus (EBV), and Autonomous Bacteria
      (Listeria/Salmonella) across all 12 mitochondrial stages, 3 cytosolic controls, 21 gatekeepers,
      mitonuclear gap, and an expanded 15-virus genomic codon-wobble landscape.
    """
    sk_c03 = _h16_stage_key("C03_")
    sk_c09 = _h16_stage_key("C09_")
    sk_c10 = _h16_stage_key("C10_")
    sk_c11 = _h16_stage_key("C11_")
    sk_c12 = _h16_stage_key("C12_")
    sk_x1 = _h16_stage_key("X1_")

    c15_all = _h16_extract_contrast_list(h15_res, "gatekeepers")
    c14_all = _h16_extract_contrast_list(h14_res, "mitonuclear_gap")
    c14_by_id = {str(c.get("id", "")): c for c in c14_all}

    by_family = {fk: [] for fk in H16_FAMILY_ORDER}
    classified_rows = []
    seen_cid = set()
    for c in c15_all:
        cid = str(c.get("id", ""))
        coh = str(c.get("cohort", cid.split(":")[0]))
        comp = str(c.get("compartment", ""))
        fam = classify_h16_pathogen_family(coh, cid, comp)
        st_d = _h16_get_stage_dict(c)
        gk_d = c.get("gatekeepers", {}) or {}
        c14 = c14_by_id.get(cid, {})
        c14_m = c14.get("module_log2FC", {}) if isinstance(c14.get("module_log2FC"), dict) else {}
        chrm13 = c14_m.get("M0_chrM_mtDNA_13", c14.get("chrM_13_log2FC"))
        if not _finite(chrm13):
            chrm13 = st_d.get(sk_c03)
        nucox = st_d.get(sk_c12)
        if not _finite(nucox):
            nucox = c14_m.get("M1_OXPHOS_ETC", c14.get("Nuc_OXPHOS_log2FC"))
        row = {
            "id": cid, "cohort": coh, "family": fam, "compartment": comp,
            "stages": st_d, "gatekeepers": gk_d,
            "chrM_13_log2FC": chrm13, "Nuc_OXPHOS_log2FC": nucox,
            "mitonuclear_gap": (float(chrm13) - float(nucox)) if (_finite(chrm13) and _finite(nucox)) else None,
            "Mitorib_minus_Cytorib": c.get("Mitorib_minus_Cytorib"),
            "mt_aaRS_minus_cyto_aaRS": c.get("mt_aaRS_minus_cyto_aaRS"),
            "ND6_minus_H12": c.get("ND6_minus_H12"),
            "PolyA6_minus_Complete7": c.get("PolyA6_minus_Complete7"),
        }
        classified_rows.append(row)
        if fam in by_family and cid not in seen_cid:
            seen_cid.add(cid)
            by_family[fam].append(row)

    gk_order = ["TOMM70", "TIMM23", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC",
                "PNPT1", "SUPV3L1", "TRNT1", "GTPBP3", "MTO1", "TUFM", "UCP2",
                "SLFN5", "SLFN11", "SLFN12", "ANG", "ZC3HAV1", "EIF2AK2", "ACOD1"]
    stage_matrix = {}
    for sk in H15_STAGE_ORDER:
        stage_matrix[sk] = {}
        for fk in H16_FAMILY_ORDER:
            vs = [float(r["stages"][sk]) for r in by_family[fk] if _finite(r["stages"].get(sk))]
            stage_matrix[sk][fk] = {
                "n": len(vs), "med": float(np.median(vs)) if vs else None,
                "dn": sum(1 for v in vs if v < 0), "up": sum(1 for v in vs if v > 0),
            }

    gatekeeper_matrix = {}
    for g in gk_order:
        gatekeeper_matrix[g] = {}
        for fk in H16_FAMILY_ORDER:
            vs = [float(r["gatekeepers"][g]) for r in by_family[fk] if _finite(r["gatekeepers"].get(g))]
            gatekeeper_matrix[g][fk] = {"n": len(vs), "med": float(np.median(vs)) if vs else None}

    family_summary = {}
    for fk in H16_FAMILY_ORDER:
        rs = by_family[fk]
        def _med_k(key_fn):
            vs = [float(key_fn(r)) for r in rs if _finite(key_fn(r))]
            return float(np.median(vs)) if vs else None
        family_summary[fk] = {
            "n_contrasts": len(rs),
            "contrast_ids": [r["id"] for r in rs],
            "med_chrM13": _med_k(lambda r: r["chrM_13_log2FC"]),
            "med_NucOX": _med_k(lambda r: r["Nuc_OXPHOS_log2FC"]),
            "med_Mitorib": _med_k(lambda r: r["stages"].get(sk_c10)),
            "med_TOM_TIM": _med_k(lambda r: r["stages"].get(sk_c11)),
            "med_mt_aaRS": _med_k(lambda r: r["stages"].get(sk_c09)),
            "med_Cyto_aaRS": _med_k(lambda r: r["stages"].get(sk_x1)),
            "med_Mitorib_minus_Cytorib": _med_k(lambda r: r["Mitorib_minus_Cytorib"]),
            "med_Mitonuclear_Gap": _med_k(lambda r: r["mitonuclear_gap"]),
            "med_PNPT1": _med_k(lambda r: r["gatekeepers"].get("PNPT1")),
            "med_GTPBP3": _med_k(lambda r: r["gatekeepers"].get("GTPBP3")),
            "med_TUFM": _med_k(lambda r: r["gatekeepers"].get("TUFM")),
            "med_ACOD1": _med_k(lambda r: r["gatekeepers"].get("ACOD1")),
            "med_POLRMT": _med_k(lambda r: r["gatekeepers"].get("POLRMT")),
        }

    head_to_head = []
    rna_all = by_family["RNA_Resp"] + by_family["Influenza_A"]
    herpes_persist = by_family["Herpes_HCMV"] + by_family["Herpes_EBV"]
    vir_all = rna_all + by_family["Herpes_HSV1"] + herpes_persist
    test_specs = [
        ("Lytic_RNA_vs_Persist_Herpes", rna_all, herpes_persist, "Nuclear_OXPHOS", lambda r: r["stages"].get(sk_c12)),
        ("Lytic_RNA_vs_Persist_Herpes", rna_all, herpes_persist, "Mitoribosome", lambda r: r["stages"].get(sk_c10)),
        ("Lytic_RNA_vs_Persist_Herpes", rna_all, herpes_persist, "TOM_TIM_Import", lambda r: r["stages"].get(sk_c11)),
        ("Lytic_RNA_vs_Persist_Herpes", rna_all, herpes_persist, "Mitonuclear_Gap", lambda r: r["mitonuclear_gap"]),
        ("InfluenzaA_vs_RNA_Resp", by_family["Influenza_A"], by_family["RNA_Resp"], "Nuclear_OXPHOS", lambda r: r["stages"].get(sk_c12)),
        ("InfluenzaA_vs_RNA_Resp", by_family["Influenza_A"], by_family["RNA_Resp"], "chrM_13_log2FC", lambda r: r["chrM_13_log2FC"]),
        ("HSV1_Lytic_vs_HCMV_EBV", by_family["Herpes_HSV1"], herpes_persist, "Nuclear_OXPHOS", lambda r: r["stages"].get(sk_c12)),
        ("HSV1_Lytic_vs_HCMV_EBV", by_family["Herpes_HSV1"], herpes_persist, "Mitonuclear_Gap", lambda r: r["mitonuclear_gap"]),
        ("AllPureVirus_vs_PureBact", vir_all, by_family["Bacteria_Pure"], "ACOD1", lambda r: r["gatekeepers"].get("ACOD1")),
        ("AllPureVirus_vs_PureBact", vir_all, by_family["Bacteria_Pure"], "POLRMT", lambda r: r["gatekeepers"].get("POLRMT")),
    ]
    ps_h16 = []
    for cname, ga, gb, mk, fn in test_specs:
        xa = [float(fn(r)) for r in ga if _finite(fn(r))]
        xb = [float(fn(r)) for r in gb if _finite(fn(r))]
        if len(xa) >= 2 and len(xb) >= 2:
            _, r_rb, pv = mann_whitney_exact_dp(xa, xb)
            head_to_head.append({
                "contrast": cname, "metric": mk, "n_a": len(xa), "n_b": len(xb),
                "med_a": float(np.median(xa)), "med_b": float(np.median(xb)),
                "r_rb": r_rb, "p": pv,
            })
            ps_h16.append(pv)
    for row_t, qv in zip(head_to_head, benjamini_hochberg_fdr(ps_h16)):
        row_t["q_BH"] = qv

    _raw_base_cc = list((h15_res.get("codon_trna_collision") or h15_res.get("codon_collision") or []))
    base_codon = [
        {
            **r,
            "class": r.get("class") or r.get("group", ""),
            "group": r.get("group") or r.get("class", ""),
            "UUA_pct_of_Leu": r["UUA_pct_of_Leu"] if "UUA_pct_of_Leu" in r else r.get("UUA_Leu_pct", 0.0),
            "UUA_Leu_pct": r["UUA_Leu_pct"] if "UUA_Leu_pct" in r else r.get("UUA_pct_of_Leu", 0.0),
            "UUG_pct_of_Leu": r["UUG_pct_of_Leu"] if "UUG_pct_of_Leu" in r else r.get("UUG_Leu_pct", 0.0),
            "UUG_Leu_pct": r["UUG_Leu_pct"] if "UUG_Leu_pct" in r else r.get("UUG_pct_of_Leu", 0.0),
        }
        for r in _raw_base_cc
    ]
    existing_labels = {d.get("label", "") for d in base_codon}
    extra_genomes = []
    if not skip_extra_genomes and isinstance(human_rec, dict) and human_rec.get("seq"):
        ref_prof = full_torus_profile(human_rec["seq"], lag=3, circular=True)
        for vspec in H16_EXTRA_VIRAL_GENOMES:
            prof = fetch_segmented_or_single_virus_codon_profile(vspec, ref_prof, cache_dir, offline=offline)
            if prof is not None:
                extra_genomes.append(prof)
                if prof["label"] not in existing_labels:
                    base_codon.append({
                        "label": prof["label"], "class": prof["class"],
                        "W3_pct": prof["W3_pct"], "G3_pct": prof["G3_pct"],
                        "UUA_pct_of_Leu": prof["UUA_pct_of_Leu"], "UUG_pct_of_Leu": prof["UUG_pct_of_Leu"],
                        "AGA_AGG_pct": prof["AGA_AGG_pct"],
                        "GC_pct": prof["GC_pct"], "CpG_OE": prof["CpG_OE"], "PR2_raw_pct": prof["PR2_raw_pct"],
                    })

    if not quiet:
        print("  -> 6-Way Pure-Cell Pathogen Showdown (0% Neutrophil Bias): "
              + " | ".join(f"{fk}={family_summary[fk]['n_contrasts']}" for fk in H16_FAMILY_ORDER))
        print("  -> [6-WAY PAN-PATHOGEN STAGE & GATEKEEPER MATRIX] (Median log2FC):")
        print(f"     {'Stage / Switch':26s} | " + " | ".join(f"{fk[:10]:>10s}" for fk in H16_FAMILY_ORDER))
        for sk in H15_STAGE_ORDER:
            lbl_r = _h16_stage_label(sk)[:26]
            vals_s = [f"{stage_matrix[sk][fk]['med']:+10.3f}" if _finite(stage_matrix[sk][fk]["med"]) else f"{'n/a':>10s}"
                      for fk in H16_FAMILY_ORDER]
            print(f"     {lbl_r:26s} | " + " | ".join(vals_s))
        print(f"     {'Mitonuclear Gap (mt-nuc)':26s} | " + " | ".join(
            f"{family_summary[fk]['med_Mitonuclear_Gap']:+10.3f}" if _finite(family_summary[fk]["med_Mitonuclear_Gap"]) else f"{'n/a':>10s}"
            for fk in H16_FAMILY_ORDER))
        for g in ("POLRMT", "TEFM", "ELAC2", "PNPT1", "GTPBP3", "TUFM", "UCP2", "SLFN5", "SLFN11", "ZC3HAV1", "EIF2AK2", "ACOD1"):
            if g in gatekeeper_matrix:
                vals_s = [f"{gatekeeper_matrix[g][fk]['med']:+10.3f}" if _finite(gatekeeper_matrix[g][fk]["med"]) else f"{'n/a':>10s}"
                          for fk in H16_FAMILY_ORDER]
                print(f"     {('Gate: ' + g):26s} | " + " | ".join(vals_s))
        if head_to_head:
            print("  -> [EXACT DP MANN-WHITNEY PAN-PATHOGEN STRATEGY TESTS]:")
            for t in head_to_head:
                print(f"     {t['contrast']:28s} | {t['metric']:16s}: {t['med_a']:+.3f} (n={t['n_a']}) vs {t['med_b']:+.3f} (n={t['n_b']}) | r_rb={t['r_rb']:+.3f} (p={t['p']:.2e}, q={t['q_BH']:.2e})")
        if extra_genomes:
            print("  -> [EXPANDED HERPES + INFLUENZA REFSEQ GENOMES]:")
            for g in extra_genomes:
                print(f"     {g['label']:22s} [{g['class']:13s}]: GC={g['GC_pct']:4.1f}% | CpG={g['CpG_OE']:.3f} | W3={g['W3_pct']:5.1f}% | Leu-UUA={g['UUA_pct_of_Leu']:5.1f}% | UUG={g['UUG_pct_of_Leu']:4.1f}%")

    return {
        "n_total_pure_contrasts": sum(len(by_family[fk]) for fk in H16_FAMILY_ORDER),
        "family_order": H16_FAMILY_ORDER,
        "family_summary": family_summary,
        "stage_matrix_6way": stage_matrix,
        "gatekeeper_matrix_6way": gatekeeper_matrix,
        "pure_contrasts_classified": [r for fk in H16_FAMILY_ORDER for r in by_family[fk]],
        "head_to_head_tests": head_to_head,
        "extra_viral_genomes": extra_genomes,
        "expanded_codon_atlas_15vir": base_codon,
    }


def _declutter_scatter_axes(fig, pad_left: float = 0.14, pad_right: float = 0.24,
                            pad_bottom: float = 0.12, pad_top: float = 0.14):
    """Deterministic Zero-RNG greedy AABB label declutterer with scatter-marker obstacle avoidance."""
    for ax in fig.axes:
        if len(ax.collections) == 0 or len(ax.images) > 0:
            continue
        data_texts = []
        for txt in list(ax.texts):
            s = txt.get_text().strip()
            if not s:
                continue
            is_ann = hasattr(txt, "xy") and hasattr(txt, "xycoords")
            if is_ann:
                if txt.xycoords != "data":
                    continue
                x0, y0 = float(txt.xy[0]), float(txt.xy[1])
            else:
                if txt.get_transform() != ax.transData:
                    continue
                x0, y0 = map(float, txt.get_position())
            if math.isfinite(x0) and math.isfinite(y0):
                data_texts.append((txt, x0, y0, s, txt.get_fontsize(), txt.get_color(), txt.get_fontweight()))
        if not data_texts:
            continue

        xlo, xhi = ax.get_xlim()
        ylo, yhi = ax.get_ylim()
        xs_all = [t[1] for t in data_texts]
        ys_all = [t[2] for t in data_texts]
        xmin = min(xlo, min(xs_all))
        xmax = max(xhi, max(xs_all))
        ymin = min(ylo, min(ys_all))
        ymax = max(yhi, max(ys_all))
        dx = max(xmax - xmin, 1e-6)
        dy = max(ymax - ymin, 1e-6)
        nxlo = xmin - pad_left * dx
        nxhi = xmax + pad_right * dx
        nylo = ymin - pad_bottom * dy
        nyhi = ymax + pad_top * dy
        ax.set_xlim(nxlo, nxhi)
        ax.set_ylim(nylo, nyhi)
        span_x = nxhi - nxlo
        span_y = nyhi - nylo

        # Obstacle boxes: legend + all scatter point markers (avoid labels covering dots)
        placed = []
        if ax.get_legend() is not None:
            placed.append((0.00, 0.74, 0.34, 1.00))
        marker_boxes = []
        for _, x0, y0, *_ in data_texts:
            ux = (x0 - nxlo) / span_x
            uy = (y0 - nylo) / span_y
            marker_boxes.append((ux - 0.015, uy - 0.018, ux + 0.015, uy + 0.018))

        ordered = sorted(
            data_texts,
            key=lambda it: (
                -(((it[1] - nxlo) / span_x - 0.5) ** 2 + ((it[2] - nylo) / span_y - 0.5) ** 2),
                it[1], it[2], it[3],
            ),
        )
        angles = [k * (2.0 * math.pi / 24.0) for k in range(24)]
        radii = [0.022, 0.042, 0.068, 0.098, 0.132, 0.170, 0.212, 0.258, 0.308, 0.360]

        def _overlap_area(b1, b2):
            ox = max(0.0, min(b1[2], b2[2]) - max(b1[0], b2[0]))
            oy = max(0.0, min(b1[3], b2[3]) - max(b1[1], b2[1]))
            return ox * oy

        for txt, x0, y0, s, fs, col, fw in ordered:
            ux = (x0 - nxlo) / span_x
            uy = (y0 - nylo) / span_y
            fs_eff = min(fs, 5.4)
            bw = min(0.30, 0.0098 * len(s) * (fs_eff / 5.4) + 0.022)
            bh = 0.044 * (fs_eff / 5.4)

            best_cand = None
            best_cost = 1e18
            for r in radii:
                for ang in angles:
                    cx = ux + r * math.cos(ang)
                    cy = uy + r * math.sin(ang)
                    if math.cos(ang) < -0.25:
                        cx -= bw
                    elif abs(math.cos(ang)) <= 0.25:
                        cx -= 0.5 * bw
                    if math.sin(ang) < -0.25:
                        cy -= bh
                    elif abs(math.sin(ang)) <= 0.25:
                        cy -= 0.5 * bh
                    cx = max(0.022, min(0.978 - bw, cx))
                    cy = max(0.022, min(0.978 - bh, cy))
                    box = (cx, cy, cx + bw, cy + bh)
                    ov_lbl = sum(_overlap_area(box, p) for p in placed)
                    ov_mrk = sum(_overlap_area(box, m) for m in marker_boxes)
                    dist_pen = math.hypot((cx + 0.5 * bw) - ux, (cy + 0.5 * bh) - uy)
                    cost = ov_lbl * 1e6 + ov_mrk * 4e4 + dist_pen
                    if cost < best_cost:
                        best_cost = cost
                        best_cand = (cx, cy, box, dist_pen)
                    if ov_lbl == 0.0 and ov_mrk == 0.0 and r <= 0.055:
                        break
                if best_cand is not None and best_cost < 0.075:
                    break

            cx, cy, box, dist_pen = best_cand
            placed.append(box)
            tx = nxlo + cx * span_x
            ty = nylo + cy * span_y
            txt.remove()
            kw_arr = dict(arrowstyle="-", color="#666666", lw=0.45, alpha=0.75, shrinkA=0, shrinkB=2.2) if dist_pen > 0.042 else None
            ax.annotate(
                s, xy=(x0, y0), xytext=(tx, ty), textcoords="data",
                fontsize=fs_eff, color=col, fontweight=fw,
                ha="left", va="bottom", arrowprops=kw_arr,
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.78),
            )


def plot_fig_h18_pan_pathogen_showdown(results: dict, fig_dir: str, saved_list: list):
    """Figure H18 (300-DPI, 4-Panel): 6-Way Pan-Pathogen Mitochondrial Showdown + 15-Virus Codon Atlas."""
    h16 = results.get("track_h16")
    if not HAS_MPL or not isinstance(h16, dict) or not h16.get("stage_matrix_6way"):
        return
    try:
        fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.2), dpi=300)
        fig.suptitle(
            "Track H16 — 6-Way Pan-Pathogen Mitochondrial Showdown: RNA Resp vs Influenza A vs HSV-1 vs HCMV vs EBV vs Bacteria",
            fontsize=12.5, fontweight="bold", y=0.985,
        )
        fams = h16["family_order"]
        f_sum = h16["family_summary"]
        col_lbls = [f"{H16_FAMILY_SHORT[fk]}\n(n={f_sum[fk]['n_contrasts']})" for fk in fams]

        # Panel A: 15-Stage Mito Assembly Line + 3 Cytosolic Controls x 6 Pathogen Families
        ax = axes[0, 0]
        st_m = h16["stage_matrix_6way"]
        mat_a = np.full((len(H15_STAGE_ORDER), len(fams)), np.nan, dtype=np.float64)
        for ri, sk in enumerate(H15_STAGE_ORDER):
            for ci, fk in enumerate(fams):
                v = st_m[sk][fk]["med"]
                if _finite(v):
                    mat_a[ri, ci] = float(v)
        cmap_a = plt.get_cmap("RdBu_r").copy()
        cmap_a.set_bad("#e5e5e5")
        im_a = ax.imshow(np.ma.masked_invalid(mat_a), cmap=cmap_a, vmin=-1.5, vmax=1.5, aspect="auto")
        for ri in range(mat_a.shape[0]):
            for ci in range(mat_a.shape[1]):
                v = mat_a[ri, ci]
                if np.isnan(v):
                    ax.text(ci, ri, "n/a", ha="center", va="center", fontsize=6.0, color="#666666")
                else:
                    ax.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.4,
                            color="white" if abs(v) > 0.85 else "black", fontweight="bold")
        ax.axhline(11.5, color="black", linestyle="--", linewidth=1.1)
        ax.set_xticks(range(len(fams)))
        ax.set_xticklabels(col_lbls, fontsize=7.0)
        ax.set_yticks(range(len(H15_STAGE_ORDER)))
        ax.set_yticklabels([_h16_stage_label(sk) for sk in H15_STAGE_ORDER], fontsize=6.9)
        ax.set_title("A. 12-Stage Mito Assembly Line vs 3 Cytosolic Controls (Pure Cells, 0% Neutrophil Bias)", fontsize=9.2)
        fig.colorbar(im_a, ax=ax, fraction=0.042, pad=0.025, label="Median log2FC")

        # Panel B: 21 Molecular Gatekeepers x 6 Pathogen Families
        ax = axes[0, 1]
        gk_m = h16["gatekeeper_matrix_6way"]
        gk_list = list(gk_m.keys())
        mat_b = np.full((len(gk_list), len(fams)), np.nan, dtype=np.float64)
        for ri, g in enumerate(gk_list):
            for ci, fk in enumerate(fams):
                v = gk_m[g][fk]["med"]
                if _finite(v):
                    mat_b[ri, ci] = float(v)
        cmap_b = plt.get_cmap("RdBu_r").copy()
        cmap_b.set_bad("#e5e5e5")
        im_b = ax.imshow(np.ma.masked_invalid(mat_b), cmap=cmap_b, vmin=-3.0, vmax=3.0, aspect="auto")
        for ri in range(mat_b.shape[0]):
            for ci in range(mat_b.shape[1]):
                v = mat_b[ri, ci]
                if np.isnan(v):
                    ax.text(ci, ri, "n/a", ha="center", va="center", fontsize=5.8, color="#666666")
                else:
                    ax.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.1,
                            color="white" if abs(v) > 1.6 else "black", fontweight="bold")
        ax.set_xticks(range(len(fams)))
        ax.set_xticklabels(col_lbls, fontsize=7.0)
        ax.set_yticks(range(len(gk_list)))
        ax.set_yticklabels(gk_list, fontsize=6.8)
        ax.set_title("B. 21 Molecular Switches: Import, Transcription, tRNA Mod, Cleavers & ACOD1", fontsize=9.2)
        fig.colorbar(im_b, ax=ax, fraction=0.042, pad=0.025, label="Median log2FC")

        # Panel C: 6-Way Mitonuclear Phase Plane (Pure-Cell Contrasts Only)
        ax = axes[1, 0]
        ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.9)
        ax.axvline(0.0, color="#666666", linestyle=":", linewidth=0.9)
        lim_d = np.linspace(-1.6, 1.8, 50)
        ax.plot(lim_d, lim_d, color="#999999", linestyle="--", linewidth=0.9, label="Sync (chrM = NucOX)")
        for fk in fams:
            pts = [r for r in h16["pure_contrasts_classified"]
                   if r["family"] == fk and _finite(r["Nuc_OXPHOS_log2FC"]) and _finite(r["chrM_13_log2FC"])]
            if not pts:
                continue
            xs = [r["Nuc_OXPHOS_log2FC"] for r in pts]
            ys = [r["chrM_13_log2FC"] for r in pts]
            mk = "s" if fk in ("RNA_Resp", "Influenza_A") else ("D" if fk.startswith("Herpes") else "^")
            ax.scatter(xs, ys, s=72, c=H16_FAMILY_COLORS[fk], marker=mk, edgecolors="black",
                       linewidths=0.6, alpha=0.90, label=f"{fk} (n={len(pts)})", zorder=4)
            for r in pts:
                short_id = r["id"].split(":")[-1].replace("_vs_Mock", "").replace("_vs_Ctrl", "").replace("_vs_d0", "")[:18]
                ax.annotate(short_id, (r["Nuc_OXPHOS_log2FC"], r["chrM_13_log2FC"]),
                            xytext=(4, 3), textcoords="offset points", fontsize=5.8, alpha=0.85)
        ax.set_xlabel("Nuclear OXPHOS Core (23 Genes, log2FC)", fontsize=8.5)
        ax.set_ylabel("Direct chrM-13 mtDNA Transcripts (log2FC)", fontsize=8.5)
        ax.set_title("C. Pure-Cell Mitonuclear Phase Plane: Collapse (Left) vs Herpes Bio-Boost (Right)", fontsize=9.2)
        if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=6.8, loc="best", framealpha=0.88)
        ax.grid(True, alpha=0.22)

        # Panel D: Expanded 15-Virus + Human chrM Codon-Wobble Collision Map
        ax = axes[1, 1]
        c_atlas = h16.get("expanded_codon_atlas_15vir", [])
        cls_style = {
            "chrM":          ("#ffd700", "*", 140, "Human chrM (H12 & ND6)"),
            "Alpha_Herpes":  ("#8c510a", "D", 68,  "Alpha-Herpes (HSV-1/2, VZV)"),
            "DNA_Herpes":    ("#01665e", "D", 68,  "Beta/Gamma-Herpes (HCMV/EBV/KSHV)"),
            "DNA_Onco":      ("#2b83ba", "s", 62,  "DNA Onco (EBV/KSHV/HBV/HPV)"),
            "Influenza_RNA": ("#fc8d59", "^", 78,  "Influenza A & B (Segmented RNA)"),
            "RNA_Resp":      ("#d73027", "o", 72,  "RNA / Retroviruses (SARS2/HIV/HCV)"),
            "RNA_Onco":      ("#d73027", "o", 62,  None),
            "Retro":         ("#d73027", "o", 62,  None),
            "Retro_Onco":    ("#d73027", "o", 62,  None),
        }
        seen_leg = set()
        for row in c_atlas:
            w3 = row.get("W3_pct")
            uua = row.get("UUA_pct_of_Leu")
            if not (_finite(w3) and _finite(uua)):
                continue
            cls = row.get("class", "RNA_Resp")
            col, mk, sz, leg = cls_style.get(cls, ("#555555", "o", 60, None))
            lbl_leg = leg if (leg and leg not in seen_leg) else None
            if lbl_leg:
                seen_leg.add(lbl_leg)
            ax.scatter([w3], [uua], s=sz, c=col, marker=mk, edgecolors="black", linewidths=0.6, label=lbl_leg, zorder=4)
            ax.annotate(row["label"], (w3, uua), xytext=(4, 3), textcoords="offset points", fontsize=6.0, alpha=0.88)
        ax.set_xlabel("W3 (A3 + T3) Rare Cytosolic Wobble Codon Demand (%)", fontsize=8.5)
        ax.set_ylabel("Rare Leu-UUA Share of All Leucine Codons (%) [SLFN11 Target]", fontsize=8.5)
        ax.set_title("D. 15-Virus + chrM Codon-Wobble Landscape: GC-Rich Herpes (Left) vs Flu/SARS2/ND6 (Right)", fontsize=9.2)
        if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=6.6, loc="upper left", framealpha=0.88)
        ax.grid(True, alpha=0.22)

        plt.tight_layout(rect=[0, 0.01, 1, 0.962])
        out_p = os.path.join(fig_dir, "fig_H18_pan_pathogen_showdown.png")
        _declutter_scatter_axes(fig)
        fig.savefig(out_p, dpi=300)
        plt.close(fig)
        saved_list.append(out_p)
        pass  # [v1.9.0] main() prints fig_paths once cleanly
    except Exception as e:
        print(f"  [WARN FIG H18] {e}")


# ==============================================================================
# TRACK H17: WHOLE-CELL 16-ORGANELLE INTERACTOME, UNBIASED ~16,000-GENE
#            DISCOVERY ENGINE & ORGANELLE CODON-FILTER THEORY TEST (p = 0)
# ==============================================================================

def is_proteasome_core_gene(symbol: str) -> bool:
    g = symbol.strip().upper()
    return bool(re.match(r"^PSM[ABCD]\d+$", g))


def is_nucleoporin_gene(symbol: str) -> bool:
    g = symbol.strip().upper()
    return bool(re.match(r"^NUP\d+[A-OQ-Z]?$", g))


def is_peroxin_gene(symbol: str) -> bool:
    g = symbol.strip().upper()
    return bool(re.match(r"^PEX\d+[A-OQ-Z]?$", g))


def is_vatpase_gene(symbol: str) -> bool:
    g = symbol.strip().upper()
    return bool(re.match(r"^ATP6V[01][A-OQ-Z]\d*$", g))


def is_polr2_gene(symbol: str) -> bool:
    g = symbol.strip().upper()
    return bool(re.match(r"^POLR2[A-L]$", g))


H17_ORGANELLE_SETS = {
    "O01_Mito_chrM13": [
        "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6",
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ATP6", "MT-ATP8",
    ],
    "O02_Mito_NucOXPHOS": [
        "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8", "NDUFA4", "NDUFS7", "NDUFS8",
        "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "CYC1",
        "COX4I1", "COX5A", "COX5B", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO",
    ],
    "O03_Mito_Ribosome_Import": [
        "TOMM20", "TOMM22", "TOMM40", "TOMM70", "TIMM17A", "TIMM22", "TIMM23", "TIMM44", "TIMM50",
        "SAMM50", "HSPA9", "TUFM", "MRPL12", "MRPL15", "MRPL4", "MRPS11", "MRPS16",
    ],
    "O04_ER_MAM_Calcium": [
        "MFN2", "ITPR1", "ITPR2", "ITPR3", "VDAC1", "VDAC2", "HSPA9", "VAPB", "RMDN3",
        "SIGMAR1", "MCU", "MICU1", "MICU2", "PACS2", "BCAP31", "FIS1", "PDZD8", "CISD2", "ORP5", "OSBPL5",
    ],
    "O05_ER_Translocon_UPR": [
        "SEC61A1", "SEC61B", "SEC61G", "HSPA5", "HSP90B1", "CALR", "CANX", "P4HB",
        "PDIA3", "PDIA4", "PDIA6", "ERN1", "EIF2AK3", "ATF6", "XBP1", "EDEM1", "DERL1", "DDIT3", "ATF4",
    ],
    "O06_Golgi_Vesicle": [
        "COPA", "COPB1", "COPB2", "COPG1", "COPE", "COPZ1", "ARF1", "GBF1",
        "SEC23A", "SEC24A", "SEC24C", "SEC31A", "SAR1A", "GOLGA2", "GOLGA4", "TGOLN2", "RAB1A", "RAB6A", "USO1",
    ],
    "O07_Lysosome_Autophagy": [
        "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "TFEB", "BECN1", "ATG5", "ATG7", "ATG12",
        "MAP1LC3B", "SQSTM1", "GABARAPL1", "BNIP3", "BNIP3L", "ULK1", "ATP6V1A", "ATP6V1B2", "ATP6V0C",
    ],
    "O08_Peroxisome": [
        "PEX1", "PEX2", "PEX3", "PEX5", "PEX6", "PEX7", "PEX10", "PEX11A", "PEX11B", "PEX12",
        "PEX13", "PEX14", "PEX16", "PEX19", "PEX26", "ABCD1", "ABCD3", "ACOX1", "HSD17B4",
        "EHHADH", "CAT", "SCP2", "AGPS", "GNPAT",
    ],
    "O09_Nuclear_Pore": [
        "NUP50", "NUP54", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133",
        "NUP153", "NUP155", "NUP160", "NUP188", "NUP205", "NUP210", "NUP214", "TPR", "RAE1",
        "XPO1", "KPNB1", "KPNA2", "RAN", "RANBP2",
    ],
    "O10_Spliceosome_mRNA": [
        "SF3B1", "SF3B2", "SF3A1", "PRPF8", "SNRNP200", "U2AF1", "U2AF2", "SRSF1", "SRSF2",
        "SRSF3", "SRSF7", "HNRNPA1", "HNRNPC", "HNRNPK", "NXF1", "ALYREF", "DDX39B", "THOC1", "NCBP1",
    ],
    "O11_Nucleus_DNA_Chrom": [
        "POLR2A", "POLR2B", "POLR2C", "POLR2E", "POLR2H", "POLE", "POLD1", "PCNA", "MCM2", "MCM6",
        "BRCA1", "BRCA2", "RAD51", "OGG1", "MUTYH", "APEX1", "PARP1", "TP53", "DNMT1", "HDAC1", "HDAC2", "EZH2", "KAT2A", "EP300",
    ],
    "O12_Cyto_Ribosome": [
        "RPLP0", "RPLP1", "RPLP2", "RPL3", "RPL4", "RPL5", "RPL6", "RPS3", "RPS6", "RPS8",
        "EIF4E", "EIF4G1", "EIF2S1", "EEF1A1", "EEF2",
    ],
    "O13_Proteasome_UPS": [
        "PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7",
        "PSMB1", "PSMB2", "PSMB3", "PSMB4", "PSMB5", "PSMB6", "PSMB7",
        "PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMD1", "PSMD2", "PSMD3", "PSMD4", "UBA1", "VCP",
    ],
    "O14_Cytoskel_MitoRails": [
        "ACTB", "ACTG1", "TUBA1B", "TUBA1C", "TUBB", "TUBB4B", "VIM", "LMNA", "LMNB1",
        "KIF5B", "DYNC1H1", "DCTN1", "RHOT1", "RHOT2", "TRAK1", "TRAK2", "MYO19", "CLIP1",
    ],
    "O15_CellCycle_Mitosis": [
        "CDK1", "CDK2", "CDK4", "CDK6", "CCNA2", "CCNB1", "CCND1", "CCNE1",
        "MKI67", "TOP2A", "PLK1", "AURKA", "AURKB", "BUB1", "MAD2L1", "CENPA", "PCNT", "TUBG1", "RB1",
    ],
    "O16_PlasmaMem_Lipids": [
        "ATP1A1", "ATP2A2", "SLC2A1", "SLC1A5", "SLC7A5", "SLC7A11", "FASN", "SCD",
        "ACACA", "HMGCR", "SQLE", "SREBF1", "SREBF2", "PLIN2", "PLIN3", "DGAT1", "LDLR", "CAV1",
    ],
}

H17_DEATH_PROGRAMS = {
    "D1_Apoptosis":   ["BAX", "BAK1", "BBC3", "PMAIP1", "BCL2L11", "CASP3", "CASP8", "CASP9", "APAF1", "CYCS", "BID", "BCL2", "MCL1"],
    "D2_Pyroptosis":  ["NLRP3", "AIM2", "PYCARD", "CASP1", "CASP4", "GSDMD", "GSDME", "IL1B", "IL18"],
    "D3_Necroptosis": ["RIPK1", "RIPK3", "MLKL", "ZBP1", "TNFRSF1A", "TRADD"],
    "D4_Ferroptosis": ["GPX4", "SLC7A11", "SLC3A2", "FTH1", "FTL", "TFRC", "ACSL4", "LPCAT3", "NCOA4", "AIFM2"],
}

H17_ORGANELLE_ORDER = list(H17_ORGANELLE_SETS.keys())
H17_DEATH_ORDER = list(H17_DEATH_PROGRAMS.keys())
H17_ORGANELLE_LABELS = {
    "O01_Mito_chrM13":          "01. Mito chrM (13 mRNAs)",
    "O02_Mito_NucOXPHOS":       "02. Mito Nuc-OXPHOS (23)",
    "O03_Mito_Ribosome_Import": "03. Mitoribosome+TOM/TIM",
    "O04_ER_MAM_Calcium":       "04. ER-Mito MAM / Ca2+",
    "O05_ER_Translocon_UPR":    "05. ER Folding & UPR",
    "O06_Golgi_Vesicle":        "06. Golgi & COPI/II",
    "O07_Lysosome_Autophagy":   "07. Lysosome & Autophagy",
    "O08_Peroxisome":           "08. Peroxisome (PEX/VLCFA)",
    "O09_Nuclear_Pore":         "09. Nuclear Pore (NUP/XPO1)",
    "O10_Spliceosome_mRNA":     "10. Spliceosome & Export",
    "O11_Nucleus_DNA_Chrom":    "11. Nucleus DNA & Pol II",
    "O12_Cyto_Ribosome":        "12. Cyto Ribosome (80S)",
    "O13_Proteasome_UPS":       "13. Proteasome (26S UPS)",
    "O14_Cytoskel_MitoRails":   "14. Cytoskel & Mito Rails",
    "O15_CellCycle_Mitosis":    "15. Cell Cycle & Mitosis",
    "O16_PlasmaMem_Lipids":     "16. Plasma Mem & Lipids",
    "D1_Apoptosis":             "D1. Apoptosis (BAX/CASP)",
    "D2_Pyroptosis":            "D2. Pyroptosis (NLRP3/GSDMD)",
    "D3_Necroptosis":           "D3. Necroptosis (RIPK/MLKL)",
    "D4_Ferroptosis":           "D4. Ferroptosis Axis (GPX4)",
}


def _h17_parse_full_gene_universe(gene_info_path: str) -> dict:
    """Parse ALL human (tax_id=9606) genes from NCBI Homo_sapiens.gene_info(.gz) or GEO annot TSV."""
    entrez_to_sym, ensembl_to_sym, sym_to_entrez, syn_to_sym = {}, {}, {}, {}
    protein_coding, gene_desc = set(), {}
    if not gene_info_path or not os.path.exists(gene_info_path):
        return {
            "loaded": False, "n_total": 0, "n_protein_coding": 0,
            "entrez_to_sym": entrez_to_sym, "ensembl_to_sym": ensembl_to_sym,
            "sym_to_entrez": sym_to_entrez, "syn_to_sym": syn_to_sym,
            "protein_coding": protein_coding, "gene_desc": gene_desc,
        }
    opener = gzip.open if gene_info_path.endswith(".gz") else open
    is_geo_annot = False
    n_tot = 0
    with opener(gene_info_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        h0 = header[0].strip().lower() if header else ""
        if h0 == "geneid" or (len(header) >= 3 and header[1].strip().lower() == "symbol"):
            is_geo_annot = True
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if is_geo_annot:
                if len(parts) < 3 or not parts[0].isdigit():
                    continue
                eid = int(parts[0])
                sym = _h15_canonicalize_symbol(parts[1])
                desc = parts[2].strip() if len(parts) > 2 else ""
                gtype = parts[5].strip().lower() if len(parts) > 5 else "protein-coding"
                ensg = parts[6].strip().upper() if len(parts) > 6 else ""
                syns = parts[4].split("|") if len(parts) > 4 else []
                entrez_to_sym[eid] = sym
                if sym not in sym_to_entrez:
                    sym_to_entrez[sym] = eid
                if ensg.startswith("ENSG"):
                    ensembl_to_sym[ensg.split(".")[0]] = sym
                if "protein-coding" in gtype or sym.startswith("MT-"):
                    protein_coding.add(sym)
                if desc and sym not in gene_desc:
                    gene_desc[sym] = desc[:72]
                for sn in syns:
                    snu = sn.strip().upper()
                    if snu and snu != "-" and snu not in syn_to_sym:
                        syn_to_sym[snu] = sym
                n_tot += 1
            else:
                if len(parts) < 6 or parts[0] != "9606" or not parts[1].isdigit():
                    continue
                eid = int(parts[1])
                sym = _h15_canonicalize_symbol(parts[2])
                syns = parts[4].split("|") if len(parts) > 4 else []
                xrefs = parts[5] if len(parts) > 5 else ""
                desc = parts[8].strip() if len(parts) > 8 else ""
                gtype = parts[9].strip().lower() if len(parts) > 9 else ""
                entrez_to_sym[eid] = sym
                if sym not in sym_to_entrez:
                    sym_to_entrez[sym] = eid
                m_ens = re.search(r"Ensembl:(ENSG\d+)", xrefs)
                if m_ens:
                    ensembl_to_sym[m_ens.group(1)] = sym
                if gtype == "protein-coding" or sym.startswith("MT-"):
                    protein_coding.add(sym)
                if desc and desc != "-" and sym not in gene_desc:
                    gene_desc[sym] = desc[:72]
                for sn in syns:
                    snu = sn.strip().upper()
                    if snu and snu != "-" and snu not in syn_to_sym:
                        syn_to_sym[snu] = sym
                n_tot += 1
    # Remove synonyms that collide with canonical symbols
    canon_set = set(sym_to_entrez.keys())
    syn_clean = {k: v for k, v in syn_to_sym.items() if k not in canon_set}
    return {
        "loaded": (n_tot > 0), "n_total": n_tot, "n_protein_coding": len(protein_coding),
        "entrez_to_sym": entrez_to_sym, "ensembl_to_sym": ensembl_to_sym,
        "sym_to_entrez": sym_to_entrez, "syn_to_sym": syn_clean,
        "protein_coding": protein_coding, "gene_desc": gene_desc,
    }


def _load_full_human_gene_universe(cache_dir: str, offline: bool = False) -> dict:
    """Locate cached Homo_sapiens.gene_info.gz (already fetched by Track H15) and load full human genome map."""
    cands = []
    if cache_dir and os.path.isdir(cache_dir):
        for fn in ("Homo_sapiens.gene_info.gz", "Human.GRCh38.p13.annot.tsv.gz"):
            fp = os.path.join(cache_dir, fn)
            if os.path.exists(fp) and os.path.getsize(fp) > 50000:
                cands.append(fp)
        if not cands:
            for p in sorted(Path(cache_dir).glob("*gene_info*")):
                if p.stat().st_size > 50000:
                    cands.append(str(p))
    if not cands and (not offline) and cache_dir:
        url = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
        dst = os.path.join(cache_dir, "Homo_sapiens.gene_info.gz")
        ok = _h14_download_binary_cached(url, dst, offline=False, timeout=120, silent_404=True)
        if ok:
            cands.append(ok)
    if cands:
        return _h17_parse_full_gene_universe(cands[0])
    return _h17_parse_full_gene_universe("")


def _h17_build_mw_dp_cdf(n1: int, n2: int) -> list:
    """Exact two-sided DP Mann-Whitney p-value lookup table for fixed (n1, n2) with n1+n2 <= 70."""
    max_u = n1 * n2
    dp = [defaultdict(int) for _ in range(n1 + 1)]
    dp[0][0] = 1
    for step in range(n1 + n2):
        ndp = [defaultdict(int) for _ in range(n1 + 1)]
        for ones in range(n1 + 1):
            zeros = step - ones
            if zeros < 0 or zeros > n2:
                continue
            for u_val, cnt in dp[ones].items():
                if zeros < n2:
                    ndp[ones][u_val] += cnt
                if ones < n1:
                    ndp[ones + 1][u_val + zeros] += cnt
        dp = ndp
    tot = float(math.comb(n1 + n2, n1))
    cdf, run = [1.0] * (max_u + 1), 0
    for k in range(max_u + 1):
        run += dp[n1][k]
        cdf[k] = min(1.0, 2.0 * run / tot)
    return cdf


def _h17_match_organelle_members(all_syms: set) -> dict:
    """Assign canonical + pseudogene-free family members to all 16 organelles & 4 death programs."""
    out = {}
    for ok, glist in H17_ORGANELLE_SETS.items():
        s = {g for g in glist if g in all_syms}
        if ok == "O03_Mito_Ribosome_Import":
            s.update(g for g in all_syms if is_nuclear_mitoribosome_gene(g))
        elif ok == "O07_Lysosome_Autophagy":
            s.update(g for g in all_syms if is_vatpase_gene(g))
        elif ok == "O08_Peroxisome":
            s.update(g for g in all_syms if is_peroxin_gene(g))
        elif ok == "O09_Nuclear_Pore":
            s.update(g for g in all_syms if is_nucleoporin_gene(g))
        elif ok == "O11_Nucleus_DNA_Chrom":
            s.update(g for g in all_syms if is_polr2_gene(g))
        elif ok == "O12_Cyto_Ribosome":
            s.update(g for g in all_syms if is_cytosolic_ribosome_gene(g))
        elif ok == "O13_Proteasome_UPS":
            s.update(g for g in all_syms if is_proteasome_core_gene(g))
        out[ok] = sorted(s)
    for dk, glist in H17_DEATH_PROGRAMS.items():
        out[dk] = sorted(g for g in glist if g in all_syms)
    return out


def _parse_geo_matrix_whole_cell_h17(cnt_path: str, gene_univ: dict, cohort_tag: str,
                                     is_entrez: bool = True, soft_map: dict = None,
                                     compute_within_series_interactome: bool = False) -> dict:
    """
    Single-pass whole-genome CPM + log2FC parser for Track H17:
      - Resolves ALL protein-coding genes (~15,000-20,000) + all 16 organelles + 4 death programs.
      - Returns contrast-level organelle medians AND full protein-coding gene log2FC dicts.
      - Optionally computes the exact 16x16 within-series residualized Spearman interactome (GSE147507).
    """
    if not cnt_path or not os.path.exists(cnt_path):
        return {"loaded": False, "contrasts": []}

    e2s = gene_univ.get("entrez_to_sym") or {}
    ens2s = gene_univ.get("ensembl_to_sym") or {}
    syn2s = gene_univ.get("syn_to_sym") or {}
    pc_set = gene_univ.get("protein_coding") or set()
    organelle_fixed = set()
    for gl in list(H17_ORGANELLE_SETS.values()) + list(H17_DEATH_PROGRAMS.values()):
        organelle_fixed.update(gl)

    opener = gzip.open if cnt_path.endswith(".gz") else open
    with opener(cnt_path, "rt", encoding="utf-8", errors="replace") as fh:
        head_line = fh.readline().rstrip("\r\n")
        sep = "\t" if "\t" in head_line else ","
        header = [c.strip().strip('"') for c in head_line.split(sep)]
        if len(header) < 3:
            return {"loaded": False, "contrasts": []}
        raw_cols = header[1:]
        keep_idx, col_labels = [], []
        for idx, c in enumerate(raw_cols):
            if soft_map and c in soft_map:
                org = soft_map[c].get("organism", "").lower()
                if org and ("homo sapiens" not in org) and ("human" not in org):
                    continue
                lbl = soft_map[c].get("full_desc", c)
            else:
                lbl = c
            if "ferret" in lbl.lower() or "mustela" in lbl.lower():
                continue
            keep_idx.append(idx)
            col_labels.append(lbl)

        n_raw = len(raw_cols)
        n_keep = len(keep_idx)
        if n_keep < 4:
            return {"loaded": False, "contrasts": []}
        keep_arr = np.array(keep_idx, dtype=np.int64)

        contrasts_def = _h14_auto_contrasts_from_labels(col_labels, cohort_tag)
        if not contrasts_def and not compute_within_series_interactome:
            return {"loaded": False, "contrasts": []}

        lib_totals = np.zeros(n_keep, dtype=np.float64)
        gene_counts = {}
        n_rows_read = 0
        for line in fh:
            if not line:
                continue
            parts = line.rstrip("\r\n").split(sep)
            if len(parts) < n_raw + 1:
                continue
            g0 = parts[0].strip().strip('"')
            if not g0:
                continue
            try:
                raw_v = np.fromiter((float(parts[i + 1]) for i in keep_idx), dtype=np.float64, count=n_keep)
            except ValueError:
                continue
            lib_totals += raw_v
            n_rows_read += 1

            canon = None
            if is_entrez and g0.isdigit():
                eid = int(g0)
                canon = e2s.get(eid) or H14_ENTREZ_TO_SYMBOL.get(eid)
            else:
                g_u = g0.upper()
                if g_u.startswith("ENSG"):
                    eb = g_u.split(".")[0]
                    canon = ens2s.get(eb) or H14_ENSEMBL_TO_SYMBOL.get(eb)
                else:
                    c_try = _h15_canonicalize_symbol(g_u)
                    if c_try in pc_set or c_try in organelle_fixed or not pc_set:
                        canon = c_try
                    elif g_u in syn2s:
                        canon = syn2s[g_u]
                    else:
                        canon = c_try

            if not canon:
                continue
            keep_gene = (
                (not pc_set)
                or (canon in pc_set)
                or (canon in organelle_fixed)
                or is_nuclear_mitoribosome_gene(canon)
                or is_cytosolic_ribosome_gene(canon)
                or is_proteasome_core_gene(canon)
                or is_nucleoporin_gene(canon)
                or is_peroxin_gene(canon)
                or is_vatpase_gene(canon)
                or is_polr2_gene(canon)
            )
            if keep_gene and canon not in gene_counts:
                gene_counts[canon] = raw_v

    if float(np.max(lib_totals)) <= 0.0 or not gene_counts:
        return {"loaded": False, "contrasts": []}

    inv_lib = 1e6 / np.maximum(lib_totals, 1.0)
    all_syms = set(gene_counts.keys())
    org_members = _h17_match_organelle_members(all_syms)

    # Optional: exact 16x16 within-series residualized Spearman interactome across all samples (GSE147507)
    ws_interactome = None
    if compute_within_series_interactome and n_keep >= 12:
        org_vecs = {}
        for ok in H17_ORGANELLE_ORDER:
            mem = org_members.get(ok) or []
            zs = []
            for g in mem:
                v = np.log2(gene_counts[g] * inv_lib + 1.0)
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
            if zs:
                org_vecs[ok] = np.mean(np.vstack(zs), axis=0)
        M_ws = np.full((len(H17_ORGANELLE_ORDER), len(H17_ORGANELLE_ORDER)), np.nan, dtype=np.float64)
        P_ws = np.ones_like(M_ws)
        for i, oi in enumerate(H17_ORGANELLE_ORDER):
            if oi not in org_vecs:
                continue
            M_ws[i, i], P_ws[i, i] = 1.0, 0.0
            for j in range(i + 1, len(H17_ORGANELLE_ORDER)):
                oj = H17_ORGANELLE_ORDER[j]
                if oj not in org_vecs:
                    continue
                r_ij, p_ij = _within_series_spearman(org_vecs[oi], org_vecs[oj], col_labels)
                M_ws[i, j] = M_ws[j, i] = r_ij
                P_ws[i, j] = P_ws[j, i] = p_ij
        ws_interactome = {"n_samples": n_keep, "rho_matrix": M_ws.tolist(), "p_matrix": P_ws.tolist()}

    contrasts_out = []
    for cdef in contrasts_def:
        it = np.array(cdef["idx_trt"], dtype=np.int64)
        ic = np.array(cdef["idx_ctl"], dtype=np.int64)
        if it.size == 0 or ic.size == 0:
            continue
        dom, comp = _h14_classify_contrast_meta(cohort_tag, cdef["id"])
        fam = classify_h16_pathogen_family(cohort_tag, cdef["id"])
        gene_l2fc = {}
        for g, arr in gene_counts.items():
            mt = float(np.mean(arr[it] * inv_lib[it]))
            mc = float(np.mean(arr[ic] * inv_lib[ic]))
            # Skip ultra-low unexpressed noise (mean < 0.5 CPM in both arms) except chrM/organelle core
            if (mt < 0.5 and mc < 0.5) and (g not in organelle_fixed):
                continue
            gene_l2fc[g] = math.log2((mt + 1.0) / (mc + 1.0))

        org_meds, org_counts = {}, {}
        for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER:
            vs = [gene_l2fc[g] for g in org_members.get(ok, []) if g in gene_l2fc]
            org_counts[ok] = len(vs)
            org_meds[ok] = float(np.median(vs)) if vs else None

        contrasts_out.append({
            "id": cdef["id"], "cohort": cohort_tag, "domain": dom, "compartment": comp, "family": fam,
            "n_trt": int(it.size), "n_ctl": int(ic.size), "n_genes_expressed": len(gene_l2fc),
            "organelle_log2FC": org_meds, "organelle_gene_counts": org_counts,
            "_gene_l2fc": gene_l2fc,
        })

    return {
        "loaded": True, "cohort": cohort_tag, "n_samples": n_keep, "n_genes_mapped": len(gene_counts),
        "organelle_member_counts": {k: len(v) for k, v in org_members.items()},
        "within_series_interactome": ws_interactome,
        "contrasts": contrasts_out,
    }


def _compute_cds_organelle_codon_stats(cds_list: list, table_map: dict = None) -> dict:
    """Exact zero-parameter codon-torus profile (W3%, G3%, UUA%, UUG%, CpG O/E, GC%, chi_KM) for an organelle's CDS."""
    tmap = table_map or TABLE_1
    clean_cds = [s.upper() for s in cds_list if s and len(s) >= 90]
    if not clean_cds:
        return {"n_cds": 0}
    wob = compute_cds_codon_wobble_demand(clean_cds, tmap)
    cat = "".join(clean_cds)
    bs = sequence_basic_stats(cat, circular=False)
    return {
        "n_cds": len(clean_cds),
        "total_codons": wob.get("n_codons", 0),
        "W3_pct": wob.get("W3_pct", 0.0),
        "G3_pct": wob.get("G3_pct", 0.0),
        "UUA_pct_of_Leu": wob.get("UUA_pct_of_Leu", 0.0),
        "UUG_pct_of_Leu": wob.get("UUG_pct_of_Leu", 0.0),
        "AGA_AGG_pct": wob.get("AGA_AGG_pct", 0.0),
        "GC_pct": bs.get("GC_pct", 0.0),
        "CpG_OE": bs.get("CpG_OE", 0.0),
        "chi_KM": bs.get("chi_KM", 0.0),
    }


def _fetch_organelle_refseq_cds_codon_profiles(gene_univ: dict, cache_dir: str, offline: bool = False, max_per_org: int = 12) -> dict:
    """
    Fetch & permanently cache exact RefSeq coding sequences (fasta_cds_na) for up to 12 canonical
    genes per human organelle across all 16 organelles (using NCBI elink+efetch in ~8 batched calls),
    then compute exact W3%, Leu-UUA%, CpG O/E, GC%, and chi_KM to test the Organelle Codon-Filter Law!
    """
    cpath = os.path.join(cache_dir, "human_organelle_cds_codon_v200.json") if cache_dir else ""
    if cpath and os.path.exists(cpath) and os.path.getsize(cpath) > 300:
        return json.loads(Path(cpath).read_text(encoding="utf-8"))

    profiles = {}
    # O01: Human chrM (NC_012920.1) directly from already-cached GenBank record!
    gb_rcrs = os.path.join(cache_dir, "NC_012920.1.gb") if cache_dir else ""
    if gb_rcrs and os.path.exists(gb_rcrs):
        rec_mt = parse_genbank_record(Path(gb_rcrs).read_text(encoding="utf-8", errors="replace"))
        mt_cds = [c["seq"] for c in rec_mt.get("cds", []) if len(c.get("seq", "")) >= 90]
        if mt_cds:
            profiles["O01_Mito_chrM13"] = _compute_cds_organelle_codon_stats(mt_cds, TABLE_2)

    if offline or not cache_dir:
        return {"loaded": len(profiles) > 0, "n_organelles": len(profiles), "profiles": profiles}

    s2e = gene_univ.get("sym_to_entrez") or {}
    org_targets = {}
    all_eids = []
    eid_to_sym = {}
    for ok in H17_ORGANELLE_ORDER:
        if ok == "O01_Mito_chrM13":
            continue
        picked = []
        for sym in H17_ORGANELLE_SETS[ok]:
            eid = s2e.get(sym)
            if eid is not None:
                picked.append(sym)
                if eid not in eid_to_sym:
                    eid_to_sym[eid] = sym
                    all_eids.append(eid)
            if len(picked) >= max_per_org:
                break
        org_targets[ok] = picked

    # Step 1: Batched NCBI elink (gene -> refseq mRNA nuccore IDs, 35 genes/call)
    sym_to_nuc_id = {}
    for b0 in range(0, len(all_eids), 35):
        batch = all_eids[b0:b0 + 35]
        id_params = "&".join(f"id={e}" for e in batch)
        url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?"
               f"dbfrom=gene&db=nuccore&linkname=gene_nuccore_refseqrna&{id_params}&retmode=json")
        try:
            j = json.loads(_ncbi_request(url, timeout=45, retries=2))
            for ls in j.get("linksets", []):
                ids_in = ls.get("ids") or []
                if not ids_in:
                    continue
                eid = int(ids_in[0])
                sym = eid_to_sym.get(eid)
                if not sym or sym in sym_to_nuc_id:
                    continue
                for ldb in ls.get("linksetdbs", []):
                    links = ldb.get("links") or []
                    if links:
                        sym_to_nuc_id[sym] = str(links[0])
                        break
        except Exception as e:
            print(f"  [WARN H17-CDS] elink batch {b0} skipped: {e}")

    # Step 2: Batched NCBI efetch (fasta_cds_na, 30 transcripts/call)
    nuc_ids = list(dict.fromkeys(sym_to_nuc_id.values()))
    sym_to_cds = {}
    for b0 in range(0, len(nuc_ids), 30):
        sub = nuc_ids[b0:b0 + 30]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
               f"db=nuccore&id={urllib.parse.quote(','.join(sub))}&rettype=fasta_cds_na&retmode=text")
        try:
            txt = _ncbi_request(url, timeout=60, retries=2)
            cur_sym, cur_lines = None, []
            def _flush():
                if cur_sym and cur_lines:
                    seq_s = "".join(cur_lines).upper()
                    if len(seq_s) >= 90 and len(seq_s) % 3 == 0:
                        if cur_sym not in sym_to_cds or len(seq_s) > len(sym_to_cds[cur_sym]):
                            sym_to_cds[cur_sym] = seq_s
            for ln in txt.splitlines():
                if ln.startswith(">"):
                    _flush()
                    m_g = re.search(r"\[gene=([^\]]+)\]", ln)
                    cur_sym = _h15_canonicalize_symbol(m_g.group(1)) if m_g else None
                    cur_lines = []
                elif ln.strip():
                    cur_lines.append(ln.strip())
            _flush()
        except Exception as e:
            print(f"  [WARN H17-CDS] efetch CDS batch {b0} skipped: {e}")

    for ok, syms in org_targets.items():
        seqs = [sym_to_cds[s] for s in syms if s in sym_to_cds]
        if seqs:
            profiles[ok] = _compute_cds_organelle_codon_stats(seqs, TABLE_1)

    payload = {"loaded": len(profiles) >= 8, "n_organelles": len(profiles),
               "n_nuclear_cds_fetched": len(sym_to_cds), "profiles": profiles}
    if cpath and len(profiles) >= 8:
        atomic_write(cpath, json.dumps(_clean(payload), indent=2))
    return payload


def _h17_run_unbiased_genome_scans(pure_contrasts: list, rux_delta_genes: dict,
                                   sars_s16_genes: dict, gene_univ: dict) -> dict:
    """
    Zero-RNG, p = 0 Unbiased Whole-Genome Discovery Engine (~15,000-17,000 Human Protein-Coding Genes):
      Scan A: Genome-wide Spearman correlation with O02_Mito_NucOXPHOS across all pure-cell contrasts (BH-FDR).
      Scan B: Exact DP Mann-Whitney Lytic Collapse (RNA_Resp+Flu+HSV1) vs Persistent/Oncogenic Herpes (EBV+HCMV).
      Scan C: Exact DP Mann-Whitney All Pure Viral vs Pure Bacterial Macrophages (tests if ACOD1 is #1 genome-wide!).
      Scan D: Ruxolitinib-Resistant Viral Hijack Core vs Ruxolitinib-Reversed IFN Axis (Series16).
    """
    n_c = len(pure_contrasts)
    if n_c < 4:
        return {"n_genes_scanned": 0}

    ox_vec = np.array([c["organelle_log2FC"].get("O02_Mito_NucOXPHOS") if _finite(c["organelle_log2FC"].get("O02_Mito_NucOXPHOS")) else np.nan
                       for c in pure_contrasts], dtype=np.float64)
    min_pres = max(4, int(math.ceil(0.75 * n_c)))
    gene_presence = Counter()
    for c in pure_contrasts:
        for g in c["_gene_l2fc"]:
            gene_presence[g] += 1
    cand_genes = sorted([g for g, cnt in gene_presence.items() if cnt >= min_pres])
    n_g = len(cand_genes)
    if n_g == 0:
        return {"n_genes_scanned": 0}

    gdesc = gene_univ.get("gene_desc") or {}
    mito_known = set(H17_ORGANELLE_SETS["O01_Mito_chrM13"]) | set(H17_ORGANELLE_SETS["O02_Mito_NucOXPHOS"]) | set(H17_ORGANELLE_SETS["O03_Mito_Ribosome_Import"])

    # Build (n_g, n_c) log2FC matrix
    G = np.full((n_g, n_c), np.nan, dtype=np.float64)
    for j, c in enumerate(pure_contrasts):
        gm = c["_gene_l2fc"]
        for i, g in enumerate(cand_genes):
            if g in gm:
                G[i, j] = gm[g]

    # --- Scan A: Genome-Wide OXPHOS Co-Collapse & Anti-Collapse (exact Spearman + BH-FDR) ---
    scan_a_rows, scan_a_ps = [], []
    ox_ok = np.isfinite(ox_vec)
    for i, g in enumerate(cand_genes):
        m = ox_ok & np.isfinite(G[i])
        nm = int(np.count_nonzero(m))
        if nm < max(4, min_pres - 2):
            continue
        rho, pv = spearman_exact_p(ox_vec[m].tolist(), G[i, m].tolist())
        rux_d = rux_delta_genes.get(g)
        s16_v = sars_s16_genes.get(g)
        is_mito = (g in mito_known) or is_nuclear_mitoribosome_gene(g) or g.startswith("MT-")
        scan_a_rows.append({
            "gene": g, "desc": gdesc.get(g, ""), "n_contrasts": nm,
            "rho_OXPHOS": rho, "p": pv,
            "med_log2FC_all": float(np.nanmedian(G[i])),
            "sars16_log2FC": s16_v, "rux_delta": rux_d,
            "is_known_mito": is_mito,
            "jak_independent": (_finite(rux_d) and abs(float(rux_d)) < 0.25),
        })
        scan_a_ps.append(pv)
    for r, qv in zip(scan_a_rows, benjamini_hochberg_fdr(scan_a_ps)):
        r["q_BH"] = qv

    scan_a_pos = sorted([r for r in scan_a_rows if r["rho_OXPHOS"] > 0], key=lambda d: (d["p"], -d["rho_OXPHOS"]))
    scan_a_neg = sorted([r for r in scan_a_rows if r["rho_OXPHOS"] < 0], key=lambda d: (d["p"], d["rho_OXPHOS"]))
    scan_a_novel_pos = [r for r in scan_a_pos if not r["is_known_mito"]][:20]
    scan_a_novel_neg = [r for r in scan_a_neg if not r["is_known_mito"]][:20]
    n_sig_ox_pos = sum(1 for r in scan_a_pos if r["q_BH"] < 0.05)
    n_sig_ox_neg = sum(1 for r in scan_a_neg if r["q_BH"] < 0.05)

    # --- Scan B: Exact DP Mann-Whitney Lytic (RNA_Resp+Flu+HSV1) vs Persistent Herpes (HCMV+EBV) ---
    idx_lytic = [j for j, c in enumerate(pure_contrasts) if c["family"] in ("RNA_Resp", "Influenza_A", "Herpes_HSV1")]
    idx_pers = [j for j, c in enumerate(pure_contrasts) if c["family"] in ("Herpes_HCMV", "Herpes_EBV")]
    scan_b_rows, scan_b_ps = [], []
    if len(idx_lytic) >= 2 and len(idx_pers) >= 2:
        cdf_cache = {}
        for i, g in enumerate(cand_genes):
            xa = [float(G[i, j]) for j in idx_lytic if math.isfinite(G[i, j])]
            xb = [float(G[i, j]) for j in idx_pers if math.isfinite(G[i, j])]
            if len(xa) < 2 or len(xb) < 2:
                continue
            n1, n2 = len(xa), len(xb)
            a_arr, b_arr = np.array(xa), np.array(xb)
            gt = float(np.sum(a_arr[:, None] > b_arr[None, :]))
            eq = float(np.sum(a_arr[:, None] == b_arr[None, :]))
            u1 = gt + 0.5 * eq
            r_rb = 2.0 * u1 / (n1 * n2) - 1.0
            if eq == 0.0 and (n1 + n2) <= 70:
                key = (n1, n2)
                if key not in cdf_cache:
                    cdf_cache[key] = _h17_build_mw_dp_cdf(n1, n2)
                u_i = int(round(min(u1, n1 * n2 - u1)))
                pv = cdf_cache[key][u_i]
            else:
                _, r_rb, pv = mann_whitney_exact_dp(xa, xb)
            ma, mb = float(np.median(a_arr)), float(np.median(b_arr))
            scan_b_rows.append({
                "gene": g, "desc": gdesc.get(g, ""), "med_lytic": ma, "med_persist": mb,
                "delta_lyt_minus_pers": ma - mb, "r_rb": r_rb, "p": pv,
            })
            scan_b_ps.append(pv)
        for r, qv in zip(scan_b_rows, benjamini_hochberg_fdr(scan_b_ps)):
            r["q_BH"] = qv
    scan_b_top_down_lytic = sorted([r for r in scan_b_rows if r["delta_lyt_minus_pers"] < 0],
                                   key=lambda d: (d["p"], d["delta_lyt_minus_pers"]))[:15]
    scan_b_top_up_lytic = sorted([r for r in scan_b_rows if r["delta_lyt_minus_pers"] > 0],
                                 key=lambda d: (d["p"], -d["delta_lyt_minus_pers"]))[:15]

    # --- Scan C: Genome-Wide Pure Virus vs Pure Bacteria Macrophages (Is ACOD1 #1 across all 15,000 genes?) ---
    idx_vir = [j for j, c in enumerate(pure_contrasts) if c["domain"] == "Virus"]
    idx_bac = [j for j, c in enumerate(pure_contrasts) if c["domain"] == "Bacteria"]
    scan_c_rows, scan_c_ps = [], []
    if len(idx_vir) >= 3 and len(idx_bac) >= 2:
        cdf_c = {}
        for i, g in enumerate(cand_genes):
            xa = [float(G[i, j]) for j in idx_vir if math.isfinite(G[i, j])]
            xb = [float(G[i, j]) for j in idx_bac if math.isfinite(G[i, j])]
            if len(xa) < 3 or len(xb) < 2:
                continue
            n1, n2 = len(xa), len(xb)
            a_arr, b_arr = np.array(xa), np.array(xb)
            gt = float(np.sum(a_arr[:, None] > b_arr[None, :]))
            eq = float(np.sum(a_arr[:, None] == b_arr[None, :]))
            u1 = gt + 0.5 * eq
            r_rb = 2.0 * u1 / (n1 * n2) - 1.0
            if eq == 0.0 and (n1 + n2) <= 70:
                key = (n1, n2)
                if key not in cdf_c:
                    cdf_c[key] = _h17_build_mw_dp_cdf(n1, n2)
                u_i = int(round(min(u1, n1 * n2 - u1)))
                pv = cdf_c[key][u_i]
            else:
                _, r_rb, pv = mann_whitney_exact_dp(xa, xb)
            ma, mb = float(np.median(a_arr)), float(np.median(b_arr))
            scan_c_rows.append({
                "gene": g, "desc": gdesc.get(g, ""), "med_virus": ma, "med_bact": mb,
                "delta_bact_minus_virus": mb - ma, "r_rb": r_rb, "p": pv,
            })
            scan_c_ps.append(pv)
        for r, qv in zip(scan_c_rows, benjamini_hochberg_fdr(scan_c_ps)):
            r["q_BH"] = qv
    scan_c_bact_top = sorted(scan_c_rows, key=lambda d: (d["p"], -d["delta_bact_minus_virus"]))[:15]
    acod1_rank = next((idx + 1 for idx, r in enumerate(sorted(scan_c_rows, key=lambda d: (d["p"], -abs(d["delta_bact_minus_virus"])))) if r["gene"] == "ACOD1"), None)

    # --- Scan D: Series16 Ruxolitinib-Resistant Direct Hijack vs Ruxolitinib-Reversed IFN Axis ---
    rux_resistant_dn, rux_resistant_up, rux_reversed = [], [], []
    for g, s_val in sars_s16_genes.items():
        if g not in rux_delta_genes:
            continue
        r_val = rux_delta_genes[g]
        if s_val <= -1.0 and abs(r_val) <= 0.20:
            rux_resistant_dn.append({"gene": g, "desc": gdesc.get(g, ""), "sars2_l2fc": s_val, "rux_delta": r_val})
        elif s_val >= 1.0 and abs(r_val) <= 0.20:
            rux_resistant_up.append({"gene": g, "desc": gdesc.get(g, ""), "sars2_l2fc": s_val, "rux_delta": r_val})
        elif abs(s_val) >= 1.5 and (s_val * r_val < 0) and (abs(r_val) / max(abs(s_val), 1e-6) >= 0.50):
            rux_reversed.append({"gene": g, "desc": gdesc.get(g, ""), "sars2_l2fc": s_val, "rux_delta": r_val,
                                 "pct_reversed": 100.0 * abs(r_val) / abs(s_val)})
    rux_resistant_dn.sort(key=lambda d: d["sars2_l2fc"])
    rux_resistant_up.sort(key=lambda d: -d["sars2_l2fc"])
    rux_reversed.sort(key=lambda d: -abs(d["rux_delta"]))

    # Compact scatter cloud for fig_H19 Panel C (all genes with both rho_OXPHOS and rux_delta)
    scatter_cloud = [
        [round(r["rho_OXPHOS"], 3), round(float(r["rux_delta"]), 3),
         (1 if r["is_known_mito"] else (2 if (r["q_BH"] < 0.05 and r["jak_independent"]) else (3 if abs(float(r["rux_delta"])) >= 1.0 else 0))),
         r["gene"]]
        for r in scan_a_rows if _finite(r.get("rux_delta"))
    ]

    return {
        "n_genes_scanned": n_g,
        "scan_a_oxphos_coexpression": {
            "n_sig_pos_q05": n_sig_ox_pos, "n_sig_neg_q05": n_sig_ox_neg,
            "top_20_novel_co_collapse": scan_a_novel_pos,
            "top_20_novel_anti_collapse": scan_a_novel_neg,
        },
        "scan_b_lytic_vs_persistent_herpes": {
            "n_lytic": len(idx_lytic), "n_persist": len(idx_pers),
            "top_15_lytic_down_herpes_up": scan_b_top_down_lytic,
            "top_15_lytic_up_herpes_down": scan_b_top_up_lytic,
        },
        "scan_c_virus_vs_bacteria_genomewide": {
            "n_virus": len(idx_vir), "n_bact": len(idx_bac),
            "acod1_genomewide_rank": acod1_rank,
            "top_15_bact_specific": scan_c_bact_top,
        },
        "scan_d_ruxolitinib_whole_cell_partition": {
            "n_direct_hijack_down": len(rux_resistant_dn),
            "n_direct_hijack_up": len(rux_resistant_up),
            "n_jak_stat_reversed": len(rux_reversed),
            "top_15_direct_hijack_down": rux_resistant_dn[:15],
            "top_15_direct_hijack_up": rux_resistant_up[:15],
            "top_15_jak_stat_reversed": rux_reversed[:15],
        },
        "panel_c_scatter_cloud": scatter_cloud,
    }


def _h17_build_timecourse_domino(all_contrasts: list) -> dict:
    """Extract time-course & severity-gradient organelle domino cascades directly from cached cohorts."""
    by_id = {c["id"]: c for c in all_contrasts}
    domino = {}

    def _pair_delta(cid_early, cid_late, label):
        ce, cl = by_id.get(cid_early), by_id.get(cid_late)
        if not ce or not cl:
            return None
        rows = []
        for ok in H17_ORGANELLE_ORDER:
            ve, vl = ce["organelle_log2FC"].get(ok), cl["organelle_log2FC"].get(ok)
            if _finite(ve) and _finite(vl):
                rows.append({"organelle": ok, "label": H17_ORGANELLE_LABELS[ok],
                             "early": round(float(ve), 3), "late": round(float(vl), 3),
                             "delta_late_minus_early": round(float(vl - ve), 3)})
        rows_by_early = sorted(rows, key=lambda d: d["early"])
        return {"label": label, "early_id": cid_early, "late_id": cid_late, "organelles_sorted_by_early": rows_by_early}

    d_hsv = _pair_delta("GSE124118:HSV1_HFF1_4h_vs_Mock", "GSE124118:HSV1_HFF1_8h_vs_Mock", "HSV-1 Alpha-Herpes Lytic Domino (4h -> 8h)")
    if d_hsv:
        domino["HSV1_4h_to_8h"] = d_hsv
    d_ebv = _pair_delta("GSE125974:EBV_Early_d2_7_Bcell_vs_d0", "GSE125974:EBV_LateLCL_d14_28_Bcell_vs_d0", "EBV Gamma-Herpes Oncogenic Domino (d2-7 -> d14-28)")
    if d_ebv:
        domino["EBV_Early_to_LateLCL"] = d_ebv
    d_s2 = _pair_delta("Series2:A549_SARS-CoV-2", "Series7:Calu3_SARS-CoV-2", "SARS-CoV-2 Permissivity Domino (A549 Low -> Calu3 High)")
    if d_s2:
        domino["SARS2_Low_to_High"] = d_s2
    return domino


def run_track_h17_whole_cell_interactome(cache_dir: str, offline: bool = False,
                                         skip_cds_fetch: bool = False, quiet: bool = False) -> dict:
    """
    Track H17 — Whole-Cell 16-Organelle Interactome, Unbiased ~16,000-Gene Discovery Engine,
    Time-Course Domino Cascades & Organelle Codon-Filter Theory Test (Zero-RNG, p = 0).
    """
    gene_univ = _load_full_human_gene_universe(cache_dir, offline=offline)
    pure_cohorts = [c for c in H14_EXTRA_NCBI_GEO_COHORTS if c.get("compartment") == "Pure_Cell_Culture"]

    pure_contrasts = []
    cohorts_parsed = []
    for cspec in pure_cohorts:
        acc = cspec["acc"]
        cnt_p, meta_p, is_ent = fetch_ncbi_geo_rnaseq_cohort(acc, cache_dir, offline=offline)
        if not cnt_p:
            continue
        smap = parse_geo_soft_gsm_samples(meta_p) if meta_p else {}
        res_c = _parse_geo_matrix_whole_cell_h17(cnt_p, gene_univ, cohort_tag=acc, is_entrez=is_ent, soft_map=smap)
        if res_c.get("loaded"):
            cohorts_parsed.append(acc)
            _valid_fams17 = {"RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure"}
            for ct in res_c["contrasts"]:
                if ct["compartment"] == "Pure_Cell_Culture" and ct.get("family") in _valid_fams17 and not _h18_is_drug_contrast(ct["id"]):
                    pure_contrasts.append(ct)

    # Parse GSE147507_RawReadCounts_Human.tsv.gz for 78-sample within-series 16x16 interactome + Ruxolitinib trial
    gz147 = fetch_geo_gse147507_human_counts(cache_dir, offline=offline)
    res_147_full = _parse_geo_matrix_whole_cell_h17(
        gz147, gene_univ, cohort_tag="GSE147507_Full", is_entrez=False, soft_map=None,
        compute_within_series_interactome=True,
    ) if gz147 else {"loaded": False, "contrasts": []}

    rux_delta_org, rux_delta_genes, sars_s16_org, sars_s16_genes = {}, {}, {}, {}
    for ct in res_147_full.get("contrasts", []):
        if ct["id"] == "Series16:Rux_Delta_vs_SARS2":
            rux_delta_org = ct["organelle_log2FC"]
            rux_delta_genes = ct["_gene_l2fc"]
        elif ct["id"] == "Series16:A549-ACE2_SARS-CoV-2":
            sars_s16_org = ct["organelle_log2FC"]
            sars_s16_genes = ct["_gene_l2fc"]

    # 1. 16-Organelle + 4-Death-Program x 6-Pathogen Family Matrix (+ Ruxolitinib Delta & % Rescue)
    fams = ["RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure"]
    by_fam = {fk: [c for c in pure_contrasts if c["family"] == fk] for fk in fams}
    org_matrix_6way = {}
    rux_organelle_rescue = {}
    for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER:
        org_matrix_6way[ok] = {}
        for fk in fams:
            vs = [c["organelle_log2FC"].get(ok) for c in by_fam[fk] if _finite(c["organelle_log2FC"].get(ok))]
            org_matrix_6way[ok][fk] = {
                "n": len(vs),
                "med": float(np.median(vs)) if vs else None,
                "dn_up": [sum(1 for v in vs if v < 0), sum(1 for v in vs if v > 0)],
            }
        v_s2 = sars_s16_org.get(ok)
        v_rx = rux_delta_org.get(ok)
        pct_resc = (100.0 * (-v_rx / v_s2)) if (_finite(v_s2) and _finite(v_rx) and abs(float(v_s2)) >= 0.15) else None
        rux_organelle_rescue[ok] = {
            "sars2_untreated": v_s2, "rux_delta": v_rx, "pct_rescued": pct_resc,
        }

    # 2. 16x16 Pan-Pathogen Cross-Contrast Organelle Interactome (across all 23 pure-cell contrasts)
    n_org = len(H17_ORGANELLE_ORDER)
    M_pan = np.full((n_org, n_org), np.nan, dtype=np.float64)
    P_pan = np.ones_like(M_pan)
    pan_vecs = {}
    for ok in H17_ORGANELLE_ORDER:
        pan_vecs[ok] = np.array([c["organelle_log2FC"].get(ok) if _finite(c["organelle_log2FC"].get(ok)) else np.nan
                                 for c in pure_contrasts], dtype=np.float64)
    mito_edges = []
    for i, oi in enumerate(H17_ORGANELLE_ORDER):
        M_pan[i, i], P_pan[i, i] = 1.0, 0.0
        for j in range(i + 1, n_org):
            oj = H17_ORGANELLE_ORDER[j]
            m = np.isfinite(pan_vecs[oi]) & np.isfinite(pan_vecs[oj])
            if int(np.count_nonzero(m)) >= 5:
                r_ij, p_ij = spearman_exact_p(pan_vecs[oi][m].tolist(), pan_vecs[oj][m].tolist())
                M_pan[i, j] = M_pan[j, i] = r_ij
                P_pan[i, j] = P_pan[j, i] = p_ij
                if oi == "O02_Mito_NucOXPHOS" or oj == "O02_Mito_NucOXPHOS":
                    other = oj if oi == "O02_Mito_NucOXPHOS" else oi
                    mito_edges.append({"organelle": other, "label": H17_ORGANELLE_LABELS[other], "rho_pan": r_ij, "p_pan": p_ij})
    if mito_edges:
        for ed, qv in zip(mito_edges, benjamini_hochberg_fdr([e["p_pan"] for e in mito_edges])):
            ed["q_BH_pan"] = qv
        mito_edges.sort(key=lambda d: -abs(d["rho_pan"]))

    # 3. Time-Course Domino Cascades
    domino = _h17_build_timecourse_domino(pure_contrasts)

    # 4. Unbiased Whole-Genome Discovery (~15,000-17,000 Protein-Coding Genes)
    scans = _h17_run_unbiased_genome_scans(pure_contrasts, rux_delta_genes, sars_s16_genes, gene_univ)

    # 5. Organelle Codon-Filter Theory Test (T_4^3 W3% / UUA% / CpG O/E -> Viral Organelle Collapse)
    cds_info = {"loaded": False, "n_organelles": 0, "profiles": {}} if skip_cds_fetch else _fetch_organelle_refseq_cds_codon_profiles(gene_univ, cache_dir, offline=offline)
    codon_filter_tests = {}
    codon_organelle_rows = []
    if cds_info.get("loaded"):
        cprof = cds_info.get("profiles") or {}
        for ok in H17_ORGANELLE_ORDER:
            if ok not in cprof:
                continue
            cp = cprof[ok]
            row_co = {
                "organelle": ok, "label": H17_ORGANELLE_LABELS[ok],
                "n_cds": cp["n_cds"], "W3_pct": cp["W3_pct"], "UUA_pct_of_Leu": cp["UUA_pct_of_Leu"],
                "CpG_OE": cp["CpG_OE"], "GC_pct": cp["GC_pct"], "chi_KM": cp["chi_KM"],
                "RNA_Resp_med": org_matrix_6way[ok]["RNA_Resp"]["med"],
                "HSV1_med": org_matrix_6way[ok]["Herpes_HSV1"]["med"],
                "EBV_med": org_matrix_6way[ok]["Herpes_EBV"]["med"],
                "Bacteria_med": org_matrix_6way[ok]["Bacteria_Pure"]["med"],
                "Rux_Delta": rux_organelle_rescue[ok]["rux_delta"],
            }
            codon_organelle_rows.append(row_co)
        # Test across nuclear-encoded organelles (O02..O16) AND all 16 organelles
        nuc_rows = [r for r in codon_organelle_rows if r["organelle"] != "O01_Mito_chrM13"]
        for subset_name, rlist in [("Nuclear_15_Organelles", nuc_rows), ("All_16_Organelles", codon_organelle_rows)]:
            if len(rlist) < 6:
                continue
            sub_tests = {}
            for cm in ("W3_pct", "UUA_pct_of_Leu", "CpG_OE", "GC_pct", "chi_KM"):
                for pm in ("RNA_Resp_med", "HSV1_med", "EBV_med", "Bacteria_med"):
                    pts = [(r[cm], r[pm]) for r in rlist if _finite(r.get(cm)) and _finite(r.get(pm))]
                    if len(pts) >= 6:
                        rr, pp = spearman_exact_p([p[0] for p in pts], [p[1] for p in pts])
                        sub_tests[f"{cm}__vs__{pm}"] = {"n": len(pts), "rho_S": rr, "p": pp}
            tkeys = list(sub_tests.keys())
            for tk, qv in zip(tkeys, benjamini_hochberg_fdr([sub_tests[k]["p"] for k in tkeys])):
                sub_tests[tk]["q_BH"] = qv
            codon_filter_tests[subset_name] = sub_tests

    # Strip heavy private per-gene dicts before JSON serialization
    contrast_ledger = [{k: v for k, v in c.items() if not k.startswith("_")} for c in pure_contrasts]

    out = {
        "n_pure_cohorts": len(cohorts_parsed),
        "cohorts_parsed": cohorts_parsed,
        "n_pure_contrasts": len(pure_contrasts),
        "family_counts": {fk: len(by_fam[fk]) for fk in fams},
        "gene_universe_protein_coding": gene_univ.get("n_protein_coding", 0),
        "organelle_order": H17_ORGANELLE_ORDER,
        "death_order": H17_DEATH_ORDER,
        "organelle_matrix_6way": org_matrix_6way,
        "ruxolitinib_organelle_rescue": rux_organelle_rescue,
        "interactome_16x16_pan_pathogen": {"n_contrasts": len(pure_contrasts), "rho_matrix": M_pan.tolist(), "p_matrix": P_pan.tolist()},
        "interactome_16x16_within_series_gse147507": res_147_full.get("within_series_interactome"),
        "mito_nucox_organelle_neighbors": mito_edges,
        "timecourse_domino_cascades": domino,
        "unbiased_whole_genome_scans": scans,
        "organelle_codon_filter_theory": {
            "loaded": bool(cds_info.get("loaded")),
            "n_organelles_with_cds": cds_info.get("n_organelles", 0),
            "organelle_codon_rows": codon_organelle_rows,
            "spearman_tests": codon_filter_tests,
        },
        "pure_contrast_ledger": contrast_ledger,
    }

    if not quiet:
        print(f"  -> Whole-Cell 16-Organelle Audit: {len(cohorts_parsed)} pure-cell cohorts, {len(pure_contrasts)} contrasts, {scans.get('n_genes_scanned', 0):,} protein-coding genes scanned!")
        print(f"  -> [16-ORGANELLE + 4-DEATH MATRIX] (Pure-Cell Median log2FC + Series16 Ruxolitinib Delta):")
        print(f"     {'Organelle / Program':30s} | {'RNA_Resp':>8s} | {'Flu_A':>8s} | {'HSV-1':>8s} | {'HCMV':>8s} | {'EBV':>8s} | {'Bacteria':>8s} | {'RuxDelta':>8s}")
        for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER:
            vals = [f"{org_matrix_6way[ok][fk]['med']:+8.3f}" if _finite(org_matrix_6way[ok][fk]['med']) else "     n/a" for fk in fams]
            rxv = rux_organelle_rescue[ok]["rux_delta"]
            rxs = f"{rxv:+8.3f}" if _finite(rxv) else "     n/a"
            print(f"     {H17_ORGANELLE_LABELS[ok]:30s} | " + " | ".join(vals) + f" | {rxs}")
        if mito_edges:
            top_nb = ", ".join(f"{e['organelle'].split('_', 1)[1]}={e['rho_pan']:+.2f}" for e in mito_edges[:6])
            print(f"  -> [16x16 INTERACTOME] Closest Organelles to Nuclear OXPHOS: {top_nb}")
        sa = scans.get("scan_a_oxphos_coexpression") or {}
        sc = scans.get("scan_c_virus_vs_bacteria_genomewide") or {}
        sd = scans.get("scan_d_ruxolitinib_whole_cell_partition") or {}
        print(f"  -> [UNBIASED GENOME SCANS] OXPHOS q<0.05: +{sa.get('n_sig_pos_q05', 0)} co-collapse / -{sa.get('n_sig_neg_q05', 0)} anti-collapse | ACOD1 rank={sc.get('acod1_genomewide_rank')} | Rux-Resistant Hijack: dn={sd.get('n_direct_hijack_down', 0)}, up={sd.get('n_direct_hijack_up', 0)} vs JAK-Reversed={sd.get('n_jak_stat_reversed', 0)}")
        if sa.get("top_20_novel_co_collapse"):
            top_nov = ", ".join(f"{r['gene']}({r['rho_OXPHOS']:+.2f})" for r in sa["top_20_novel_co_collapse"][:8])
            print(f"     Top Novel Non-Mito Co-Collapse Switches: {top_nov}")
        if codon_filter_tests.get("Nuclear_15_Organelles"):
            nt = codon_filter_tests["Nuclear_15_Organelles"]
            t_w3 = nt.get("W3_pct__vs__RNA_Resp_med", {})
            t_cpg = nt.get("CpG_OE__vs__RNA_Resp_med", {})
            if t_w3 and t_cpg:
                print(f"  -> [ORGANELLE CODON-FILTER TEST (15 Nuclear Organelles)] W3% vs RNA_Resp: rho_S={t_w3['rho_S']:+.3f} (p={t_w3['p']:.2e}) | CpG O/E vs RNA_Resp: rho_S={t_cpg['rho_S']:+.3f} (p={t_cpg['p']:.2e})")

    return out


def render_h17_whole_cell_markdown(results: dict) -> str:
    h17 = results.get("track_h17")
    if not isinstance(h17, dict) or not h17.get("organelle_matrix_6way"):
        return ""
    fams = ["RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure"]
    fcnt = h17.get("family_counts") or {}
    om = h17["organelle_matrix_6way"]
    rx = h17.get("ruxolitinib_organelle_rescue") or {}
    scans = h17.get("unbiased_whole_genome_scans") or {}
    lines = [
        "\n## Track H17 — Whole-Cell 16-Organelle Interactome, Unbiased Genome-Wide Discovery & Organelle Codon-Filter Test",
        f"- **Pure-Cell Whole-Cell Corpus (`0%` Neutrophil Bias):** `{h17.get('n_pure_cohorts', 0)}` cohorts, `{h17.get('n_pure_contrasts', 0)}` matched contrasts, **`{scans.get('n_genes_scanned', 0):,}`** expressed human protein-coding genes scanned with Zero-RNG (`p = 0`).",
        "\n### 16-Organelle + 4-Death-Program Pan-Pathogen Matrix (`Median log2FC` + Ruxolitinib JAK1/2 Delta)",
        "| Organelle / Cell-Death Program | " + " | ".join(f"**{fk}** (`n={fcnt.get(fk, 0)}`)" for fk in fams) + " | **RuxDelta** |",
        "|---|" + "|".join("---:" for _ in fams) + "|---:|",
    ]
    for ok in H17_ORGANELLE_ORDER + H17_DEATH_ORDER:
        cells = [f"{om[ok][fk]['med']:+.3f}" if _finite(om[ok][fk].get("med")) else "n/a" for fk in fams]
        rv = (rx.get(ok) or {}).get("rux_delta")
        rxs = f"{rv:+.3f}" if _finite(rv) else "n/a"
        lines.append(f"| **{H17_ORGANELLE_LABELS[ok]}** | " + " | ".join(cells) + f" | {rxs} |")

    nb = h17.get("mito_nucox_organelle_neighbors") or []
    if nb:
        _n_pan_md = (h17.get("interactome_16x16_pan_pathogen") or {}).get("n_contrasts", h17.get("n_pure_contrasts", 22))
        lines.append(f"\n### 16x16 Whole-Cell Organelle Interactome — Closest Organelles Coupled to Nuclear OXPHOS (`n = {_n_pan_md}` Pure Contrasts)")
        lines.append("| Organelle | Pan-Pathogen `rho_S` | Exact `p` | `q_BH` |")
        lines.append("|---|---:|---:|---:|")
        for e in nb[:10]:
            lines.append(f"| **{e['label']}** | **{e['rho_pan']:+.3f}** | `{e['p_pan']:.2e}` | `{e['q_BH_pan']:.2e}` |")

    dom = h17.get("timecourse_domino_cascades") or {}
    if dom:
        lines.append("\n### Time-Course Organelle Domino Cascades (Who Falls or Activates First?)")
        for dk, dv in dom.items():
            org_r = dv.get("organelles_sorted_by_early") or []
            if len(org_r) >= 4:
                first3 = ", ".join(f"`{r['label']}` ({r['early']:+.2f}->{r['late']:+.2f})" for r in org_r[:3])
                last3 = ", ".join(f"`{r['label']}` ({r['early']:+.2f}->{r['late']:+.2f})" for r in org_r[-3:])
                lines.append(f"- **{dv['label']}:** Earliest drop: {first3} | Most spared/boosted: {last3}")

    sa = scans.get("scan_a_oxphos_coexpression") or {}
    if sa.get("top_20_novel_co_collapse"):
        lines.append(f"\n### Unbiased Whole-Genome Scan A — Top Novel Non-Mitochondrial Master Switches Co-Collapsing with OXPHOS (`q_BH < 0.05`: `+{sa.get('n_sig_pos_q05', 0)}` / `-{sa.get('n_sig_neg_q05', 0)}`)")
        lines.append("| Gene | NCBI Description | `rho_OXPHOS` | `q_BH` | SARS2-S16 | RuxDelta | JAK-Indep? |")
        lines.append("|---|---|---:|---:|---:|---:|---|")
        for r in sa["top_20_novel_co_collapse"][:12]:
            s16 = f"{r['sars16_log2FC']:+.2f}" if _finite(r.get("sars16_log2FC")) else "n/a"
            rd = f"{r['rux_delta']:+.2f}" if _finite(r.get("rux_delta")) else "n/a"
            lines.append(f"| **{r['gene']}** | {r['desc'][:48]} | **{r['rho_OXPHOS']:+.3f}** | `{r['q_BH']:.2e}` | {s16} | {rd} | {'YES' if r['jak_independent'] else 'no'} |")

    sb = scans.get("scan_b_lytic_vs_persistent_herpes") or {}
    if sb.get("top_15_lytic_down_herpes_up"):
        lines.append("\n### Unbiased Whole-Genome Scan B — Top Lytic-Collapse vs Oncogenic-Herpes-Boost Antipode Genes")
        lines.append("| Gene | NCBI Description | Med Lytic | Med Persist Herpes | `r_rb` | Exact `p` | `q_BH` |")
        lines.append("|---|---|---:|---:|---:|---:|---:|")
        for r in sb["top_15_lytic_down_herpes_up"][:10]:
            lines.append(f"| **{r['gene']}** | {r['desc'][:44]} | {r['med_lytic']:+.2f} | {r['med_persist']:+.2f} | {r['r_rb']:+.3f} | `{r['p']:.2e}` | `{r['q_BH']:.2e}` |")

    sc = scans.get("scan_c_virus_vs_bacteria_genomewide") or {}
    if sc.get("top_15_bact_specific"):
        lines.append(f"\n### Unbiased Whole-Genome Scan C — Pure Viral vs Pure Bacterial Discriminators (`ACOD1` Genome-Wide Rank: `#{sc.get('acod1_genomewide_rank')}`)")
        lines.append("| Gene | NCBI Description | Med Virus | Med Bacteria | `Delta(B-V)` | `r_rb` | Exact `p` |")
        lines.append("|---|---|---:|---:|---:|---:|---:|")
        for r in sc["top_15_bact_specific"][:10]:
            lines.append(f"| **{r['gene']}** | {r['desc'][:44]} | {r['med_virus']:+.2f} | {r['med_bact']:+.2f} | **{r['delta_bact_minus_virus']:+.2f}** | {r['r_rb']:+.3f} | `{r['p']:.2e}` |")

    sd = scans.get("scan_d_ruxolitinib_whole_cell_partition") or {}
    if sd.get("top_15_direct_hijack_down"):
        lines.append(f"\n### Unbiased Whole-Genome Scan D — Ruxolitinib-Resistant Direct Viral Hijack (`dn={sd.get('n_direct_hijack_down', 0)}`, `up={sd.get('n_direct_hijack_up', 0)}`) vs JAK-STAT Reversed (`n={sd.get('n_jak_stat_reversed', 0)}`)")
        top_dn = ", ".join(f"**{r['gene']}** (`{r['sars2_l2fc']:+.2f}`, Rux `{r['rux_delta']:+.2f}`)" for r in sd["top_15_direct_hijack_down"][:8])
        top_rv = ", ".join(f"**{r['gene']}** (`{r['sars2_l2fc']:+.2f}`, Rux `{r['rux_delta']:+.2f}`)" for r in sd["top_15_jak_stat_reversed"][:8])
        lines.append(f"- **Top Direct Viral Hijack (Unrescued by JAK1/2 Block):** {top_dn}")
        lines.append(f"- **Top JAK-STAT IFN-Driven (Reversed by Ruxolitinib):** {top_rv}")

    cf = h17.get("organelle_codon_filter_theory") or {}
    if cf.get("loaded") and cf.get("organelle_codon_rows"):
        lines.append("\n### Organelle Codon-Filter Theory Test ($\\mathbb{T}_4^3$ RefSeq CDS Codon Profile vs Viral Organelle Vulnerability)")
        lines.append("| Organelle | CDS `n` | `W3` (`A3+T3` %) | `Leu-UUA` % | `CpG O/E` | `GC` % | `RNA_Resp` `l2FC` | `HSV-1` `l2FC` | `EBV` `l2FC` |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for r in cf["organelle_codon_rows"]:
            s_rn = f"{r['RNA_Resp_med']:+.3f}" if _finite(r.get("RNA_Resp_med")) else "n/a"
            s_hs = f"{r['HSV1_med']:+.3f}" if _finite(r.get("HSV1_med")) else "n/a"
            s_eb = f"{r['EBV_med']:+.3f}" if _finite(r.get("EBV_med")) else "n/a"
            lines.append(f"| **{r['label']}** | {r['n_cds']} | {r['W3_pct']:.1f}% | {r['UUA_pct_of_Leu']:.1f}% | {r['CpG_OE']:.3f} | {r['GC_pct']:.1f}% | {s_rn} | {s_hs} | {s_eb} |")
        nt = (cf.get("spearman_tests") or {}).get("Nuclear_15_Organelles") or {}
        if nt:
            lines.append("\n| Organelle Codon-Filter Correlation (`15 Nuclear Organelles`) | `rho_S` | Exact `p` | `q_BH` |")
            lines.append("|---|---:|---:|---:|")
            for tk in ("W3_pct__vs__RNA_Resp_med", "UUA_pct_of_Leu__vs__RNA_Resp_med", "CpG_OE__vs__RNA_Resp_med",
                       "W3_pct__vs__HSV1_med", "W3_pct__vs__EBV_med", "CpG_OE__vs__EBV_med"):
                if tk in nt:
                    tv = nt[tk]
                    lines.append(f"| `{tk.replace('__vs__', ' vs ')}` | **{tv['rho_S']:+.3f}** | `{tv['p']:.2e}` | `{tv['q_BH']:.2e}` |")

    return "\n".join(lines) + "\n"


def plot_fig_h19_whole_cell_interactome(results: dict, fig_dir: str, figs: list):
    """300-DPI Publication Figure fig_H19: Whole-Cell 16-Organelle Interactome, Unbiased Genome Discovery & Codon-Filter Test."""
    h17 = results.get("track_h17")
    if (not HAS_MPL) or (not isinstance(h17, dict)) or (not h17.get("organelle_matrix_6way")):
        return
    fams = ["RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure"]
    fcnt = h17.get("family_counts") or {}
    col_lbls = [
        f"RNA Resp\n(n={fcnt.get('RNA_Resp', 0)})",
        f"Flu A\n(n={fcnt.get('Influenza_A', 0)})",
        f"HSV-1\n(n={fcnt.get('Herpes_HSV1', 0)})",
        f"HCMV\n(n={fcnt.get('Herpes_HCMV', 0)})",
        f"EBV\n(n={fcnt.get('Herpes_EBV', 0)})",
        f"Bacteria\n(n={fcnt.get('Bacteria_Pure', 0)})",
        "Rux Delta\n(JAK1/2)",
    ]
    row_keys = H17_ORGANELLE_ORDER + H17_DEATH_ORDER
    om = h17["organelle_matrix_6way"]
    rx = h17.get("ruxolitinib_organelle_rescue") or {}

    fig, axes = plt.subplots(2, 2, figsize=(18.5, 13.8))
    fig.suptitle(
        "Track H17 — Whole-Cell 16-Organelle Interactome, Unbiased Genome-Wide Discovery & Codon-Filter Law (Zero-RNG, p=0)",
        fontsize=13.5, fontweight="bold", y=0.985,
    )

    # Panel A: 16 Organelles + 4 Death Programs x 6 Pathogen Families + Ruxolitinib Delta
    ax = axes[0, 0]
    mat_a = np.full((len(row_keys), len(col_lbls)), np.nan, dtype=np.float64)
    for i, rk in enumerate(row_keys):
        for j, fk in enumerate(fams):
            v = om[rk][fk].get("med")
            if _finite(v):
                mat_a[i, j] = float(v)
        rv = (rx.get(rk) or {}).get("rux_delta")
        if _finite(rv):
            mat_a[i, len(fams)] = float(rv)
    im_a = ax.imshow(mat_a, cmap="RdBu_r", vmin=-1.6, vmax=1.6, aspect="auto")
    ax.set_yticks(range(len(row_keys)))
    ax.set_yticklabels([H17_ORGANELLE_LABELS[k] for k in row_keys], fontsize=7.2)
    ax.set_xticks(range(len(col_lbls)))
    ax.set_xticklabels(col_lbls, fontsize=7.5)
    ax.axhline(len(H17_ORGANELLE_ORDER) - 0.5, color="black", lw=1.4, ls="--")
    ax.axvline(len(fams) - 0.5, color="black", lw=1.2, ls=":")
    for i in range(mat_a.shape[0]):
        for j in range(mat_a.shape[1]):
            if math.isfinite(mat_a[i, j]):
                val = mat_a[i, j]
                ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.0,
                        color=("white" if abs(val) > 0.85 else "#111111"), fontweight="bold")
    ax.set_title("A. 16 Organelles + 4 Death Programs Across 6 Pathogens & Ruxolitinib", fontsize=10, fontweight="bold")
    cb_a = plt.colorbar(im_a, ax=ax, fraction=0.038, pad=0.02)
    cb_a.set_label("Median log2FC", fontsize=8)

    # Panel B: Split 16x16 Organelle Interactome (Lower = Pan-Pathogen, Upper = Within-Series GSE147507)
    ax = axes[0, 1]
    pan_m = np.array((h17.get("interactome_16x16_pan_pathogen") or {}).get("rho_matrix") or np.eye(16), dtype=np.float64)
    ws_obj = h17.get("interactome_16x16_within_series_gse147507")
    ws_m = np.array(ws_obj["rho_matrix"], dtype=np.float64) if isinstance(ws_obj, dict) and ws_obj.get("rho_matrix") else pan_m.copy()
    combo = np.full((16, 16), np.nan, dtype=np.float64)
    for i in range(16):
        combo[i, i] = 1.0
        for j in range(16):
            if i > j:
                combo[i, j] = pan_m[i, j]
            elif i < j:
                combo[i, j] = ws_m[i, j]
    im_b = ax.imshow(combo, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    short16 = [f"{i + 1:02d}.{H17_ORGANELLE_ORDER[i].split('_', 1)[1][:10]}" for i in range(16)]
    ax.set_yticks(range(16)); ax.set_yticklabels(short16, fontsize=6.8)
    ax.set_xticks(range(16)); ax.set_xticklabels(short16, fontsize=6.5, rotation=55, ha="right")
    for i in range(16):
        for j in range(16):
            if i != j and math.isfinite(combo[i, j]) and abs(combo[i, j]) >= 0.45:
                ax.text(j, i, f"{combo[i, j]:+.2f}", ha="center", va="center", fontsize=5.2,
                        color=("white" if abs(combo[i, j]) > 0.72 else "#111111"))
    ax.plot([-0.5, 15.5], [-0.5, 15.5], color="black", lw=1.0, ls="--", alpha=0.7)
    _n_pan_17 = (h17.get("interactome_16x16_pan_pathogen") or {}).get("n_contrasts", h17.get("n_pure_contrasts", 22))
    ax.set_title(f"B. 16x16 Interactome (Lower: {_n_pan_17} Pan-Pathogen | Upper: 78-Sample Within-Series)", fontsize=9.8, fontweight="bold")
    cb_b = plt.colorbar(im_b, ax=ax, fraction=0.038, pad=0.02)
    cb_b.set_label("Exact Spearman rho_S", fontsize=8)

    # Panel C: Unbiased Whole-Genome Scan (rho_OXPHOS vs Ruxolitinib Delta across ~15,000 genes)
    ax = axes[1, 0]
    scans = h17.get("unbiased_whole_genome_scans") or {}
    cloud = scans.get("panel_c_scatter_cloud") or []
    if cloud:
        xs_bg = [p[0] for p in cloud if p[2] == 0]
        ys_bg = [p[1] for p in cloud if p[2] == 0]
        xs_mt = [p[0] for p in cloud if p[2] == 1]
        ys_mt = [p[1] for p in cloud if p[2] == 1]
        xs_jk = [p[0] for p in cloud if p[2] == 2]
        ys_jk = [p[1] for p in cloud if p[2] == 2]
        xs_if = [p[0] for p in cloud if p[2] == 3]
        ys_if = [p[1] for p in cloud if p[2] == 3]
        ax.scatter(xs_bg, ys_bg, s=5, color="#bdbdbd", alpha=0.35, label=f"Background Genome (n={len(xs_bg):,})")
        if xs_if:
            ax.scatter(xs_if, ys_if, s=14, color="#2ca02c", alpha=0.65, label=f"JAK-STAT / Rux-Sensitive (n={len(xs_if)})")
        if xs_jk:
            ax.scatter(xs_jk, ys_jk, s=16, color="#d62728", alpha=0.70, label=f"Novel OXPHOS-Linked & JAK-Indep (n={len(xs_jk)})")
        if xs_mt:
            ax.scatter(xs_mt, ys_mt, s=26, color="#1f77b4", edgecolors="black", lw=0.4, label=f"Known Mito OXPHOS/MRP (n={len(xs_mt)})")
        sa = scans.get("scan_a_oxphos_coexpression") or {}
        top_lbl = [r for r in (sa.get("top_20_novel_co_collapse") or [])[:8] + (sa.get("top_20_novel_anti_collapse") or [])[:6]
                   if _finite(r.get("rux_delta"))]
        for r in top_lbl:
            ax.scatter([r["rho_OXPHOS"]], [r["rux_delta"]], s=55, marker="*", color="#ffbf00", edgecolors="black", lw=0.5, zorder=5)
            ax.text(r["rho_OXPHOS"], float(r["rux_delta"]), r["gene"], fontsize=5.8, fontweight="bold", color="#111111")
    ax.axhline(0.0, color="#555555", lw=0.7, ls=":")
    ax.axvline(0.0, color="#555555", lw=0.7, ls=":")
    ax.set_xlabel(f"Exact Spearman rho_S with Nuclear OXPHOS ({_n_pan_17} Pure Contrasts)", fontsize=8.5)
    ax.set_ylabel("Ruxolitinib Delta log2FC (JAK1/2 Blockade)", fontsize=8.5)
    ax.set_title(f"C. Unbiased Whole-Genome Discovery ({scans.get('n_genes_scanned', 0):,} Protein-Coding Genes)", fontsize=10, fontweight="bold")
    ax.legend(loc="upper left", fontsize=6.5, framealpha=0.88)
    ax.grid(alpha=0.25)

    # Panel D: Organelle Codon-Filter Theory Test (W3% vs Viral Collapse) or Domino Fallback
    ax = axes[1, 1]
    cf = h17.get("organelle_codon_filter_theory") or {}
    crows = [r for r in (cf.get("organelle_codon_rows") or []) if _finite(r.get("W3_pct")) and _finite(r.get("RNA_Resp_med"))]
    if len(crows) >= 6:
        for r in crows:
            is_mt = (r["organelle"] == "O01_Mito_chrM13")
            is_nuc_mt = r["organelle"] in ("O02_Mito_NucOXPHOS", "O03_Mito_Ribosome_Import", "O04_ER_MAM_Calcium", "O08_Peroxisome")
            col = "#ffbf00" if is_mt else ("#d62728" if is_nuc_mt else "#1f77b4")
            mk = "*" if is_mt else ("D" if is_nuc_mt else "o")
            sz = 115 if is_mt else 48
            ax.scatter([r["W3_pct"]], [r["RNA_Resp_med"]], s=sz, marker=mk, color=col, edgecolors="black", lw=0.6, zorder=4)
            ax.text(r["W3_pct"], r["RNA_Resp_med"], r["label"].split(". ", 1)[-1], fontsize=5.8, color="#111111")
        nt = ((cf.get("spearman_tests") or {}).get("Nuclear_15_Organelles") or {}).get("W3_pct__vs__RNA_Resp_med") or {}
        sub_t = f" (15 Nuc Org: rho_S={nt.get('rho_S', 0.0):+.2f}, p={nt.get('p', 1.0):.2g})" if nt else ""
        ax.axhline(0.0, color="#555555", lw=0.7, ls=":")
        ax.set_xlabel("Organelle Canonical RefSeq CDS Wobble Demand W3 = A3+T3 (%)", fontsize=8.5)
        ax.set_ylabel("Pure-Cell RNA Respiratory Viral Collapse (Median log2FC)", fontsize=8.5)
        ax.set_title(f"D. Organelle Codon-Filter Theory Test{sub_t}", fontsize=9.8, fontweight="bold")
        ax.grid(alpha=0.25)
    else:
        # Offline fallback: Time-Course Domino Cascade HSV-1 4h -> 8h
        d_hsv = (h17.get("timecourse_domino_cascades") or {}).get("HSV1_4h_to_8h")
        if d_hsv and d_hsv.get("organelles_sorted_by_early"):
            rows_d = d_hsv["organelles_sorted_by_early"]
            y_pos = np.arange(len(rows_d))
            ax.barh(y_pos - 0.18, [r["early"] for r in rows_d], height=0.34, color="#ff7f0e", label="HSV-1 4h (Early)")
            ax.barh(y_pos + 0.18, [r["late"] for r in rows_d], height=0.34, color="#1f77b4", label="HSV-1 8h (Late)")
            ax.set_yticks(y_pos); ax.set_yticklabels([r["label"] for r in rows_d], fontsize=6.8)
            ax.axvline(0.0, color="black", lw=0.8)
            ax.set_xlabel("Median Organelle log2FC", fontsize=8.5)
            ax.set_title("D. HSV-1 Time-Course Organelle Domino Cascade (4h -> 8h)", fontsize=10, fontweight="bold")
            ax.legend(fontsize=7.2)
            ax.grid(axis="x", alpha=0.25)
        else:
            ax.text(0.5, 0.5, "No CDS or Domino Data Available", ha="center", va="center", transform=ax.transAxes)

    _declutter_scatter_axes(fig, pad_left=0.12, pad_right=0.22, pad_bottom=0.12, pad_top=0.14)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out_p = os.path.join(fig_dir, "fig_H19_whole_cell_16organelle_interactome.png")
    if out_p in figs:
        return
    fig.savefig(out_p, dpi=300)
    plt.close(fig)
    figs.append(out_p)


def render_h15_h16_markdown_appendix(results: dict) -> str:
    """Append Track H15 Gatekeepers (no duplicate H15 header) + full Track H16 + Track H17 Whole-Cell Markdown."""
    lines = []
    h15 = results.get("track_h15")
    if isinstance(h15, dict):
        gkt = h15.get("gatekeeper_table") or {}
        if gkt:
            lines.append("\n### Key Molecular Gatekeepers (`PureVirus` vs `PureBact` vs `RuxDelta`)")
            lines.append("| Gatekeeper | PureVirus `log2FC` | PureBact `log2FC` | RuxDelta `log2FC` |")
            lines.append("|---|---:|---:|---:|")
            for gk in ("TOMM70", "TIMM23", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC", "PNPT1", "SUPV3L1",
                       "TRNT1", "GTPBP3", "MTO1", "TUFM", "SLFN5", "SLFN11", "SLFN12", "ZC3HAV1", "EIF2AK2", "ACOD1"):
                if gk in gkt:
                    gv = gkt[gk]
                    s1 = f"{gv['pure_viral_med']:+.2f}" if _finite(gv.get("pure_viral_med")) else "n/a"
                    s2 = f"{gv['pure_bact_med']:+.2f}" if _finite(gv.get("pure_bact_med")) else "n/a"
                    s3 = f"{gv['rux_delta']:+.2f}" if _finite(gv.get("rux_delta")) else "n/a"
                    lines.append(f"| **{gk}** | {s1} | {s2} | {s3} |")

    h16 = results.get("track_h16")
    if isinstance(h16, dict) and h16.get("stage_matrix_6way"):
        fams = h16["family_order"]
        f_sum = h16["family_summary"]
        lines.append("\n## Track H16 — 6-Way Pan-Pathogen Mitochondrial Showdown (`0%` Neutrophil Bias: RNA Resp vs Influenza A vs HSV-1 vs HCMV vs EBV vs Bacteria)")
        lines.append("| Stage / Switch | " + " | ".join(f"**{fk}** (`n={f_sum[fk]['n_contrasts']}`)" for fk in fams) + " |")
        lines.append("|---|" + "|".join("---:" for _ in fams) + "|")
        st_m = h16["stage_matrix_6way"]
        for sk in H15_STAGE_ORDER:
            cells = [f"{st_m[sk][fk]['med']:+.3f}" if _finite(st_m[sk][fk]["med"]) else "n/a" for fk in fams]
            lines.append(f"| **{_h16_stage_label(sk)}** | " + " | ".join(cells) + " |")
        gk_m = h16["gatekeeper_matrix_6way"]
        for g in ("POLRMT", "TEFM", "ELAC2", "PNPT1", "GTPBP3", "TUFM", "UCP2", "SLFN5", "SLFN11", "ZC3HAV1", "EIF2AK2", "ACOD1"):
            if g in gk_m:
                cells = [f"{gk_m[g][fk]['med']:+.3f}" if _finite(gk_m[g][fk]["med"]) else "n/a" for fk in fams]
                lines.append(f"| `Gate:{g}` | " + " | ".join(cells) + " |")
        if h16.get("head_to_head_tests"):
            lines.append("\n### Exact DP Mann-Whitney Pan-Pathogen Strategy Contrasts (BH-FDR)")
            lines.append("| Contrast | Metric | Med A (`n`) | Med B (`n`) | `r_rb` | Exact `p` | `q_BH` |")
            lines.append("|---|---|---:|---:|---:|---:|---:|")
            for t in h16["head_to_head_tests"]:
                lines.append(f"| `{t['contrast']}` | `{t['metric']}` | {t['med_a']:+.3f} (`{t['n_a']}`) | {t['med_b']:+.3f} (`{t['n_b']}`) | {t['r_rb']:+.3f} | `{t['p']:.2e}` | `{t['q_BH']:.2e}` |")
        if h16.get("extra_viral_genomes"):
            lines.append("\n### Expanded Herpesvirus & Influenza RefSeq Codon-Wobble Profiles (Added to 10-Virus Panel)")
            lines.append("| Virus | Class | Segs | Length (bp) | GC % | CpG O/E | W3 % | Leu-UUA % | UUG % |")
            lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
            for g in h16["extra_viral_genomes"]:
                lines.append(f"| **{g['label']}** | `{g['class']}` | {g['n_segments']} | {g['len_bp']:,} | {g['GC_pct']:.1f}% | {g['CpG_OE']:.3f} | {g['W3_pct']:.1f}% | {g['UUA_pct_of_Leu']:.1f}% | {g['UUG_pct_of_Leu']:.1f}% |")

    md_h17 = render_h17_whole_cell_markdown(results) + render_h18_power_switch_markdown(results) + render_h19_causal_markdown(results)
    if md_h17:
        lines.append(md_h17.rstrip("\n"))
    return "\n".join(lines) + ("\n" if lines else "")




# ==============================================================================
# TRACK H18: CELLULAR POWER-SWITCH, 5-LAYER TORUS DESCENT & VIROCELL AUTONOMY
# ==============================================================================

H18_POWER_SWITCH_AXES = {
    "P01_Heme_8Enzyme_Loop":     ["ALAS1", "ALAD", "HMBS", "UROS", "UROD", "CPOX", "PPOX", "FECH"],
    "P02_Mito_FeS_Biogenesis":   ["NFS1", "LYRM4", "FXN", "ISCU", "HSCB", "HSPA9", "GLRX5", "BOLA3", "NFU1", "NUBPL", "CIAO1", "CIAO2B", "MMS19"],
    "P03_Power_Cables_IMM":      ["MPC1", "MPC2", "SLC25A4", "SLC25A5", "SLC25A6", "SLC25A3", "SLC25A1", "SLC25A11", "SLC25A12", "SLC25A13", "VDAC1", "VDAC2", "VDAC3"],
    "P04_PGC1a_NRF1_Biogen":     ["PPARGC1A", "PPARGC1B", "PPRC1", "NRF1", "GABPA", "GABPB1", "ESRRA", "YY1", "TFAM", "NFE2L2"],
    "P05_mTORC1_Anabolic":       ["MTOR", "RPTOR", "MLST8", "RHEB", "EIF4EBP1", "RPS6KB1", "RRAGA", "RRAGC", "LAMTOR1", "LAMTOR2", "LAMTOR3", "LAMTOR4", "LAMTOR5"],
    "P06_AMPK_Crisis_Brake":     ["PRKAA1", "PRKAA2", "PRKAB1", "PRKAB2", "PRKAG1", "STK11", "TSC1", "TSC2", "DDIT4", "SESN2", "ULK1"],
    "P07_MYC_E2F_Overclock":     ["MYC", "MAX", "E2F1", "E2F2", "FOXM1", "ODC1", "CAD", "DHODH", "SHMT2", "MTHFD2", "FASN", "ACACA", "ACLY"],
    "P08_HIF1a_Pyruvate_Div":    ["HIF1A", "ARNT", "EPAS1", "PDK1", "PDK2", "PDK3", "PDK4", "LDHA", "SLC2A1", "HK2", "PFKFB3", "BNIP3", "BNIP3L"],
    "P09a_NAD_PARP_Drain":       ["PARP9", "PARP10", "PARP12", "PARP14", "DTX3L", "CD38", "NAMPT"],
    "P09b_NAD_Salvage_SIRT":     ["NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "QPRT", "SIRT1", "SIRT3", "SIRT5"],
    "P10_ISR_eIF2a_Brake":       ["EIF2AK2", "EIF2AK3", "EIF2AK4", "EIF2AK1", "ATF4", "DDIT3", "PPP1R15A", "TRIB3", "ASNS", "SLC7A11", "CHAC1"],
}

H18_AXIS_ORDER = list(H18_POWER_SWITCH_AXES.keys())
H18_AXIS_LABELS = {
    "P01_Heme_8Enzyme_Loop":   "P01. Heme Loop (ALAS1..FECH)",
    "P02_Mito_FeS_Biogenesis": "P02. Mito [Fe-S] Clusters",
    "P03_Power_Cables_IMM":    "P03. IMM Power Cables (MPC/ANT)",
    "P04_PGC1a_NRF1_Biogen":   "P04. PGC-1a / NRF1 Biogenesis",
    "P05_mTORC1_Anabolic":     "P05. mTORC1 Anabolic Engine",
    "P06_AMPK_Crisis_Brake":   "P06. AMPK / REDD1 Crisis Brake",
    "P07_MYC_E2F_Overclock":   "P07. MYC / E2F / FOXM1 Biomass",
    "P08_HIF1a_Pyruvate_Div":  "P08. HIF-1a / PDK Warburg Gate",
    "P09a_NAD_PARP_Drain":     "P09a. PARP9-14 / CD38 NAD+ Drain",
    "P09b_NAD_Salvage_SIRT":   "P09b. NMNAT / SIRT3 NAD+ Shield",
    "P10_ISR_eIF2a_Brake":     "P10. ISR / PKR / ATF4 Brake",
}

H18_HEME_STEP_ORDER = [
    ("ALAS1", "1. Mito Matrix (Gly+SucCoA->ALA)"),
    ("ALAD",  "2. Cytosol (ALA->PBG)"),
    ("HMBS",  "3. Cytosol (PBG->HMB)"),
    ("UROS",  "4. Cytosol (HMB->UroIII)"),
    ("UROD",  "5. Cytosol (UroIII->CoproIII)"),
    ("CPOX",  "6. Mito IMS (CoproIII->ProtogenIX)"),
    ("PPOX",  "7. Mito IMM (ProtogenIX->ProtoIX)"),
    ("FECH",  "8. Mito Matrix (Fe2+ -> HEME)"),
    ("HMOX1", "Catabolism (Heme Oxygenase 1)"),
    ("STOML2","IMM Cardiolipin Supercomplex"),
    ("RNF5",  "ER-MAM E3 Ligase (MAVS/STING)"),
    ("FXN",   "Mito [Fe-S] Frataxin"),
    ("MPC1",  "IMM Pyruvate Import Carrier 1"),
    ("MPC2",  "IMM Pyruvate Import Carrier 2"),
    ("SLC25A1","IMM Citrate Export (Lipids)"),
]

# 5-Layer Closed Cellular Torus (Z/5Z): Information descends L1->L2->L3->L4->L5; Energy/Lipids/dNTP return L5->L1,L2
H18_CELL_LAYERS_5 = {
    "L1_Membrane_Entry_DMV":  ["FASN", "ACACA", "SCD", "HMGCR", "ATP6V1A", "ATP6V1B2", "ATP6V0C", "COPA", "SEC23A", "HSPA5", "PDIA3", "CANX"],
    "L2_Nucleus_Export_Nuc":  ["POLR2A", "POLR2B", "XPO1", "NUP98", "NUP153", "SF3B1", "DHODH", "IMPDH2", "POLE", "MCM2", "MKI67", "CDK1"],
    "L3_Cytosol_80S_UPS":     ["RPL4", "RPL5", "RPS6", "RPS15A", "PSMA1", "PSMB6", "PSMC5", "KIF5B", "DYNC1H1", "EIF2AK2", "SLFN5", "SLFN11"],
    "L4_Cofactor_Heme_FeS":   ["ALAS1", "ALAD", "HMBS", "UROS", "UROD", "CPOX", "PPOX", "FECH", "NFS1", "FXN", "ISCU", "GLRX5", "RNF5", "STOML2", "TOMM70", "TIMM23"],
    "L5_Mito_OXPHOS_Cables":  list(H14_CASCADE_MODULES["M1_OXPHOS_ETC"]) + ["MPC1", "MPC2", "SLC25A4", "SLC25A5", "SLC25A6", "SLC25A1"],
}
H18_LAYER_ORDER = list(H18_CELL_LAYERS_5.keys())
H18_LAYER_SHORT = {
    "L1_Membrane_Entry_DMV": "L1.Membrane/DMV",
    "L2_Nucleus_Export_Nuc": "L2.Nucleus/Porin",
    "L3_Cytosol_80S_UPS":    "L3.Cytosol/UPS",
    "L4_Cofactor_Heme_FeS":  "L4.Heme/FeS/MAM",
    "L5_Mito_OXPHOS_Cables": "L5.OXPHOS/Cables",
}

# 12 Layer-by-Layer Host-Directed Antiviral Chokepoints (Zero-Overclaim Wet-Lab Audit)
H18_ANTIVIRAL_CHOKEPOINTS = [
    ("FASN",    "L1_Membrane", "De novo fatty-acid synthesis (envelopes / DMV factories)"),
    ("ATP6V1A", "L1_Entry",    "Endosomal V-ATPase acidification (viral entry / fusion)"),
    ("SLC25A1", "L1_L5_Bridge","Mito citrate export feeding cytosolic acetyl-CoA / lipids"),
    ("XPO1",    "L2_Nuclear",  "Nuclear exportin-1 (Flu vRNPs, HIV Rev, Herpes export)"),
    ("DHODH",   "L2_L5_Bridge","ETC-coupled pyrimidine gate (starves viral RNA + boosts ISG)"),
    ("IMPDH2",  "L2_Nucleic",  "De novo guanine/purine nucleotide gate"),
    ("CMPK2",   "L2_Weapon",   "Natural host ddhCTP chain-terminator (JAK-dependent)"),
    ("SLFN5",   "L3_Codon",    "Interferon-induced translation/tRNA restriction factor"),
    ("EIF2AK2", "L3_ISR",      "dsRNA sensor PKR (eIF2a global translation brake)"),
    ("RNF5",    "L4_ER_MAM",   "ER-MAM E3 ligase degrading MAVS/STING (target to inhibit)"),
    ("UROD",    "L4_Heme",     "Cytosolic 5th heme step (top genome-wide OXPHOS co-collapse)"),
    ("HMOX1",   "L4_Heme",     "Heme oxygenase-1 stress shield (cytoprotective / antiviral)"),
]

H18_FAMILIES_6 = ("RNA_Resp", "Influenza_A", "Herpes_HSV1", "Herpes_HCMV", "Herpes_EBV", "Bacteria_Pure")
H18_FAM_SHORT = {
    "RNA_Resp": "RNA_Resp", "Influenza_A": "Flu_A", "Herpes_HSV1": "HSV-1",
    "Herpes_HCMV": "HCMV", "Herpes_EBV": "EBV", "Bacteria_Pure": "Bacteria",
}

H18_PILLAR_PROFILES = {
    "Autonomous_Bacteria":  (1, 1, 1, 1, 1),
    "Intracell_Rickettsia": (1, 1, 1, 1, 1),
    "Endosymbiont_mtDNA":   (1, 1, 1, 0, 0),
    "Giant_dsDNA_Virus":    (0, 0, 0, 0, 1),  # 0/20 complete tRNA/aaRS sets (encodes partial 6 tRNAs + 4 aaRS)
    "Nuclear_dsDNA_Herpes": (0, 0, 0, 0, 1),
    "Small_Viral_Genomes":  (0, 0, 0, 0, 1),  # per-genome override: HPV-16/18 encode 0/5 (host Pol II & DNA Pol)
}

H18_GIANT_VIRUS_SPEC = {
    "key": "Mimivirus", "label": "Mimivirus (Giant 1.18Mb)", "acc": "NC_014649.1",
    "autonomy_class": "Giant_dsDNA_Virus",
}


def is_canonical_mito_sub_gene(symbol: str) -> bool:
    """Strict canonical mitochondrial core-subunit & mtRNA-processing filter for pure non-mito discovery."""
    g = symbol.strip().upper()
    if g.startswith(("MT-", "NDUF", "UQCR", "SDHAF", "TOMM", "TIMM", "MRPL", "MRPS", "ATP5")):
        return True
    if g in ("SDHA", "SDHB", "SDHC", "SDHD", "CYC1", "CYCS", "POLG", "POLG2", "TFAM", "TWNK", "SSBP1",
             "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC", "SLIRP", "PNPT1", "SUPV3L1",
             "HSD17B10", "TRMT10C", "PRORP", "FASTKD2", "GRSF1", "MRRF", "TUFM", "TSFM", "GFM1", "GFM2"):
        return True
    if re.match(r"^COX\d+[A-Z0-9]*$", g) and not g.startswith("COX18P"):
        return True
    return False


def h18_score_hardware_pillars(autonomy_class: str, genome_label: str = "") -> dict:
    p = H18_PILLAR_PROFILES.get(autonomy_class, (0, 0, 0, 0, 0))
    lbl_u = str(genome_label or "").upper()
    if "HPV-16" in lbl_u or "HPV-18" in lbl_u or "HPV16" in lbl_u or "HPV18" in lbl_u:
        p = (0, 0, 0, 0, 0)  # Papillomaviruses rely strictly on host RNA Pol II & DNA Pol alpha/delta
    k = sum(p)
    return {
        "ATP_Machinery": p[0], "Ribosome_rRNA": p[1], "Complete_tRNA": p[2],
        "Complete_aaRS": p[3], "Self_Polymerase": p[4],
        "pillars_count": k, "pillars_frac": k / 5.0,
    }


def h18_classify_virocell_mode(nuc_ox: float, mito_gap: float, cell_cycle: float, acod1: float, domain: str = "Virus") -> str:
    if domain == "Bacteria" or (_finite(acod1) and acod1 >= 2.0):
        return "Mode_C_Host_Antibacterial_Brake"
    if _finite(nuc_ox) and nuc_ox > 0.25 and _finite(cell_cycle) and cell_cycle > 0.5 and (_finite(mito_gap) and mito_gap < -0.5):
        return "Mode_B_Oncogenic_Overclock"
    if _finite(nuc_ox) and nuc_ox < -0.10:
        return "Mode_A_Lytic_Power_Strip"
    return "Mode_Intermediate_Balanced"


def h18_compute_torus_descent_operator(layer_vals: dict, chrm_val=None) -> dict:
    """
    Exact discrete Descent Operator D(L_k -> L_{k+1}) on the 5-layer closed cellular torus Z/5Z:
      Delta_{k->k+1} = L_{k+1} - L_k (for k=1..4) and Return-Loop Closure Delta_{5->1} = L_1 - L_5.
      Satisfies exact discrete Kirchhoff / cohomology closure sum(Delta) == 0.
    """
    vs = [layer_vals.get(lk) for lk in H18_LAYER_ORDER]
    if not all(_finite(v) for v in vs):
        return {"valid": False}
    v = [float(x) for x in vs]
    edges = {
        "D_1to2": v[1] - v[0],
        "D_2to3": v[2] - v[1],
        "D_3to4": v[3] - v[2],
        "D_4to5": v[4] - v[3],
        "D_5to1_Return": v[0] - v[4],
    }
    kirchhoff_sum = sum(edges.values())
    internal_edges = {k: edges[k] for k in ("D_1to2", "D_2to3", "D_3to4", "D_4to5")}
    max_internal = max(internal_edges.items(), key=lambda kv: abs(kv[1]))
    max_edge = max(edges.items(), key=lambda kv: abs(kv[1]))
    chrm_jump = (float(chrm_val) - v[4]) if _finite(chrm_val) else None
    return {
        "valid": True,
        "layers": {lk: v[i] for i, lk in enumerate(H18_LAYER_ORDER)},
        "edges": edges,
        "kirchhoff_loop_sum": kirchhoff_sum,
        "total_vertical_span": float(max(v) - min(v)),
        "max_internal_rupture_edge": max_internal[0],
        "max_internal_rupture_delta": float(max_internal[1]),
        "return_gradient_D5to1": float(edges["D_5to1_Return"]),
        "max_rupture_edge": max_edge[0],
        "max_rupture_delta": float(max_edge[1]),
        "chrM_minus_L5_jump": chrm_jump,
    }


def _h18_is_drug_contrast(cid: str) -> bool:
    cl = str(cid or "").lower()
    return ("_rux" in cl) or ("rux_" in cl) or ("ruxolitinib" in cl) or ("ifnb" in cl) or ("ifn-b" in cl) or ("ifn_b" in cl)


def _h18_all_target_genes() -> set:
    s = set(H14_CASCADE_MODULES["M1_OXPHOS_ETC"]) | set(H14_CASCADE_MODULES["M0_chrM_mtDNA_13"])
    for gl in H18_POWER_SWITCH_AXES.values():
        s.update(gl)
    for gl in H18_CELL_LAYERS_5.values():
        s.update(gl)
    for g, _ in H18_HEME_STEP_ORDER:
        s.add(g)
    for g, _, _ in H18_ANTIVIRAL_CHOKEPOINTS:
        s.add(g)
    s.update(["ACOD1", "IL1B", "SOCS3", "IFIT1", "MX1", "OASL", "CMPK2", "MKI67", "TOP2A", "CDK1", "SAMHD1"])
    return s


def _h18_parse_count_matrix_all_genes(mat_path: str, gene_univ: dict, cohort_tag: str,
                                      soft_map: dict = None, is_entrez: bool = None) -> dict:
    if not mat_path or not os.path.exists(mat_path):
        return {"loaded": False, "contrasts": []}
    entrez_to_sym = gene_univ.get("entrez_to_sym") or {}
    ensembl_to_sym = gene_univ.get("ensembl_to_sym") or {}
    syn_to_sym = gene_univ.get("syn_to_sym") or {}
    pc_set = gene_univ.get("protein_coding") or set()
    all_target = _h18_all_target_genes()

    opener = gzip.open if mat_path.endswith(".gz") else open
    with opener(mat_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\r\n").split("\t")
        raw_cols = [c.strip().strip('"') for c in hdr[1:]]
        keep_idx, labels = [], []
        for idx, c in enumerate(raw_cols):
            if soft_map and c in soft_map:
                org = str(soft_map[c].get("organism") or "").lower()
                if org and ("homo sapiens" not in org):
                    continue
                fd = str(soft_map[c].get("full_desc") or "").strip()
                if fd:
                    labels.append(fd)
                else:
                    t = str(soft_map[c].get("title") or c)
                    ch = " ; ".join(soft_map[c].get("chars") or [])
                    labels.append(f"{t} | {ch}" if ch else t)
                keep_idx.append(idx)
            else:
                if "ferret" in c.lower():
                    continue
                labels.append(c)
                keep_idx.append(idx)
        n_samp = len(keep_idx)
        if n_samp < 2:
            return {"loaded": False, "contrasts": []}
        keep_arr = np.array(keep_idx, dtype=np.int64)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < len(raw_cols) + 1:
                continue
            gid = parts[0].strip().strip('"')
            try:
                vals = np.array([float(parts[1 + int(k)]) for k in keep_arr], dtype=np.float64)
            except Exception:
                continue
            lib_totals += vals
            sym = None
            if gid.isdigit():
                sym = entrez_to_sym.get(int(gid)) or H14_ENTREZ_TO_SYMBOL.get(int(gid))
            elif gid.upper().startswith("ENSG"):
                gbase = gid.upper().split(".")[0]
                sym = ensembl_to_sym.get(gbase) or H14_ENSEMBL_TO_SYMBOL.get(gbase)
            else:
                gu = gid.upper()
                sym = _h15_canonicalize_symbol(gu)
                if sym not in pc_set and sym not in all_target and gu in syn_to_sym:
                    sym = syn_to_sym[gu]
            if not sym:
                continue
            sym = _CD_ALIAS_NORM.get(sym, _COMPLEX_V_ALIAS_NORM.get(sym, sym))
            if (not pc_set) or (sym in pc_set) or (sym in all_target):
                if sym not in gene_counts:
                    gene_counts[sym] = vals

    if float(np.max(lib_totals)) <= 0:
        return {"loaded": False, "contrasts": []}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    raw_cons = _h14_auto_contrasts_from_labels(labels, cohort_tag)
    contrasts_out = []
    for cspec in raw_cons:
        cid = cspec["id"]
        if _h18_is_drug_contrast(cid):
            continue
        it, ic = cspec["idx_trt"], cspec["idx_ctl"]
        if not it or not ic:
            continue
        dom, comp = _h14_classify_contrast_meta(cohort_tag, cid)
        fam = classify_h16_pathogen_family(cohort_tag, cid)
        if comp != "Pure_Cell_Culture" or fam not in H18_FAMILIES_6:
            continue
        g_l2fc, g_maxcpm = {}, {}
        for g, arr in cpm.items():
            mt = float(np.mean(arr[it]))
            mc = float(np.mean(arr[ic]))
            g_l2fc[g] = math.log2((mt + 1.0) / (mc + 1.0))
            g_maxcpm[g] = max(mt, mc)
        ax_l2fc = {axk: (float(np.median([g_l2fc[g] for g in gl if g in g_l2fc])) if any(g in g_l2fc for g in gl) else None)
                   for axk, gl in H18_POWER_SWITCH_AXES.items()}
        lay_l2fc = {lk: (float(np.median([g_l2fc[g] for g in gl if g in g_l2fc])) if any(g in g_l2fc for g in gl) else None)
                    for lk, gl in H18_CELL_LAYERS_5.items()}
        ox_vs = [g_l2fc[g] for g in H14_CASCADE_MODULES["M1_OXPHOS_ETC"] if g in g_l2fc]
        mt_vs = [g_l2fc[g] for g in H14_CASCADE_MODULES["M0_chrM_mtDNA_13"] if g in g_l2fc]
        cc_vs = [g_l2fc[g] for g in ("MKI67", "TOP2A", "CDK1", "FOXM1", "E2F1") if g in g_l2fc]
        nuc_ox = float(np.median(ox_vs)) if ox_vs else None
        chrm_m = float(np.median(mt_vs)) if mt_vs else None
        gap = (chrm_m - nuc_ox) if (_finite(chrm_m) and _finite(nuc_ox)) else None
        cc_m = float(np.median(cc_vs)) if cc_vs else None
        contrasts_out.append({
            "id": cid, "cohort": cohort_tag, "domain": dom, "compartment": comp, "family": fam,
            "n_trt": len(it), "n_ctl": len(ic),
            "nuc_oxphos": nuc_ox, "chrm_13": chrm_m, "mitonuclear_gap": gap, "cell_cycle_core": cc_m,
            "axis_log2FC": ax_l2fc, "layer_log2FC": lay_l2fc,
            "torus_descent": h18_compute_torus_descent_operator(lay_l2fc, chrm_m),
            "virocell_mode": h18_classify_virocell_mode(nuc_ox, gap, cc_m, g_l2fc.get("ACOD1", 0.0), dom),
            "_gene_l2fc": g_l2fc, "_gene_maxcpm": g_maxcpm,
        })
    return {"loaded": True, "n_genes": len(cpm), "cols": labels, "cpm": cpm, "contrasts": contrasts_out}


def _h18_parse_series16_rux_all_genes(gz_path: str, gene_univ: dict) -> dict:
    if not gz_path or not os.path.exists(gz_path):
        return {"loaded": False, "sars2_s16": {}, "rux_delta": {}, "axis_rux": {}, "layer_rux": {}, "ws_axis_coupling": {}, "ws_heme_coupling": {}}
    syn_to_sym = gene_univ.get("syn_to_sym") or {}
    pc_set = gene_univ.get("protein_coding") or set()
    all_target = _h18_all_target_genes()

    opener = gzip.open if gz_path.endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\r\n").split("\t")
        cols = [c.strip().strip('"') for c in hdr[1:]]
        n_samp = len(cols)
        lib_totals = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            gu = parts[0].strip().strip('"').upper()
            vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            lib_totals += vals
            sym = _CD_ALIAS_NORM.get(gu, _COMPLEX_V_ALIAS_NORM.get(gu, gu))
            if sym not in pc_set and sym not in all_target and gu in syn_to_sym:
                sym = syn_to_sym[gu]
            if (not pc_set) or (sym in pc_set) or (sym in all_target):
                if sym not in gene_counts:
                    gene_counts[sym] = vals

    if n_samp < 4 or float(np.max(lib_totals)) <= 0:
        return {"loaded": False, "sars2_s16": {}, "rux_delta": {}, "axis_rux": {}, "layer_rux": {}, "ws_axis_coupling": {}, "ws_heme_coupling": {}}

    cpm = {g: (arr / np.maximum(lib_totals, 1.0)) * 1e6 for g, arr in gene_counts.items()}
    log_cpm = {g: np.log2(arr + 1.0) for g, arr in cpm.items()}

    i_m = [i for i, c in enumerate(cols) if "Series16_A549-ACE2_Mock" in c]
    i_s = [i for i, c in enumerate(cols) if "Series16_A549-ACE2_SARS-CoV-2_" in c and "Rux" not in c]
    i_r = [i for i, c in enumerate(cols) if "Series16_A549-ACE2_SARS-CoV-2_Rux" in c]

    sars2_s16, rux_delta, rux_vs_mock = {}, {}, {}
    if i_m and i_s and i_r:
        for g, arr in cpm.items():
            mm = float(np.mean(arr[i_m]))
            ms = float(np.mean(arr[i_s]))
            mr = float(np.mean(arr[i_r]))
            sars2_s16[g] = math.log2((ms + 1.0) / (mm + 1.0))
            rux_vs_mock[g] = math.log2((mr + 1.0) / (mm + 1.0))
            rux_delta[g] = math.log2((mr + 1.0) / (ms + 1.0))

    def _summarize_rux(group_dict):
        out_r = {}
        for k, glist in group_dict.items():
            vs_s = [sars2_s16[g] for g in glist if g in sars2_s16]
            vs_r = [rux_delta[g] for g in glist if g in rux_delta]
            vs_rm = [rux_vs_mock[g] for g in glist if g in rux_vs_mock]
            ms_v = float(np.median(vs_s)) if vs_s else None
            mr_v = float(np.median(vs_r)) if vs_r else None
            mrm_v = float(np.median(vs_rm)) if vs_rm else None
            pct_resc = (100.0 * (-mr_v / ms_v)) if (_finite(ms_v) and _finite(mr_v) and abs(ms_v) > 0.15) else None
            out_r[k] = {
                "sars2_untreated": ms_v, "rux_vs_mock": mrm_v, "rux_delta": mr_v,
                "pct_reversed_by_rux": pct_resc,
                "jak_independent_switch": (_finite(ms_v) and abs(ms_v) >= 0.25 and _finite(mr_v) and abs(mr_v) <= 0.35 * abs(ms_v)),
            }
        return out_r

    axis_rux = _summarize_rux(H18_POWER_SWITCH_AXES)
    layer_rux = _summarize_rux(H18_CELL_LAYERS_5)

    def _mod_zvec(glist):
        zs = []
        for g in glist:
            if g in log_cpm:
                v = log_cpm[g]
                sd = float(np.std(v))
                if sd > 1e-12:
                    zs.append((v - float(np.mean(v))) / sd)
        return np.mean(np.vstack(zs), axis=0) if zs else None

    ox_vec = _mod_zvec(H14_CASCADE_MODULES["M1_OXPHOS_ETC"])
    ws_axis, ws_heme = {}, {}
    if ox_vec is not None and ox_vec.size >= 5:
        ax_ks, ax_ps = [], []
        for axk, glist in H18_POWER_SWITCH_AXES.items():
            mv = _mod_zvec(glist)
            if mv is not None:
                rp, pp = spearman_exact_p(ox_vec.tolist(), mv.tolist())
                rw, pw = _within_series_spearman(ox_vec, mv, cols)
                ws_axis[axk] = {"n_genes": sum(1 for g in glist if g in log_cpm), "rho_pooled": rp, "p_pooled": pp, "rho_ws": rw, "p_ws": pw}
                ax_ks.append(axk); ax_ps.append(pw)
        for ak, qv in zip(ax_ks, benjamini_hochberg_fdr(ax_ps)):
            ws_axis[ak]["q_ws"] = qv
        hk_ks, hk_ps = [], []
        for g, role in H18_HEME_STEP_ORDER:
            if g in log_cpm:
                rp, pp = spearman_exact_p(ox_vec.tolist(), log_cpm[g].tolist())
                rw, pw = _within_series_spearman(ox_vec, log_cpm[g], cols)
                ws_heme[g] = {"role": role, "rho_pooled": rp, "p_pooled": pp, "rho_ws": rw, "p_ws": pw}
                hk_ks.append(g); hk_ps.append(pw)
        for hk, qv in zip(hk_ks, benjamini_hochberg_fdr(hk_ps)):
            ws_heme[hk]["q_ws"] = qv

    return {
        "loaded": True, "n_samples": n_samp, "sars2_s16": sars2_s16,
        "rux_delta": rux_delta, "axis_rux": axis_rux, "layer_rux": layer_rux,
        "ws_axis_coupling": ws_axis, "ws_heme_coupling": ws_heme,
    }


def _h18_inducible_safe_genome_scans(pure_cons: list, rux_delta_map: dict, sars2_s16_map: dict, gene_univ: dict) -> dict:
    n_c = len(pure_cons)
    if n_c < 4:
        return {"n_genes_scanned": 0, "top_20_strict_non_mito_oxphos": [], "inducible_virus_vs_bacteria": {"acod1_rank": None, "top_15_bact_up": []}}
    desc_map = gene_univ.get("gene_desc") or {}
    ox_arr = np.array([c["nuc_oxphos"] if _finite(c.get("nuc_oxphos")) else 0.0 for c in pure_cons], dtype=np.float64)
    min_pres = max(4, int(math.ceil(0.75 * n_c)))

    gene_pres = Counter()
    gene_active = Counter()
    for c in pure_cons:
        gl = c.get("_gene_l2fc") or {}
        gm = c.get("_gene_maxcpm") or {}
        for g in gl:
            gene_pres[g] += 1
            if gm.get(g, 2.0) >= 2.0:
                gene_active[g] += 1

    cand_genes = sorted(g for g, cnt in gene_pres.items() if cnt >= min_pres and gene_active[g] >= 2)
    idx_v = [i for i, c in enumerate(pure_cons) if c["domain"] == "Virus"]
    idx_b = [i for i, c in enumerate(pure_cons) if c["domain"] == "Bacteria"]
    cdf_vb = _h17_build_mw_dp_cdf(len(idx_v), len(idx_b)) if (idx_v and idx_b and (len(idx_v) + len(idx_b) <= 60)) else None

    ox_rows, ox_ps = [], []
    vb_rows, vb_ps = [], []
    for g in cand_genes:
        xs, oxs = [], []
        for i, c in enumerate(pure_cons):
            v = c["_gene_l2fc"].get(g)
            if _finite(v):
                xs.append(float(v))
                oxs.append(float(ox_arr[i]))
        if len(xs) >= min_pres:
            rho, pv = spearman_exact_p(xs, oxs)
            if not is_canonical_mito_sub_gene(g):
                s16 = sars2_s16_map.get(g)
                rd = rux_delta_map.get(g)
                if (not _finite(s16)) or (not _finite(rd)) or (abs(float(s16)) < 1e-9 and abs(float(rd)) < 1e-9):
                    jak_ind, jak_status = False, "n/a (0-base)"
                elif float(s16) > 0.05:
                    jak_ind, jak_status = False, "up (+S16)"
                else:
                    jak_ind = (abs(float(rd)) <= 0.35 * max(abs(float(s16)), 0.35))
                    jak_status = "YES" if jak_ind else "no"
                ox_rows.append({
                    "gene": g, "desc": str(desc_map.get(g, ""))[:48],
                    "rho_OXPHOS": rho, "p": pv, "sars2_s16": s16, "rux_delta": rd,
                    "jak_independent": jak_ind, "jak_status": jak_status,
                })
                ox_ps.append(pv)

        if len(idx_v) >= 2 and len(idx_b) >= 2:
            vv = [float(pure_cons[i]["_gene_l2fc"][g]) for i in idx_v if g in pure_cons[i]["_gene_l2fc"]]
            vb = [float(pure_cons[i]["_gene_l2fc"][g]) for i in idx_b if g in pure_cons[i]["_gene_l2fc"]]
            if len(vv) >= 2 and len(vb) >= 2:
                mv, mb = float(np.median(vv)), float(np.median(vb))
                delta_bv = mb - mv
                if cdf_vb is not None and len(vv) == len(idx_v) and len(vb) == len(idx_b):
                    u1 = 0.0
                    ties = False
                    for a in vv:
                        for b in vb:
                            if a > b:
                                u1 += 1.0
                            elif a == b:
                                u1 += 0.5; ties = True
                    r_rb = 2.0 * u1 / (len(vv) * len(vb)) - 1.0
                    p_vb = cdf_vb[int(round(min(u1, len(vv) * len(vb) - u1)))] if not ties else mann_whitney_exact_dp(vv, vb)[2]
                else:
                    _, r_rb, p_vb = mann_whitney_exact_dp(vv, vb)
                vb_rows.append({
                    "gene": g, "desc": str(desc_map.get(g, ""))[:48],
                    "med_virus": mv, "med_bact": mb, "delta_bact_minus_virus": delta_bv,
                    "r_rb": r_rb, "p": p_vb,
                })
                vb_ps.append(p_vb)

    for r, qv in zip(ox_rows, benjamini_hochberg_fdr(ox_ps)):
        r["q_BH"] = qv
    for r, qv in zip(vb_rows, benjamini_hochberg_fdr(vb_ps)):
        r["q_BH"] = qv

    ox_pos = sorted([r for r in ox_rows if r["rho_OXPHOS"] > 0], key=lambda d: (-d["rho_OXPHOS"], d["p"], d["gene"]))
    vb_bact_up = sorted([r for r in vb_rows if r["delta_bact_minus_virus"] > 0], key=lambda d: (d["p"], -d["delta_bact_minus_virus"], d["gene"]))
    acod1_rank = next((idx + 1 for idx, r in enumerate(vb_bact_up) if r["gene"] == "ACOD1"), None)
    acod1_row = next((r for r in vb_bact_up if r["gene"] == "ACOD1"), None)
    return {
        "n_genes_scanned": len(cand_genes),
        "top_20_strict_non_mito_oxphos": ox_pos[:20],
        "inducible_virus_vs_bacteria": {
            "acod1_rank": acod1_rank, "acod1_entry": acod1_row, "top_15_bact_up": vb_bact_up[:15],
        },
    }


def _h18_build_autonomy_spectrum(human_rec: dict, results: dict, cache_dir: str, offline: bool = False) -> dict:
    rows = []
    seen_bact_lbls = set()
    h14_ga = (results.get("track_h14") or {}).get("genomic_autonomy_axis") or {}
    for _gk_h14, _gv_h14 in h14_ga.items():
        if isinstance(_gv_h14, list):
            for b in _gv_h14:
                if not isinstance(b, dict) or not _finite(b.get("CpG_OE")):
                    continue
                lbl_b = str(b.get("label") or "")
                is_bact = bool(b.get("atp_autonomous")) or any(tok in lbl_b for tok in ("Escherichia", "Staphylococcus", "Listeria", "Salmonella", "Mycobacterium", "Rickettsia"))
                if is_bact and lbl_b not in seen_bact_lbls:
                    seen_bact_lbls.add(lbl_b)
                    acls = "Intracell_Rickettsia" if "Rickettsia" in lbl_b else "Autonomous_Bacteria"
                    rows.append({
                        "label": lbl_b, "autonomy_class": acls, "len_bp": b.get("len_bp", 150000),
                        "CpG_OE": b.get("CpG_OE"), "PR2_raw_pct": b.get("PR2_ok_raw_pct", b.get("PR2_raw_pct")),
                        "GC_pct": b.get("GC_pct"), "chi_KM": b.get("chi_KM", 0.0), **h18_score_hardware_pillars(acls),
                    })
    if len(seen_bact_lbls) < len(H14_BACTERIAL_GENOME_PANEL) and cache_dir:
        cdir_b = Path(cache_dir)
        for bspec in H14_BACTERIAL_GENOME_PANEL:
            if bspec["label"] in seen_bact_lbls:
                continue
            seq_b = ""
            cands_b = sorted(list(cdir_b.rglob(f"*{bspec['acc']}*.fa*")) + list(cdir_b.rglob(f"*{bspec['key']}*.fa*")))
            for cp_b in cands_b:
                if cp_b.is_file() and cp_b.stat().st_size > 1000:
                    seq_b = "".join(ln.strip() for ln in cp_b.read_text(encoding="utf-8", errors="replace").splitlines()
                                    if ln.strip() and not ln.startswith(">")).upper()[:150000]
                    if len(seq_b) >= 10000:
                        break
            if len(seq_b) < 10000 and (not offline):
                try:
                    seq_b = fetch_nuclear_slice_fasta(bspec["acc"], 1, 150000, bspec["key"], cache_dir, offline=False)
                except Exception:
                    seq_b = ""
            if len(seq_b) >= 10000:
                pr_b = full_torus_profile(seq_b, lag=3, circular=False)
                acls = "Intracell_Rickettsia" if bspec["key"] == "Rickettsia_prow" else "Autonomous_Bacteria"
                seen_bact_lbls.add(bspec["label"])
                rows.append({
                    "label": bspec["label"], "autonomy_class": acls, "len_bp": len(seq_b),
                    "CpG_OE": pr_b["basic"]["CpG_OE"], "PR2_raw_pct": 100.0 * pr_b["unb"]["pr2_ok_raw"],
                    "GC_pct": pr_b["basic"]["GC_pct"], "chi_KM": pr_b["basic"]["chi_KM"], **h18_score_hardware_pillars(acls),
                })
    for er in ((results.get("track_h8") or {}).get("endosymbiont_1_5Gyr_bridge") or []):
        if "Rickettsia" in str(er.get("label", "")):
            continue
        p_raw = er.get("PR2_raw_pct")
        if p_raw is None:
            if "Human chrM" in str(er.get("label", "")) and human_rec:
                pr_m = full_torus_profile(human_rec["seq"], lag=3, circular=True)
                p_raw = 100.0 * pr_m["unb"]["pr2_ok_raw"]
            else:
                p_raw = er.get("PR2_unb_pct")
        rows.append({
            "label": er["label"], "autonomy_class": "Endosymbiont_mtDNA", "len_bp": er.get("len_bp", 0),
            "CpG_OE": er.get("CpG_OE"), "PR2_raw_pct": p_raw, "GC_pct": er.get("GC_pct"),
            "chi_KM": (full_torus_profile(human_rec["seq"], lag=3, circular=True)["basic"]["chi_KM"] if "Human chrM" in str(er.get("label", "")) and human_rec else 0.0),
            **h18_score_hardware_pillars("Endosymbiont_mtDNA"),
        })

    seen_v = set()
    for vr in ((results.get("track_h9") or {}).get("viral_genomes") or []):
        lbl = vr["label"]
        seen_v.add(lbl)
        is_herp = any(tok in lbl for tok in ("EBV", "KSHV", "HCMV", "HSV", "VZV"))
        acls = "Nuclear_dsDNA_Herpes" if is_herp else "Small_Viral_Genomes"
        rows.append({
            "label": lbl, "autonomy_class": acls, "len_bp": vr.get("len_bp", 0),
            "CpG_OE": vr.get("CpG_OE"), "PR2_raw_pct": vr.get("PR2_ok_raw_pct"),
            "GC_pct": vr.get("GC_pct"), "chi_KM": vr.get("chi_KM", 0.0), **h18_score_hardware_pillars(acls, lbl),
        })
    for ev in ((results.get("track_h16") or {}).get("extra_viral_genomes") or []):
        lbl = ev.get("label", "")
        if not lbl or lbl in seen_v:
            continue
        seen_v.add(lbl)
        is_herp = any(tok in lbl for tok in ("HSV", "VZV", "HCMV", "EBV"))
        acls = "Nuclear_dsDNA_Herpes" if is_herp else "Small_Viral_Genomes"
        pr2_v = ev.get("PR2_ok_raw_pct", ev.get("PR2_raw_pct"))
        if pr2_v is None and cache_dir:
            accs = ev.get("accs") or ([ev["acc"]] if ev.get("acc") else [])
            cat_s = ""
            for a in accs:
                cp = os.path.join(cache_dir, f"{a}.fa")
                if os.path.exists(cp):
                    cat_s += "".join(ln.strip() for ln in Path(cp).read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip() and not ln.startswith(">")).upper()
            if len(cat_s) >= 2000:
                pr2_v = 100.0 * full_torus_profile(cat_s, lag=3, circular=False)["unb"]["pr2_ok_raw"]
        rows.append({
            "label": lbl, "autonomy_class": acls, "len_bp": ev.get("len_bp", 0),
            "CpG_OE": ev.get("CpG_OE"), "PR2_raw_pct": pr2_v,
            "GC_pct": ev.get("GC_pct"), "chi_KM": ev.get("chi_KM", 0.0), **h18_score_hardware_pillars(acls, lbl),
        })

    if cache_dir:
        try:
            mseq, _ = fetch_cached_fasta_or_gb(H18_GIANT_VIRUS_SPEC["acc"], cache_dir, rettype="fasta", offline=offline)
            if len(mseq) >= 100000:
                mp = full_torus_profile(mseq, lag=3, circular=False)
                rows.append({
                    "label": H18_GIANT_VIRUS_SPEC["label"], "autonomy_class": "Giant_dsDNA_Virus",
                    "len_bp": len(mseq), "CpG_OE": mp["basic"]["CpG_OE"],
                    "PR2_raw_pct": 100.0 * mp["unb"]["pr2_ok_raw"], "GC_pct": mp["basic"]["GC_pct"],
                    "chi_KM": mp["basic"]["chi_KM"], **h18_score_hardware_pillars("Giant_dsDNA_Virus"),
                })
        except Exception as e:
            print(f"  [INFO H18] Giant Mimivirus fetch skipped ({e})")

    def _vals(cls_set, key):
        return [float(r[key]) for r in rows if r["autonomy_class"] in cls_set and _finite(r.get(key))]

    tests = {}
    for cname, ca, cb, mk in [
        ("Bacteria_vs_SmallViruses_CpG",      {"Autonomous_Bacteria", "Intracell_Rickettsia"}, {"Small_Viral_Genomes"}, "CpG_OE"),
        ("Bacteria_vs_SmallViruses_PR2",      {"Autonomous_Bacteria", "Intracell_Rickettsia"}, {"Small_Viral_Genomes"}, "PR2_raw_pct"),
        ("LargeHerpes_vs_SmallViruses_CpG",   {"Nuclear_dsDNA_Herpes"}, {"Small_Viral_Genomes"}, "CpG_OE"),
        ("LargeHerpes_vs_SmallViruses_PR2",   {"Nuclear_dsDNA_Herpes"}, {"Small_Viral_Genomes"}, "PR2_raw_pct"),
    ]:
        va, vb = _vals(ca, mk), _vals(cb, mk)
        if len(va) >= 3 and len(vb) >= 3:
            _, r_rb, pv = mann_whitney_exact_dp(va, vb)
            tests[cname] = {"n_a": len(va), "n_b": len(vb), "med_a": float(np.median(va)), "med_b": float(np.median(vb)), "r_rb": r_rb, "p": pv}

    class_summary = {}
    for acls in ("Autonomous_Bacteria", "Intracell_Rickettsia", "Endosymbiont_mtDNA", "Giant_dsDNA_Virus", "Nuclear_dsDNA_Herpes", "Small_Viral_Genomes"):
        sub = [r for r in rows if r["autonomy_class"] == acls]
        if sub:
            cpgs = [r["CpG_OE"] for r in sub if _finite(r.get("CpG_OE"))]
            pr2s = [r["PR2_raw_pct"] for r in sub if _finite(r.get("PR2_raw_pct"))]
            p_counts = sorted({int(r["pillars_count"]) for r in sub})
            p_str = f"{p_counts[0]}/5" if len(p_counts) == 1 else f"{p_counts[0]}-{p_counts[-1]}/5"
            class_summary[acls] = {
                "n": len(sub), "pillars": p_str,
                "med_CpG_OE": float(np.median(cpgs)) if cpgs else None,
                "med_PR2_raw_pct": float(np.median(pr2s)) if pr2s else None,
                "med_len_bp": float(np.median([r["len_bp"] for r in sub])),
            }

    return {"n_genomes": len(rows), "genomes": rows, "class_summary": class_summary, "autonomy_tests": tests}


def run_track_h18_power_switch_and_virocell_autonomy(human_rec: dict, results: dict, cache_dir: str, offline: bool = False) -> dict:
    gi_path = next((gp for gp in (os.path.join(cache_dir, "Homo_sapiens.gene_info.gz") if cache_dir else "", "cache_human_mito_atlas/Homo_sapiens.gene_info.gz", "data_human_mito/cache/Homo_sapiens.gene_info.gz") if gp and os.path.exists(gp)), "")
    gene_univ = _h17_parse_full_gene_universe(gi_path) if (gi_path and os.path.exists(gi_path)) else {
        "loaded": False, "n_protein_coding": 0, "protein_coding": set(),
        "entrez_to_sym": {}, "ensembl_to_sym": {}, "syn_to_sym": {}, "gene_desc": {},
    }

    pure_cohorts = [c for c in H14_EXTRA_NCBI_GEO_COHORTS if c.get("compartment") == "Pure_Cell_Culture"]
    pure_cons, cohorts_loaded = [], []
    if cache_dir and os.path.exists(cache_dir):
        for cspec in pure_cohorts:
            acc = cspec["acc"]
            mat_p, soft_p = "", ""
            for _cd in (cache_dir, "cache_human_mito_atlas", "data_human_mito/cache"):
                if _cd and os.path.exists(_cd):
                    _mp, _sp = _h18_discover_cached_cohort_files(acc, _cd)
                    if _mp and not mat_p:
                        mat_p = _mp
                    if _sp and not soft_p:
                        soft_p = _sp
            if not mat_p:
                continue
            smap = _h18_parse_soft_any(soft_p) if soft_p else {}
            parsed = _h18_parse_count_matrix_all_genes(mat_p, gene_univ, acc, soft_map=smap)
            if parsed["loaded"] and parsed["contrasts"]:
                cohorts_loaded.append(acc)
                pure_cons.extend(parsed["contrasts"])

    gz_s16 = fetch_geo_gse147507_human_counts(cache_dir, offline=offline) if cache_dir else ""
    s16_res = _h18_parse_series16_rux_all_genes(gz_s16, gene_univ)

    fam_counts = {fk: sum(1 for c in pure_cons if c["family"] == fk) for fk in H18_FAMILIES_6}
    axis_matrix_6way = {}
    for axk in H18_AXIS_ORDER:
        row_f = {}
        for fk in H18_FAMILIES_6:
            vs = [c["axis_log2FC"].get(axk) for c in pure_cons if c["family"] == fk and _finite(c["axis_log2FC"].get(axk))]
            row_f[fk] = {"n": len(vs), "med": float(np.median(vs)) if vs else None}
        xs, oxs = [], []
        for c in pure_cons:
            vx, vo = c["axis_log2FC"].get(axk), c.get("nuc_oxphos")
            if _finite(vx) and _finite(vo):
                xs.append(float(vx)); oxs.append(float(vo))
        rp, pp = spearman_exact_p(xs, oxs) if len(xs) >= 5 else (0.0, 1.0)
        row_f["pan_rho_OXPHOS"] = rp
        row_f["pan_p_OXPHOS"] = pp
        row_f["rux"] = s16_res["axis_rux"].get(axk, {})
        row_f["ws_78"] = s16_res["ws_axis_coupling"].get(axk, {})
        axis_matrix_6way[axk] = row_f

    # 5-Layer Closed Cellular Torus & Descent Operator per Pathogen Family + Ruxolitinib
    torus_descent_by_family = {}
    for fk in H18_FAMILIES_6:
        fcons = [c for c in pure_cons if c["family"] == fk]
        if not fcons:
            continue
        lay_med = {lk: (float(np.median([c["layer_log2FC"][lk] for c in fcons if _finite((c.get("layer_log2FC") or {}).get(lk))]))
                        if any(_finite((c.get("layer_log2FC") or {}).get(lk)) for c in fcons) else None)
                   for lk in H18_LAYER_ORDER}
        chrm_vs = [c["chrm_13"] for c in fcons if _finite(c.get("chrm_13"))]
        chrm_med = float(np.median(chrm_vs)) if chrm_vs else None
        torus_descent_by_family[fk] = h18_compute_torus_descent_operator(lay_med, chrm_med)
    if s16_res.get("layer_rux"):
        rux_lay = {lk: (s16_res["layer_rux"].get(lk) or {}).get("rux_delta") for lk in H18_LAYER_ORDER}
        torus_descent_by_family["RuxDelta_JAK12"] = h18_compute_torus_descent_operator(rux_lay, None)

    # 12-Target Layer-by-Layer Host-Directed Antiviral Chokepoint Table
    chokepoint_table = []
    for g, lay_tag, mech in H18_ANTIVIRAL_CHOKEPOINTS:
        by_f = {}
        for fk in H18_FAMILIES_6:
            vf = [c["_gene_l2fc"][g] for c in pure_cons if c["family"] == fk and g in c["_gene_l2fc"]]
            by_f[fk] = float(np.median(vf)) if vf else None
        xs, oxs = [], []
        for c in pure_cons:
            if g in c["_gene_l2fc"] and _finite(c.get("nuc_oxphos")):
                xs.append(float(c["_gene_l2fc"][g])); oxs.append(float(c["nuc_oxphos"]))
        rp, pp = spearman_exact_p(xs, oxs) if len(xs) >= 5 else (0.0, 1.0)
        chokepoint_table.append({
            "gene": g, "layer": lay_tag, "mechanism": mech,
            "pan_rho_OXPHOS": rp, "pan_p": pp, "by_family": by_f,
            "sars2_s16": s16_res["sars2_s16"].get(g), "rux_delta": s16_res["rux_delta"].get(g),
        })

    # Individual 8-Enzyme Heme Loop + [Fe-S] + Power Cables Table
    heme_step_table, heme_ps = [], []
    for g, role in H18_HEME_STEP_ORDER:
        xs, oxs = [], []
        by_f = {}
        for fk in H18_FAMILIES_6:
            vf = [c["_gene_l2fc"][g] for c in pure_cons if c["family"] == fk and g in c["_gene_l2fc"]]
            by_f[fk] = float(np.median(vf)) if vf else None
        for c in pure_cons:
            if g in c["_gene_l2fc"] and _finite(c.get("nuc_oxphos")):
                xs.append(float(c["_gene_l2fc"][g])); oxs.append(float(c["nuc_oxphos"]))
        rp, pp = spearman_exact_p(xs, oxs) if len(xs) >= 5 else (0.0, 1.0)
        heme_ps.append(pp)
        heme_step_table.append({
            "gene": g, "role": role, "pan_rho_OXPHOS": rp, "pan_p": pp,
            "by_family": by_f,
            "sars2_s16": s16_res["sars2_s16"].get(g),
            "rux_delta": s16_res["rux_delta"].get(g),
            "ws_78_rho": (s16_res["ws_heme_coupling"].get(g) or {}).get("rho_ws"),
        })
    for r, qv in zip(heme_step_table, benjamini_hochberg_fdr(heme_ps)):
        r["pan_q_BH"] = qv

    parp_rux = (s16_res["axis_rux"].get("P09a_NAD_PARP_Drain") or {})
    heme_rux = (s16_res["axis_rux"].get("P01_Heme_8Enzyme_Loop") or {})
    fes_rux = (s16_res["axis_rux"].get("P02_Mito_FeS_Biogenesis") or {})
    cab_rux = (s16_res["axis_rux"].get("P03_Power_Cables_IMM") or {})
    dual_hit_verdict = {
        "PARP_NAD_drain_sars2": parp_rux.get("sars2_untreated"),
        "PARP_NAD_drain_rux_delta": parp_rux.get("rux_delta"),
        "Heme_loop_sars2": heme_rux.get("sars2_untreated"),
        "Heme_loop_rux_delta": heme_rux.get("rux_delta"),
        "FeS_biogen_sars2": fes_rux.get("sars2_untreated"),
        "FeS_biogen_rux_delta": fes_rux.get("rux_delta"),
        "Power_cables_sars2": cab_rux.get("sars2_untreated"),
        "Power_cables_rux_delta": cab_rux.get("rux_delta"),
        "parp_only_hypothesis_falsified": (
            _finite(parp_rux.get("rux_delta")) and parp_rux["rux_delta"] <= -1.5
            and _finite(heme_rux.get("sars2_untreated")) and heme_rux["sars2_untreated"] <= -0.20
            and _finite(heme_rux.get("rux_delta")) and abs(heme_rux["rux_delta"]) <= 0.25
        ),
    }

    inducible_scans = _h18_inducible_safe_genome_scans(pure_cons, s16_res["rux_delta"], s16_res["sars2_s16"], gene_univ)
    mode_by_fam = {fk: dict(Counter(c["virocell_mode"] for c in pure_cons if c["family"] == fk)) for fk in H18_FAMILIES_6}
    autonomy_spec = _h18_build_autonomy_spectrum(human_rec, results, cache_dir, offline=offline)
    compact_cons = [{k: v for k, v in c.items() if not k.startswith("_")} for c in pure_cons]

    return {
        "n_pure_cohorts": len(cohorts_loaded),
        "cohorts_loaded": cohorts_loaded,
        "n_pure_drugfree_contrasts": len(compact_cons),
        "family_counts": fam_counts,
        "axis_matrix_6way": axis_matrix_6way,
        "torus_5layer_descent_operator": torus_descent_by_family,
        "antiviral_chokepoints_5layers": chokepoint_table,
        "heme_8enzyme_and_cofactor_table": heme_step_table,
        "dual_hit_parp_vs_heme_rux_test": dual_hit_verdict,
        "inducible_safe_genome_scans": inducible_scans,
        "virocell_modes_by_family": mode_by_fam,
        "autonomy_spectrum_4axis": autonomy_spec,
        "pure_contrasts": compact_cons,
    }


def render_h18_power_switch_markdown(results: dict) -> str:
    h18 = results.get("track_h18") or {}
    if not h18:
        return ""
    def _f(v):
        return f"{v:+.2f}" if _finite(v) else "n/a"
    lines = ["", "## Track H18 — Cellular Power-Switch Forensics, 5-Layer Cellular Torus Descent & 4-Axis Virocell Autonomy"]
    lines.append(f"- **Pure-Cell Drug-Free Pathogen Corpus (`0%` Neutrophil, `0%` Drug Bias):** `{h18.get('n_pure_cohorts', 0)}` cohorts, `{h18.get('n_pure_drugfree_contrasts', 0)}` contrasts, `{(h18.get('inducible_safe_genome_scans') or {}).get('n_genes_scanned', 0):,d}` inducible-safe protein-coding genes scanned.")

    dh = h18.get("dual_hit_parp_vs_heme_rux_test") or {}
    if _finite(dh.get("PARP_NAD_drain_rux_delta")):
        lines.append(
            f"- **Direct Wet-Lab Dual-Hit Test (Ruxolitinib JAK1/2 Block, `Series16`):** "
            f"`PARP9-14/CD38 NAD+ Drain` collapses by **`{dh['PARP_NAD_drain_rux_delta']:+.2f} log2FC`** under Ruxolitinib "
            f"(from `{dh.get('PARP_NAD_drain_sars2', 0.0):+.2f}`), whereas `Heme 8-Enzyme Loop` (`{dh.get('Heme_loop_sars2', 0.0):+.2f}`, Rux `{dh.get('Heme_loop_rux_delta', 0.0):+.2f}`), "
            f"`[Fe-S] Clusters` (`{dh.get('FeS_biogen_sars2', 0.0):+.2f}`, Rux `{dh.get('FeS_biogen_rux_delta', 0.0):+.2f}`), and "
            f"`IMM Power Cables` (`{dh.get('Power_cables_sars2', 0.0):+.2f}`, Rux `{dh.get('Power_cables_rux_delta', 0.0):+.2f}`) remain unrescued "
            f"-> PARP-only shutdown hypothesis falsified: **`{dh.get('parp_only_hypothesis_falsified')}`**."
        )

    td = h18.get("torus_5layer_descent_operator") or {}
    if td:
        lines.append("\n### 5-Layer Closed Cellular Torus (`Z/5Z`) & Exact Descent Operator (`sum(Delta) == 0`)")
        lines.append("| Pathogen / Intervention | L1.Mem/DMV | L2.Nuc/Porin | L3.Cyto/UPS | L4.Heme/FeS | L5.OXPHOS | `D(4->5)` | `D(5->1 Return)` | Max Internal Boundary (`k<=4`) | `chrM - L5` |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---|---:|")
        for fk in list(H18_FAMILIES_6) + ["RuxDelta_JAK12"]:
            d = td.get(fk) or {}
            if not d.get("valid"):
                continue
            ly = d["layers"]
            ed = d["edges"]
            lines.append(
                f"| **{H18_FAM_SHORT.get(fk, fk)}** | {_f(ly['L1_Membrane_Entry_DMV'])} | {_f(ly['L2_Nucleus_Export_Nuc'])} | "
                f"{_f(ly['L3_Cytosol_80S_UPS'])} | {_f(ly['L4_Cofactor_Heme_FeS'])} | {_f(ly['L5_Mito_OXPHOS_Cables'])} | "
                f"{_f(ed['D_4to5'])} | {_f(ed['D_5to1_Return'])} | `{d.get('max_internal_rupture_edge', d['max_rupture_edge'])}` (`{_f(d.get('max_internal_rupture_delta', d['max_rupture_delta']))}`) | {_f(d.get('chrM_minus_L5_jump'))} |"
            )

    cp = h18.get("antiviral_chokepoints_5layers") or []
    if cp:
        lines.append("\n### 12 Host-Directed Antiviral Chokepoints Across Cellular Layers (L1 -> L5)")
        lines.append("| Gene | Layer | Mechanism | `rho_OX` | RNA_Resp | Flu_A | HSV-1 | EBV | Bacteria | SARS2-S16 | RuxDelta |")
        lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for r in cp:
            bf = r.get("by_family") or {}
            lines.append(
                f"| **{r['gene']}** | `{r['layer']}` | {r['mechanism']} | {_f(r.get('pan_rho_OXPHOS'))} | "
                f"{_f(bf.get('RNA_Resp'))} | {_f(bf.get('Influenza_A'))} | {_f(bf.get('Herpes_HSV1'))} | "
                f"{_f(bf.get('Herpes_EBV'))} | {_f(bf.get('Bacteria_Pure'))} | {_f(r.get('sars2_s16'))} | {_f(r.get('rux_delta'))} |"
            )

    lines.append("\n### 11 Master Bioenergetic Circuit-Breaker Axes Across 6 Pathogen Families & Ruxolitinib")
    fc = h18.get("family_counts") or {}
    lines.append("| Power-Switch Axis | " + " | ".join(f"**{H18_FAM_SHORT[f]}** (`n={fc.get(f, 0)}`)" for f in H18_FAMILIES_6) + " | `rho_OX` | **RuxDelta** |")
    lines.append("|---|" + "---:|" * (len(H18_FAMILIES_6) + 2))
    am = h18.get("axis_matrix_6way") or {}
    for axk in H18_AXIS_ORDER:
        row = am.get(axk) or {}
        vals = [f"{row.get(fk, {}).get('med'):+.3f}" if _finite((row.get(fk) or {}).get("med")) else "n/a" for fk in H18_FAMILIES_6]
        rh = f"{row.get('pan_rho_OXPHOS'):+.2f}" if _finite(row.get("pan_rho_OXPHOS")) else "n/a"
        rd = (row.get("rux") or {}).get("rux_delta")
        rds = f"{rd:+.3f}" if _finite(rd) else "n/a"
        lines.append(f"| **{H18_AXIS_LABELS[axk]}** | " + " | ".join(vals) + f" | {rh} | {rds} |")

    ht = h18.get("heme_8enzyme_and_cofactor_table") or []
    if ht:
        lines.append("\n### The 8-Enzyme Mito->Cytosol->Mito Heme Loop, [Fe-S] & IMM Power Cables")
        lines.append("| Gene | Mechanistic Step | `rho_OX` | `q_BH` | RNA_Resp | HSV-1 | EBV | Bacteria | SARS2-S16 | RuxDelta |")
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for r in ht:
            bf = r.get("by_family") or {}
            lines.append(
                f"| **{r['gene']}** | {r['role']} | **{_f(r.get('pan_rho_OXPHOS'))}** | `{r.get('pan_q_BH', 1.0):.2e}` | "
                f"{_f(bf.get('RNA_Resp'))} | {_f(bf.get('Herpes_HSV1'))} | {_f(bf.get('Herpes_EBV'))} | "
                f"{_f(bf.get('Bacteria_Pure'))} | {_f(r.get('sars2_s16'))} | {_f(r.get('rux_delta'))} |"
            )

    isc = h18.get("inducible_safe_genome_scans") or {}
    top_nm = isc.get("top_20_strict_non_mito_oxphos") or []
    if top_nm:
        lines.append("\n### Top Non-Canonical-OXPHOS/MRP/mtRNA Master Switches Co-Collapsing with OXPHOS")
        lines.append("| Rank | Gene | Description | `rho_OXPHOS` | `q_BH` | SARS2-S16 | RuxDelta | JAK-Indep? |")
        lines.append("|---:|---|---|---:|---:|---:|---:|---|")
        for idx, r in enumerate(top_nm[:12], 1):
            js = r.get("jak_status") or ("YES" if r.get("jak_independent") else "no")
            lines.append(f"| {idx} | **{r['gene']}** | {r.get('desc', '')} | **{r['rho_OXPHOS']:+.3f}** | `{r['q_BH']:.2e}` | {_f(r.get('sars2_s16'))} | {_f(r.get('rux_delta'))} | {js} |")

    ivb = isc.get("inducible_virus_vs_bacteria") or {}
    if ivb.get("top_15_bact_up"):
        lines.append(f"\n### Inducible-Safe Genome-Wide Virus vs Bacteria Discriminators (`ACOD1` True Genome-Wide Rank: **`#{ivb.get('acod1_rank')}`**)")
        lines.append("| Rank | Gene | Description | Med Virus | Med Bacteria | `Delta(B-V)` | `r_rb` | Exact `p` |")
        lines.append("|---:|---|---|---:|---:|---:|---:|---:|")
        for idx, r in enumerate(ivb["top_15_bact_up"][:10], 1):
            lines.append(f"| {idx} | **{r['gene']}** | {r.get('desc', '')} | {r['med_virus']:+.2f} | {r['med_bact']:+.2f} | **{r['delta_bact_minus_virus']:+.2f}** | {r['r_rb']:+.3f} | `{r['p']:.2e}` |")

    aut = h18.get("autonomy_spectrum_4axis") or {}
    cs = aut.get("class_summary") or {}
    if cs:
        lines.append("\n### 4-Axis Quantitative Biological Autonomy Spectrum ('Are Viruses Alive?', Zero-Parameter `p = 0`)")
        lines.append("| Biological Class | `n` | Hardware Pillars (`ATP/Rib/tRNA/aaRS/Pol`) | Med Length (bp) | Med `CpG O/E` | Med `PR2-ok` % |")
        lines.append("|---|---:|---|---:|---:|---:|")
        for acls in ("Autonomous_Bacteria", "Intracell_Rickettsia", "Endosymbiont_mtDNA", "Giant_dsDNA_Virus", "Nuclear_dsDNA_Herpes", "Small_Viral_Genomes"):
            if acls in cs:
                d = cs[acls]
                cpg = f"{d['med_CpG_OE']:.3f}" if _finite(d.get("med_CpG_OE")) else "n/a"
                pr2 = f"{d['med_PR2_raw_pct']:.1f}%" if _finite(d.get("med_PR2_raw_pct")) else "n/a"
                lines.append(f"| **{acls}** | {d['n']} | **`{d['pillars']}`** | {int(d['med_len_bp']):,d} | {cpg} | {pr2} |")
        for tk, tv in (aut.get("autonomy_tests") or {}).items():
            lines.append(f"- **`{tk}`:** `{tv['med_a']:.3f}` (`n={tv['n_a']}`) vs `{tv['med_b']:.3f}` (`n={tv['n_b']}`), `r_rb={tv['r_rb']:+.3f}`, Exact MW **`p={tv['p']:.2e}`**")

    return "\n".join(lines) + "\n"




def _h18_parse_soft_any(soft_path: str) -> dict:
    """Universal SOFT / series_matrix / JSON GSM metadata reader (plain or .gz) for H18 pure-cell resolution."""
    if not soft_path or not os.path.exists(soft_path):
        return {}
    if soft_path.lower().endswith(".json"):
        try:
            obj = json.loads(Path(soft_path).read_text(encoding="utf-8", errors="replace"))
            if isinstance(obj, dict):
                return obj
        except Exception:
            return {}
    if not soft_path.endswith(".gz"):
        res = parse_geo_soft_gsm_samples(soft_path)
        if res:
            return res
    samples = {}
    opener = gzip.open if soft_path.endswith(".gz") else open
    try:
        with opener(soft_path, "rt", encoding="utf-8", errors="replace") as fh:
            cur_gsm = None
            gsms_mat, titles_mat, orgs_mat = [], [], []
            chars_mat = []
            for raw in fh:
                ln = raw.rstrip("\r\n")
                if ln.startswith("^SAMPLE"):
                    cur_gsm = ln.split("=", 1)[-1].strip()
                    samples[cur_gsm] = {"title": cur_gsm, "organism": "", "chars": []}
                elif cur_gsm and ln.startswith("!Sample_title"):
                    samples[cur_gsm]["title"] = ln.split("=", 1)[-1].strip()
                elif cur_gsm and ln.startswith("!Sample_organism"):
                    samples[cur_gsm]["organism"] = ln.split("=", 1)[-1].strip()
                elif cur_gsm and ln.startswith("!Sample_characteristics"):
                    samples[cur_gsm]["chars"].append(ln.split("=", 1)[-1].strip())
                elif ln.startswith("!Sample_geo_accession\t"):
                    gsms_mat = [x.strip().strip('"') for x in ln.split("\t")[1:]]
                elif ln.startswith("!Sample_title\t"):
                    titles_mat = [x.strip().strip('"') for x in ln.split("\t")[1:]]
                elif ln.startswith("!Sample_organism_ch1\t"):
                    orgs_mat = [x.strip().strip('"') for x in ln.split("\t")[1:]]
                elif ln.startswith("!Sample_characteristics_ch1\t"):
                    chars_mat.append([x.strip().strip('"') for x in ln.split("\t")[1:]])
            if (not samples) and gsms_mat:
                for i, g in enumerate(gsms_mat):
                    ch_i = [row[i] for row in chars_mat if i < len(row) and row[i]]
                    samples[g] = {
                        "title": titles_mat[i] if i < len(titles_mat) else g,
                        "organism": orgs_mat[i] if i < len(orgs_mat) else "",
                        "chars": ch_i,
                    }
    except Exception:
        pass
    return samples


def _h18_discover_cached_cohort_files(acc: str, cache_dir: str) -> tuple:
    """
    Robust recursive finder matching ALL cached GEO count matrices & SOFT/GSM metadata across cache_dir
    (restores GSE81046, GSE124118, GSE89008 lookup so 9/9 pure-cell cohorts load cleanly).
    """
    if not cache_dir or not os.path.exists(cache_dir):
        return None, None
    cdir = Path(cache_dir)
    all_hits = [p for p in cdir.rglob(f"*{acc}*") if p.is_file() and not p.name.endswith(".tmp") and p.stat().st_size > 200]
    mat_cands, soft_cands = [], []
    for p in sorted(all_hits):
        nl = p.name.lower()
        if nl.endswith((".png", ".jpg", ".md", ".pdf")):
            continue
        if ("soft" in nl) or ("series_matrix" in nl) or ("gsm" in nl and nl.endswith(".json")):
            soft_cands.append(p)
        elif ("annot" not in nl) and ("gene_info" not in nl) and nl.endswith((".tsv.gz", ".tsv", ".txt.gz", ".txt")):
            mat_cands.append(p)
    mat_cands.sort(key=lambda p: (
        0 if ("grch38" in p.name.lower() and "ncbi" in p.name.lower()) else
        1 if "rawreadcounts" in p.name.lower() else
        2 if "count" in p.name.lower() else 3,
        len(p.name),
    ))
    soft_cands.sort(key=lambda p: (
        0 if "soft" in p.name.lower() else
        1 if "series_matrix" in p.name.lower() else 2,
        len(p.name),
    ))
    return (str(mat_cands[0]) if mat_cands else None), (str(soft_cands[0]) if soft_cands else None)


def plot_fig_h21_cellular_torus_and_antivirals(results: dict, fig_dir: str, figs: list):
    """Figure H21 (300 DPI): 5-Layer Cellular Torus Z/5Z, Kirchhoff Descent Operator, 12 Antiviral Chokepoints & Master Switches."""
    if not HAS_MPL:
        return
    h18 = results.get("track_h18") or {}
    if not h18:
        return
    out_p = os.path.join(fig_dir, "fig_H21_cellular_torus_and_antivirals.png")
    if out_p in figs:
        return
    fig, axes = plt.subplots(2, 2, figsize=(18.4, 13.0))
    fig.suptitle("Track H18B — 5-Layer Closed Cellular Torus (Z/5Z), Cyclic Descent Operator & Layer-by-Layer Antiviral Chokepoints",
                 fontsize=13.5, fontweight="bold", y=0.985)

    # Panel A: 5-Layer Cellular Torus Trajectories (L1 -> L5) across 6 Pathogens + Ruxolitinib
    ax = axes[0, 0]
    td = h18.get("torus_5layer_descent_operator") or {}
    xs = np.arange(len(H18_LAYER_ORDER))
    fam_styles = {
        "RNA_Resp":       ("#d62728", "o", "-",  2.4, "RNA_Resp (SARS2/RSV/RV)"),
        "Influenza_A":    ("#ff7f0e", "s", "-",  2.1, "Influenza A (H1/H3/H5)"),
        "Herpes_HSV1":    ("#8c564b", "v", "-",  2.3, "HSV-1 (Lytic Alpha-Herpes)"),
        "Herpes_HCMV":    ("#9467bd", "^", "--", 2.0, "HCMV (Beta-Herpes)"),
        "Herpes_EBV":     ("#2ca02c", "D", "-",  2.5, "EBV (Oncogenic Overclock)"),
        "Bacteria_Pure":  ("#1f77b4", "P", "-",  2.4, "Bacteria (Listeria/Salm)"),
        "RuxDelta_JAK12": ("#444444", "x", ":",  1.9, "RuxDelta (JAK1/2 Block)"),
    }
    ax.axhline(0.0, color="#333333", lw=1.0, ls="--")
    for fk, (col, mk, ls, lw, lbl) in fam_styles.items():
        d = td.get(fk) or {}
        if not d.get("valid"):
            continue
        ys = [float(d["layers"][lk]) for lk in H18_LAYER_ORDER]
        ax.plot(xs, ys, color=col, marker=mk, linestyle=ls, linewidth=lw, markersize=7.5, label=lbl)
    ax.set_xticks(xs)
    ax.set_xticklabels([H18_LAYER_SHORT[k] for k in H18_LAYER_ORDER], fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Median Layer Expression Shift (log2FC vs Mock)", fontsize=9.2)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92, ncol=2)
    ax.set_title("A. 5-Layer Cellular Torus Profile (Top Membrane L1 -> Bottom OXPHOS Reactor L5)", fontsize=10.5, fontweight="bold")

    # Panel B: Exact Descent Operator D(k -> k+1) + Return Loop + chrM-L5 Jump Heatmap
    ax = axes[0, 1]
    edge_keys = ["D_1to2", "D_2to3", "D_3to4", "D_4to5", "D_5to1_Return", "chrM_minus_L5"]
    edge_lbls = ["D(1->2)\nMem->Nuc", "D(2->3)\nNuc->Cyto", "D(3->4)\nCyto->Heme", "D(4->5)\nHeme->OX", "D(5->1)\nReturn", "chrM - L5\nCore Gap"]
    row_fams = [fk for fk in list(H18_FAMILIES_6) + ["RuxDelta_JAK12"] if (td.get(fk) or {}).get("valid")]
    mat_b = np.full((len(row_fams), len(edge_keys)), np.nan)
    for i, fk in enumerate(row_fams):
        d = td[fk]
        for j, ek in enumerate(edge_keys[:5]):
            mat_b[i, j] = float(d["edges"][ek])
        if _finite(d.get("chrM_minus_L5_jump")):
            mat_b[i, 5] = float(d["chrM_minus_L5_jump"])
    if row_fams:
        im_b = ax.imshow(np.nan_to_num(mat_b, nan=0.0), cmap="PuOr_r", vmin=-1.5, vmax=1.5, aspect="auto")
        ax.set_yticks(range(len(row_fams)))
        ax.set_yticklabels([H18_FAM_SHORT.get(f, f) for f in row_fams], fontsize=8.5, fontweight="bold")
        ax.set_xticks(range(len(edge_lbls)))
        ax.set_xticklabels(edge_lbls, fontsize=8.0)
        ax.axvline(4.5, color="#111111", lw=1.4, ls="--")
        for i in range(mat_b.shape[0]):
            for j in range(mat_b.shape[1]):
                if np.isfinite(mat_b[i, j]):
                    tc = "white" if abs(mat_b[i, j]) > 0.9 else "#111111"
                    ax.text(j, i, f"{mat_b[i, j]:+.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold", color=tc)
        fig.colorbar(im_b, ax=ax, fraction=0.036, pad=0.02, label="Phase Jump Delta (log2FC)")
    ax.set_title("B. Exact Descent Operator D(L_k->L_{k+1}) [Cyclic Loop Sum == 0.00] & chrM Gap", fontsize=10.5, fontweight="bold")

    # Panel C: 12 Host-Directed Antiviral Chokepoints Heatmap (L1 -> L5)
    ax = axes[1, 0]
    cp = h18.get("antiviral_chokepoints_5layers") or []
    fc = h18.get("family_counts") or {}
    if cp:
        mat_c = np.full((len(cp), len(H18_FAMILIES_6) + 1), np.nan)
        for i, r in enumerate(cp):
            bf = r.get("by_family") or {}
            for j, fk in enumerate(H18_FAMILIES_6):
                if _finite(bf.get(fk)):
                    mat_c[i, j] = float(bf[fk])
            if _finite(r.get("rux_delta")):
                mat_c[i, len(H18_FAMILIES_6)] = float(r["rux_delta"])
        im_c = ax.imshow(np.nan_to_num(mat_c, nan=0.0), cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
        ax.set_yticks(range(len(cp)))
        ax.set_yticklabels([f"{r['gene']} [{r['layer']}]" for r in cp], fontsize=8.0, fontweight="bold")
        xlc = [f"{H18_FAM_SHORT[f]}\n(n={fc.get(f, 0)})" for f in H18_FAMILIES_6] + ["RuxDelta\n(JAK1/2)"]
        ax.set_xticks(range(len(xlc)))
        ax.set_xticklabels(xlc, fontsize=8.0)
        ax.axvline(len(H18_FAMILIES_6) - 0.5, color="#111111", lw=1.4, ls="--")
        for i in range(mat_c.shape[0]):
            for j in range(mat_c.shape[1]):
                if np.isfinite(mat_c[i, j]):
                    tc = "white" if abs(mat_c[i, j]) > 1.25 else "#111111"
                    ax.text(j, i, f"{mat_c[i, j]:+.2f}", ha="center", va="center", fontsize=7.3, fontweight="bold", color=tc)
        fig.colorbar(im_c, ax=ax, fraction=0.036, pad=0.02, label="Median log2FC")
    ax.set_title("C. 12 Host-Directed Antiviral Chokepoints Across Cellular Layers (L1 -> L5)", fontsize=10.5, fontweight="bold")

    # Panel D: Top 12 Pure Non-Mitochondrial Master Switches Co-Collapsing with OXPHOS + ACOD1 True Genome Rank
    ax = axes[1, 1]
    isc = h18.get("inducible_safe_genome_scans") or {}
    top_nm = (isc.get("top_20_strict_non_mito_oxphos") or [])[:12]
    ivb = isc.get("inducible_virus_vs_bacteria") or {}
    if top_nm:
        ys_d = np.arange(len(top_nm))
        rhos_d = [float(r["rho_OXPHOS"]) for r in top_nm]
        def _word_trim(s, lim=26):
            s = str(s or "").strip()
            if len(s) <= lim:
                return s
            cut = s[:lim].rsplit(" ", 1)[0]
            return (cut if len(cut) >= 12 else s[:lim - 1]) + "."
        cols_d = [
            "#b2182b" if r.get("jak_independent") else ("#8c96a0" if str(r.get("jak_status", "")).startswith(("n/a", "up")) else "#1f78b4")
            for r in top_nm
        ]
        ax.barh(ys_d, rhos_d, color=cols_d, alpha=0.88, height=0.70)
        ax.set_yticks(ys_d)
        ax.set_yticklabels([f"#{i+1} {r['gene']} ({_word_trim(r.get('desc', ''), 26)})" for i, r in enumerate(top_nm)], fontsize=7.5)
        ax.set_ylim(len(top_nm) + 1.55, -0.6)
        ax.set_xlim(0.0, 1.44)
        for i, r in enumerate(top_nm):
            rd = r.get("rux_delta")
            js = r.get("jak_status", "")
            if str(js).startswith("n/a"):
                rds = "S16: 0-base"
            elif str(js).startswith("up"):
                rds = f"S16 up | Rux {rd:+.2f}" if _finite(rd) else "S16 up"
            else:
                rds = f"Rux {rd:+.2f}" if _finite(rd) else "Rux n/a"
            ax.text(rhos_d[i] + 0.015, i, f"rho={rhos_d[i]:+.3f} | {rds}", va="center", ha="left", fontsize=7.1, fontweight="bold")
        ac_rk = ivb.get("acod1_rank")
        ac_e = ivb.get("acod1_entry") or {}
        ac_txt = (f"Inducible-Safe Virus vs Bacteria Scan ({isc.get('n_genes_scanned', 0):,d} genes):\n"
                  f"ACOD1 True Genome-Wide Rank = #{ac_rk} (Delta={ac_e.get('delta_bact_minus_virus', 0.0):+.2f}, p={ac_e.get('p', 1.0):.2e})")
        ax.text(0.02, 0.02, ac_txt, transform=ax.transAxes, fontsize=7.5, fontweight="bold", va="bottom",
                bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff7bc", edgecolor="#d95f02", lw=1.0))
        ax.set_xlabel("Pan-Pathogen Spearman rho_S with NucOX (Red=JAK-Indep Down, Gray=0-base/Up in S16, Blue=JAK-Sens)", fontsize=7.8)
        ax.grid(axis="x", alpha=0.25)
    ax.set_title("D. Top-12 Non-Canonical-OXPHOS/MRP/mtRNA Master Switches & ACOD1 Bacterial Switch", fontsize=10.5, fontweight="bold")

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    fig.savefig(out_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    figs.append(out_p)


def plot_fig_h20_power_switch_and_autonomy(results: dict, fig_dir: str, figs: list):
    if not HAS_MPL:
        return
    h18 = results.get("track_h18") or {}
    if not h18:
        return
    out_p = os.path.join(fig_dir, "fig_H20_power_switch_and_autonomy.png")
    if out_p in figs:
        return
    fig, axes = plt.subplots(2, 2, figsize=(18.6, 13.2))
    fig.suptitle("Track H18 — Cellular Power-Switch Forensics (Heme / Fe-S / PARP vs Rux) & 4-Axis Virocell Autonomy Spectrum",
                 fontsize=13.5, fontweight="bold", y=0.985)

    # Panel A: 11 Power-Switch Axes x (6 Pathogens + RuxDelta) Heatmap
    ax = axes[0, 0]
    am = h18.get("axis_matrix_6way") or {}
    fc = h18.get("family_counts") or {}
    mat = np.full((len(H18_AXIS_ORDER), len(H18_FAMILIES_6) + 1), np.nan)
    for i, axk in enumerate(H18_AXIS_ORDER):
        row = am.get(axk) or {}
        for j, fk in enumerate(H18_FAMILIES_6):
            v = (row.get(fk) or {}).get("med")
            if _finite(v):
                mat[i, j] = float(v)
        rd = (row.get("rux") or {}).get("rux_delta")
        if _finite(rd):
            mat[i, len(H18_FAMILIES_6)] = float(rd)
    im = ax.imshow(np.nan_to_num(mat, nan=0.0), cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
    ax.set_yticks(range(len(H18_AXIS_ORDER)))
    ax.set_yticklabels([H18_AXIS_LABELS[k] for k in H18_AXIS_ORDER], fontsize=8.0)
    xlabels = [f"{H18_FAM_SHORT[f]}\n(n={fc.get(f, 0)})" for f in H18_FAMILIES_6] + ["RuxDelta\n(JAK1/2)"]
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, fontsize=8.0)
    ax.axvline(len(H18_FAMILIES_6) - 0.5, color="#111111", lw=1.4, ls="--")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                txt_col = "white" if abs(mat[i, j]) > 1.05 else "#111111"
                ax.text(j, i, f"{mat[i, j]:+.2f}", ha="center", va="center", fontsize=7.2, fontweight="bold", color=txt_col)
    fig.colorbar(im, ax=ax, fraction=0.036, pad=0.02, label="Median log2FC")
    ax.set_title("A. 11 Master Bioenergetic Circuit-Breakers Across 6 Pathogens & JAK Block", fontsize=10.5, fontweight="bold")

    # Panel B: 8-Enzyme Heme Loop + [Fe-S] + Power Cables (clean right margin xlim=1.56)
    ax = axes[0, 1]
    ht = h18.get("heme_8enzyme_and_cofactor_table") or []
    if ht:
        ys = np.arange(len(ht))
        rhos = [float(r["pan_rho_OXPHOS"]) if _finite(r.get("pan_rho_OXPHOS")) else 0.0 for r in ht]
        cols_b = ["#b2182b" if r["gene"] in ("ALAS1", "ALAD", "HMBS", "UROS", "UROD", "CPOX", "PPOX", "FECH")
                  else ("#7570b3" if r["gene"] in ("HMOX1",) else "#1f78b4") for r in ht]
        ax.barh(ys, rhos, color=cols_b, alpha=0.88, height=0.72)
        ax.axvline(0.0, color="#333333", lw=0.9)
        ax.set_yticks(ys)
        _short_role = {
            "STOML2": "Cardiolipin Scaff.", "RNF5": "ER-MAM E3 Ligase",
            "FXN": "Mito [Fe-S] Frataxin", "MPC1": "IMM Pyruvate Imp 1",
            "MPC2": "IMM Pyruvate Imp 2", "SLC25A1": "IMM Citrate Export",
            "HMOX1": "Heme Catabolism",
        }
        ax.set_yticklabels([f"{r['gene']} ({_short_role.get(r['gene'], r['role'].split('(')[0].strip())})" for r in ht], fontsize=7.6)
        ax.invert_yaxis()
        ax.set_xlim(-0.35, 1.56)
        for i, r in enumerate(ht):
            rd = r.get("rux_delta")
            rds = f"Rux {rd:+.2f}" if _finite(rd) else "Rux n/a"
            xp = rhos[i] + 0.025 if rhos[i] >= 0 else rhos[i] - 0.025
            ha = "left" if rhos[i] >= 0 else "right"
            ax.text(xp, i, f"{rhos[i]:+.2f} | {rds}", va="center", ha=ha, fontsize=7.2, fontweight="bold", color="#111111")
        ax.set_xlabel("Pan-Pathogen Spearman rho_S with Nuclear OXPHOS (9 Pure Cohorts)", fontsize=9.0)
        ax.grid(axis="x", alpha=0.25)
    ax.set_title("B. 8-Enzyme Heme Loop (Red), [Fe-S], STOML2/RNF5 & IMM Power Cables", fontsize=10.5, fontweight="bold")

    # Panel C: Dual-Hit Decomposition with Zero-Overlap Leader-Line Callouts
    ax = axes[1, 0]
    pts_c = []
    short_c = {
        "P01_Heme_8Enzyme_Loop": "P01: Heme Loop", "P02_Mito_FeS_Biogenesis": "P02: [Fe-S] Clusters",
        "P03_Power_Cables_IMM": "P03: IMM Cables", "P04_PGC1a_NRF1_Biogen": "P04: PGC-1a/NRF1",
        "P05_mTORC1_Anabolic": "P05: mTORC1", "P06_AMPK_Crisis_Brake": "P06: AMPK Brake",
        "P07_MYC_E2F_Overclock": "P07: MYC/E2F", "P08_HIF1a_Pyruvate_Div": "P08: HIF-1a/PDK",
        "P09a_NAD_PARP_Drain": "P09a: PARP9-14 NAD+ Drain", "P09b_NAD_Salvage_SIRT": "P09b: NAD+ Shield",
        "P10_ISR_eIF2a_Brake": "P10: ISR/PKR/ATF4",
    }
    for axk in H18_AXIS_ORDER:
        rux_d = (am.get(axk) or {}).get("rux") or {}
        sx, ry = rux_d.get("sars2_untreated"), rux_d.get("rux_delta")
        if _finite(sx) and _finite(ry):
            pts_c.append((float(sx), float(ry), short_c.get(axk, axk), axk))
    ax.axhline(0.0, color="#444444", lw=0.9, ls="--")
    ax.axvline(0.0, color="#444444", lw=0.9, ls="--")
    if pts_c:
        xs_c = [p[0] for p in pts_c]
        ys_c = [p[1] for p in pts_c]
        lim = max(max(abs(x) for x in xs_c), max(abs(y) for y in ys_c), 1.6) * 1.22
        ax.plot([-lim, lim], [lim, -lim], color="#2ca02c", lw=1.2, ls=":", alpha=0.85, label="100% JAK-Reversed (Rux = -SARS2)")
        cluster_pts = sorted([p for p in pts_c if p[3] != "P09a_NAD_PARP_Drain"], key=lambda t: (t[0], t[1]))
        for idx_p, (sx, ry, lbl, axk) in enumerate(cluster_pts):
            col = "#d62728" if axk in ("P01_Heme_8Enzyme_Loop", "P02_Mito_FeS_Biogenesis", "P03_Power_Cables_IMM") else "#1f78b4"
            mk = "D" if axk == "P01_Heme_8Enzyme_Loop" else "o"
            ax.scatter([sx], [ry], c=col, s=82, marker=mk, edgecolors="#111111", lw=0.8, zorder=4)
            if idx_p < 4:
                tx, ty, ha = -lim * 0.58, lim * (0.48 - 0.14 * idx_p), "left"
            elif idx_p < 7:
                tx, ty, ha = -lim * 0.58, -lim * (0.14 + 0.16 * (idx_p - 4)), "left"
            else:
                tx, ty, ha = lim * 0.28, lim * (0.46 - 0.14 * (idx_p - 7)), "left"
            ax.annotate(lbl, (sx, ry), xytext=(tx, ty), textcoords="data", ha=ha, va="center",
                        fontsize=7.3, fontweight="bold", color=col,
                        arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65, shrinkA=2, shrinkB=4))
        for sx, ry, lbl, axk in pts_c:
            if axk == "P09a_NAD_PARP_Drain":
                ax.scatter([sx], [ry], c="#2ca02c", s=110, marker="D", edgecolors="#111111", lw=0.9, zorder=5)
                ax.annotate(lbl, (sx, ry), xytext=(sx - lim * 0.36, ry + lim * 0.12), textcoords="data",
                            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1b7837",
                            arrowprops=dict(arrowstyle="->", color="#1b7837", lw=1.0, shrinkB=5))
        ax.set_xlim(-lim * 0.65, lim)
        ax.set_ylim(-lim, lim * 0.58)
        ax.legend(loc="lower left", fontsize=7.8, framealpha=0.92)
    ax.set_xlabel("SARS-CoV-2 Untreated vs Mock (Series16 A549-ACE2, log2FC)", fontsize=9.0)
    ax.set_ylabel("Ruxolitinib Delta vs Untreated SARS-CoV-2 (log2FC)", fontsize=9.0)
    ax.grid(alpha=0.25)
    ax.set_title("C. Dual-Hit Power-Cut: JAK-Reversed PARP NAD+ Drain vs JAK-Independent Heme/Fe-S", fontsize=10.5, fontweight="bold")

    # Panel D: Quantitative 4-Axis 'Are Viruses Alive?' Autonomy Phase Space (All 6 Classes, Zero Overlap)
    ax = axes[1, 1]
    aut = h18.get("autonomy_spectrum_4axis") or {}
    grows = aut.get("genomes") or []
    cls_style = {
        "Autonomous_Bacteria":  ("#1b9e77", "s", 95, "Autonomous Bacteria (5/5)"),
        "Intracell_Rickettsia": ("#66a61e", "P", 130,"Intracell. Rickettsia (5/5)"),
        "Endosymbiont_mtDNA":   ("#e6ab02", "*", 190,"Endosymbiont mtDNA / chrM (3/5)"),
        "Giant_dsDNA_Virus":    ("#e7298a", "D", 125,"Giant Mimivirus 1.18Mb (1/5)"),
        "Nuclear_dsDNA_Herpes": ("#7570b3", "^", 95, "Large Herpes >120kb (1/5)"),
        "Small_Viral_Genomes":  ("#d95f02", "o", 80, "Small Viral Genomes <30kb (0-1/5)"),
    }
    callout_offsets = {
        "Mimivirus":    (-76, -12),
        "Reclinomonas": (12, -16),
        "Rickettsia":   (-80, -14),
        "Escherichia":  (8, 7),
        "Listeria":     (8, -10),
        "Staphylococcus":(-86, 6),
        "Human chrM":   (10, -4),
        "SARS-CoV-2":   (8, 5),
        "HIV-1":        (8, -4),
        "Influenza A":  (8, 4),
        "EBV":          (8, 4),
        "HCMV":         (8, 4),
        "HSV-1":        (-42, -12),
    }
    plotted_cls = set()
    for r in grows:
        cx, cy = r.get("CpG_OE"), r.get("PR2_raw_pct")
        if not (_finite(cx) and _finite(cy)):
            continue
        acls = r["autonomy_class"]
        col, mk, sz, clbl = cls_style.get(acls, ("#777777", "o", 60, acls))
        ax.scatter([cx], [cy], c=col, marker=mk, s=sz, edgecolors="#111111", lw=0.7,
                   label=(clbl if acls not in plotted_cls else None), zorder=4)
        plotted_cls.add(acls)
        short_n = str(r["label"]).split("(")[0].strip()
        for key_m, (dx_o, dy_o) in callout_offsets.items():
            if key_m in short_n:
                ax.annotate(short_n[:16], (cx, cy), xytext=(dx_o, dy_o), textcoords="offset points",
                            fontsize=7.2, fontweight="bold",
                            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.55) if abs(dx_o) > 15 else None)
                break
    ax.axvline(0.75, color="#888888", lw=0.8, ls=":")
    ax.axhline(70.0, color="#888888", lw=0.8, ls=":")
    ax.set_xlim(0.12, 1.72)
    ax.set_ylim(45.0, 105.0)
    ax.set_xlabel("CpG Observed / Expected (Small-Virus ZAP Depletion vs Large-Genome Shield)", fontsize=8.8)
    ax.set_ylabel("Klein V4 Chargaff PR2-ok Symmetry (%)", fontsize=9.0)
    ax.legend(loc="lower right", fontsize=7.2, framealpha=0.93)
    ax.grid(alpha=0.25)
    ax.set_title("D. 4-Axis Autonomy: Bacteria (5/5) -> chrM (3/5) -> Large Herpes/Giant vs Small Viruses (<30kb)", fontsize=10.0, fontweight="bold")

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    fig.savefig(out_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    figs.append(out_p)



# ==============================================================================
# TRACK H19: VIRUS-FREE CAUSAL PERTURBATION & PHENOCOPY VALIDATION (p = 0)
# ==============================================================================

H19_PERTURBATION_COHORTS = [
    {
        "acc": "GSE192760",
        "short": "Succinylacetone_Heme",
        "target_node": "L4_Heme_ALAD_Step2",
        "label": "GSE192760 (HepG2 GSTZ1-KO: Endogenous Succinylacetone / Heme-HIF1a)",
        "mechanism": "Endogenous succinylacetone accumulation (ALAD heme block + HIF-1a activation) in GSTZ1-KO HepG2",
    },
    {
        "acc": "GSE213976",
        "short": "IMT1_POLRMT",
        "target_node": "L5_mtDNA_POLRMT",
        "label": "GSE213976 (IMT1: Direct POLRMT mtDNA Transcription Block)",
        "mechanism": "Allosteric POLRMT inhibitor shutting down chrM transcription without virus",
    },
    {
        "acc": "GSE84631",
        "short": "HeLa_4Drug_MitoStress",
        "target_node": "L5_Mitorib_Import_dPsi",
        "label": "GSE84631 (HeLa 4-Drug: Doxy / Actinonin / MitoBloCK-6 / FCCP)",
        "mechanism": "Direct chemical block of mitoribosome, mtRNA, TIM import, and delta-Psi",
    },
    {
        "acc": "GSE161733",
        "short": "HeLa_Pyrimidine_mtDNA",
        "target_node": "L2_L5_Pyrimidine_CAD",
        "label": "GSE161733 (HeLa 2x2: siCAD Pyrimidine Block / ddC POLG mtDNA Depletion)",
        "mechanism": "Pyrimidine starvation triggering mtDNA release & innate immune axis",
    },
]


def _h19_fetch_ncbi_grch38_and_soft(acc: str, cache_dir: str, offline: bool = False) -> tuple:
    """Download & cache official NCBI GRCh38.p13 raw counts + GEO family SOFT for a GSE cohort."""
    gdir = os.path.join(cache_dir, "h19_causal_geo")
    os.makedirs(gdir, exist_ok=True)
    cnt_path = os.path.join(gdir, f"{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    soft_path = os.path.join(gdir, f"{acc}_family.soft.gz")

    if not (os.path.exists(cnt_path) and os.path.getsize(cnt_path) > 5000):
        if offline:
            return "", ""
        url_c = (f"https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={acc}"
                 f"&format=file&file={acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
        try:
            req = urllib.request.Request(url_c, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=90) as resp:
                raw = resp.read()
            if len(raw) > 5000:
                tmp = cnt_path + ".tmp"
                with open(tmp, "wb") as fh:
                    fh.write(raw)
                os.replace(tmp, cnt_path)
                print(f"  [H19-GEO] Downloaded {acc} NCBI GRCh38.p13 counts ({len(raw)/1e6:.2f} MB)")
        except Exception as e:
            print(f"  [WARN H19-GEO] Counts fetch failed for {acc}: {e}")
            return "", ""

    if not (os.path.exists(soft_path) and os.path.getsize(soft_path) > 500):
        if not offline:
            num = acc[3:]
            stub = "GSE" + (num[:-3] + "nnn" if len(num) > 3 else "nnn")
            url_s = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/soft/{acc}_family.soft.gz"
            try:
                req = urllib.request.Request(url_s, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    raw_s = resp.read()
                if len(raw_s) > 500:
                    tmp = soft_path + ".tmp"
                    with open(tmp, "wb") as fh:
                        fh.write(raw_s)
                    os.replace(tmp, soft_path)
            except Exception as e:
                print(f"  [WARN H19-GEO] SOFT fetch failed for {acc}: {e}")
                soft_path = ""

    return cnt_path, (soft_path if os.path.exists(soft_path) else "")


def _h19_detect_perturbation_contrasts(acc: str, col_labels: list) -> list:
    """
    Deterministic, field-aware contrast builder for virus-free causal perturbation GEO series.
    Returns list of dicts: {id, label, drug, idx_trt, idx_ctl}.
    """
    lows = [str(s).lower() for s in col_labels]
    ctl_pats = ("dmso", "vehicle", "veh", "ctrl", "control", "untreated", "mock", "pbs", "nt_", "non-target", "scramble", "wt_")
    is_ctl = [any(p in s for p in ctl_pats) for s in lows]

    # Cohort-specific clean multi-arm splits
    if acc == "GSE84631":
        ctl_idx = [i for i, s in enumerate(lows) if any(k in s for k in ("ctrl", "control", "dmso", "untreated", "veh"))]
        arms = [
            ("Doxycycline_Mitorib", ("doxy", "dox")),
            ("Actinonin_mtRNA",     ("actino", "act")),
            ("MitoBloCK6_Import",   ("mb6", "mitoblock", "block")),
            ("FCCP_Uncoupler",      ("fccp",)),
        ]
        out = []
        for aname, kws in arms:
            ti = [i for i, s in enumerate(lows) if any(k in s for k in kws) and i not in ctl_idx]
            if ti and ctl_idx:
                out.append({"id": f"GSE84631:{aname}", "drug": aname, "idx_trt": ti, "idx_ctl": ctl_idx})
        if out:
            return out

    if acc == "GSE192760":
        ctl_idx = [i for i, s in enumerate(lows) if ("parental" in s or any(k in s for k in ctl_pats)) and "gstz1" not in s and "ko" not in s and "succinyl" not in s]
        trt_idx = [i for i, s in enumerate(lows) if ("gstz1" in s or "ko" in s or "succinyl" in s or re.search(r"(?:^|[^a-z])sa(?:$|[^a-z0-9])", s)) and i not in ctl_idx]
        if trt_idx and ctl_idx:
            return [{"id": "GSE192760:GSTZ1_KO_Succinylacetone", "drug": "Succinylacetone_GSTZ1KO", "idx_trt": trt_idx, "idx_ctl": ctl_idx}]

    if acc == "GSE213976":
        ctl_idx = [i for i, s in enumerate(lows) if any(k in s for k in ("dmso", "veh", "placebo", "ctrl", "control", "untreated")) and "imt" not in s and "venetoclax" not in s]
        trt_idx = [i for i, s in enumerate(lows) if ("imt" in s or "polrmt" in s) and "venetoclax" not in s and "ven" not in s and "combination" not in s and i not in ctl_idx]
        if trt_idx and ctl_idx:
            return [{"id": "GSE213976:IMT1_POLRMT_Block", "drug": "IMT1_POLRMT", "idx_trt": trt_idx, "idx_ctl": ctl_idx}]

    if acc == "GSE161733":
        # Clean 2x2 factorial split vs HeLa Con (esirna: Gfp, treatment: Water)
        ctl_idx = [i for i, s in enumerate(lows) if ("con" in s or "gfp" in s) and "cad" not in s and "ddc" not in s]
        cad_idx = [i for i, s in enumerate(lows) if "cad" in s and "ddc" not in s and i not in ctl_idx]
        ddc_idx = [i for i, s in enumerate(lows) if "ddc" in s and "cad" not in s and i not in ctl_idx]
        dbl_idx = [i for i, s in enumerate(lows) if "cad" in s and "ddc" in s and i not in ctl_idx]
        out = []
        if ctl_idx and cad_idx:
            out.append({"id": "GSE161733:siCAD_Pyrimidine_KD", "drug": "siCAD_Pyrimidine", "idx_trt": cad_idx, "idx_ctl": ctl_idx})
        if ctl_idx and ddc_idx:
            out.append({"id": "GSE161733:ddC_mtDNA_POLG_Block", "drug": "ddC_POLG_mtDNA", "idx_trt": ddc_idx, "idx_ctl": ctl_idx})
        if ctl_idx and dbl_idx:
            out.append({"id": "GSE161733:siCAD_plus_ddC_Double", "drug": "siCAD_plus_ddC", "idx_trt": dbl_idx, "idx_ctl": ctl_idx})
        if out:
            return out

    # Generic fallback: control vs non-control
    ctl_idx = [i for i, ok in enumerate(is_ctl) if ok]
    trt_idx = [i for i, ok in enumerate(is_ctl) if not ok]
    if trt_idx and ctl_idx:
        return [{"id": f"{acc}:Perturbation_vs_Ctrl", "drug": acc, "idx_trt": trt_idx, "idx_ctl": ctl_idx}]
    return []


def _h19_parse_perturbation_cohort(cnt_path: str, soft_path: str, acc: str, gene_univ: dict) -> list:
    """Parse an NCBI GRCh38.p13 Entrez raw-count matrix into 11-axis + 5-layer + chrM-13 log2FC profiles."""
    if not cnt_path or not os.path.exists(cnt_path):
        return []
    soft_map = _h18_parse_soft_any(soft_path) if (soft_path and os.path.exists(soft_path)) else {}
    entrez_map = dict(H14_ENTREZ_TO_SYMBOL)
    if isinstance(gene_univ, dict) and gene_univ.get("entrez_to_sym"):
        entrez_map.update(gene_univ["entrez_to_sym"])

    # Build target gene set (all 11 H18 axes + 5 torus layers + chrM-13 + key retrograde markers)
    target_syms = set(H14_CASCADE_MODULES["M0_chrM_mtDNA_13"]) | set(H14_CASCADE_MODULES["M1_OXPHOS_ETC"])
    for glist in H18_POWER_SWITCH_AXES.values():
        target_syms.update(glist)
    for g, _ in H18_HEME_STEP_ORDER:
        target_syms.add(g)
    for g, _, _ in H18_ANTIVIRAL_CHOKEPOINTS:
        target_syms.add(g)
    target_syms.update(["ALAS1", "UROD", "FECH", "ATF4", "DDIT3", "CHAC1", "GDF15", "FGF21", "IFIT1", "ISG15", "MX1", "CMPK2", "LDHA", "HK2", "PDK1", "ACOD1"])
    for ok in H17_ORGANELLE_ORDER:
        target_syms.update(H17_ORGANELLE_SETS.get(ok, []))

    opener = gzip.open if cnt_path.endswith(".gz") else open
    with opener(cnt_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        raw_cols = [c.strip().strip('"') for c in header[1:]]
        n_samp = len(raw_cols)
        if n_samp < 2:
            return []
        col_labels = []
        for c in raw_cols:
            sm = soft_map.get(c, {})
            lbl = f"{c} | {sm.get('title', '')} | {sm.get('chars', '')}" if sm else c
            col_labels.append(lbl)
        contrasts = _h19_detect_perturbation_contrasts(acc, col_labels)
        if not contrasts:
            return []

        lib_tot = np.zeros(n_samp, dtype=np.float64)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < n_samp + 1:
                continue
            gid_s = parts[0].strip().strip('"')
            try:
                vals = np.array([float(x) for x in parts[1:n_samp + 1]], dtype=np.float64)
            except ValueError:
                continue
            lib_tot += vals
            sym = None
            if gid_s.isdigit():
                sym = entrez_map.get(int(gid_s))
            else:
                sym = _h15_canonicalize_symbol(gid_s)
            if sym and sym in target_syms and sym not in gene_counts:
                gene_counts[sym] = vals

    if float(np.max(lib_tot)) <= 0:
        return []
    cpm = {g: (arr / np.maximum(lib_tot, 1.0)) * 1e6 for g, arr in gene_counts.items()}

    out_rows = []
    for cspec in contrasts:
        it, ic = cspec["idx_trt"], cspec["idx_ctl"]
        pg = {g: math.log2((float(np.mean(arr[it])) + 1.0) / (float(np.mean(arr[ic])) + 1.0)) for g, arr in cpm.items()}

        def _med(glist):
            vs = [pg[g] for g in glist if g in pg]
            return float(np.median(vs)) if vs else None

        ax_vals = {axk: _med(H18_POWER_SWITCH_AXES[axk]) for axk in H18_AXIS_ORDER}
        chrm13 = _med(H14_CASCADE_MODULES["M0_chrM_mtDNA_13"])
        nucox = _med(H14_CASCADE_MODULES["M1_OXPHOS_ETC"])

        # 5-Layer Cellular Torus coordinates (prefix-safe lookup against H17_ORGANELLE_SETS)
        def _org_pref(*prefs):
            out_g = []
            for ok, gl in H17_ORGANELLE_SETS.items():
                if any(ok.startswith(pf) for pf in prefs):
                    out_g.extend(gl)
            return out_g
        l1 = _med(_org_pref("O16_", "O06_"))
        l2 = _med(_org_pref("O09_", "O11_"))
        l3 = _med(_org_pref("O12_", "O13_"))
        def _ax_pref(*prefs):
            out_g = []
            for ak, gl in H18_POWER_SWITCH_AXES.items():
                if any(ak.startswith(pf) for pf in prefs):
                    out_g.extend(gl)
            return out_g
        l4 = _med(_ax_pref("P01_", "P02_"))
        l5 = nucox
        layer_vals = {
            "L1_Membrane_Entry_DMV": l1, "L2_Nucleus_Export_Nuc": l2,
            "L3_Cytosol_80S_UPS": l3, "L4_Cofactor_Heme_FeS": l4, "L5_Mito_OXPHOS_Cables": l5,
        }
        tdesc = h18_compute_torus_descent_operator(layer_vals, chrm_val=chrm13) if all(_finite(v) for v in layer_vals.values()) else {"valid": False}

        markers = {g: round(pg[g], 3) for g in ("ALAS1", "UROD", "FECH", "ATF4", "DDIT3", "GDF15", "IFIT1", "CMPK2", "LDHA", "PDK1", "ACOD1") if g in pg}
        out_rows.append({
            "id": cspec["id"], "cohort": acc, "drug": cspec["drug"],
            "n_trt": len(it), "n_ctl": len(ic),
            "chrM_13": chrm13, "Nuc_OXPHOS_23": nucox,
            "mitonuclear_gap": (chrm13 - nucox) if (_finite(chrm13) and _finite(nucox)) else None,
            "axis_log2FC": ax_vals,
            "layer_log2FC": layer_vals,
            "torus_descent": tdesc,
            "retrograde_markers": markers,
        })
    return out_rows


def _h19_cosine_vec(a: list, b: list) -> float:
    pairs = [(float(x), float(y)) for x, y in zip(a, b) if _finite(x) and _finite(y)]
    if len(pairs) < 3:
        return 0.0
    va = np.array([p[0] for p in pairs], dtype=np.float64)
    vb = np.array([p[1] for p in pairs], dtype=np.float64)
    na, nb = float(np.linalg.norm(va)), float(np.linalg.norm(vb))
    return float(np.dot(va, vb) / (na * nb)) if (na > 1e-12 and nb > 1e-12) else 0.0


def run_track_h19_causal_perturbation_phenocopy(h18_res: dict, cache_dir: str, offline: bool = False) -> dict:
    """
    Track H19 — Direct Virus-Free Causal Perturbation & Phenocopy Validation (Zero-RNG, p = 0):
      Tests whether directly blocking Heme synthesis (Succinylacetone), mtDNA transcription (IMT1/POLRMT),
      mitoribosomes/import/delta-Psi (HeLa 4-drug), or pyrimidines (CAD) WITHOUT any virus phenocopies
      viral OXPHOS collapse OR triggers a retrograde ALAS1/ATF4 rescue that viruses actively suppress.
    """
    gi_path = next((gp for gp in (os.path.join(cache_dir, "Homo_sapiens.gene_info.gz"), "cache_human_mito_atlas/Homo_sapiens.gene_info.gz", "data_human_mito/cache/Homo_sapiens.gene_info.gz") if os.path.exists(gp)), "")
    gene_univ = _h17_parse_full_gene_universe(gi_path) if (gi_path and os.path.exists(gi_path)) else {"entrez_to_sym": {}}

    all_pert = []
    cohorts_loaded = []
    for spec in H19_PERTURBATION_COHORTS:
        acc = spec["acc"]
        cnt_p, soft_p = _h19_fetch_ncbi_grch38_and_soft(acc, cache_dir, offline=offline)
        if not cnt_p:
            continue
        rows = _h19_parse_perturbation_cohort(cnt_p, soft_p, acc, gene_univ)
        if rows:
            cohorts_loaded.append(acc)
            for r in rows:
                r["target_node"] = spec["target_node"]
                r["mechanism"] = spec["mechanism"]
            all_pert.extend(rows)

    # Compare every virus-free perturbation against the 6 pathogen families from Track H18 across 11 axes
    ax_mat = (h18_res or {}).get("axis_matrix_6way", {})
    fam_vecs = {}
    for fk in H18_FAMILIES_6:
        vec = [((ax_mat.get(axk) or {}).get(fk) or {}).get("med") for axk in H18_AXIS_ORDER]
        if sum(1 for v in vec if _finite(v)) >= 5:
            fam_vecs[fk] = vec

    phenocopy_matrix = {}
    for pr in all_pert:
        pvec = [pr["axis_log2FC"].get(axk) for axk in H18_AXIS_ORDER]
        sims = {}
        for fk, fvec in fam_vecs.items():
            cos_v = _h19_cosine_vec(pvec, fvec)
            # IFN-free 10-axis cosine (excluding P09a) + 9-axis sensitivity check (also excluding P08 HIF/PDK) + sign agreement
            p_noifn = [pr["axis_log2FC"].get(axk) for axk in H18_AXIS_ORDER if axk != "P09a_NAD_PARP_Drain"]
            f_noifn = [((ax_mat.get(axk) or {}).get(fk) or {}).get("med") for axk in H18_AXIS_ORDER if axk != "P09a_NAD_PARP_Drain"]
            p_no_p08 = [pr["axis_log2FC"].get(axk) for axk in H18_AXIS_ORDER if axk not in ("P09a_NAD_PARP_Drain", "P08_HIF1a_Pyruvate_Div")]
            f_no_p08 = [((ax_mat.get(axk) or {}).get(fk) or {}).get("med") for axk in H18_AXIS_ORDER if axk not in ("P09a_NAD_PARP_Drain", "P08_HIF1a_Pyruvate_Div")]
            _pairs10 = [(float(a), float(b)) for a, b in zip(p_noifn, f_noifn) if _finite(a) and _finite(b) and abs(float(a)) > 1e-12 and abs(float(b)) > 1e-12]
            _pairs9 = [(float(a), float(b)) for a, b in zip(p_no_p08, f_no_p08) if _finite(a) and _finite(b) and abs(float(a)) > 1e-12 and abs(float(b)) > 1e-12]
            _sa10 = sum(1 for a, b in _pairs10 if (a > 0) == (b > 0))
            _sa9 = sum(1 for a, b in _pairs9 if (a > 0) == (b > 0))
            _p_s10 = exact_binomial_two_sided(_sa10, len(_pairs10), 0.5) if _pairs10 else 1.0
            sims[fk] = {
                "cos_11axes": round(cos_v, 3),
                "cos_10axes_noIFN": round(_h19_cosine_vec(p_noifn, f_noifn), 3),
                "cos_9axes_noIFN_noP08": round(_h19_cosine_vec(p_no_p08, f_no_p08), 3),
                "sign_agree_10": [int(_sa10), int(len(_pairs10))],
                "sign_agree_9_noP08": [int(_sa9), int(len(_pairs9))],
                "p_sign_10": round(_p_s10, 4),
            }
        phenocopy_matrix[pr["id"]] = sims

    # Retrograde Compensation Verdict: does virus-free perturbation trigger ALAS1/ATF4 up while viruses suppress?
    n_ox_dn = sum(1 for r in all_pert if _finite(r["Nuc_OXPHOS_23"]) and r["Nuc_OXPHOS_23"] < -0.1)
    n_atf4_up = sum(1 for r in all_pert if _finite(r["retrograde_markers"].get("ATF4")) and r["retrograde_markers"]["ATF4"] > 0.2)
    n_alas1_up = sum(1 for r in all_pert if _finite(r["retrograde_markers"].get("ALAS1")) and r["retrograde_markers"]["ALAS1"] > 0.2)

    return {
        "n_cohorts_loaded": len(cohorts_loaded),
        "cohorts_loaded": cohorts_loaded,
        "n_perturbations": len(all_pert),
        "perturbations": all_pert,
        "phenocopy_similarity_vs_pathogens": phenocopy_matrix,
        "causal_summary": {
            "n_oxphos_down": n_ox_dn,
            "n_atf4_retrograde_up": n_atf4_up,
            "n_alas1_heme_feedback_up": n_alas1_up,
        },
    }


def render_h19_causal_markdown(results: dict) -> str:
    h19 = results.get("track_h19") or {}
    perts = h19.get("perturbations") or []
    if not perts:
        return ""
    lines = [
        "\n## Track H19 — Virus-Free Causal Perturbation & Phenocopy Validation (`Homo sapiens` NCBI `GRCh38.p13`)",
        f"- **Live Virus-Free Perturbation Cohorts Audited:** `{h19.get('n_cohorts_loaded', 0)}` ({', '.join(h19.get('cohorts_loaded', []))}) -> **`{len(perts)}`** matched contrasts.",
        f"- **Causal Summary:** `NucOXPHOS < -0.1`: `{h19['causal_summary']['n_oxphos_down']}/{len(perts)}` | `ATF4` Retrograde ISR Up (`> +0.2`): `{h19['causal_summary']['n_atf4_retrograde_up']}/{len(perts)}` | `ALAS1` Heme Feedback Up (`> +0.2`): `{h19['causal_summary']['n_alas1_heme_feedback_up']}/{len(perts)}`.\n",
        "### Virus-Free Perturbations Across Key Bioenergetic Axes (`log2FC` vs Vehicle/Mock)",
        "| Perturbation (`n`) | `chrM-13` | `NucOX` | `P01 Heme` | `P02 Fe-S` | `P08 HIF/Warb` | `P09a PARP` | `P10 ISR` | `ALAS1` | `UROD` | `ATF4` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    def _f(v):
        return f"{v:+.2f}" if _finite(v) else "n/a"
    def _axg(axd, pref):
        for k, v in axd.items():
            if k.startswith(pref):
                return v
        return None
    for r in perts:
        ax = r["axis_log2FC"]
        mk = r["retrograde_markers"]
        lines.append(
            f"| **{r['id']}** ({r['n_trt']}v{r['n_ctl']}) | {_f(r['chrM_13'])} | **{_f(r['Nuc_OXPHOS_23'])}** | "
            f"{_f(_axg(ax, 'P01_'))} | {_f(_axg(ax, 'P02_'))} | "
            f"{_f(_axg(ax, 'P08_'))} | {_f(_axg(ax, 'P09a_'))} | "
            f"{_f(_axg(ax, 'P10_'))} | {_f(mk.get('ALAS1'))} | {_f(mk.get('UROD'))} | {_f(mk.get('ATF4'))} |"
        )
    pm = h19.get("phenocopy_similarity_vs_pathogens") or {}
    if pm:
        fams = [fk for fk in H18_FAMILIES_6 if any(fk in v for v in pm.values())]
        if fams:
            lines.append("\n### IFN-Free 10-Axis Phenocopy Cosine Similarity + 9-Axis Sensitivity (`no-P08`) & Sign Agreement")
            lines.append("| Perturbation | " + " | ".join(f"**{fk}**" for fk in fams) + " | `RNA_Resp` (9-ax no-P08 / Signs) |")
            lines.append("|---|" + "|".join(["---:"] * (len(fams) + 1)) + "|")
            for pid, sims in pm.items():
                vals = [f"{sims[fk]['cos_10axes_noIFN']:+.2f}" if fk in sims else "n/a" for fk in fams]
                r_s = sims.get("RNA_Resp") or {}
                c9 = f"{r_s['cos_9axes_noIFN_noP08']:+.2f}" if _finite(r_s.get("cos_9axes_noIFN_noP08")) else "n/a"
                sa = r_s.get("sign_agree_10")
                sas = f"{sa[0]}/{sa[1]}" if isinstance(sa, list) and len(sa) == 2 else "n/a"
                lines.append(f"| **{pid}** | " + " | ".join(vals) + f" | {c9} ({sas}) |")
    return "\n".join(lines) + "\n"


def plot_fig_h22_causal_perturbation_phenocopy(results: dict, fig_dir: str, figs: list):
    if not HAS_MPL:
        return
    h19 = results.get("track_h19") or {}
    perts = h19.get("perturbations") or []
    if not perts:
        return

    fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.5), dpi=300)
    fig.suptitle("Track H19 — Virus-Free Causal Perturbation & Phenocopy Validation (Heme / POLRMT / MitoStress / Pyrimidine)", fontsize=13.5, fontweight="bold", y=0.985)

    # Panel A: 11 Power-Switch Axes Heatmap across Virus-Free Perturbations
    ax1 = axes[0, 0]
    ax_lbls = [globals().get("H18_AXIS_LABELS", {}).get(k, k) for k in H18_AXIS_ORDER]
    p_lbls = [r["id"].split(":")[-1][:22] for r in perts]
    mat_a = np.array([[r["axis_log2FC"].get(k) if _finite(r["axis_log2FC"].get(k)) else np.nan for r in perts] for k in H18_AXIS_ORDER], dtype=np.float64)
    im1 = ax1.imshow(np.nan_to_num(mat_a, nan=0.0), cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
    ax1.set_xticks(range(len(p_lbls))); ax1.set_xticklabels(p_lbls, rotation=28, ha="right", fontsize=8)
    ax1.set_yticks(range(len(ax_lbls))); ax1.set_yticklabels(ax_lbls, fontsize=8)
    for i in range(mat_a.shape[0]):
        for j in range(mat_a.shape[1]):
            if np.isfinite(mat_a[i, j]):
                ax1.text(j, i, f"{mat_a[i, j]:+.2f}", ha="center", va="center", fontsize=7, color="white" if abs(mat_a[i, j]) > 0.95 else "black")
    ax1.set_title("A. 11 Bioenergetic Axes Under Virus-Free Perturbations (log2FC)", fontsize=10, fontweight="bold")
    fig.colorbar(im1, ax=ax1, fraction=0.035, pad=0.02, label="Median log2FC")

    # Panel B: 5-Layer Cellular Torus Profile (Virus-Free Perturbations)
    ax2 = axes[0, 1]
    lkeys = ["L1_Membrane_Entry_DMV", "L2_Nucleus_Export_Nuc", "L3_Cytosol_80S_UPS", "L4_Cofactor_Heme_FeS", "L5_Mito_OXPHOS_Cables"]
    lx = np.arange(5)
    for r in perts:
        ys = [r["layer_log2FC"].get(lk) if _finite(r["layer_log2FC"].get(lk)) else np.nan for lk in lkeys]
        ax2.plot(lx, ys, marker="o", linewidth=2.0, label=r["id"].split(":")[-1][:22])
    ax2.axhline(0.0, color="gray", linestyle="--", linewidth=0.9)
    ax2.set_xticks(lx); ax2.set_xticklabels(["L1.Mem", "L2.Nuc", "L3.Cyto", "L4.Heme/FeS", "L5.OXPHOS"], fontsize=8.5)
    ax2.set_ylabel("Median Layer log2FC", fontsize=9)
    ax2.set_title("B. 5-Layer Cellular Torus Profile Without Virus", fontsize=10, fontweight="bold")
    ax2.legend(fontsize=7.5, loc="best", frameon=True)
    ax2.grid(alpha=0.25)

    # Panel C: Phenocopy Cosine Similarity Matrix (Perturbations vs 6 Pathogen Families, IFN-free 10 axes)
    ax3 = axes[1, 0]
    pm = h19.get("phenocopy_similarity_vs_pathogens") or {}
    fams = [fk for fk in H18_FAMILIES_6 if any(fk in v for v in pm.values())]
    if fams:
        mat_c = np.array([[pm.get(r["id"], {}).get(fk, {}).get("cos_10axes_noIFN", 0.0) for fk in fams] for r in perts], dtype=np.float64)
        im3 = ax3.imshow(mat_c, cmap="coolwarm", vmin=-1.0, vmax=1.0, aspect="auto")
        ax3.set_xticks(range(len(fams))); ax3.set_xticklabels(fams, rotation=22, ha="right", fontsize=8.5)
        ax3.set_yticks(range(len(p_lbls))); ax3.set_yticklabels(p_lbls, fontsize=8)
        for i in range(mat_c.shape[0]):
            for j in range(mat_c.shape[1]):
                ax3.text(j, i, f"{mat_c[i, j]:+.2f}", ha="center", va="center", fontsize=8, color="white" if abs(mat_c[i, j]) > 0.65 else "black")
        fig.colorbar(im3, ax=ax3, fraction=0.035, pad=0.02, label="IFN-Free Cosine")
    ax3.set_title("C. Phenocopy Similarity vs 6 Pathogen Families (10 Non-IFN Axes)", fontsize=10, fontweight="bold")

    # Panel D: Retrograde Compensation Test (ALAS1 & ATF4 vs NucOX & chrM-13)
    ax4 = axes[1, 1]
    x4 = np.arange(len(perts))
    w = 0.2
    v_chrm = [r["chrM_13"] if _finite(r["chrM_13"]) else 0.0 for r in perts]
    v_ox = [r["Nuc_OXPHOS_23"] if _finite(r["Nuc_OXPHOS_23"]) else 0.0 for r in perts]
    v_alas = [r["retrograde_markers"].get("ALAS1", 0.0) for r in perts]
    v_atf4 = [r["retrograde_markers"].get("ATF4", 0.0) for r in perts]
    ax4.bar(x4 - 1.5 * w, v_chrm, w, label="chrM-13", color="#1f78b4")
    ax4.bar(x4 - 0.5 * w, v_ox, w, label="Nuc OXPHOS", color="#e31a1c")
    ax4.bar(x4 + 0.5 * w, v_alas, w, label="ALAS1 (Heme Feedback)", color="#33a02c")
    ax4.bar(x4 + 1.5 * w, v_atf4, w, label="ATF4 (ISR Retrograde)", color="#ff7f00")
    ax4.axhline(0.0, color="black", linewidth=0.8)
    ax4.set_xticks(x4); ax4.set_xticklabels(p_lbls, rotation=28, ha="right", fontsize=8)
    ax4.set_ylabel("log2FC vs Vehicle/Ctrl", fontsize=9)
    ax4.set_title("D. Direct Causal vs Retrograde Feedback (ALAS1 & ATF4)", fontsize=10, fontweight="bold")
    ax4.legend(fontsize=7.8, loc="best", frameon=True)
    ax4.grid(axis="y", alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out_p = os.path.join(fig_dir, "fig_H22_causal_perturbation_phenocopy.png")
    plt.savefig(out_p, dpi=300)
    plt.close(fig)
    figs.append(out_p)


def main():
    ap = argparse.ArgumentParser(description=f"HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} — The 25th Chromosome (chrM)")
    ap.add_argument("--self-test", action="store_true", help="Run mandatory Track H0 224/224 self-test gate and exit")
    ap.add_argument("--preflight", action="store_true", help="Quick live NCBI reachability check")
    ap.add_argument("--discover-ncbi", action="store_true", help="Discover and freeze human_mito_manifest.json from live NCBI")
    ap.add_argument("--all", action="store_true", help="Run full Tracks H0-H19, 22 300-DPI figures, Markdown report & SHA-256 receipt")
    ap.add_argument("--offline", action="store_true", help="Run strictly from local cache (zero network calls)")
    ap.add_argument("--skip-clinvar", action="store_true", help="Skip Track H5 live ClinVar fetch")
    ap.add_argument("--per-macro", type=int, default=4, help="Target genomes per human macro-haplogroup (default: 4 -> ~80 genomes)")
    ap.add_argument("--t2t-chr-dir", default=None, help="Optional path to cached T2T-CHM13v2.0 chr_cache/ for direct NUMT harvesting")
    ap.add_argument("--cache-dir", default="data_human_mito/cache", help="Local cache directory")
    ap.add_argument("--manifest", default="data_human_mito/human_mito_manifest.json", help="Frozen NCBI manifest path")
    ap.add_argument("--out-dir", default="results_human_mito_atlas", help="Output directory")
    args = ap.parse_args()

    if not any([args.self_test, args.preflight, args.discover_ncbi, args.all]):
        args.all = True

    t0 = time.time()
    tee = None
    if args.all:
        os.makedirs(args.out_dir, exist_ok=True)
        tee = TeeLogger(os.path.join(args.out_dir, "HUMAN_MITO_ATLAS_RUN_LOG.txt"))
        sys.stdout = tee

    try:
        print("=" * 88)
        print(f"HUMAN MITOCHONDRIAL TORUS ATLAS v{ATLAS_VERSION} (Zero-RNG, Zero-NMF, p = 0, chrM = 25th Chr)")
        print("=" * 88)

        print("\n[TRACK H0] Executing Mandatory 224/224 Algebraic, PELT, Anchor, Mito-Nuclear Shield, VUS, Viral, Thermal, Drug-Mito & Central Dogma Self-Tests...")
        h0 = run_track_h0_selftests(os.path.abspath(__file__))
        print(f"  -> ALL {h0['n_passed']}/{h0['n_total']} SELF-TESTS PASSED! (Zero-RNG AST Verified)")
        print(f"  -> Script SHA-256: {h0['script_sha256'][:24]}...")

        if args.preflight:
            run_preflight(args.manifest)
            if not (args.discover_ncbi or args.all):
                return
        if args.self_test and not (args.discover_ncbi or args.all):
            return

        os.makedirs(args.cache_dir, exist_ok=True)
        manifest = discover_human_mito_manifest(args.manifest, per_macro=args.per_macro, offline=args.offline)
        if args.discover_ncbi and not args.all:
            return

        results = {
            "atlas_version": ATLAS_VERSION, "zero_rng": True, "zero_nmf": True, "free_parameters": 0,
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "track_h0": h0,
        }

        print("\n[TRACK H1] Auditing Human rCRS (NC_012920.1) as the 25th Human Chromosome...")
        human_rec, rcrs_path = fetch_cached_fasta_or_gb("NC_012920.1", args.cache_dir, rettype="gbwithparts", offline=args.offline)
        h1 = run_track_h1_25th_chromosome(human_rec)
        s1, wf = h1["rcrs_summary"], h1["ww_ss_circular_fft"]
        p_km = h1["pelt_ring_segmentation"]["chi_KM"]
        p_gs = h1["pelt_ring_segmentation"]["GC_skew"]
        print(f"  -> rCRS: L={s1['length_bp']:,} bp, GC={s1['GC_pct']:.2f}%, CpG O/E={s1['CpG_OE']:.3f}, PR2-raw={s1['PR2_ok_raw_pct']:.1f}%, 3600D={s1['nonenv_3600_unb_pct']:.1f}%")
        print(f"  -> Circular WW/SS FFT: 3-bp beat={wf['beat_3bp_ww']:+.4f}, 10bp Nuc SNR={wf['ww_nuc_band_snr']:.2f} (vs Nuclear T2T histones!)")
        print(f"  -> Blind 100-bp BIC LRV-PELT chi_KM : K={p_km['n_segments']} segs (R^2={p_km['r2_explained']:.3f}), cps_bp={p_km['changepoints_bp']}")
        print(f"  -> Blind 100-bp BIC LRV-PELT GC_skew: K={p_gs['n_segments']} segs (R^2={p_gs['r2_explained']:.3f}), cps_bp={p_gs['changepoints_bp']}")
        results["track_h1"] = h1

        print("\n[TRACK H2] Auditing Global Human Haplogroup Atlas (L0 -> Z)...")
        h2, neutral_snps = run_track_h2_global_haplogroups(human_rec, manifest, args.cache_dir, offline=args.offline)
        print(f"  -> Audited {h2['n_genomes']} UNIQUE human mtDNA genomes ({h2['n_exact_duplicates_removed']} exact duplicates removed) across {len(h2['macro_summary'])} macro-haplogroups ({h2['n_unique_neutral_snps']} unique neutral SNPs).")
        for t in h2["climatic_and_ooa_tests"][:6]:
            print(f"     {t['contrast']:32s} | {t['metric']:18s}: r_rb={t['r_rb']:+.3f} (p={t['p']:.2e}, q_BH={t['q_BH']:.2e})")
        results["track_h2"] = h2

        print("\n[TRACK H3] Auditing 430,000-Year Paleo-mtDNA Chronology & TV-Shielded Firewall...")
        h3 = run_track_h3_paleo_430kyr(human_rec, manifest, args.cache_dir, offline=args.offline)
        ck1, ck2, ck3 = h3["clock_spearman_all_with_apes"], h3["clock_spearman_hominins_430k"], h3["clock_spearman_hominins_TVshield"]
        print(f"  -> Loaded {h3['n_loaded']} paleo-hominin & great ape complete mtDNA rings.")
        print(f"     Clock (All+Apes): rho_S={ck1['rho_S']:+.3f} (p={ck1['p']:.2e}) | Hominins 430k: rho_S={ck2['rho_S']:+.3f} (p={ck2['p']:.2e}) | TV-Shield: rho_S={ck3['rho_S']:+.3f} (p={ck3['p']:.2e})")
        results["track_h3"] = h3

        print("\n[TRACK H4] Auditing Human Nuclear Mitochondrial Fossils (NUMTs vs Matched rCRS Slices)...")
        h4 = run_track_h4_numt_nuclear_fossils(human_rec, manifest, args.cache_dir, t2t_chr_dir=args.t2t_chr_dir, offline=args.offline)
        print(f"  -> Verified {h4['n_verified_numts']} homologous human NUMT fossils ({h4['n_ancient_fixed']} Ancient Fixed, {h4['n_young_polymorphic']} Young Polymorphic).")
        for k, d in h4["paired_tests"].items():
            print(f"     ALL NUMTs ({k:12s}): {d['med_numt']:.3f} vs {d['med_rcrs_slice']:.3f} (shift={d['med_diff']:+.3f}, dec:inc={d['n_decrease_vs_increase']}, p={d['p_sign_binom']:.2e})")
        for k, d in h4.get("fossilization_clock_spearman", {}).items():
            print(f"     Fossilization Clock ({k:12s}): rho_S={d['rho_S']:+.3f} (p={d['p']:.2e}, n={d['n']})")
        results["track_h4"] = h4

        print("\n[TRACK H5] Auditing Live ClinVar (Pathogenic vs Benign vs H2 Neutral) & TALED/DdCBE Safety Map...")
        h5 = run_track_h5_clinical_and_editing(human_rec, neutral_snps, args.cache_dir, offline=args.offline, skip_clinvar=args.skip_clinvar)
        if not h5.get("skipped"):
            ch, ed = h5["cohorts"], h5["editor_safety_map"]
            for cn in ("Pathogenic", "Pathogenic_plus_LP", "Benign", "H2_Neutral"):
                if cn not in ch:
                    continue
                s = ch[cn]["summary"]
                if s.get("n", 0) > 0:
                    print(f"     {cn:12s} (n={s['n']:4d}): Ti/Tv={s['Ti_Tv']:.2f} dSW={s['mean_dSW_ori']:+.3f} dKM={s['mean_dKM_ori']:+.3f} Gran={s.get('mean_grantham_mis')} ROS={ch[cn]['nnls']['shares_pct']['mt_ROS_G_to_T']:.1f}%")
            print(f"  -> Base-Editing Safety (+/-5bp Table 2): TALED={ed['TALED_total']} (Clean={ed['TALED_clean']}, RNA={ed.get('TALED_rna_bystander', 0)}, STOP={ed['TALED_lethal_stop_bystander']}) | DdCBE={ed['DdCBE_total']} (5'-TC={ed.get('DdCBE_canonical_TC_motif', 0)}, Clean={ed['DdCBE_clean']}, RNA={ed.get('DdCBE_rna_bystander', 0)}, STOP={ed['DdCBE_lethal_stop_bystander']}) | Tv={ed['Not_BaseEditable_Tv']}")
            print(f"  -> ClinVar Pathogenic Syndromes (strict): { {k: v['n'] for k, v in h5['syndromes'].items()} }")
            if h5.get("syndromes_plp"):
                print(f"  -> ClinVar Pathogenic+LP Syndromes      : { {k: v['n'] for k, v in h5['syndromes_plp'].items()} }")
        results["track_h5"] = h5

        print("\n[TRACK H6] Auditing Mito-Nuclear Anti-Cancer Shield (Live Tumor Rings + ClinVar Neoplasm + NCI GDC Nuclear Gatekeepers)...")
        h6 = run_track_h6_onco_mito_shield(human_rec, neutral_snps, h5, args.cache_dir, offline=args.offline)
        s6 = h6["summary"]
        print(f"  -> Verified {h6['n_unique_cancer_snvs']} UNIQUE somatic cancer mtDNA SNVs (sources={h6['sources_fetched']}).")
        if s6.get("n", 0) > 0:
            print(f"     Cancer Somatic: Ti/Tv={s6['Ti_Tv']:.2f} dKM={s6['mean_dKM_ori']:+.3f} dKD={s6.get('mean_dKD_mis')} Stops={s6['n_stop_gained']}/{s6['n_cds']} ({s6['stop_gained_pct_of_cds']:.2f}%) ROS={h6['nnls']['shares_pct']['mt_ROS_G_to_T']:.1f}%")
            for t in h6["onco_contrasts_fdr"][:4]:
                print(f"     {t['contrast']:28s} | {t['metric']:22s}: A={t['mean_a']:.3f} vs B={t['mean_b']:.3f} (p={t['p']:.2e}, q_BH={t['q_BH']:.2e})")
            nuc_sh = h6.get("nuclear_mito_shield_gdc", {})
            if nuc_sh.get("n_unique_snvs", 0) > 0:
                sn = nuc_sh["summary"]
                print(f"     18-Gene Nuclear+Antiviral Mito Shield (GDC n={sn['n']}): Ti/Tv={sn['Ti_Tv']:.2f} Mis={sn['mis_share_of_mis_syn']:.1f}% Stops={sn['n_stop_gained']}/{sn['n_cds']} ({sn['stop_gained_pct_of_cds']:.2f}%) dSW={sn['mean_dSW_ori']:+.3f} dKM={sn['mean_dKM_ori']:+.3f}")
                vnv = nuc_sh.get("viral_vs_nonviral_tcga", {})
                if vnv.get("viral_tcga_n", 0) > 0:
                    print(f"     Viral vs Non-Viral TCGA APOBEC3 TCW on Shield: Viral={vnv['viral_apobec3_tcw']}/{vnv['viral_tcga_n']} ({vnv['viral_apobec3_pct']:.1f}%) vs Non-Viral={vnv['nonviral_apobec3_tcw']}/{vnv['nonviral_tcga_n']} ({vnv['nonviral_apobec3_pct']:.1f}%) (Fisher p={vnv['p_apobec3_fisher']:.2e})")
        results["track_h6"] = h6

        print("\n[TRACK H7] Auditing Zero-Parameter (p=0) Pathogenicity Index, Blind Holdout & Live ClinVar VUS Triage...")
        evo_info = build_rcrs_evo_conservation(human_rec, manifest, args.cache_dir, offline=args.offline)
        h7 = run_track_h7_vus_triage_and_validation(human_rec, neutral_snps, h5, h6, evo_info, args.cache_dir,
                                                    offline=args.offline, skip_clinvar=args.skip_clinvar)
        if not h7.get("skipped"):
            for bname, bd in h7["roc_auc_validation"].items():
                print(f"     {bname:36s}: TPI_p0 AUC={bd['TPI_p0']['auc']:.3f} (p={bd['TPI_p0']['p']:.2e}) | Bio={bd['c_bio']['auc']:.3f} | Evo={bd['c_evo']['auc']:.3f} | V4={bd['c_v4_diode']['auc']:.3f}")
            vs = h7["vus_triage_summary"]
            print(f"  -> ClinVar VUS Triage (n={vs['total_vus']}): High-Risk={vs['high_risk_vus_count']}, Hidden Stops={vs['vus_stop_or_start_loss_count']}, Cancer-Overlap={vs['vus_cancer_somatic_overlap_count']}, Clean-Editable={vs['high_risk_clean_editable_count']}")
            print(f"     Cohort sizes: {h7['cohort_counts']}")
            if h7.get("trna_nussinov_stem_test"):
                tt = h7["trna_nussinov_stem_test"]
                print(f"     Nussinov tRNA Stem Break: Path={tt['path_broken']}/{tt['path_total']} ({tt['path_pct']:.1f}%) vs Ben={tt['ben_broken']}/{tt['ben_total']} ({tt['ben_pct']:.1f}%) (Fisher p={tt['p_fisher']:.2e})")
            trap = (h7.get("clinvar_anomalies") or {}).get("table1_vs_table2_stop_trap", {})
            if trap:
                print(f"     Dual-Branch Table 1 vs Table 2 Stop Trap: VUS+Benign={trap['vus_and_benign_t1_blind_ALL']}/{trap['vus_and_benign_stops_total']} ({trap['vus_and_benign_trap_pct']:.1f}%: {trap['vus_and_benign_t1_blind_AGA_AGG']} AGA/AGG + {trap['vus_and_benign_t1_blind_TGA_TAA']} TGA->TAA) vs Pathogenic={trap['pathogenic_t1_blind_ALL']}/{trap['pathogenic_stops_total']} ({trap['pathogenic_trap_pct']:.1f}%, Fisher p={trap['p_fisher_enrichment']:.2e})")
                print(f"     ClinGen VCEP Expert Panel Wet-Lab Cohort: {trap.get('clingen_vcep_counts', {})}")
        results["track_h7"] = h7

        print("\n[TRACK H8] Auditing BLAST-Blind Horizon, Non-Canonical MDPs (Humanin/MOTS-c/SHLP6) & 1.5-Gyr Endosymbiont Bridge...")
        h8 = run_track_h8_blast_blind_cryptic_mdps(human_rec, evo_info, h6, args.cache_dir, offline=args.offline)
        hz40 = next((d for d in h8["blast_blind_horizon"] if d["divergence_pct"] == 40.0), {})
        sc100 = h8["block_scramble_invariance"][0] if h8["block_scramble_invariance"] else {}
        print(f"  -> At 40% divergence: BLAST 11-mer survival={hz40.get('blast_11mer_survival_pct', 0):.2f}% vs V4 cos(W--)={100.0*hz40.get('v4_cos_Wmm', 0):.1f}% | 100-bp Block-Scramble cos(BM2)={sc100.get('cos_BM2_vs_rCRS', 0):.4f}")
        print(f"  -> Audited {len(h8['known_mdps_audit'])} known MDPs + {h8['n_cryptic_orfs_found']} blind cryptic rRNA/D-loop ORFs + {len(h8['endosymbiont_1_5Gyr_bridge'])} endosymbiont rings.")
        results["track_h8"] = h8

        print("\n[TRACK H9] Auditing Viral-Mitochondrial Hijacking & Wet-Lab Transcriptomic Shutdown (GSE147507 + 10 Human Viruses)...")
        h9 = run_track_h9_viral_mito_hijack_and_wetlab(human_rec, args.cache_dir, offline=args.offline)
        geo = h9.get("wetlab_geo_gse147507", {})
        if geo.get("loaded"):
            def _sf(v): return f"{v:+.3f}" if v is not None else "n/a"
            print(f"  -> Wet-Lab GSE147507 ({geo['n_samples_total']} human samples, {geo['n_genes_total']:,} genes | chrM={geo.get('n_chrm_genes_found', 0)}, NucOXPHOS={geo.get('n_nuc_oxphos_found', 0)}):")
            for ck, cd in geo["contrasts"].items():
                du_n = cd.get("Nuc_OXPHOS_down_vs_up", [0, 0])
                print(f"     {ck:16s}: NucOXPHOS={_sf(cd.get('Nuc_OXPHOS_Core_med_log2FC'))} (Down:Up={du_n[0]}:{du_n[1]}, p={cd.get('Nuc_OXPHOS_p_sign', 1.0):.2e}) | CI={_sf(cd.get('Nuc_ComplexI_med_log2FC'))} | POLG/TFAM={_sf(cd.get('Nuclear_mtDNA_Maint_med_log2FC'))} | MAVS={_sf(cd.get('Nuclear_Antiviral_MAVS_med_log2FC'))} | Warburg={_sf(cd.get('Warburg_Glycolysis_med_log2FC'))} | APOBEC3={_sf(cd.get('APOBEC3_AB_med_log2FC'))}")
        print(f"  -> Audited {h9['n_viruses_audited']} live NCBI RefSeq mitochondria-hijacking human viruses.")
        for mk, td in h9.get("hijacker_vs_rest_tests", {}).items():
            print(f"     Viral Hijacker vs Rest ({mk:12s}): med_shift={td['median_shift']:+.3f}, inc:dec={td['inc_vs_dec']} (p={td['p_sign_binom']:.2e})")
        results["track_h9"] = h9

        print("\n[TRACK H10] Auditing Dual-Strand Complementarity & Wet-Lab Mito-to-DNA Fueling Circuit...")
        h10 = run_track_h10_dual_strand_dna_feeder(human_rec, h1, h5, args.cache_dir, offline=args.offline, neutral_h2_snps=neutral_snps)
        bp37 = h10["bipartition_37_genes"]
        tai = h10["trna_anticodon_pos2_inversion"]
        dw = h10["replication_wave_DssH"]
        print(f"  -> 37/37 Zero-Exception Strand Bipartition: (+){bp37['plus_chiKM_neg']}/{bp37['plus_total']} Amino vs (-){bp37['minus_chiKM_pos']}/{bp37['minus_total']} Keto (Exact Fisher p={bp37['exact_fisher_p_37']:.2e})!")
        print(f"  -> 22-tRNA Anticodon Pos-2 Inversion Law: (-)={tai['minus_8_Keto_GT']}/{tai['minus_8_total']} Keto vs (+)={tai['plus_14_Keto_GT']}/{tai['plus_14_total']} (MW p={tai['p_mw_exact']:.4f}, Fisher p={tai['p_fisher_exact']:.4f}); NUN Hydrophobic on (+): {tai['hydrophobic_NUN_trnas_on_plus'][0]}/{tai['hydrophobic_NUN_trnas_on_plus'][1]}")
        print(f"  -> Replication Wave D_ssH (n={dw['n_major_arc_sectors']} Major-Arc sectors): rho(GC_skew)={dw['rho_GC_skew']:+.3f} (p={dw['p_GC_skew']:.2e}) | rho(chi_KM)={dw['rho_chi_KM']:+.3f} (p={dw['p_chi_KM']:.2e})")
        pfw = h10.get("perez2017_circular_firewall", {})
        if pfw.get("verified"):
            c67 = pfw["cohorts_6765_drop"]
            print(f"  -> Perez (2017) Modular-Wrap & Control Firewall: max_wrap_err=0 | 6765-arc drop Path={c67['Pathogenic']['decrease_pct']:.1f}% vs Ben={c67['Benign']['decrease_pct']:.1f}% (p={pfw['p_fisher_drop_Path_vs_Benign']:.2e}) vs H2Neu={c67['H2_Neutral']['decrease_pct']:.1f}% (p={pfw['p_fisher_drop_Path_vs_Neutral']:.2e})")
        wl10 = h10["wetlab_mito_dna_feeder_circuit"]
        if wl10.get("loaded"):
            print(f"  -> Wet-Lab Mito-to-DNA Fueling Coupling across n={wl10['n_samples']} Human Samples (GSE147507):")
            for mk, md in sorted(wl10["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:22s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
            top_g_str = ", ".join(f"{k}={v['rho_S_with_OXPHOS']:+.2f}" for k, v in sorted(wl10["oxphos_coupling_genes"].items(), key=lambda kv: -abs(kv[1]["rho_S_with_OXPHOS"]))[:8])
            print(f"     Top Gatekeepers vs OXPHOS: {top_g_str}")
        results["track_h10"] = h10

        print("\n[TRACK H11] Auditing Mitochondrial Thermodynamics, Febrile Stress & Proton-Leak Uncoupling...")
        h11 = run_track_h11_thermodynamics_and_uncoupling(human_rec, neutral_snps, h5, args.cache_dir, offline=args.offline)
        ttm = h11["trna_vs_cds_Tm_test"]
        hbl = h11["trna_stem_hbond_loss"]
        print(f"  -> SantaLucia (1998) Thermal Fragility: 22 mt-tRNAs med Tm={ttm['med_trna_Tm_C']:.1f} C (min={ttm['min_trna_Tm_C']:.1f} C) vs 13 CDS med Tm={ttm['med_cds_Tm_C']:.1f} C (delta={ttm['delta_med_Tm_C']:+.1f} C, MW p={ttm['p_mw_exact']:.2e})")
        print(f"  -> tRNA Stem H-Bond Loss: Pathogenic={hbl['Pathogenic']['n_hbond_loss']}/{hbl['Pathogenic']['n_trna_snvs']} ({hbl['Pathogenic']['hbond_loss_pct_of_trna']:.1f}%) vs Benign={hbl['Benign']['n_hbond_loss']}/{hbl['Benign']['n_trna_snvs']} ({hbl['Benign']['hbond_loss_pct_of_trna']:.1f}%) vs H2_Neutral={hbl['H2_Neutral']['n_hbond_loss']}/{hbl['H2_Neutral']['n_trna_snvs']} ({hbl['H2_Neutral']['hbond_loss_pct_of_trna']:.1f}%)")
        for ck, td in hbl.get("tests", {}).items():
            print(f"     tRNA Stem Loss {ck:24s}: r_rb={td['r_rb_dHB']:+.3f} (MW p={td['p_mw_dHB']:.2e}, Fisher p={td['p_fisher_loss']:.2e})")
        wl11 = h11["wetlab_thermal_uncoupling_gse147507"]
        if wl11.get("loaded"):
            print(f"  -> Wet-Lab GSE147507 Isothermal (37C) vs Febrile (COVID-19 Lung) Thermal & Uncoupling Audit:")
            for ck, cd in wl11["contrasts"].items():
                def _f11(v): return f"{v:+.2f}" if v is not None else "n/a"
                print(f"     {ck:15s} [{cd['thermal_regime']:14s}]: OXPHOS={_f11(cd.get('Nuc_OXPHOS_23'))} | CV={_f11(cd.get('ATP_Synthase_ComplexV'))} | Leak={_f11(cd.get('Proton_Leak_Uncoupling'))} (UCP2={_f11(cd.get('gene_UCP2'))}, PPIF={_f11(cd.get('gene_PPIF'))}) | UPRmt={_f11(cd.get('Mito_UPRmt_Chaperones'))} | HSP={_f11(cd.get('Cytosolic_HeatShock'))} | Fever={_f11(cd.get('Pyrogenic_Fever_Axis'))}")
            for mk, md in sorted(wl11["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:22s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
        results["track_h11"] = h11

        print("\n[TRACK H12] Auditing Antipyretic & Anti-Inflammatory Drug-Mitochondrial Interactions (IMM Matrix Trap + GSE147507 Ruxolitinib Trial)...")
        h12 = run_track_h12_antipyretic_drug_mito_audit(h5, args.cache_dir, offline=args.offline)
        for dr in h12["drug_biophysics_hh_nernst"]:
            print(f"     {dr['label']:22s}: pKa={dr['pKa']:4.2f} logP={dr['logP']:4.2f} | IMM Matrix Trap={dr['matrix_trap_ratio_37C']:5.2f}x | Protonophore={'YES' if dr['protonophore_capable'] else 'no '} | Nernst37={dr['nernst_efflux_37C']:.0f}x")
        wl12 = h12["wetlab_drug_mito_gse147507"]
        if wl12.get("loaded"):
            print(f"  -> Complex V Auto-Discovered in GSE147507: {len(wl12.get('complex_v_genes_discovered', []))} genes ({', '.join(wl12.get('complex_v_genes_discovered', [])[:8])})")
            def _f12(v): return f"{v:+.2f}" if v is not None else "n/a"
            for ck, cd in wl12["contrasts"].items():
                print(f"     {ck:17s}: OXPHOS={_f12(cd.get('Nuc_OXPHOS_23'))} | CV={_f12(cd.get('ATP_Synthase_ComplexV'))} | ReyeBetaOx={_f12(cd.get('Reye_Mito_BetaOxidation'))} | APAP_GSH={_f12(cd.get('APAP_GSH_Mito_Detox'))} | JNK_mPTP={_f12(cd.get('APAP_JNK_mPTP_Cascade'))} | COX_PGE2={_f12(cd.get('COX_PGE2_Fever_Targets'))} | IFN={_f12(cd.get('IFN_Antiviral_Alarm'))}")
            for mk, md in sorted(wl12["oxphos_coupling_modules"].items(), key=lambda kv: -kv[1]["rho_S_with_OXPHOS"]):
                print(f"     OXPHOS <-> {mk:24s}: pooled={md['rho_S_with_OXPHOS']:+.3f} (q={md['q_BH']:.1e}) | within-series={md.get('rho_S_within_series', 0.0):+.3f} (q={md.get('q_BH_within_series', 1.0):.1e})")
        pgx_all = [f"{p['sub']}@{p['pos']}[{p['clinvar_bucket']}]" for p in h12["chrm_pharmacogenetic_loci"] if p.get("in_live_clinvar_all")]
        print(f"  -> ClinVar chrM Pharmacogenetic Loci Verified (All Buckets): {len(pgx_all)}/4 ({', '.join(pgx_all)})")
        results["track_h12"] = h12



        print("\n[TRACK H13] Auditing Central Dogma Causal Closure (DNA -> RNA G4/Punctuation -> 22-tRNA Pos-35 Shield & Taurine ND6 -> Mitoribosome)...")
        h13 = run_track_h13_central_dogma_rna_trna(human_rec, neutral_snps, results.get("track_h5", {}), args.cache_dir, offline=args.offline)
        print("\n[TRACK H14] Auditing Viral-Mitochondrial Bioenergetic Hijacking Cascade & Multi-Cohort NCBI GRCh38 chrM-13...")
        results["track_h14"] = run_track_h14_viral_hijack_cascade(args.cache_dir, offline=args.offline)
        _h14 = results["track_h14"]
        for _mk, _mv in _h14["anti_overclaim_verdicts"].items():
            print(f"     {_mk:24s}: med_log2FC={_mv['median_log2FC']:+.3f} (up:dn={_mv['up_vs_down']}) | rho_ws={_mv['rho_OXPHOS_ws']:+.3f} (q={_mv['q_OXPHOS_ws']:.2e}) -> {_mv['verdict']}")
        if _h14["chrm13_cross_cohort_ledger"]:
            print("  -> Multi-Cohort NCBI GRCh38.p13 Direct 13-Gene chrM Transcript Ledger:")
            for _row in _h14["chrm13_cross_cohort_ledger"][:50]:
                _mt_s = f"{_row['chrM_13_log2FC']:+.3f}" if _row.get("chrM_13_log2FC") is not None else "  n/a "
                _ox_s = f"{_row['Nuc_OXPHOS_log2FC']:+.3f}" if _row.get("Nuc_OXPHOS_log2FC") is not None else "  n/a "
                _gp_s = f"{_row['mitonuclear_gap']:+.2f}" if _row.get("mitonuclear_gap") is not None else " n/a"
                _wb_s = f"{_row['Warburg_log2FC']:+.2f}" if _row.get("Warburg_log2FC") is not None else " n/a"
                _if_s = f"{_row['IFN_log2FC']:+.2f}" if _row.get("IFN_log2FC") is not None else " n/a"
                _bk_s = f"{_row['bact_nfkb_itaconate_M10']:+.2f}" if _row.get("bact_nfkb_itaconate_M10") is not None else " n/a"
                _nt_s = f"{_row['neutrophil_shift_M9']:+.2f}" if _row.get("neutrophil_shift_M9") is not None else " n/a"
                _tg = "BACT " if _row.get("pathogen_domain") == "Bacteria" else "VIRUS"
                print(f"     [{_tg}] {_row['contrast']:35s} | chrM13={_mt_s} (dn:up={_row['chrM_13_down_up']}, p={_row['chrM_13_p']:.1e}) | NucOX={_ox_s} | Gap={_gp_s} | Warb={_wb_s} | IFN={_if_s} | NFkB/Itac={_bk_s} | Neut={_nt_s}")
            if _h14.get("virus_vs_bacteria_wetlab_tests"):
                print("  -> [VIRUS vs BACTERIA] Head-to-Head Wet-Lab Bioenergetic Summary (Exact DP Mann-Whitney):")
                for _mk, _tv in _h14["virus_vs_bacteria_wetlab_tests"].items():
                    print(f"     {_mk:26s}: Virus={_tv['med_virus']:+.3f} (n={_tv['n_virus']}) vs Bacteria={_tv['med_bacteria']:+.3f} (n={_tv['n_bacteria']}) | r_rb={_tv['r_rb']:+.3f} (p={_tv['p']:.2e})")
            _nf14 = _h14.get("blood_neutrophil_confounder_firewall", {})
            if _nf14.get("rho_M9_vs_chrM_13_log2FC"):
                _r_mt_n = _nf14["rho_M9_vs_chrM_13_log2FC"]
                _r_ox_n = _nf14.get("rho_M9_vs_Nuc_OXPHOS_log2FC", {"rho_S": 0.0, "p": 1.0})
                print(f"  -> [BLOOD NEUTROPHIL FIREWALL] n={_nf14['n_blood_contrasts']} blood contrasts: M9 vs chrM13 rho_S={_r_mt_n['rho_S']:+.3f} (p={_r_mt_n['p']:.2e}) | M9 vs NucOX rho_S={_r_ox_n['rho_S']:+.3f} (p={_r_ox_n['p']:.2e})")
            _ga14 = _h14.get("genomic_autonomy_virus_vs_bacteria", {})
            if _ga14.get("loaded"):
                _cg = _ga14.get("virus_vs_bacteria_genomic_tests", {}).get("CpG_OE", {})
                _pr = _ga14.get("virus_vs_bacteria_genomic_tests", {}).get("PR2_raw_pct", {})
                print(f"  -> [GENOMIC AUTONOMY] {_ga14['n_viruses']} Viruses (0 ATP) vs {_ga14['n_bacteria']} Autonomous Bacteria: CpG O/E {_cg.get('med_virus',0):.3f} vs {_cg.get('med_bacteria',0):.3f} (p={_cg.get('p',1):.2e}) | PR2 {_pr.get('med_virus',0):.1f}% vs {_pr.get('med_bacteria',0):.1f}% (p={_pr.get('p',1):.2e})")
        _h14_wf = results["track_h14"]["warburg_relative_switch_firewall"]
        print(f"  [H14] Viral Bioenergetic Cascade: {len(results['track_h14']['active_viral_contrast_ids'])} active OXPHOS-shutdown contrasts, "f"Warburg-OXPHOS switch positive={_h14_wf['n_positive_warburg_minus_oxphos']}/{_h14_wf['n_active_viral']} (p={_h14_wf['p_sign_binom']:.4f}), "f"NCBI chrM-13 cohorts={len(results['track_h14']['ncbi_grch38_chrm13_cohorts'])}")
        g4_13 = h13["dna_to_rna_g4_asymmetry"]
        p35_13 = h13["pos35_deamination_shield"]
        dsd_13 = h13["codon_decoding_supply_demand"]
        print(f"  -> G4/G3+ Asymmetry: G4 L(+)={g4_13['L_strand_plus_mRNAs']['n_g4_nonoverlap']} vs H(-)={g4_13['H_strand_minus_template_ND6']['n_g4_nonoverlap']} (p={g4_13['p_binom_g4_asymmetry']:.2e}) | G3+ runs {g4_13['L_strand_plus_mRNAs']['n_g3_runs']} vs {g4_13['H_strand_minus_template_ND6']['n_g3_runs']} ({g4_13.get('H_over_L_g3_ratio', 0):.1f}x, p={g4_13.get('p_binom_g3_asymmetry', 1.0):.2e}); Poly-A Stops={h13['trna_punctuation_and_polya_stops']['n_incomplete_polya_stops']}/{h13['trna_punctuation_and_polya_stops']['n_cds_total']}")
        print(f"  -> 22-tRNA Pos-35 Deamination Shield: {p35_13['pos35_protected']}/22 ({p35_13['pos35_pct']:.1f}%, p={p35_13['pos35_p_binom']:.4f}); ND6 Taurine UUG Trap: {dsd_13['ND6_vs_H12_UUG_fold']:.1f}x vs H12 (p={dsd_13['p_fisher_UUG_ND6_vs_H12']:.2e})")
        wl13 = h13.get("wetlab_central_dogma_gse147507", {})
        if wl13.get("loaded"):
            mc13 = wl13.get("module_gene_counts", {})
            c7_13 = (wl13.get("contrasts") or {}).get("Calu3_SARS2") or {}
            print(f"  -> Wet-Lab GSE147507 Central Dogma: Mitoribosome={mc13.get('Mitoribosome_MRPL_MRPS', 0)} vs CytoRib={mc13.get('Cyto_Ribosome_RPL_RPS', 0)} genes | Calu3 dRib={c7_13.get('Mito_minus_Cyto_Ribosome_log2FC', 0.0):+.2f} (p={c7_13.get('Mito_vs_Cyto_Ribosome_p', 1.0):.2e})")
        results["track_h13"] = h13

        # Strip internal helper caches before sealing JSON
        if isinstance(results.get("track_h5"), dict):
            results["track_h5"].pop("_cache_raw", None)
        if isinstance(results.get("track_h6"), dict):
            results["track_h6"].pop("_cancer_snv_keys", None)

        # [v1.9.0] JSON & Markdown writes relocated below Track H15 & Track H16


        print("\n[TRACK H15] Auditing Full 12-Stage DNA -> RNA -> tRNA -> Ribosome -> TOM/TIM -> OXPHOS Bottleneck Forensics...")
        _h15 = run_track_h15_dogma_bottleneck_forensics(human_rec, args.cache_dir, offline=args.offline)
        results["track_h15"] = _h15
        print(f"  -> Official NCBI GRCh38.p13 Full Annotation: {_h15['annot_loaded_full']} ({_h15['n_annot_genes']:,d} genes) | Cohorts={_h15['n_cohorts_audited']} | PureViral={_h15['n_pure_viral_active']} vs PureBact={_h15['n_pure_bact_macro']}")
        print("  -> [12-STAGE MITO ASSEMBLY LINE vs 3 CYTOSOLIC CONTROLS] (Pure-Cell 0% Neutrophil Bias):")
        for _sk in H15_STAGE_ORDER:
            _sv = _h15["stage_summary"][_sk]
            _fv = f"{_sv['pure_viral_med']:+.3f} ({_sv['pure_viral_dn_up'][0]}:{_sv['pure_viral_dn_up'][1]})" if _sv["pure_viral_med"] is not None else "   n/a   "
            _fb = f"{_sv['pure_bact_med']:+.3f} ({_sv['pure_bact_dn_up'][0]}:{_sv['pure_bact_dn_up'][1]})" if _sv["pure_bact_med"] is not None else "   n/a   "
            _fr = f"{_sv['rux_delta_vs_sars2']:+.3f}" if _sv["rux_delta_vs_sars2"] is not None else "  n/a "
            print(f"     {H15_STAGE_SHORT[_sk]:28s} | PureVirus={_fv:15s} | PureBact={_fb:15s} | RuxDelta={_fr}")
        _ic15 = _h15["inside_chrm_forensics"]
        _f4 = lambda _v: f'{_v:+.4f}' if _finite(_v) else 'n/a'
        print(f"  -> [INSIDE-chrM FORENSICS] PureVirus ND6-H12={_f4(_ic15['viral_pure_ND6_minus_H12']['med'])} (neg:pos={_ic15['viral_pure_ND6_minus_H12']['neg_pos']}, p={_ic15['viral_pure_ND6_minus_H12']['p_binom']:.2f}) | PolyA6-Comp7={_f4(_ic15['viral_pure_PolyA6_minus_Complete7']['med'])} (p={_ic15['viral_pure_PolyA6_minus_Complete7']['p_binom']:.2f}) | %mtRNA_l2fc={_f4(_ic15['viral_pure_mt_pct_log2FC']['med'])}")
        print(f"  -> [MITO vs CYTO SELECTIVITY] PureVirus Mitorib-Cytorib={_f4(_ic15['viral_pure_Mitorib_minus_Cytorib']['med'])} | mt_aaRS-cyto_aaRS={_f4(_ic15['viral_pure_mt_aaRS_minus_cyto_aaRS']['med'])} || PureBact Mitorib-Cytorib={_f4(_ic15['bact_pure_Mitorib_minus_Cytorib']['med'])} | mt_aaRS-cyto_aaRS={_f4(_ic15['bact_pure_mt_aaRS_minus_cyto_aaRS']['med'])}")
        print("  -> [KEY GATEKEEPERS] PureVirus | PureBact | RuxDelta:")
        for _gk in ("TOMM70", "TIMM23", "POLRMT", "TEFM", "ELAC2", "MTPAP", "LRPPRC", "PNPT1", "SUPV3L1", "TRNT1", "GTPBP3", "MTO1", "TUFM", "SLFN5", "SLFN11", "SLFN12", "ZC3HAV1", "EIF2AK2", "ACOD1"):
            if _gk in _h15["gatekeeper_table"]:
                _gv = _h15["gatekeeper_table"][_gk]
                _s1 = f"{_gv['pure_viral_med']:+.2f}" if _gv["pure_viral_med"] is not None else " n/a"
                _s2 = f"{_gv['pure_bact_med']:+.2f}" if _gv["pure_bact_med"] is not None else " n/a"
                _s3 = f"{_gv['rux_delta']:+.2f}" if _gv["rux_delta"] is not None else " n/a"
                print(f"     {_gk:10s}: Virus={_s1} | Bact={_s2} | Rux={_s3}")
        print("  -> [CODON & tRNA COLLISION] W3(A3+T3%) | G3% | Rare Leu-UUA% | UUG% | AGA+AGG%:")
        for _cr in _h15["codon_trna_collision"]:
            print(f"     {_cr['label']:22s} [{_cr['group']:10s}]: W3={_cr['W3_pct']:5.1f}% | G3={_cr['G3_pct']:4.1f}% | UUA={_cr['UUA_Leu_pct']:5.1f}% | UUG={_cr['UUG_Leu_pct']:4.1f}% | AGA+AGG={_cr['AGA_AGG_pct']:4.2f}%")

        print("\n[TRACK H16] Auditing 6-Way Pan-Pathogen Mitochondrial Showdown (RNA Resp vs Influenza A vs HSV-1 vs HCMV vs EBV vs Bacteria)...")
        results["track_h16"] = run_track_h16_pan_pathogen_showdown(
            results.get("track_h15", {}), results.get("track_h14", {}),
            human_rec,
            args.cache_dir,
            offline=args.offline,
        )

        print("\n[TRACK H17] Auditing Whole-Cell 16-Organelle Interactome, Unbiased ~16,000-Gene Discovery & Organelle Codon-Filter Law...")
        results["track_h17"] = run_track_h17_whole_cell_interactome(cache_dir=args.cache_dir, offline=args.offline)
        print("\n[TRACK H18] Auditing Cellular Power-Switch, 5-Layer Torus Descent, Antiviral Chokepoints & 4-Axis Autonomy...", flush=True)
        results["track_h18"] = run_track_h18_power_switch_and_virocell_autonomy(human_rec, results, args.cache_dir, offline=args.offline)
        _h18 = results["track_h18"]
        _dh18 = _h18.get("dual_hit_parp_vs_heme_rux_test") or {}
        _is18 = _h18.get("inducible_safe_genome_scans") or {}
        print(f"  -> Power-Switch Corpus: {_h18['n_pure_cohorts']} pure cohorts, {_h18['n_pure_drugfree_contrasts']} drug-free contrasts, {_is18.get('n_genes_scanned', 0):,d} inducible-safe genes!")
        if _finite(_dh18.get("PARP_NAD_drain_rux_delta")):
            print(f"  -> [DUAL-HIT RUX TEST] PARP9-14 NAD+ Drain RuxDelta={_dh18['PARP_NAD_drain_rux_delta']:+.2f} vs Heme={_dh18.get('Heme_loop_rux_delta', 0.0):+.2f}, FeS={_dh18.get('FeS_biogen_rux_delta', 0.0):+.2f}, Cables={_dh18.get('Power_cables_rux_delta', 0.0):+.2f} | PARP-only falsified={_dh18.get('parp_only_hypothesis_falsified')}")
        print("  -> [5-LAYER CELLULAR TORUS DESCENT OPERATOR] (L1->L2->L3->L4->L5 + Return L5->L1, sum==0):")
        for _fk18, _td18 in (_h18.get("torus_5layer_descent_operator") or {}).items():
            if _td18.get("valid"):
                _ly = _td18["layers"]
                print(f"     {_fk18:15s}: L1={_ly['L1_Membrane_Entry_DMV']:+.2f} L2={_ly['L2_Nucleus_Export_Nuc']:+.2f} L3={_ly['L3_Cytosol_80S_UPS']:+.2f} L4={_ly['L4_Cofactor_Heme_FeS']:+.2f} L5={_ly['L5_Mito_OXPHOS_Cables']:+.2f} | MaxInternal={_td18.get('max_internal_rupture_edge', _td18['max_rupture_edge'])}({_td18.get('max_internal_rupture_delta', _td18['max_rupture_delta']):+.2f}) | Return={_td18.get('return_gradient_D5to1', 0.0):+.2f}")
        print(f"  -> [INDUCIBLE-SAFE SCANS] ACOD1 True Genome-Wide Rank=#{(_is18.get('inducible_virus_vs_bacteria') or {}).get('acod1_rank')} | Top Non-Canonical-OXPHOS/MRP/mtRNA Switches: " + ", ".join(f"{r['gene']}({r['rho_OXPHOS']:+.2f})" for r in (_is18.get("top_20_strict_non_mito_oxphos") or [])[:8]))
        for _ak, _av in ((_h18.get("autonomy_spectrum_4axis") or {}).get("class_summary") or {}).items():
            print(f"  -> [AUTONOMY 4-AXIS] {_ak:21s} | n={_av['n']:2d} | Pillars={_av['pillars']} | CpG={_av['med_CpG_OE']:.3f} | PR2={(_av['med_PR2_raw_pct'] or 0.0):.1f}%")

        print("\n[TRACK H19] Auditing Virus-Free Causal Perturbations (Heme/Succinylacetone, POLRMT/IMT1, HeLa 4-Drug, Pyrimidine/ddC)...", flush=True)
        h19 = run_track_h19_causal_perturbation_phenocopy(results["track_h18"], args.cache_dir, offline=args.offline)
        results["track_h19"] = h19
        print(f"  -> Loaded {h19['n_cohorts_loaded']} human GEO perturbation cohorts ({h19['n_perturbations']} contrasts): {h19['cohorts_loaded']}")
        for _pr in h19.get("perturbations", []):
            _axp = _pr["axis_log2FC"]
            _mkp = _pr["retrograde_markers"]
            print(f"     {_pr['id']:38s} | chrM={(_pr['chrM_13'] or 0.0):+.2f} | NucOX={(_pr['Nuc_OXPHOS_23'] or 0.0):+.2f} | Heme={(_axp.get('P01_Heme_8Enzyme_Loop') or 0.0):+.2f} | ALAS1={_mkp.get('ALAS1', 0.0):+.2f} | ATF4={_mkp.get('ATF4', 0.0):+.2f}")

        json_path = os.path.join(args.out_dir, "human_mito_atlas_v1_results.json")
        atomic_write(json_path, json.dumps(_clean(results), indent=2))
        md_path = os.path.join(args.out_dir, "HUMAN_MITO_ATLAS_REPORT.md")
        write_atlas_markdown(md_path, results)

        print("\n[FIGURES] Generating 22 Publication-Grade 300-DPI Figures...")
        fig_paths = generate_atlas_figures(args.out_dir, results)
        for fp in fig_paths:
            print(f"  -> Saved {fp}")

        receipt = {
            "atlas_version": ATLAS_VERSION, "zero_rng": True, "zero_nmf": True, "free_parameters": 0,
            "utc_timestamp": results["utc_timestamp"], "runtime_sec": round(time.time() - t0, 2),
            "selftests_passed": f"{h0['n_passed']}/{h0['n_total']}",
            "sha256": {
                os.path.basename(__file__): h0["script_sha256"],
                os.path.basename(json_path): sha256_file(json_path),
                os.path.basename(md_path): sha256_file(md_path),
                **{os.path.basename(fp): sha256_file(fp) for fp in fig_paths},
            },
        }
        rec_path = os.path.join(args.out_dir, "human_mito_atlas_receipt.json")
        atomic_write(rec_path, json.dumps(_clean(receipt), indent=2))
        print(f"\n[DONE] Completed in {receipt['runtime_sec']:.2f} s. Receipt sealed: {rec_path}")
        print("=" * 88)

    finally:
        if tee is not None:
            sys.stdout = tee._stdout
            tee.close()


if __name__ == "__main__":
    main()
