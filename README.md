# Pompe Disease (`GAA`): Functional Genomics, C-Branched Iminosugar SASA, and +1 Selectivity-Shelf Vector Design

Passed internal AI review (2026-12-08).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24959713.svg)](https://doi.org/10.5281/zenodo.24959713) [![Source and artifact checks](https://github.com/jmbailey-bio/GAA/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/GAA/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (`Independent Researcher`, [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Date:** 7 December 2026  
**Preprint DOI:** [`10.5281/zenodo.24959713`](https://doi.org/10.5281/zenodo.24959713)  
**Manuscript:** [GAA_Translational_Pharmacology_Preprint.pdf](https://github.com/jmbailey-bio/GAA/blob/main/GAA_Translational_Pharmacology_Preprint.pdf) · [GAA_Translational_Pharmacology_Preprint.md](https://github.com/jmbailey-bio/GAA/blob/main/GAA_Translational_Pharmacology_Preprint.md)

## Overview

This repository provides a computational translational pharmacology and structural chemistry audit of human lysosomal acid α-glucosidase (*GAA*, UniProt P10253) in Pompe disease (glycogen storage disease type II), integrating:

1. **Primary clinical and translational literature (`clinical_sources.py` → `gaa_primary_literature.csv`, `gaa_clinical_trials.csv`):** 22 articles verified against PubMed XML, with conditional Crossref online-date lookup when ArticleDate is missing or Entrez predates it, and 9 ClinicalTrials.gov v2 Pompe trial records spanning LOTS, COMET, PROPEL, Mini-COMET, MZE001, FORTIS, RESOLUTE, ACTUS-101, and late-2025/2026 C-branched iminosugar, spatial transcriptomics, and French Pompe Registry immunogenicity studies.
2. **Open Targets 26.09 association scores & tractability, adaptive ClinVar, and 4-cohort human functional genomics (`geo_gaa_genomics_audit.py`):**
   - Direct target-level Open Targets 26.09 scores (`enableIndirect: false`, zero pagination loss; 49/72 direct pairs across 24 pre-nominated genes) against glycogen storage disease II (`MONDO_0009290`; *GAA* overall **0.883**, `genetic_association` **0.989**; *UGCG* **0.494 overall**, **0.809 clinical** (0.8092), 0.0760 literature and 0.000 genetic, supported by 10 miglustat `clinical_precedence` records), glycogen metabolism disorder (`MONDO_0002412`), and Gaucher disease (`MONDO_0018150`).
   - Adaptive paginated ClinVar retrieval verifying **760 of 934** strict Pathogenic/Likely pathogenic *GAA* records (**251 missense** across **137/952 = 14.4%** positions; **461/952 = 48.4%** excluding the 5 synonymous records (463 positions including synonymous); GH31 barrel **97/380 = 25.5%** missense) against UniProt P10253, with complete accounting of all 174 excluded/non-coding records including the sole *c.-32-13T>G* record in the entire export (IVS1).
   - In **GSE38680**, biceps cases (9) and controls (10) had median ages of 7 and 24 months. Age-adjusted OLS reduced discoveries from 5,287 to 2,301. *TFEB* attenuated (q = 0.0094 to 0.213) while *GYS1*, *CTSD*, and *HSPA5* retained positive associations. Baseline quadriceps *IGF2R* showed little evidence of upregulation (p = 0.669). The 10 paired biopsies span 52 weeks of ERT and postnatal maturation (*IGF2R* −0.571, q = 0.040). **GSE159062** evaluated paired rhGAA in engineered muscle. In **GSE155637**, DESeq2 size factors and a Welch test yielded *GAA* +0.708 in a single immortalized fibroblast line (p = 0.0259, q_panel = 0.067, q_full = 0.239).
   - **GSE316968** is a sensitivity analysis pending sample reconciliation. GAA_bsa_1 and GAA_bsa_2 agree on 13,824/13,827 rows (r = 1.000000, maximum difference 0.00252). GEO assigns GAA_bsa_2 to GSM9463222. GAA_bsa_3 lacks independent GSM confirmation. All six columns yield one genome-wide BH-FDR hit (*PDK4*), versus zero with BSA columns 1 and 3 (3 vs 2).
3. **OpenFDA FAERS** (`faers_gaa_analysis.py`). The archived 7 December 2026 probe returned HTTP 429 (Retry-After 4,642 s, `openfda_rate_limit_status.json`). The client passed **12/12 offline mock tests**. No live FAERS counts or signals are available. The implementation deduplicates reports by latest version, checks forward versus reverse pagination, restricts by Pompe indication, checks a Weber/notoriety launch window, and treats FDA drugcharacterization = 1 as suspect without primary-suspect ranking. It groups other matched roles as concomitant_or_other. Pediatric counts and negative-control PT queries are summary exports. It does not estimate an adult-versus-pediatric comparative signal or perform negative-control calibration.
4. **Biological-assembly 960-point SASA analysis (`pdb_gaa_structure_sasa.py`):** 13 human GAA X-ray crystal structures (1.75–2.58 Å; Kabsch Cα RMSD 0.09–0.25 Å across 841–845 shared Cα vs apo 5NN3, 839–843 shared Cα vs 9GTW), encompassing all eight 2025 C-branched iminosugar complexes (**PDB 9GTW–9GTC**) and five comparators (**PDB 5NN3–5NN8**), decomposing −1 catalytic core versus +1 aglycone selectivity-shelf burial, matched-denominator ClinVar enrichment (**5NN5 −1 core 8/13 = 61.5%, p = 1.0 × 10⁻⁴** vs **+1 shelf 0/7 = 0.0%, upper-tail p = 1.000, lower-tail p = 0.336** and **5NN4 NAC allosteric 1/10 = 10.0%, p = 0.790**), N-glycan/crystal-packing sensitivity, explicit top-10 160-vs-960 swap audits, and 3-step exit-ray screening on PDB 9GTW and PDB 9GSV. The shelf result establishes neither enrichment nor significant depletion and the NAC result does not establish baseline equivalence. With neighboring-unit-cell expansion, four rays pass all steps (2.50 Å external and 2.00 Å self cutoff). At 5.0 Å the clearances are 3.15 Å (9GTW C15), 4.52 Å (C17), 2.91 Å (9GSV C11 meta), and 4.36 Å (C12 para). GAA-OPT-4 through -6 follow the C12 para vector.
5. **Dual-pH chaperone cheminformatics & vector design (`validate_gaa_compounds_rdkit.py`):** Round-trip canonicalized RDKit descriptors (formatted via exact `Decimal` `ROUND_HALF_UP`), PAINS/Brenk filters, `dimorphite-dl==2.1.0` pH 7.4 versus pH 4.5 ionization audit using the matched amine SMARTS rule (pKa 8.16 ± 2.52). For 17 iminosugars and acarbose, precision = 0.0 gives +1 at both pH values. Precision = 1.0 admits {0, +1} at pH 7.4 and {+1} at pH 4.5. The audit includes six stereodefined, alert-free, Lipinski-compliant computational C-branched analogs (**GAA-OPT-1** through **GAA-OPT-6**).

## Reproducibility & Environment

PDF rendering requires Chrome or Chromium (set `CHROME_BIN` if needed) and installed STIX Two Text TrueType faces. The builder embeds print subsets derived from STIX Two Text. It scales only digit outlines vertically to the font cap height and baseline, preserving widths and the 14.25 pt body leading.

Tested in an isolated Python 3.12 virtual environment (`pyproject.toml`):
- `Python 3.12`, `numpy`, `pandas`, `scipy`, `certifi`, `gemmi`, `rdkit`, `dimorphite-dl==2.1.0`, `matplotlib`, `pillow`, `markdown`, `pymupdf`, `fonttools`, `openpyxl`.

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python3 -r <(python3 -c 'import tomllib; print("\n".join(tomllib.load(open("pyproject.toml","rb"))["project"]["dependencies"]))')
.venv/bin/python3 clinical_sources.py
.venv/bin/python3 geo_gaa_genomics_audit.py
.venv/bin/python3 pdb_gaa_structure_sasa.py
.venv/bin/python3 validate_gaa_compounds_rdkit.py
.venv/bin/python3 faers_gaa_analysis.py --self-test
.venv/bin/python3 make_gaa_figures.py
.venv/bin/python3 build_pdf.py
```

## Licenses & Transparency Disclosure

- **Code:** MIT License ([LICENSE](LICENSE)).
- **Manuscript & Figures:** Creative Commons Attribution 4.0 International (CC-BY-4.0).
- **Upstream Public Data:** Subject to RCSB PDB, NCBI GEO, NCBI ClinVar, UniProtKB, Open Targets, ClinicalTrials.gov, and OpenFDA public-domain / CC0 / CC-BY terms.
- **Transparency Note:** AI assisted code, analysis, and manuscript drafting. Clinical estimates and trial metadata are attributed to source reports or registries. GEO, structural, and chemical results derive from the specified computational analyses. GSE316968 sample identities and experimental validation of the six proposed analogs remain open.
