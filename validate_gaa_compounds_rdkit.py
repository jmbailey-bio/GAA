"""RDKit and dimorphite-dl 2.1.0 dual-pH (pH 7.4 vs pH 4.5) audit for GAA pharmacological chaperones."""

from __future__ import annotations

import csv
from primary import fmt_dec as rhu
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from dimorphite_dl import protonate_smiles
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, rdMolDescriptors

ROOT = Path(__file__).resolve().parent

# Canonical RCSB CCD / clinical SMILES for all 13 comparators + 6 computational C-branched analogs
COMPOUNDS = [
    # 8 C-branched iminosugars from 2025/2026 J Med Chem + RCSB PDB 9GTW-9GTC (exact RCSB CCD SMILES)
    ("9GTW_3g", "3g (1-C-heptyl-LAB pyrrolidine)", "Crystal chaperone (PDB 9GTW)", "9GTW", "A1IPC",
     "CCCCCCC[C@H]1[C@@H]([C@H]([C@@H](N1)CO)O)O", "Parent 9GTW pyrrolidine (C17 exit ray)"),
    ("9GTN_4k", "4k (5-C-hydroxyethyl-DNJ)", "Crystal chaperone (PDB 9GTN)", "9GTN", "A1IPA",
     "C1[C@@H]([C@H]([C@@H]([C@@](N1)(CCO)CO)O)O)O", "Crystal 5-C-polar DNJ"),
    ("9GSV_4c", "4c (5-C-phenethyl-DNJ)", "Crystal chaperone (PDB 9GSV)", "9GSV", "A1IO6",
     "c1ccc(cc1)CC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "Parent 9GSV 5-C-phenethyl-DNJ (C12 para exit ray)"),
    ("9GSW_4d", "4d (5-C-trimethylsilylethyl-DNJ)", "Crystal chaperone (PDB 9GSW)", "9GSW", "A1IO5",
     "C[Si](C)(C)CC[C@]1([C@H]([C@@H]([C@H](CN1)O)O)O)CO", "Crystal sila-substituted 5-C-DNJ"),
    ("9GTL_4j", "4j (5-C-phenylpropyl-DNJ)", "Crystal chaperone (PDB 9GTL)", "9GTL", "A1IO9",
     "c1ccc(cc1)CCC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "Crystal extended 5-C-phenylpropyl-DNJ"),
    ("9GTD_4i", "4i (5-C-cyclohexylethyl-DNJ)", "Crystal chaperone (PDB 9GTD)", "9GTD", "A1IO8",
     "C1CCC(CC1)CC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "Crystal saturated 5-C-cyclohexylethyl-DNJ"),
    ("9GTT_4l", "4l (5-C-adamantylethyl-DNJ)", "Crystal chaperone (PDB 9GTT)", "9GTT", "A1IPB",
     "C1[C@@H]([C@H]([C@@H]([C@@](N1)(CCC23CC4CC(C2)CC(C4)C3)CO)O)O)O", "Crystal bulky 5-C-adamantylethyl-DNJ"),
    ("9GTC_4g", "4g (5-C-pentyl-DNJ)", "Crystal chaperone (PDB 9GTC)", "9GTC", "A1IO7",
     "CCCCC[C@]1([C@H]([C@@H]([C@H](CN1)O)O)O)CO", "Crystal 5-C-pentyl-DNJ"),
    # 5 Clinical and crystal comparators
    ("5NN5_DNJ", "1-Deoxynojirimycin (duvoglustat)", "Clinical/crystal comparator (PDB 5NN5)", "5NN5", "NOJ",
     "C1[C@@H]([C@H]([C@@H]([C@H](N1)CO)O)O)O", "Parent -1 core iminosugar (AT2220)"),
    ("5NN6_MIG", "N-hydroxyethyl-DNJ (miglitol)", "Crystal comparator (PDB 5NN6)", "5NN6", "MIG",
     "C1[C@@H]([C@H]([C@@H]([C@H]([N@@]1CCO)CO)O)O)O", "N-alkylated clinical alpha-glucosidase inhibitor"),
    ("CLIN_MIGLUSTAT", "Miglustat (NB-DNJ, Opfolda)", "Approved ERT stabilizer (PROPEL)", "Clinical", "NBD",
     "CCCCN1C[C@H](O)[C@@H](O)[C@H](O)[C@H]1CO", "Approved co-chaperone with cipaglucosidase alfa"),
    ("5NN4_NAC", "N-acetyl-L-cysteine (NAC)", "Allosteric comparator (PDB 5NN4)", "5NN4", "SC2",
     "CC(=O)N[C@@H](CS)C(=O)O", "Non-catalytic allosteric stabilizer (Sites 1 & 2)"),
    ("5NN8_ACARBOSE", "Acarbose", "Crystal comparator (PDB 5NN8)", "5NN8", "AC1",
     "C[C@H]1O[C@H](O[C@@H]2[C@@H](CO)O[C@H](O[C@@H]3[C@@H](CO)O[C@@H](O)[C@H](O)[C@H]3O)[C@H](O)[C@H]2O)[C@H](O)[C@@H](O)[C@@H]1N[C@H]4C=C(CO)[C@@H](O)[C@H](O)[C@H]4O",
     "Pseudotetrasaccharide spanning -1..+3 and trefoil"),
    # 6 Stereodefined, alert-free (PAINS=0, Brenk=0), Lipinski-compliant (0 violations) computational analogs
    ("GAA-OPT-1", "3g THP-ethyl-LAB (2-(2-(tetrahydropyran-4-yl)ethyl)-LAB)", "Designed analog (9GTW C15/C17 ray)", "Design", "OPT1",
     "C1COCCC1CC[C@H]2[C@@H]([C@H]([C@@H](N2)CO)O)O", "Cyclic THP ether bioisostere clearing Brenk Aliphatic_long_chain (HBD 4)"),
    ("GAA-OPT-2", "3g 4-MeO-phenethyl-LAB hybrid", "Designed analog (9GTW C15/C17 ray)", "Design", "OPT2",
     "COc1ccc(cc1)CC[C@H]2[C@@H]([C@H]([C@@H](N2)CO)O)O", "9GTW LAB + 9GSV aryl +1 hybrid clearing Aliphatic_long_chain (HBD 4)"),
    ("GAA-OPT-3", "3g ethylsulfonyl-propyl-LAB", "Designed analog (9GTW C15/C17 ray)", "Design", "OPT3",
     "CCS(=O)(=O)CCC[C@H]1[C@@H]([C@H]([C@@H](N1)CO)O)O", "Sulfone-interrupted +1 vector eliminating Aliphatic_long_chain (Brenk 0; HBD 4)"),
    ("GAA-OPT-4", "4c para-methoxy-phenethyl-DNJ", "Designed analog (9GSV C12 para ray)", "Design", "OPT4",
     "COc1ccc(cc1)CC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "HBD-neutral para-OMe on 9GSV C12 para ray (Lipinski 0, Brenk 0; HBD 5)"),
    ("GAA-OPT-5", "4c para-dimethylcarbamoyl-phenethyl-DNJ", "Designed analog (9GSV C12 para ray)", "Design", "OPT5",
     "CN(C)C(=O)c1ccc(cc1)CC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "HBD-neutral para-CONMe2 polar acceptor on 9GSV C12 para ray (Lipinski 0, Brenk 0)"),
    ("GAA-OPT-6", "4c para-methylsulfonyl-phenethyl-DNJ", "Designed analog (9GSV C12 para ray)", "Design", "OPT6",
     "CS(=O)(=O)c1ccc(cc1)CC[C@]2([C@H]([C@@H]([C@H](CN2)O)O)O)CO", "HBD-neutral para-SO2Me metabolically stable cap on 9GSV C12 para ray (Lipinski 0, Brenk 0)"),
]


def compute_dimorphite_exact(smi: str, ph: float) -> tuple[float, str]:
    """Use dimorphite_dl.protonate_smiles directly for transparent dual-pH audit."""
    forms = protonate_smiles(smi, ph_min=ph, ph_max=ph, precision=0.0)
    charges = []
    for f in forms:
        m = Chem.MolFromSmiles(f)
        if m is not None:
            charges.append(Chem.GetFormalCharge(m))
    mean_q = sum(charges) / len(charges) if charges else 0.0
    forms_rng = protonate_smiles(smi, ph_min=ph, ph_max=ph, precision=1.0)
    rng_charges = sorted({Chem.GetFormalCharge(Chem.MolFromSmiles(f)) for f in forms_rng if Chem.MolFromSmiles(f)})
    rng_str = ",".join((f"{c:+d}" if c else "0") for c in rng_charges)
    return mean_q, rng_str


def main():
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    dim_version = version("dimorphite-dl")
    rules = files("dimorphite_dl").joinpath("smarts/site_substructures.smarts").read_text()
    rule_name = "Amines_primary_secondary_tertiary"
    _, smarts, _, mean, sd = next(line.split() for line in rules.splitlines() if line.startswith(rule_name + "\t"))
    rows = []
    for cid, name, category, pdb_ref, ccd, smi_in, role in COMPOUNDS:
        mol = Chem.MolFromSmiles(smi_in)
        assert mol is not None, f"Invalid SMILES for {cid}: {smi_in}"
        # Strict round-trip canonicalization
        canon = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        mol2 = Chem.MolFromSmiles(canon)
        assert mol2 is not None and Chem.MolToSmiles(mol2, isomericSmiles=True, canonical=True) == canon

        mw = Descriptors.MolWt(mol2)
        clogp = Crippen.MolLogP(mol2)
        tpsa = rdMolDescriptors.CalcTPSA(mol2)
        hbd = Lipinski.NumHDonors(mol2)
        hba = Lipinski.NumHAcceptors(mol2)
        rot = Lipinski.NumRotatableBonds(mol2)
        heavy = mol2.GetNumHeavyAtoms()
        chiral = len(Chem.FindMolChiralCenters(mol2, includeUnassigned=False))
        unassigned_chiral = len(Chem.FindMolChiralCenters(mol2, includeUnassigned=True)) - chiral
        lipinski_v = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)

        pains_matches = [e.GetDescription() for e in pains_cat.GetMatches(mol2)]
        brenk_matches = [e.GetDescription() for e in brenk_cat.GetMatches(mol2)]

        # Dual-pH dimorphite-dl 2.1.0 audit: ER/plasma pH 7.4 vs lysosomal pH 4.5
        q_74, rng_74 = compute_dimorphite_exact(canon, 7.4)
        q_45, rng_45 = compute_dimorphite_exact(canon, 4.5)
        dq = q_45 - q_74

        amine = cid != "5NN4_NAC"
        if amine:
            assert mol2.HasSubstructMatch(Chem.MolFromSmarts(smarts))
            caveat = (f"dimorphite-dl {dim_version} rule {rule_name} {smarts}: mean pKa {rhu(mean, 2)}, SD {rhu(sd, 2)}. "
                      f"At pH 7.4/4.5, precision=0.0 gives {q_74:+g}/{q_45:+g}; precision=1.0 admits "
                      f"{{{rng_74}}}/{{{rng_45}}}. Polyhydroxyl β/γ-OH substituents can lower amine basicity. "
                      "These class-based states are not measured ionization fractions.")
        else:
            caveat = "N-acetyl-L-cysteine has a carboxylic acid and a free thiol. Its class-based states are tabulated separately."

        rows.append({
            "compound_id": cid,
            "name": name,
            "category": category,
            "pdb_ref": pdb_ref,
            "ccd_id": ccd,
            "canonical_smiles": canon,
            "heavy_atoms": heavy,
            "mw": mw,
            "mw_disp": rhu(mw, 1),
            "clogp": clogp,
            "clogp_disp": rhu(clogp, 2),
            "tpsa": tpsa,
            "tpsa_disp": rhu(tpsa, 1),
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rot,
            "chiral_centers": chiral,
            "unassigned_chiral": unassigned_chiral,
            "lipinski_violations": lipinski_v,
            "pains_count": len(pains_matches),
            "pains_alerts": "; ".join(pains_matches) if pains_matches else "None",
            "brenk_count": len(brenk_matches),
            "brenk_alerts": "; ".join(brenk_matches) if brenk_matches else "None",
            "dimorphite_q_pH74": q_74,
            "dimorphite_range_pH74": rng_74,
            "dimorphite_q_pH45": q_45,
            "dimorphite_range_pH45": rng_45,
            "dimorphite_delta_q_45_minus_74": dq,
            "dimorphite_version": dim_version,
            "amine_rule": rule_name if amine else "",
            "amine_smarts": smarts if amine else "",
            "rule_mean_pka": mean if amine else "",
            "rule_sd_pka": sd if amine else "",
            "design_role": role,
            "ionization_caveat": caveat,
        })

    out_path = ROOT / "gaa_compound_candidates.csv"
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {len(rows)} validated compounds to {out_path.name}")
    for r in rows:
        print(
            f"  {r['compound_id']:14s} | MW={r['mw_disp']:>5s} | cLogP={r['clogp_disp']:>5s} | "
            f"TPSA={r['tpsa_disp']:>5s} | HBD={r['hbd']} | Lip={r['lipinski_violations']} | "
            f"PAINS={r['pains_count']} | Brenk={r['brenk_count']} ({r['brenk_alerts']}) | "
            f"q7.4={rhu(r['dimorphite_q_pH74'], 1)} q4.5={rhu(r['dimorphite_q_pH45'], 1)}"
        )


if __name__ == "__main__":
    main()
