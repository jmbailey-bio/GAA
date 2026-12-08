"""Biological-assembly 960-point Fibonacci SASA, 160-vs-960 swap audit, ClinVar enrichment, symmetry-mate/N-glycan ablation, Kabsch RMSD, and 3-step exit-ray screening across 13 human GAA crystal structures."""

from __future__ import annotations

import csv
import math
from itertools import product
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.stats import hypergeom, pearsonr, spearmanr

from primary import CACHE, ROOT, fetch, fmt_dec, uniprot_sequence

STRUCTURES: list[dict[str, Any]] = [
    {"pdb": "9GTW", "series": "C-branched iminosugar (2025)", "compound": "3g (1-C-heptyl-LAB pyrrolidine)", "ccd": "A1IPC", "chain": "A", "site": "catalytic"},
    {"pdb": "9GTN", "series": "C-branched iminosugar (2025)", "compound": "4k (5-C-hydroxyethyl-DNJ)", "ccd": "A1IPA", "chain": "A", "site": "catalytic"},
    {"pdb": "9GSV", "series": "C-branched iminosugar (2025)", "compound": "4c (5-C-phenethyl-DNJ)", "ccd": "A1IO6", "chain": "A", "site": "catalytic"},
    {"pdb": "9GSW", "series": "C-branched iminosugar (2025)", "compound": "4d (5-C-trimethylsilylethyl-DNJ)", "ccd": "A1IO5", "chain": "A", "site": "catalytic"},
    {"pdb": "9GTL", "series": "C-branched iminosugar (2025)", "compound": "4j (5-C-phenylpropyl-DNJ)", "ccd": "A1IO9", "chain": "A", "site": "catalytic"},
    {"pdb": "9GTD", "series": "C-branched iminosugar (2025)", "compound": "4i (5-C-cyclohexylethyl-DNJ)", "ccd": "A1IO8", "chain": "A", "site": "catalytic"},
    {"pdb": "9GTT", "series": "C-branched iminosugar (2025)", "compound": "4l (5-C-adamantylethyl-DNJ)", "ccd": "A1IPB", "chain": "A", "site": "catalytic"},
    {"pdb": "9GTC", "series": "C-branched iminosugar (2025)", "compound": "4g (5-C-pentyl-DNJ)", "ccd": "A1IO7", "chain": "A", "site": "catalytic"},
    {"pdb": "5NN3", "series": "Comparator (2017)", "compound": "Apo rhGAA", "ccd": "", "chain": "", "site": "apo"},
    {"pdb": "5NN4", "series": "Comparator (2017)", "compound": "N-acetyl-L-cysteine (NAC)", "ccd": "SC2", "chain": "A", "site": "allosteric"},
    {"pdb": "5NN5", "series": "Comparator (2017)", "compound": "1-Deoxynojirimycin (DNJ)", "ccd": "NOJ", "chain": "A", "site": "catalytic"},
    {"pdb": "5NN6", "series": "Comparator (2017)", "compound": "N-hydroxyethyl-DNJ (miglitol)", "ccd": "MIG", "chain": "A", "site": "catalytic"},
    {"pdb": "5NN8", "series": "Comparator (2017)", "compound": "Acarbose (catalytic -1..+3 & trefoil)", "ccd": "ACARBOSE", "chain": "G", "site": "catalytic_and_trefoil"},
]

VDW_RADII = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "SI": 2.10,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "FE": 1.40,
    "ZN": 1.39,
    "MG": 1.73,
    "CA": 1.74,
}
PROBE_RADIUS = 1.40
GLYCAN_RESNAMES = {"NAG", "BMA", "MAN", "FUC", "NDG", "GAL", "SIA"}
CATALYTIC_MINUS1_CORE = {376, 404, 405, 441, 481, 516, 518, 519, 600, 613, 616, 649, 674}
PLUS1_SHELF_RESIDUES = {282, 525, 618, 650, 676, 677, 678}


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"Empty CSV {path.name}")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as handle:
        w = csv.DictWriter(handle, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def fibonacci_sphere(n_points: int) -> np.ndarray:
    """Deterministic golden-angle Fibonacci unit sphere with n_points."""
    idx = np.arange(n_points, dtype=np.float64) + 0.5
    z = 1.0 - 2.0 * idx / n_points
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = idx * math.pi * (3.0 - math.sqrt(5.0))
    return np.column_stack((r * np.cos(phi), r * np.sin(phi), z))


SPHERE_960 = fibonacci_sphere(960)
SPHERE_160 = fibonacci_sphere(160)


def compute_sasa(coords: np.ndarray, radii: np.ndarray, sphere: np.ndarray, probe: float = PROBE_RADIUS) -> np.ndarray:
    """Exact Shrake-Rupley Fibonacci SASA per atom via cKDTree spatial indexing."""
    n = len(coords)
    if n == 0:
        return np.zeros(0, dtype=np.float64)
    er = radii + probe
    max_er = float(np.max(er))
    tree = cKDTree(coords)
    neighbors = tree.query_ball_tree(tree, 2.0 * max_er)
    sasa = np.zeros(n, dtype=np.float64)
    n_pts = float(len(sphere))
    four_pi = 4.0 * math.pi
    for i in range(n):
        nbrs = [j for j in neighbors[i] if j != i]
        ri = er[i]
        if not nbrs:
            sasa[i] = four_pi * ri * ri
            continue
        ci = coords[i]
        nbr_idx = np.array(nbrs, dtype=np.int32)
        nbr_c = coords[nbr_idx]
        nbr_r = er[nbr_idx]
        # Prune neighbors strictly farther than ri + rj
        dist_sq = np.sum((nbr_c - ci) ** 2, axis=1)
        keep = dist_sq < (ri + nbr_r) ** 2
        if not np.any(keep):
            sasa[i] = four_pi * ri * ri
            continue
        nbr_c = nbr_c[keep]
        nbr_r2 = nbr_r[keep] ** 2
        pts = ci + ri * sphere  # (M, 3)
        # Check whether each sphere point lies inside any neighbor sphere
        # Vectorized distance matrix (M, K)
        diff = pts[:, None, :] - nbr_c[None, :, :]
        d2 = np.sum(diff * diff, axis=2)
        exposed = np.all(d2 >= nbr_r2[None, :], axis=1)
        sasa[i] = four_pi * ri * ri * (float(np.count_nonzero(exposed)) / n_pts)
    return sasa


def _best_atoms(res: gemmi.Residue) -> list[gemmi.Atom]:
    """Deduplicate altlocs by highest occupancy (tie-break: first listed), omitting H and occ<=0."""
    best: dict[str, gemmi.Atom] = {}
    for a in res:
        if a.element.is_hydrogen or a.occ <= 0:
            continue
        if a.name not in best or a.occ > best[a.name].occ:
            best[a.name] = a
    return list(best.values())


def _atom_radius(atom: gemmi.Atom) -> float:
    return VDW_RADII.get(atom.element.name.upper(), 1.70)


def load_structure_atoms(pdb_id: str, seq: str, spec: dict[str, Any]) -> dict[str, Any]:
    """Build author biological assembly 1 and extract protein, N-glycan, focal ligand, and symmetry-mate atoms."""
    cif_path = fetch(f"https://files.rcsb.org/download/{pdb_id}.cif.gz", f"pdb/{pdb_id}.cif.gz", timeout=60)
    st = gemmi.read_structure(str(cif_path))
    asm = st.assemblies[0]
    model = gemmi.make_assembly(asm, st[0], gemmi.HowToNameCopiedChain.Short)

    prot_rows: list[dict[str, Any]] = []
    glycan_rows: list[dict[str, Any]] = []
    lig_groups: dict[str, list[dict[str, Any]]] = {}

    poly_chain = model["A"]
    resolved_nums: set[int] = set()
    polymorphisms: list[str] = []
    modified_res: list[str] = []

    for r in poly_chain.get_polymer():
        pos = r.seqid.num
        if not (1 <= pos <= 952):
            continue
        resolved_nums.add(pos)
        one = gemmi.find_tabulated_residue(r.name).one_letter_code
        if one.islower() or not one:
            modified_res.append(f"{r.name}{pos}")
        elif one != seq[pos - 1]:
            polymorphisms.append(f"{seq[pos-1]}{pos}{one}")
        for a in _best_atoms(r):
            prot_rows.append(
                {
                    "chain": poly_chain.name,
                    "pos": pos,
                    "resname": r.name,
                    "atom": a.name,
                    "element": a.element.name.upper(),
                    "radius": _atom_radius(a),
                    "bfactor": float(a.b_iso),
                    "x": float(a.pos.x),
                    "y": float(a.pos.y),
                    "z": float(a.pos.z),
                }
            )

    # Extract covalently linked N-glycan chains (B..F or any NAG/BMA/MAN/FUC) and focal ligands
    for ch in model:
        for r in ch:
            if r.is_water():
                continue
            if r.entity_type == gemmi.EntityType.Polymer:
                continue
            if spec["ccd"] == "ACARBOSE" and ch.name in ("G", "H"):
                key = f"{ch.name}:ACARBOSE_CATALYTIC" if ch.name == "G" else f"{ch.name}:ACARBOSE_TREFOIL"
                for a in _best_atoms(r):
                    lig_groups.setdefault(key, []).append(
                        {
                            "chain": ch.name, "resseq": r.seqid.num, "resname": r.name,
                            "atom": a.name, "element": a.element.name.upper(),
                            "radius": _atom_radius(a), "bfactor": float(a.b_iso),
                            "x": float(a.pos.x), "y": float(a.pos.y), "z": float(a.pos.z),
                        }
                    )
            elif spec["ccd"] and r.name == spec["ccd"] and ch.name == spec["chain"]:
                key = f"{ch.name}:{r.name}:{r.seqid.num}"
                for a in _best_atoms(r):
                    lig_groups.setdefault(key, []).append(
                        {
                            "chain": ch.name, "resseq": r.seqid.num, "resname": r.name,
                            "atom": a.name, "element": a.element.name.upper(),
                            "radius": _atom_radius(a), "bfactor": float(a.b_iso),
                            "x": float(a.pos.x), "y": float(a.pos.y), "z": float(a.pos.z),
                        }
                    )
            elif r.name in GLYCAN_RESNAMES:
                for a in _best_atoms(r):
                    glycan_rows.append(
                        {
                            "chain": ch.name, "resseq": r.seqid.num, "resname": r.name,
                            "atom": a.name, "element": a.element.name.upper(),
                            "radius": _atom_radius(a), "bfactor": float(a.b_iso),
                            "x": float(a.pos.x), "y": float(a.pos.y), "z": float(a.pos.z),
                        }
                    )

    # Crystal-packing symmetry-mate heavy atoms within 6.0 A of any protein atom (using NeighborSearch on st[0])
    ns = gemmi.NeighborSearch(st[0], st.cell, 6.0).populate()
    sym_coords_list: list[list[float]] = []
    sym_radii_list: list[float] = []
    sym_contact_positions: set[int] = set()
    seen_sym_keys: set[tuple[int, int, int, int]] = set()

    for r in st[0]["A"].get_polymer():
        pos = r.seqid.num
        for a in _best_atoms(r):
            marks = ns.find_atoms(a.pos, '\0', radius=4.5)
            for mk in marks:
                if mk.image_idx == 0:
                    continue
                cra = mk.to_cra(st[0])
                if cra.residue.is_water() or cra.atom.element.is_hydrogen:
                    continue
                sym_contact_positions.add(pos)
                # Compute exact symmetry-transformed position
                p_sym = st.cell.find_nearest_pbc_position(a.pos, cra.atom.pos, mk.image_idx)
                qkey = (int(round(p_sym.x * 100)), int(round(p_sym.y * 100)), int(round(p_sym.z * 100)), mk.image_idx)
                if qkey not in seen_sym_keys:
                    seen_sym_keys.add(qkey)
                    sym_coords_list.append([p_sym.x, p_sym.y, p_sym.z])
                    sym_radii_list.append(_atom_radius(cra.atom))

    # Missing loops within crystallized span 81..952
    missing = sorted(set(range(81, 953)) - resolved_nums)
    missing_spans = []
    if missing:
        s_lo = s_hi = missing[0]
        for x in missing[1:]:
            if x == s_hi + 1:
                s_hi = x
            else:
                missing_spans.append(f"{s_lo}-{s_hi}" if s_lo != s_hi else str(s_lo))
                s_lo = s_hi = x
        missing_spans.append(f"{s_lo}-{s_hi}" if s_lo != s_hi else str(s_lo))

    return {
        "pdb": pdb_id,
        "structure": st,
        "resolution": float(st.resolution),
        "spacegroup": st.spacegroup_hm,
        "assembly_details": f"{asm.oligomeric_details} ({sum(len(g.operators) for g in asm.generators)} op)",
        "prot": pd.DataFrame(prot_rows),
        "glycans": pd.DataFrame(glycan_rows) if glycan_rows else pd.DataFrame(columns=["chain", "resseq", "resname", "atom", "element", "radius", "bfactor", "x", "y", "z"]),
        "ligs": {k: pd.DataFrame(v) for k, v in lig_groups.items()},
        "resolved_nums": resolved_nums,
        "missing_spans": "; ".join(missing_spans),
        "polymorphisms": "; ".join(polymorphisms),
        "modified_res": "; ".join(modified_res),
        "sym_contact_positions": sym_contact_positions,
        "sym_coords": np.array(sym_coords_list, dtype=np.float64) if sym_coords_list else np.zeros((0, 3)),
        "sym_radii": np.array(sym_radii_list, dtype=np.float64) if sym_radii_list else np.zeros(0),
    }


def kabsch_ca_rmsd(prot_a: pd.DataFrame, prot_b: pd.DataFrame) -> tuple[float, int]:
    ca_a = prot_a[prot_a["atom"] == "CA"].set_index("pos")[["x", "y", "z"]]
    ca_b = prot_b[prot_b["atom"] == "CA"].set_index("pos")[["x", "y", "z"]]
    common = ca_a.index.intersection(ca_b.index)
    P = ca_a.loc[common].to_numpy(dtype=np.float64)
    Q = ca_b.loc[common].to_numpy(dtype=np.float64)
    P0 = P - P.mean(axis=0)
    Q0 = Q - Q.mean(axis=0)
    rot, _rssd = Rotation.align_vectors(Q0, P0)
    aligned = rot.apply(P0)
    rmsd = float(np.sqrt(np.mean(np.sum((Q0 - aligned) ** 2, axis=1))))
    return rmsd, int(len(common))


def periodic_ray_mates(structure, ligand_xyz, reach):
    """Generate every nearby non-water ASU image, including identity translations."""
    atoms = [(chain, res, atom) for chain in structure[0] for res in chain
             if not res.is_water() for atom in _best_atoms(res)]
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for _, _, a in atoms])
    cell = structure.cell
    frac = xyz @ np.asarray(cell.frac.mat).T
    center = ligand_xyz.mean(axis=0)
    center_frac = center @ np.asarray(cell.frac.mat).T
    radius = np.linalg.norm(ligand_xyz - center, axis=1).max() + reach
    coords, labels = [], []
    for op in structure.find_spacegroup().operations():
        rotation = np.asarray(op.rot) / op.DEN
        transformed = frac @ rotation.T + np.asarray(op.tran) / op.DEN
        nearest = np.rint(center_frac - transformed).astype(int)
        for shift in product((-1, 0, 1), repeat=3):
            offset = nearest + shift
            images = (transformed + offset) @ np.asarray(cell.orth.mat).T
            keep = np.linalg.norm(images - center, axis=1) <= radius
            if op.triplet() == "x,y,z":
                keep &= (offset != 0).any(axis=1)
            for i in np.flatnonzero(keep):
                ch, res, atom = atoms[i]
                coords.append(images[i])
                labels.append(f"SYMMATE_{ch.name}:{res.name}{res.seqid}.{atom.name} [{op.triplet()};{','.join(map(str, offset[i]))}]")
    return np.asarray(coords), labels


def screen_exit_rays(
    pdb_id: str,
    lig_key: str,
    lig_df: pd.DataFrame,
    prot_df: pd.DataFrame,
    glyc_df: pd.DataFrame,
    structure: gemmi.Structure,
    steps: tuple[float, ...] = (2.0, 3.5, 5.0),
    pass_thresh: float = 2.5,
) -> list[dict[str, Any]]:
    """3-step parent-ligand exit-vector ray screening along every heavy-atom outward vector."""
    l_xyz = lig_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
    l_names = lig_df["atom"].tolist()
    l_elems = lig_df["element"].tolist()
    n_l = len(l_xyz)

    # Combine protein + glycan + symmetry-mate obstacles
    p_xyz = prot_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
    p_labels = [f"{r.resname}{r.pos}.{r.atom}" for r in prot_df.itertuples(index=False)]

    obs_xyz_parts = [p_xyz]
    obs_labels = list(p_labels)
    if len(glyc_df) > 0:
        obs_xyz_parts.append(glyc_df[["x", "y", "z"]].to_numpy(dtype=np.float64))
        obs_labels.extend([f"GLYCAN_{r.chain}:{r.resname}{r.resseq}.{r.atom}" for r in glyc_df.itertuples(index=False)])
    # An ASU protein atom supplies an upper bound for each nearest distance.
    # The triangle inequality bounds every potentially limiting mate about the ligand.
    upper = cKDTree(p_xyz).query(l_xyz)[0].max() + max(steps)
    sym_coords, sym_labels = periodic_ray_mates(structure, l_xyz, max(steps) + upper)
    if len(sym_coords) > 0:
        obs_xyz_parts.append(sym_coords)
        obs_labels.extend(sym_labels)
    obs_xyz = np.vstack(obs_xyz_parts)

    # Build ligand bond graph (< 1.78 A)
    bond_nbrs: dict[int, list[int]] = {i: [] for i in range(n_l)}
    for i in range(n_l):
        for j in range(i + 1, n_l):
            if np.linalg.norm(l_xyz[i] - l_xyz[j]) < 1.78:
                bond_nbrs[i].append(j)
                bond_nbrs[j].append(i)

    lig_centroid = l_xyz.mean(axis=0)
    rows: list[dict[str, Any]] = []
    for i in range(n_l):
        pt = l_xyz[i]
        nbrs = bond_nbrs[i]
        if len(nbrs) == 1:
            # Terminal heavy atom: ray continues strictly along parent->terminal bond vector!
            vec = pt - l_xyz[nbrs[0]]
            v_type = f"terminal_bond({l_names[nbrs[0]]}->{l_names[i]})"
        elif len(nbrs) >= 2:
            # Ring / internal atom: outward bisector away from mean of bonded neighbors
            mean_nbr = l_xyz[nbrs].mean(axis=0)
            vec = pt - mean_nbr
            if np.linalg.norm(vec) < 0.05:
                vec = pt - lig_centroid
            v_type = f"outward_bisector({l_names[i]})"
        else:
            vec = pt - lig_centroid
            v_type = f"radial({l_names[i]})"
        norm = float(np.linalg.norm(vec))
        unit = vec / norm if norm > 1e-6 else np.array([0.0, 0.0, 1.0])

        step_res = {}
        min_all = 999.0
        for stp in steps:
            probe_pt = pt + stp * unit
            dists = np.linalg.norm(obs_xyz - probe_pt, axis=1)
            j_min = int(np.argmin(dists))
            d_min = float(dists[j_min])
            # Also check self-clash with non-bonded ligand atoms (>2 bonds away)
            other_lig = [k for k in range(n_l) if k != i and k not in nbrs]
            self_min = float(np.min(np.linalg.norm(l_xyz[other_lig] - probe_pt, axis=1))) if other_lig else 99.0
            eff_min = min(d_min, self_min)
            min_all = min(min_all, eff_min)
            s_tag = str(stp).replace(".", "p")
            step_res[f"clear_{s_tag}A"] = d_min
            step_res[f"self_clear_{s_tag}A"] = self_min
            step_res[f"limiting_res_{s_tag}A"] = obs_labels[j_min]

        # Parent-ligand atom SASA proxy: distance from atom itself to nearest protein heavy atom
        d_atom_prot = float(np.min(np.linalg.norm(p_xyz - pt, axis=1)))
        passed = all(step_res[f"clear_{str(s).replace('.','p')}A"] >= pass_thresh and step_res[f"self_clear_{str(s).replace('.','p')}A"] >= 2.0 for s in steps)
        rows.append(
            {
                "pdb": pdb_id,
                "ligand_key": lig_key,
                "atom": l_names[i],
                "element": l_elems[i],
                "bonded_degree": len(nbrs),
                "vector_type": v_type,
                "ux": float(unit[0]),
                "uy": float(unit[1]),
                "uz": float(unit[2]),
                "atom_min_prot_dist_A": d_atom_prot,
                **step_res,
                "min_clearance_3step_A": min_all,
                "external_cutoff_A": pass_thresh,
                "self_cutoff_A": 2.0,
                "passes_3step_ray": passed,
            }
        )
    return rows


def main() -> None:
    seq = uniprot_sequence("P10253")
    assert len(seq) == 952

    # Load ClinVar verified positions for matched-denominator enrichment
    cv = pd.read_csv(ROOT / "gaa_genetic_variants.csv")
    cv_strict = cv[cv["strict_plp"] == True]
    missense_pos_set = set(cv_strict[cv_strict["consequence"] == "missense"]["position"].dropna().astype(int).tolist())
    any_clinvar_pos_set: set[int] = set()
    for s in cv_strict["reported_positions"].dropna().astype(str):
        for tok in s.split("|"):
            if tok.strip().isdigit():
                any_clinvar_pos_set.add(int(tok))

    # Load all 13 structures
    loaded: dict[str, dict[str, Any]] = {}
    for spec in STRUCTURES:
        loaded[spec["pdb"]] = load_structure_atoms(spec["pdb"], seq, spec)

    # Exact shared P10253 coordinate-completeness-matched residue intersection across all 13 structures
    shared_positions = set.intersection(*(d["resolved_nums"] for d in loaded.values()))
    print(f"Loaded 13 GAA biological assemblies. Shared coordinate-complete P10253 positions across all 13 PDBs: {len(shared_positions)}/952.")

    # Reference structures for Kabsch C-alpha RMSD
    ref_9gtw = loaded["9GTW"]["prot"]
    ref_5nn3 = loaded["5NN3"]["prot"]

    inv_rows: list[dict[str, Any]] = []
    sasa_summary_rows: list[dict[str, Any]] = []
    pocket_rows: list[dict[str, Any]] = []
    top10_rows: list[dict[str, Any]] = []
    env_rows: list[dict[str, Any]] = []
    ray_rows: list[dict[str, Any]] = []

    # Track pocket residue sets for ClinVar enrichment
    pocket_sets_for_enrichment: dict[str, set[int]] = {}
    all_cat_union: set[int] = set()
    cbranch_union: set[int] = set()

    # Shared catalytic pocket definition across all 13 PDBs (coordinate-completeness-matched)
    # First pass: compute exact apo and holo SASA for every structure
    for spec in STRUCTURES:
        pid = spec["pdb"]
        d = loaded[pid]
        prot = d["prot"]
        glyc = d["glycans"]
        p_xyz = prot[["x", "y", "z"]].to_numpy(dtype=np.float64)
        p_rad = prot["radius"].to_numpy(dtype=np.float64)

        # Apo protein-only 960 & 160 SASA
        apo_960 = compute_sasa(p_xyz, p_rad, SPHERE_960)
        apo_160 = compute_sasa(p_xyz, p_rad, SPHERE_160)
        prot = prot.copy()
        prot["apo_960"] = apo_960
        prot["apo_160"] = apo_160
        d["prot_sasa"] = prot

        # Glycan proximity to catalytic nucleophile Asp518 and allosteric site Arg436
        asp518_xyz = prot[prot["pos"] == 518][["x", "y", "z"]].to_numpy(dtype=np.float64)
        arg436_xyz = prot[prot["pos"] == 436][["x", "y", "z"]].to_numpy(dtype=np.float64)
        if len(glyc) > 0:
            g_xyz = glyc[["x", "y", "z"]].to_numpy(dtype=np.float64)
            g_rad = glyc["radius"].to_numpy(dtype=np.float64)
            d_glyc_asp518 = float(np.sqrt(((g_xyz[:, None, :] - asp518_xyz[None, :, :]) ** 2).sum(axis=-1)).min())
            d_glyc_arg436 = float(np.sqrt(((g_xyz[:, None, :] - arg436_xyz[None, :, :]) ** 2).sum(axis=-1)).min())
            # Protein + glycans SASA
            pg_sasa_960 = compute_sasa(np.vstack([p_xyz, g_xyz]), np.concatenate([p_rad, g_rad]), SPHERE_960)[: len(p_xyz)]
            glyc_burial_total = float(np.sum(apo_960 - pg_sasa_960))
        else:
            d_glyc_asp518 = float("nan")
            d_glyc_arg436 = float("nan")
            pg_sasa_960 = apo_960
            glyc_burial_total = 0.0

        # Symmetry-mate burial audit (protein + symmetry mates within 4.5 A)
        if len(d["sym_coords"]) > 0:
            ps_sasa_960 = compute_sasa(
                np.vstack([p_xyz, d["sym_coords"]]),
                np.concatenate([p_rad, d["sym_radii"]]),
                SPHERE_960,
            )[: len(p_xyz)]
            sym_burial_total = float(np.sum(apo_960 - ps_sasa_960))
        else:
            ps_sasa_960 = apo_960
            sym_burial_total = 0.0

        rmsd_9gtw, n_ca_9gtw = kabsch_ca_rmsd(prot, ref_9gtw)
        rmsd_5nn3, n_ca_5nn3 = kabsch_ca_rmsd(prot, ref_5nn3)

        # Matched active-site apo exposure on shared catalytic core (CATALYTIC_MINUS1_CORE | PLUS1_SHELF_RESIDUES)
        shared_active = (CATALYTIC_MINUS1_CORE | PLUS1_SHELF_RESIDUES) & shared_positions
        active_apo_960 = float(prot[prot["pos"].isin(shared_active)]["apo_960"].sum())
        minus1_apo_960 = float(prot[prot["pos"].isin(CATALYTIC_MINUS1_CORE & shared_positions)]["apo_960"].sum())
        plus1_apo_960 = float(prot[prot["pos"].isin(PLUS1_SHELF_RESIDUES & shared_positions)]["apo_960"].sum())

        sym_in_active = sorted(shared_active & d["sym_contact_positions"])

        inv_rows.append(
            {
                "pdb": pid,
                "series": spec["series"],
                "compound": spec["compound"],
                "ccd": spec["ccd"] or "APO",
                "resolution_A": d["resolution"],
                "spacegroup": d["spacegroup"],
                "assembly": d["assembly_details"],
                "resolved_aa": len(d["resolved_nums"]),
                "missing_spans_81_952": d["missing_spans"],
                "polymorphisms_vs_P10253": d["polymorphisms"],
                "modified_residues": d["modified_res"],
                "kabsch_ca_rmsd_vs_9GTW_A": rmsd_9gtw,
                "kabsch_ca_rmsd_vs_5NN3_A": rmsd_5nn3,
                "shared_ca_count": n_ca_9gtw,
                "shared_ca_vs_5NN3": n_ca_5nn3,
                "total_apo_sasa_960_A2": float(np.sum(apo_960)),
                "total_apo_sasa_160_A2": float(np.sum(apo_160)),
                "glycan_atoms": len(glyc),
                "glycan_buried_protein_sasa_A2": glyc_burial_total,
                "glycan_min_dist_Asp518_A": d_glyc_asp518,
                "glycan_min_dist_Arg436_A": d_glyc_arg436,
                "symmate_contact_residues_4p5A": len(d["sym_contact_positions"]),
                "symmate_contacts_in_active_site": len(sym_in_active),
                "symmate_buried_protein_sasa_A2": sym_burial_total,
                "matched_active_apo_sasa_960_A2": active_apo_960,
                "matched_minus1_apo_sasa_960_A2": minus1_apo_960,
                "matched_plus1_apo_sasa_960_A2": plus1_apo_960,
            }
        )

        # Environment sensitivity rows for key representative structures (9GTW, 9GSV, 5NN3, 5NN4, 5NN5, 5NN6, 5NN8)
        if pid in {"9GTW", "9GSV", "5NN3", "5NN4", "5NN5", "5NN6", "5NN8"}:
            env_rows.append(
                {
                    "pdb": pid,
                    "compound": spec["compound"],
                    "prot_only_960_A2": float(np.sum(apo_960)),
                    "prot_only_160_A2": float(np.sum(apo_160)),
                    "grid_diff_160_vs_960_A2": float(np.sum(apo_160) - np.sum(apo_960)),
                    "prot_plus_glycans_960_A2": float(np.sum(pg_sasa_960)),
                    "glycan_delta_active_site_A2": float(
                        prot[prot["pos"].isin(shared_active)]["apo_960"].sum()
                        - pg_sasa_960[prot["pos"].isin(shared_active).to_numpy()].sum()
                    ),
                    "prot_plus_symmates_960_A2": float(np.sum(ps_sasa_960)),
                    "symmate_delta_active_site_A2": float(
                        prot[prot["pos"].isin(shared_active)]["apo_960"].sum()
                        - ps_sasa_960[prot["pos"].isin(shared_active).to_numpy()].sum()
                    ),
                }
            )

        if not d["ligs"]:
            # Apo 5NN3 summary row
            sasa_summary_rows.append(
                {
                    "pdb": pid,
                    "ligand_key": "APO",
                    "compound": spec["compound"],
                    "site_class": "apo",
                    "resolution_A": d["resolution"],
                    "ligand_heavy_atoms": 0,
                    "lig_free_sasa_960_A2": 0.0,
                    "lig_bound_sasa_960_A2": 0.0,
                    "lig_buried_sasa_960_A2": 0.0,
                    "lig_pct_buried_960": 0.0,
                    "prot_buried_sasa_960_A2": 0.0,
                    "prot_buried_sasa_160_A2": 0.0,
                    "matched_active_apo_sasa_960_A2": active_apo_960,
                    "matched_active_holo_sasa_960_A2": active_apo_960,
                    "matched_active_buried_960_A2": 0.0,
                    "minus1_buried_960_A2": 0.0,
                    "plus1_buried_960_A2": 0.0,
                    "n_contact_residues_4p5A": 0,
                    "n_contact_clinvar_missense": 0,
                    "n_contact_clinvar_any": 0,
                    "top10_swaps_160_vs_960": 0,
                    "sasa_160_vs_960_pearson_r": 1.0,
                    "max_res_delta_diff_160_vs_960_A2": 0.0,
                    "pct_burial_vs_abs_spearman_rho": 1.0,
                    "pct_burial_top5_rank_inversions": 0,
                }
            )
            continue

        # Process each bound ligand instance
        for lig_key, lig_df in d["ligs"].items():
            l_xyz = lig_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
            l_rad = lig_df["radius"].to_numpy(dtype=np.float64)

            lig_free_960 = compute_sasa(l_xyz, l_rad, SPHERE_960)
            comb_xyz = np.vstack([p_xyz, l_xyz])
            comb_rad = np.concatenate([p_rad, l_rad])
            comb_960 = compute_sasa(comb_xyz, comb_rad, SPHERE_960)
            comb_160 = compute_sasa(comb_xyz, comb_rad, SPHERE_160)

            holo_p960 = comb_960[: len(p_xyz)]
            holo_l960 = comb_960[len(p_xyz) :]
            holo_p160 = comb_160[: len(p_xyz)]

            prot_tmp = prot.copy()
            prot_tmp["holo_960"] = holo_p960
            prot_tmp["delta_960"] = prot_tmp["apo_960"] - holo_p960
            prot_tmp["delta_160"] = prot_tmp["apo_160"] - holo_p160

            # Per-residue aggregation
            res_grp = prot_tmp.groupby(["pos", "resname"], as_index=False).agg(
                apo_960=("apo_960", "sum"),
                holo_960=("holo_960", "sum"),
                delta_960=("delta_960", "sum"),
                apo_160=("apo_160", "sum"),
                delta_160=("delta_160", "sum"),
                mean_bfactor=("bfactor", "mean"),
            )

            # Compute exact minimum heavy-atom distance from each residue to ligand
            min_dists = {}
            for pos_val, grp in prot_tmp.groupby("pos"):
                g_pts = grp[["x", "y", "z"]].to_numpy(dtype=np.float64)
                min_dists[int(pos_val)] = float(
                    np.sqrt(((g_pts[:, None, :] - l_xyz[None, :, :]) ** 2).sum(axis=-1)).min()
                )
            res_grp["min_dist_A"] = res_grp["pos"].map(min_dists)
            res_grp["pct_buried_960"] = np.where(
                res_grp["apo_960"] > 0.1, 100.0 * res_grp["delta_960"] / res_grp["apo_960"], 0.0
            )

            # Determine site class
            if pid == "5NN4":
                site_class = "allosteric_NAC_site1" if "1016" in lig_key else "allosteric_NAC_site2"
            elif "TREFOIL" in lig_key:
                site_class = "secondary_trefoil_site"
            else:
                site_class = "catalytic_active_site"

            # Pocket residues: <= 4.5 A OR delta_960 >= 0.5 A^2
            pocket_df = res_grp[(res_grp["min_dist_A"] <= 4.5) | (res_grp["delta_960"] >= 0.5)].copy()
            contact_4p5 = set(res_grp[res_grp["min_dist_A"] <= 4.5]["pos"].astype(int).tolist())

            if site_class == "catalytic_active_site":
                all_cat_union |= contact_4p5
                if pid.startswith("9G"):
                    cbranch_union |= contact_4p5
            pocket_sets_for_enrichment[f"{pid}_{lig_key}"] = contact_4p5

            # 160 vs 960 top-10 swap audit
            top10_960 = res_grp.sort_values(["delta_960", "pos"], ascending=[False, True]).head(10).reset_index(drop=True)
            top10_160 = res_grp.sort_values(["delta_160", "pos"], ascending=[False, True]).head(10).reset_index(drop=True)
            rank160_map = {int(r.pos): idx + 1 for idx, r in res_grp.sort_values(["delta_160", "pos"], ascending=[False, True]).reset_index(drop=True).iterrows()}
            rankpct_map = {
                int(r.pos): idx + 1
                for idx, r in pocket_df.sort_values(["pct_buried_960", "pos"], ascending=[False, True]).reset_index(drop=True).iterrows()
            }

            swaps = 0
            for idx, r in top10_960.iterrows():
                r960 = idx + 1
                r160 = rank160_map[int(r.pos)]
                if r960 != r160:
                    swaps += 1
                top10_rows.append(
                    {
                        "pdb": pid,
                        "ligand_key": lig_key,
                        "site_class": site_class,
                        "rank_960": r960,
                        "rank_160": r160,
                        "rank_swapped_160_vs_960": r960 != r160,
                        "rank_pct_buried_in_pocket": rankpct_map.get(int(r.pos), ""),
                        "pos": int(r.pos),
                        "resname": r.resname,
                        "apo_960_A2": float(r.apo_960),
                        "delta_960_A2": float(r.delta_960),
                        "delta_160_A2": float(r.delta_160),
                        "diff_160_minus_960_A2": float(r.delta_160 - r.delta_960),
                        "pct_buried_960": float(r.pct_buried_960),
                        "min_dist_A": float(r.min_dist_A),
                    }
                )

            # Percent-burial vs absolute delta rank-inversion check across buried pocket residues (delta_960 >= 1.0 A^2)
            buried_p = pocket_df[pocket_df["delta_960"] >= 1.0].copy()
            if len(buried_p) >= 3:
                rho_pct_abs, _ = spearmanr(buried_p["delta_960"], buried_p["pct_buried_960"])
                top5_abs = list(buried_p.sort_values("delta_960", ascending=False).head(5)["pos"])
                top5_pct = list(buried_p.sort_values("pct_buried_960", ascending=False).head(5)["pos"])
                n_inv_top5 = len(set(top5_abs) - set(top5_pct))
            else:
                rho_pct_abs, n_inv_top5 = float("nan"), 0

            r_160_960, _ = pearsonr(pocket_df["delta_960"], pocket_df["delta_160"]) if len(pocket_df) >= 2 else (1.0, 0.0)
            max_diff_160 = float(np.max(np.abs(pocket_df["delta_160"] - pocket_df["delta_960"]))) if len(pocket_df) else 0.0

            # Matched active-site holo SASA
            active_holo_960 = float(prot_tmp[prot_tmp["pos"].isin(shared_active)]["holo_960"].sum())
            minus1_bur = float(prot_tmp[prot_tmp["pos"].isin(CATALYTIC_MINUS1_CORE & shared_positions)]["delta_960"].sum())
            plus1_bur = float(prot_tmp[prot_tmp["pos"].isin(PLUS1_SHELF_RESIDUES & shared_positions)]["delta_960"].sum())

            lig_free_tot = float(np.sum(lig_free_960))
            lig_bound_tot = float(np.sum(holo_l960))
            lig_bur_tot = lig_free_tot - lig_bound_tot
            lig_pct_bur = 100.0 * lig_bur_tot / lig_free_tot if lig_free_tot > 0 else 0.0

            sasa_summary_rows.append(
                {
                    "pdb": pid,
                    "ligand_key": lig_key,
                    "compound": spec["compound"],
                    "site_class": site_class,
                    "resolution_A": d["resolution"],
                    "ligand_heavy_atoms": len(lig_df),
                    "lig_free_sasa_960_A2": lig_free_tot,
                    "lig_bound_sasa_960_A2": lig_bound_tot,
                    "lig_buried_sasa_960_A2": lig_bur_tot,
                    "lig_pct_buried_960": lig_pct_bur,
                    "prot_buried_sasa_960_A2": float(res_grp["delta_960"].sum()),
                    "prot_buried_sasa_160_A2": float(res_grp["delta_160"].sum()),
                    "matched_active_apo_sasa_960_A2": active_apo_960,
                    "matched_active_holo_sasa_960_A2": active_holo_960,
                    "matched_active_buried_960_A2": active_apo_960 - active_holo_960,
                    "minus1_buried_960_A2": minus1_bur,
                    "plus1_buried_960_A2": plus1_bur,
                    "n_contact_residues_4p5A": len(contact_4p5),
                    "n_contact_clinvar_missense": len(contact_4p5 & missense_pos_set),
                    "n_contact_clinvar_any": len(contact_4p5 & any_clinvar_pos_set),
                    "top10_swaps_160_vs_960": swaps,
                    "sasa_160_vs_960_pearson_r": float(r_160_960),
                    "max_res_delta_diff_160_vs_960_A2": max_diff_160,
                    "pct_burial_vs_abs_spearman_rho": float(rho_pct_abs),
                    "pct_burial_top5_rank_inversions": n_inv_top5,
                }
            )

            # Export per-residue pocket rows
            for r in pocket_df.sort_values("delta_960", ascending=False).itertuples(index=False):
                pos_i = int(r.pos)
                if pos_i in CATALYTIC_MINUS1_CORE:
                    sub_role = "-1_catalytic_core"
                elif pos_i in PLUS1_SHELF_RESIDUES:
                    sub_role = "+1_aglycone_shelf"
                elif site_class.startswith("allosteric"):
                    sub_role = site_class
                elif site_class == "secondary_trefoil_site":
                    sub_role = "trefoil_secondary_site"
                else:
                    sub_role = "peripheral_pocket"
                pocket_rows.append(
                    {
                        "pdb": pid,
                        "ligand_key": lig_key,
                        "site_class": site_class,
                        "pos": pos_i,
                        "resname": r.resname,
                        "subsite_role": sub_role,
                        "min_dist_A": float(r.min_dist_A),
                        "apo_960_A2": float(r.apo_960),
                        "holo_960_A2": float(r.holo_960),
                        "delta_960_A2": float(r.delta_960),
                        "delta_160_A2": float(r.delta_160),
                        "pct_buried_960": float(r.pct_buried_960),
                        "mean_bfactor": float(r.mean_bfactor),
                        "clinvar_missense": pos_i in missense_pos_set,
                        "clinvar_any_plp": pos_i in any_clinvar_pos_set,
                        "symmate_contact_4p5A": pos_i in d["sym_contact_positions"],
                    }
                )

            # 3-step parent-ligand exit-vector ray screening on 9GTW (1.75 A, 3g) AND 9GSV (1.80 A, lead 4c)
            if pid in {"9GTW", "9GSV"}:
                ray_rows.extend(
                    screen_exit_rays(pid, lig_key, lig_df, prot, glyc, d["structure"])
                )

    # -----------------------------------------------------------------------
    # Matched-denominator ClinVar hypergeometric enrichment (one-sided!)
    # -----------------------------------------------------------------------
    nac_s1 = pocket_sets_for_enrichment.get("5NN4_A:SC2:1016", set())
    nac_s2 = pocket_sets_for_enrichment.get("5NN4_A:SC2:1017", set())
    nac_union = nac_s1 | nac_s2
    dnj_set = pocket_sets_for_enrichment.get("5NN5_A:NOJ:1016", set())
    gtw_set = pocket_sets_for_enrichment.get("9GTW_A:A1IPC:1003", set())
    gsv_set = pocket_sets_for_enrichment.get("9GSV_A:A1IO6:1001", set())
    acarb_cat = pocket_sets_for_enrichment.get("5NN8_G:ACARBOSE_CATALYTIC", set())
    acarb_tref = pocket_sets_for_enrichment.get("5NN8_H:ACARBOSE_TREFOIL", set())

    site_defs = [
        ("Catalytic active site union (all complexes, <=4.5 A)", all_cat_union),
        ("C-branched iminosugar pocket union (9GTW-9GTC, <=4.5 A)", cbranch_union),
        ("9GTW (3g, 1.75 A) catalytic pocket (<=4.5 A)", gtw_set),
        ("9GSV (4c, 1.80 A) catalytic pocket (<=4.5 A)", gsv_set),
        ("5NN5 (1-DNJ) -1 catalytic core (<=4.5 A)", dnj_set),
        ("5NN8 acarbose catalytic -1..+3 pocket (<=4.5 A)", acarb_cat),
        ("+1 aglycone selectivity shelf (Leu650/Ser676-678/Phe525/Trp618/Asp282)", PLUS1_SHELF_RESIDUES),
        ("5NN4 allosteric NAC union (Site 1 + Site 2, <=4.5 A)", nac_union),
        ("5NN4 allosteric NAC Site 1 (His432-Arg437/Thr834)", nac_s1),
        ("5NN4 allosteric NAC Site 2 (Ala625/His742/Leu756/Gln757)", nac_s2),
        ("5NN8 secondary trefoil carbohydrate site (Chain H)", acarb_tref),
    ]
    denominators = [
        ("Full length P10253 (1-952)", set(range(1, 953))),
        ("Crystallized mature chain (81-952)", set(range(81, 953))),
        ("GH31 catalytic barrel (347-726)", set(range(347, 727))),
    ]

    enrich_rows: list[dict[str, Any]] = []
    for s_name, s_pos in site_defs:
        for d_name, d_pos in denominators:
            # Restrict site positions strictly to the matched denominator
            s_in_d = s_pos & d_pos
            M = len(d_pos)
            N = len(s_in_d)
            if N == 0:
                continue
            K_miss = len(missense_pos_set & d_pos)
            k_miss = len(s_in_d & missense_pos_set)
            p_miss = float(hypergeom.sf(k_miss - 1, M, K_miss, N)) if k_miss > 0 else 1.0
            fe_miss = (k_miss / N) / (K_miss / M) if (K_miss > 0 and N > 0) else 0.0

            K_any = len(any_clinvar_pos_set & d_pos)
            k_any = len(s_in_d & any_clinvar_pos_set)
            p_any = float(hypergeom.sf(k_any - 1, M, K_any, N)) if k_any > 0 else 1.0
            fe_any = (k_any / N) / (K_any / M) if (K_any > 0 and N > 0) else 0.0

            enrich_rows.append(
                {
                    "site_name": s_name,
                    "denominator": d_name,
                    "denom_M": M,
                    "site_N_in_denom": N,
                    "missense_k": k_miss,
                    "missense_K": K_miss,
                    "missense_site_pct": 100.0 * k_miss / N,
                    "missense_bg_pct": 100.0 * K_miss / M,
                    "missense_fold_enrichment": fe_miss,
                    "missense_hypergeom_p": p_miss,
                    "missense_lower_tail_p": float(hypergeom.cdf(k_miss, M, K_miss, N)),
                    "any_clinvar_k": k_any,
                    "any_clinvar_K": K_any,
                    "any_clinvar_site_pct": 100.0 * k_any / N,
                    "any_clinvar_bg_pct": 100.0 * K_any / M,
                    "any_clinvar_fold_enrichment": fe_any,
                    "any_clinvar_hypergeom_p": p_any,
                    "missense_residues": "|".join(map(str, sorted(s_in_d & missense_pos_set))),
                }
            )

    write_csv(ROOT / "gaa_pdb_inventory.csv", inv_rows)
    write_csv(ROOT / "gaa_pdb_sasa_summary.csv", sasa_summary_rows)
    write_csv(ROOT / "gaa_pdb_pocket_residues.csv", pocket_rows)
    write_csv(ROOT / "gaa_pdb_top10_swap_audit.csv", top10_rows)
    write_csv(ROOT / "gaa_pdb_clinvar_enrichment.csv", enrich_rows)
    write_csv(ROOT / "gaa_pdb_exit_rays.csv", ray_rows)
    write_csv(ROOT / "gaa_pdb_environment_sensitivity.csv", env_rows)

    print("\n=== 13-Structure GAA SASA Summary ===")
    df_sum = pd.DataFrame(sasa_summary_rows)
    print(
        df_sum[
            [
                "pdb", "ligand_key", "resolution_A", "lig_pct_buried_960",
                "prot_buried_sasa_960_A2", "minus1_buried_960_A2", "plus1_buried_960_A2",
                "top10_swaps_160_vs_960", "pct_burial_top5_rank_inversions",
            ]
        ].to_string(index=False, float_format=lambda value: fmt_dec(value, 6))
    )
    print("\n=== Matched-Denominator ClinVar Enrichment (Full-Length P10253 = 952 aa) ===")
    df_en = pd.DataFrame(enrich_rows)
    print(
        df_en[df_en["denominator"] == "Full length P10253 (1-952)"][
            ["site_name", "site_N_in_denom", "missense_k", "missense_site_pct", "missense_fold_enrichment", "missense_hypergeom_p", "any_clinvar_k", "any_clinvar_hypergeom_p"]
        ].to_string(index=False, float_format=lambda value: fmt_dec(value, 6))
    )
    print("\n=== 3-Step Exit-Ray Passing Atoms (9GTW 3g & 9GSV 4c) ===")
    df_ray = pd.DataFrame(ray_rows)
    print(
        df_ray[df_ray["passes_3step_ray"] == True][
            ["pdb", "atom", "vector_type", "clear_2p0A", "clear_3p5A", "clear_5p0A", "limiting_res_5p0A"]
        ].to_string(index=False, float_format=lambda value: fmt_dec(value, 6))
    )


if __name__ == "__main__":
    main()
