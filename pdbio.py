"""PDB reading and atomic-radius helpers (vendored from legacy pycasta 1.0.8).

Behaviour is kept identical to pycasta.utils.preprocessing_utils so that
results are reproducible; only the unused connectivity code was dropped.
"""
import logging

import numpy as np
from biopandas.pdb import PandasPdb

INCLUDE_WATER = False

# Atomic radii in angstrom. Elements not listed fall back to DEFAULT_RADIUS.
ATOMIC_RADII_DICT = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
}
DEFAULT_RADIUS = 1.5


def load_and_separate_pdb(pdb_path, include_water=INCLUDE_WATER):
    ppdb = PandasPdb().read_pdb(pdb_path)

    protein_df = ppdb.df["ATOM"]
    protein_coords = protein_df[["x_coord", "y_coord", "z_coord"]].values
    logging.info(f"Protein coordinates loaded: {protein_coords.shape[0]} atoms.")

    ligand_df = ppdb.df.get("HETATM")
    if ligand_df is not None and not ligand_df.empty:
        col_name = "residue_name" if "residue_name" in ligand_df.columns else "blank_1"
        if not include_water:
            ligand_df = ligand_df[ligand_df[col_name] != "HOH"]
        ligand_coords = (
            ligand_df[["x_coord", "y_coord", "z_coord"]].values
            if not ligand_df.empty
            else np.array([])
        )
    else:
        ligand_coords = np.array([])
    logging.info(f"Ligand coordinates loaded: {ligand_coords.shape[0]} atoms.")

    protein_atoms = []
    for _, row in protein_df.iterrows():
        protein_atoms.append(
            {
                "resid": int(row["residue_number"]),
                "atom_name": row["atom_name"].strip(),
                "coord": [row["x_coord"], row["y_coord"], row["z_coord"]],
            }
        )

    return protein_coords, ligand_coords, protein_atoms, ppdb


def calculate_atomic_radii(ppdb):
    try:
        protein_df = ppdb.df.get("ATOM")
        if protein_df is None or protein_df.empty:
            raise ValueError("No ATOM data available to compute radii.")
        atom_elements = protein_df["element_symbol"].values
        radii = np.array(
            [ATOMIC_RADII_DICT.get(elem, DEFAULT_RADIUS) for elem in atom_elements]
        )
        logging.info(f"Calculated atomic radii for {len(protein_df)} atoms.")
    except Exception as e:
        logging.error(f"Error calculating atomic radii: {e}")
        raise
    return radii