# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

import lib.sscree_v1 as sc_v1
import lib.sscree_v2 as sc_v2

def main():
    # --- Model Selection ---
    MODEL_VERSION = "v2"  # Options: "v1", "v2"

    # --- File Pathways ---
    STRUCTURE_FILE = "data/ttr_alphafold_homotetramer.pdb"

    # --- Target Variant ---
    TARGET_VARIANT = "Val30Met"
    TARGET_CHAIN = "chain A"

    # --- Rotamer Accommodation Parameters (v2 only) ---
    MAX_SIDECHAIN_ANGLE_CHANGE = 15.0
    BOND_ANGLE_INCREMENTS = 2.0

    # --- Steric Strain Parameters ---
    SEARCH_DISTANCE = 5.0
    BUFFER = 0.4
    INCLUDE_HYDROGEN_ATOMS = False
    USE_STANDARD_RADII = False

    # --- Select Model ---
    if MODEL_VERSION == "v1":
        model = sc_v1.model
    elif MODEL_VERSION == "v2":
        model = sc_v2.model
    else:
        raise ValueError(f"Unsupported model version: {MODEL_VERSION}")

    model.config(STRUCTURE_FILE)

    # --- Calculate Strain ---
    if MODEL_VERSION == "v1":
        model.calculate_strain_value(
            mutation=TARGET_VARIANT,
            chain=TARGET_CHAIN,
            search_distance=SEARCH_DISTANCE,
            buffer=BUFFER,
            include_hydrogen_atoms=INCLUDE_HYDROGEN_ATOMS,
            use_standard_radii=USE_STANDARD_RADII
        )

    elif MODEL_VERSION == "v2":
        model.main(
            mutation=TARGET_VARIANT,
            chain=TARGET_CHAIN,
            max_sidechain_angle_change=MAX_SIDECHAIN_ANGLE_CHANGE,
            bond_angle_increments=BOND_ANGLE_INCREMENTS,
            search_distance=SEARCH_DISTANCE,
            buffer=BUFFER,
            include_hydrogen_atoms=INCLUDE_HYDROGEN_ATOMS,
            use_standard_radii=USE_STANDARD_RADII
        )

if __name__ == "__main__":
    main()
