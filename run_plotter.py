# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

import lib.strain_plotter as sp

def main():
    # --- File Pathways ---
    VARIANT_FILE = "data/variant_list.txt"
    STRUCTURE_FILE = "data/ttr_alphafold_homotetramer.pdb"
    OUTPUT_IMAGE = "outputs/beeswarm_plot.jpg"

    # --- Model Selection ---
    MODEL_VERSION = "v1"  # Options: "v1", "v2"

    # --- Plotting Grid Parameters ---
    CATEGORY = "protein"
    MAX_VARIANTS_PER_ROW = 15

    # --- SSCREE Parameters ---
    MAX_SIDECHAIN_ANGLE_CHANGE = 15.0
    BOND_ANGLE_INCREMENTS = 2.0
    SEARCH_DISTANCE = 5.0
    BUFFER = 0.4
    INCLUDE_HYDROGEN_ATOMS = False
    USE_STANDARD_RADII = False

    print(f"Starting batch analysis on {VARIANT_FILE}...")
    print(f"Using SSCREE {MODEL_VERSION.upper()}...")

    weighted_means = sp.run_pipeline(
        variant_file_path=VARIANT_FILE,
        structure_path=STRUCTURE_FILE,
        output_path=OUTPUT_IMAGE,
        model_version=MODEL_VERSION,
        strain_category=CATEGORY,
        default_chain="chain A",
        max_variants_per_row=MAX_VARIANTS_PER_ROW,
        max_sidechain_angle_change=MAX_SIDECHAIN_ANGLE_CHANGE,
        bond_angle_increments=BOND_ANGLE_INCREMENTS,
        search_distance=SEARCH_DISTANCE,
        buffer=BUFFER,
        include_hydrogen_atoms=INCLUDE_HYDROGEN_ATOMS,
        use_standard_radii=USE_STANDARD_RADII
    )

if __name__ == "__main__":
    main()
