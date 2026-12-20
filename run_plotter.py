# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

import lib.strain_plotter as sp

def main():
    # --- File Pathways ---
    VARIANT_FILE = "data/variant_list.txt"
    STRUCTURE_FILE = "data/ttr_alphafold_homotetramer.pdb"
    OUTPUT_IMAGE = "outputs/beeswarm_plot.jpg"
    
    # --- Plotting Grid Parameters ---
    CATEGORY = "protein"
    MAX_VARIANTS_PER_ROW = 15  # Controls chunk size. (e.g., 30 variants / 15 = 2 rows)

    print(f"Starting batch analysis on {VARIANT_FILE}...")
    
    weighted_means = sp.run_pipeline(
        variant_file_path=VARIANT_FILE,
        structure_path=STRUCTURE_FILE,
        output_path=OUTPUT_IMAGE,
        strain_category=CATEGORY,
        default_chain="chain A",
        max_variants_per_row=MAX_VARIANTS_PER_ROW,
    )

if __name__ == "__main__":
    main()
