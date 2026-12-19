# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

import lib.sscree as sc

def main():
    # --- File Pathways ---
    STRUCTURE_FILE = "data/ttr_alphafold_homotetramer.pdb"
    
    # --- Target Variant ---
    TARGET_VARIANT = "Val30Met"
    TARGET_CHAIN = "chain A"

    sc.model.config(STRUCTURE_FILE)
    sc.model.calculate_strain_value(
        mutation=TARGET_VARIANT,
        chain=TARGET_CHAIN,
    )

if __name__ == "__main__":
    main()
