# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

"""
SSCREE: Steric Strain Calculation and Repulsive Energy Estimation
-----------------------------------------------------------------

A PyMOL-integrated Python package for evaluating steric overlap 
and calculating repulsive strain across amino acid rotamers.
"""

import math
import re
import time
from pymol import cmd, stored


class StrainCalculator:
    amino_acids = (
        'ALA','ARG','ASP','ASN','CYS','GLU','GLN','GLY','HIS','ILE',
        'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'
    )
    VDW_RADII_OF_ATOMS = {
        "C": 1.70,
        "H": 1.20,
        "N": 1.55,
        "O": 1.52,
        "S": 1.80,
    }

    def __init__(self):
        self.pathway = None

        print("-" * 20)
        print("NOTE: Starting this calculate_strain_value script reinitializes everything.\n")
        print("Type 'help' for instructions on how to use this script.")

    def config(self, pathway):
        """
        Sets the target protein structure file path for calculations.

        Stores the file path in `self.pathway` so subsequent calls to `reset()` 
        and `calculate_strain_value()` can load the structure into the PyMOL workspace.

        Args:
            pathway (str): System file path to the target protein structure file 
                (e.g., PDB, MMCIF, or PyMOL session file).
        """
        self.pathway = pathway
        print(f"Protein structure file pathway set to: {self.pathway}")

    def help(self):
        """Displays comprehensive usage instructions for SSCREE commands in PyMOL."""
        help_text = """
===================================================================================================
                          SSCREE: Steric Strain & Repulsive Energy Estimator                       
===================================================================================================

COMMAND OVERVIEW
----------------
  1. config <pathway>
     Sets the target PDB structure file path for calculations. Must be run before calculating strain.
     
     Examples:
       PyMOL> config data/TTR_alphafold_homotetramer.pdb

  2. calculate_strain <mutation>, [chain], [search_distance], [buffer], [include_h], [use_std_radii]
     Calculates steric overlap and repulsive strain for every rotamer of the specified mutation.
     
     Parameters:
       - mutation          : Standard 3-letter variant string <WT><Pos><MUT> (e.g., Val30Met).
       - chain             : Target chain selection (default: chain A).
       - search_distance   : Neighbor cutoff radius in Å (default: 5.0).
       - buffer            : Distance tolerance subtracted from overlap in Å (default: 0.4).
       - include_h         : Regenerates explicit 3D hydrogens via cmd.h_add() (default: True).
       - use_std_radii     : Uses published Bondi (1964) radii dictionary (default: True).
     
     Examples:
       PyMOL> calculate_strain Val30Met
       PyMOL> calculate_strain Val30Met, chain C
       PyMOL> calculate_strain Leu55Pro, buffer=0.3, include_hydrogen_atoms=False

  3. help
     Displays this documentation message.

===================================================================================================
"""
        print(help_text)

    def reset(self, include_hydrogen_atoms):
        """
        Reloads the target structure and standardizes model protonation state.

        Clears the active PyMOL workspace and reloads the structure file configured 
        in `self.pathway`. Strips all preexisting hydrogen atoms to eliminate non-standard 
        PDB formatting or partial protonation, then conditionally rebuilds uniform 3D 
        hydrogen coordinates using PyMOL's valence geometry engine.

        Args:
            include_hydrogen_atoms (bool): If True, strips initial hydrogens and regenerates 
                standardized 3D hydrogen atoms via `cmd.h_add()`. If False, leaves the structure 
                completely stripped of all hydrogen atoms. Defaults to False.

        Raises:
            ValueError: If `self.pathway` has not been set via `config()`.
        """
        if not self.pathway:
            raise ValueError("No PDB file pathway configured. Call the config function first.")

        cmd.reinitialize()
        cmd.load(self.pathway)
        cmd.remove("hydro")

        if include_hydrogen_atoms:
            cmd.h_add()

    def bool_conversion(self, value: str) -> bool:
        if value.lower() in ("yes", "true", "on", "1"):
            return True
        elif value.lower() in ("no", "false", "off", "0"):
            return False
        else:
            raise ValueError("Invalid input. Please use 'on' or 'off'.")

    def calculate_strain_value(
        self,
        mutation,
        chain = "chain A",
        search_distance = 5.0,
        buffer = 0.4,
        include_hydrogen_atoms = False,
        use_standard_radii = False
    ):
        """
        Calculates steric overlap and quadratic repulsive strain across sidechain rotamers.

        Evaluates potential steric clashes for every rotamer of a specified mutation against 
        surrounding structural elements in the PDB model. Supports both explicit protonated 
        models (Bondi radii) and heavy-atom united-atom representations (PyMOL dynamic radii).

        Args:
            mutation (str): Variant string in <WT><Position><Mutant> format (e.g., 'Val30Met').
            chain (str, optional): Target chain selection in PyMOL syntax. Defaults to "chain A".
            search_distance (float | str, optional): Neighbor cutoff radius in Angstroms (Å) 
                around sidechain atoms for identifying potential clashing partners. Defaults to 5.0.
            buffer (float | str, optional): Distance tolerance in Angstroms (Å) subtracted 
                from atomic overlap sum to account for backbone flexibility. Defaults to 0.4.
            include_hydrogen_atoms (bool | str, optional): If True, adds explicit 3D hydrogen 
                atoms via `cmd.h_add()` and includes hydrogen clashes in distance loops. 
                Defaults to False.
            use_standard_radii (bool | str, optional): If True, uses published Bondi (1964) 
                explicit Van der Waals radii dictionary (`VDW_RADII_OF_ATOMS`). If False, uses 
                PyMOL's dynamic united-atom radii (`atom.vdw`). Defaults to False.

        Returns:
            list[list]: Matrix of per-rotamer evaluation results where each row contains:
                [
                    rotamer_number (int),
                    statistical_frequency (str),
                    total_strain (float),
                    protein_strain (float),
                    nucleic_strain (float),
                    organic_strain (float),
                    inorganic_strain (float),
                    solvent_strain (float),
                    other_strain (float)
                ]

        Raises:
            ValueError: If `mutation` string format is invalid, amino acid codes are unrecognised,
                or target residue name does not match wild-type sequence at position.
            KeyError: If specified residue position or chain is missing from loaded structure.
        """

        search_distance = float(search_distance)
        buffer = float(buffer)
        include_hydrogen_atoms = self.bool_conversion(str(include_hydrogen_atoms))
        use_standard_radii = self.bool_conversion(str(use_standard_radii))

        start_time = time.perf_counter()

        self.reset(include_hydrogen_atoms)
        strain_value_data = []
        notes = []

        # --- Input Validation ---
        match = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})", mutation)
        if not match:
            raise ValueError(
                f"Invalid format for mutation '{mutation}'. "
                "Expected format: <WT><Position><Mutant> (e.g., Val30Met)."
            )
        
        position = match.group(2)
        wild_type_residue = match.group(1).upper()
        mutant_residue = match.group(3).upper()
        residue = f"{chain} and resi {position}"

        if wild_type_residue not in self.amino_acids or mutant_residue not in self.amino_acids:
            raise ValueError(
                f"Invalid amino acid code in '{mutation}'. "
                "Please use standard three-letter amino acid codes."
            )
        
        stored.residue_name = []
        cmd.iterate(f"{residue} and name CA", "stored.residue_name.append(resn)")
        residue_name = stored.residue_name[0] if stored.residue_name else None

        if len(stored.residue_name) > 1:
            raise RuntimeError(
                f"Ambiguous selection: detected {len(stored.residue_name)} C-alpha atoms "
                f"at position {position} in {chain}."
            )
        
        if not residue_name:
            raise KeyError(f"Residue position {position} not found in {chain}.")
        
        if residue_name != wild_type_residue:
            raise ValueError(
                f"Sequence mismatch at position {position} in {chain}: "
                f"expected {wild_type_residue}, but structure contains {residue_name}."
            )
        
        # --- Rotamer Evaluation ---
        cmd.wizard("mutagenesis")
        cmd.get_wizard().do_select(residue)
        cmd.get_wizard().set_mode(mutant_residue)
        num_rotamers = cmd.count_states("mutation")
        cmd.set_wizard()

        for rotamer_number in range(1, num_rotamers + 1):

            self.reset(include_hydrogen_atoms)
            cmd.wizard("mutagenesis")
            cmd.get_wizard().do_select(residue)
            cmd.get_wizard().set_mode(mutant_residue)
            cmd.frame(rotamer_number)
            raw_frequency = cmd.get_title("mutation", rotamer_number)
            if num_rotamers == 1:
                Statistical_frequency = "100%" # Default to 100% if only one rotamer is present
                notes.append(f"No rotamer library entries for {mutation}; single conformation defaulted to 100% frequency.")
            else:
                Statistical_frequency = raw_frequency.strip() if raw_frequency else "N/A"
            cmd.get_wizard().apply()
            cmd.set_wizard()

            Total_protein_strain = 0   # (Amino acids)
            Total_nucleic_strain = 0   # (DNA/RNA)
            Total_organic_strain = 0   # (Ligands/Cofactors)
            Total_inorganic_strain = 0 # (Ions/Metals)
            Total_solvent_strain = 0   # (Water)
            Total_other_strain = 0     # (Other compounds)

            # Exclude HA (PyMOL sidechain selection includes backbone H-alpha)
            model_resi = cmd.get_model(f"{residue} and sidechain and not name HA")

            for atom_resi in model_resi.atom:

                x_i, y_i, z_i = atom_resi.coord

                cur_atom = f"model {atom_resi.model} and index {atom_resi.index}"
                model_surr = cmd.get_model(
                    f"({cur_atom} around {search_distance}) "
                    f"and not (byres ({cur_atom}))"
                )
                for atom_sur in model_surr.atom:
                    x_j, y_j, z_j = atom_sur.coord

                    if use_standard_radii:
                        atom_resi_radius = self.VDW_RADII_OF_ATOMS.get(atom_resi.symbol)
                        atom_sur_radius = self.VDW_RADII_OF_ATOMS.get(atom_sur.symbol)
                    else:
                        atom_resi_radius = atom_resi.vdw
                        atom_sur_radius = atom_sur.vdw

                    Distance = math.sqrt((x_i - x_j) ** 2 + (y_i - y_j) ** 2 + (z_i - z_j) ** 2)
                    Overlap = max(0, atom_resi_radius + atom_sur_radius - Distance - buffer)
                    
                    # Quadratic strain model for potential repulsive energy estimation
                    Strain = Overlap ** 2
                    
                    target_atom = f"model {atom_sur.model} and index {atom_sur.index}"

                    if cmd.count_atoms(f"{target_atom} and polymer.protein"):
                        Total_protein_strain += Strain
                    elif cmd.count_atoms(f"{target_atom} and polymer.nucleic"):
                        Total_nucleic_strain += Strain
                    elif cmd.count_atoms(f"{target_atom} and organic"):
                        Total_organic_strain += Strain
                    elif cmd.count_atoms(f"{target_atom} and inorganic"):
                        Total_inorganic_strain += Strain
                    elif cmd.count_atoms(f"{target_atom} and solvent"):
                        Total_solvent_strain += Strain
                    else:
                        Total_other_strain += Strain

            Total_strain = (
                Total_protein_strain
                + Total_nucleic_strain
                + Total_organic_strain
                + Total_inorganic_strain
                + Total_solvent_strain
                + Total_other_strain
            )
            strain_value_data.append([
                rotamer_number,
                Statistical_frequency,
                Total_strain,
                Total_protein_strain, 
                Total_nucleic_strain, 
                Total_organic_strain, 
                Total_inorganic_strain, 
                Total_solvent_strain,
                Total_other_strain
            ])

        cmd.sync()
        cmd.refresh()
        end_time = time.perf_counter()

        print(f"\nStrain results for {mutation} on {chain} (run_time: {end_time - start_time:.2f}s, num_rotamers: {num_rotamers})")
        print("=" * 111)
        print(
            f"{'Rotamer':<8} | {'Frequency':<10} | {'Total':<10} | "
            f"{'Protein':<10} | {'Nucleic':<10} | {'Organic':<10} | "
            f"{'Inorganic':<10} | {'Solvent':<10} | {'Other':<10}"
        )
        print("-" * 111)
        for row in strain_value_data:
            print(
                f"{row[0]:<8} | {row[1]:<10} | {row[2]:<10.4f} | "
                f"{row[3]:<10.4f} | {row[4]:<10.4f} | {row[5]:<10.4f} | "
                f"{row[6]:<10.4f} | {row[7]:<10.4f} | {row[8]:<10.4f}"
            )
        print("=" * 111)

        if notes:
            for note in notes:
                print(f"[NOTE]: {note}")

        return strain_value_data

# --- Register commands in PyMOL ---
model = StrainCalculator()

cmd.extend("help", model.help)
cmd.extend("calculate_strain", model.calculate_strain_value)
cmd.extend("config", model.config)
