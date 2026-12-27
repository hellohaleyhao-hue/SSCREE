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

  2. calculate_strain <mutation>, [chain], [max_sidechain_angle_change], [bond_angle_increments], [search_distance], [buffer], [include_hydrogen_atoms], [use_standard_radii]
     Calculates steric overlap and repulsive strain for every rotamer of the specified mutation.
     
     Parameters:
       - mutation          : Standard 3-letter variant string <WT><Pos><MUT> (e.g., Val30Met).
       - chain             : Target chain selection (default: chain A).
       - max_sidechain_angle_change : Maximum torsional deviation in degrees (default: 15.0).
       - bond_angle_increments      : Angular search increment in degrees (default: 2.0).
       - search_distance   : Neighbor cutoff radius in Å (default: 5.0).
       - buffer            : Distance tolerance subtracted from overlap in Å (default: 0.4).
       - include_hydrogen_atoms : Regenerates explicit 3D hydrogens via cmd.h_add() (default: False).
       - use_standard_radii : Uses published Bondi (1964) radii dictionary (default: False).
     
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

    def accommodate_rotamer(
        self,
        residue,
        max_sidechain_angle_change=15.0,
        bond_angle_increments=2.0,
        search_distance=5.0,
        buffer=0.4,
        use_standard_radii=False
    ):
        """
        Independently optimizes each rotatable sidechain bond to minimize
        steric strain while maintaining the original torsional angles of
        all other bonds during each search.

        After all searches are completed, the optimal torsional angles
        are collectively applied to the residue in PyMOL.

        Args:
            residue (str):
                Target residue selection in PyMOL syntax.

            max_sidechain_angle_change (float):
                Maximum permitted torsional deviation from the original
                rotamer, in degrees.

            bond_angle_increments (float):
                Angular increment between candidate conformations,
                in degrees.

            search_distance (float):
                Neighbor search radius in angstroms.

            buffer (float):
                Distance tolerance subtracted from atomic overlap.

            use_standard_radii (bool):
                Whether to use predefined Bondi van der Waals radii.

        Returns:
            dict:
                Optimal torsional angle for each rotatable bond.
        """

        # --- Define Sidechain Torsional Paths ---

        torsional_paths = {
            "ALA": [],
            "ARG": ["N", "CA", "CB", "CG", "CD", "NE", "CZ"],
            "ASN": ["N", "CA", "CB", "CG", "OD1"],
            "ASP": ["N", "CA", "CB", "CG", "OD1"],
            "CYS": ["N", "CA", "CB", "SG"],
            "GLN": ["N", "CA", "CB", "CG", "CD", "OE1"],
            "GLU": ["N", "CA", "CB", "CG", "CD", "OE1"],
            "GLY": [],
            "HIS": ["N", "CA", "CB", "CG", "ND1"],
            "ILE": ["N", "CA", "CB", "CG1", "CD1"],
            "LEU": ["N", "CA", "CB", "CG", "CD1"],
            "LYS": ["N", "CA", "CB", "CG", "CD", "CE", "NZ"],
            "MET": ["N", "CA", "CB", "CG", "SD", "CE"],
            "PHE": ["N", "CA", "CB", "CG", "CD1"],
            "PRO": [],
            "SER": ["N", "CA", "CB", "OG"],
            "THR": ["N", "CA", "CB", "OG1"],
            "TRP": ["N", "CA", "CB", "CG", "CD1"],
            "TYR": ["N", "CA", "CB", "CG", "CD1"],
            "VAL": ["N", "CA", "CB", "CG1"]
        }

        # --- Identify Residue and Rotatable Bonds ---

        residue_name = cmd.get_model(
            f"({residue}) and name CA"
        ).atom[0].resn

        path = torsional_paths[residue_name]

        bonds = []

        for i in range(len(path) - 3):
            bond = tuple(
                f"({residue}) and name {atom}"
                for atom in path[i:i + 4]
            )
            bonds.append(bond)

        if not bonds:
            return {}

        # Skip residues covalently linked through their sidechains
        if cmd.count_atoms(
            f"(neighbor (({residue}) and sidechain)) and not ({residue})"
        ):
            print("[NOTE] Crosslinked residue accommodation skipped.")
            return {}

        # --- Record Original Torsional Angles ---

        initial_angles = {
            bond: cmd.get_dihedral(*bond, state=1)
            for bond in bonds
        }

        optimal_angles = initial_angles.copy()

        # --- Generate Permitted Angular Deviations ---

        limit = float(max_sidechain_angle_change)
        increment = float(bond_angle_increments)

        if limit < 0 or increment <= 0:
            raise ValueError("Invalid angular search parameters.")

        deviations = [0.0, -limit, limit]

        for i in range(1, int(limit / increment) + 1):
            deviations.extend([-i * increment, i * increment])

        deviations = sorted(set(deviations))

        # --- Initial Steric Strain ---

        initial_strain = self.calculate_strain_value(
            residue, search_distance, buffer, use_standard_radii
        )[0]

        # --- Independent Torsional Optimization ---

        for bond in bonds:

            best_strain = initial_strain
            optimal_angle = initial_angles[bond]

            for deviation in deviations:

                trial_angle = initial_angles[bond] + deviation
                trial_angle = (trial_angle + 180) % 360 - 180

                cmd.set_dihedral(*bond, trial_angle, state=1)

                steric_strain = self.calculate_strain_value(
                    residue, search_distance, buffer, use_standard_radii
                )[0]

                if steric_strain < best_strain:
                    best_strain = steric_strain
                    optimal_angle = trial_angle

                # Restore original torsional angle after each trial
                cmd.set_dihedral(*bond, initial_angles[bond], state=1)

            optimal_angles[bond] = optimal_angle

        # --- Apply All Optimal Torsional Angles ---

        for bond in bonds:
            cmd.set_dihedral(*bond, optimal_angles[bond], state=1)

        return optimal_angles
    
    def calculate_strain_value(
        self,
        residue,
        search_distance,
        buffer,
        use_standard_radii=False
    ):
        """
        Calculates steric overlap and quadratic repulsive strain for the currently loaded residue
        conformation in PyMOL.

        Evaluates interactions between sidechain atoms and surrounding atoms without modifying
        atomic coordinates.

        Args:
            residue (str):
                Target residue selection in PyMOL syntax (e.g., 'chain A and resi 30').

            search_distance (float):
                Neighbor search radius in angstroms.

            buffer (float):
                Distance tolerance subtracted from atomic overlap, in angstroms.

            use_standard_radii (bool):
                If True, uses predefined Bondi van der Waals radii. Otherwise, uses PyMOL's assigned
                atomic radii. Defaults to False.

        Returns:
            list[float]:
                Steric strain values in the following order:
                [
                    Total_strain,
                    Total_protein_strain,
                    Total_nucleic_strain,
                    Total_organic_strain,
                    Total_inorganic_strain,
                    Total_solvent_strain,
                    Total_other_strain
                ]
        """

        search_distance = float(search_distance)
        buffer = float(buffer)
        use_standard_radii = self.bool_conversion(str(use_standard_radii))

        Total_protein_strain = 0
        Total_nucleic_strain = 0
        Total_organic_strain = 0
        Total_inorganic_strain = 0
        Total_solvent_strain = 0
        Total_other_strain = 0

        # Select sidechain atoms, excluding backbone H-alpha
        model_resi = cmd.get_model(
            f"({residue}) and sidechain and not name HA"
        )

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

        return [
            Total_strain,
            Total_protein_strain,
            Total_nucleic_strain,
            Total_organic_strain,
            Total_inorganic_strain,
            Total_solvent_strain,
            Total_other_strain
        ]
    
    def main(
        self,
        mutation,
        chain="chain A",
        max_sidechain_angle_change=15.0,
        bond_angle_increments=2.0,
        search_distance=5.0,
        buffer=0.4,
        include_hydrogen_atoms=False,
        use_standard_radii=False
    ):
        """
        Manages the complete SSCREE steric strain evaluation process.

        Validates the specified mutation, generates its sidechain rotamers using PyMOL's mutagenesis
        wizard, evaluates each conformation, and displays the resulting steric strain table.

        Args:
            mutation (str):
                Variant in <WT><Position><Mutant> format (e.g., 'Val30Met').

            chain (str):
                Target chain selection in PyMOL syntax. Defaults to "chain A".

            max_sidechain_angle_change (float):
                Maximum torsional deviation from the original rotamer, in degrees. Defaults to 15.0.

            bond_angle_increments (float):
                Angular search increment in degrees. Defaults to 2.0.

            search_distance (float):
                Neighbor search radius in angstroms. Defaults to 5.0.

            buffer (float):
                Distance tolerance subtracted from atomic overlap. Defaults to 0.4 angstroms.

            include_hydrogen_atoms (bool):
                Whether to generate and include explicit hydrogen atoms. Defaults to False.

            use_standard_radii (bool):
                Whether to use predefined Bondi van der Waals radii instead of PyMOL's assigned
                atomic radii. Defaults to False.

        Returns:
            list[list]:
                Per-rotamer evaluation results, where each row contains:
                [
                    rotamer_number,
                    statistical_frequency,
                    total_strain,
                    protein_strain,
                    nucleic_strain,
                    organic_strain,
                    inorganic_strain,
                    solvent_strain,
                    other_strain
                ]

        Raises:
            ValueError:
                If the mutation format, amino acid identity, or wild-type residue is invalid.

            KeyError:
                If the specified residue cannot be found.

            RuntimeError:
                If the residue selection is ambiguous.
        """

        start_time = time.perf_counter()

        search_distance = float(search_distance)
        buffer = float(buffer)
        include_hydrogen_atoms = self.bool_conversion(str(include_hydrogen_atoms))
        use_standard_radii = self.bool_conversion(str(use_standard_radii))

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
        if (
            wild_type_residue not in self.amino_acids
            or mutant_residue not in self.amino_acids
        ):
            raise ValueError(
                f"Invalid amino acid code in '{mutation}'. "
                "Please use standard three-letter amino acid codes."
            )

        self.reset(include_hydrogen_atoms)

        stored.residue_name = []
        cmd.iterate(
            f"{residue} and name CA",
            "stored.residue_name.append(resn)"
        )

        residue_name = stored.residue_name[0] if stored.residue_name else None

        if len(stored.residue_name) > 1:
            raise RuntimeError(
                f"Ambiguous selection: multiple C-alpha atoms "
                f"detected at position {position} in {chain}."
            )
        if not residue_name:
            raise KeyError(
                f"Residue position {position} not found in {chain}."
            )
        if residue_name != wild_type_residue:
            raise ValueError(
                f"Sequence mismatch at position {position} in {chain}: "
                f"expected {wild_type_residue}, "
                f"but structure contains {residue_name}."
            )

        # --- Count Rotamers ---

        cmd.wizard("mutagenesis")
        cmd.get_wizard().do_select(residue)
        cmd.get_wizard().set_mode(mutant_residue)
        num_rotamers = cmd.count_states("mutation")
        cmd.set_wizard()

        # --- Rotamer Evaluation ---

        for rotamer_number in range(1, num_rotamers + 1):
            self.reset(include_hydrogen_atoms)

            cmd.wizard("mutagenesis")
            cmd.get_wizard().do_select(residue)
            cmd.get_wizard().set_mode(mutant_residue)
            cmd.frame(rotamer_number)

            raw_frequency = cmd.get_title("mutation", rotamer_number)

            if num_rotamers == 1:
                Statistical_frequency = "100%"
                notes.append(f"Single conformation for {mutation} frequency defaulted to 100%.")
            else:
                Statistical_frequency = (raw_frequency.strip() if raw_frequency else "N/A")

            cmd.get_wizard().apply()
            cmd.set_wizard()

            # --- Rotamer Accommodation ---

            self.accommodate_rotamer(
                residue,
                max_sidechain_angle_change=max_sidechain_angle_change,
                bond_angle_increments=bond_angle_increments,
                search_distance=search_distance,
                buffer=buffer,
                use_standard_radii=use_standard_radii
            )

            # --- Steric Strain Calculation ---

            strain_values = self.calculate_strain_value(
                residue,
                search_distance=search_distance,
                buffer=buffer,
                use_standard_radii=use_standard_radii
            )

            strain_value_data.append([
                rotamer_number,
                Statistical_frequency,
                *strain_values
            ])

        weights = [
            1.0 if row[1] == "N/A" else float(row[1].rstrip("%")) / 100
            for row in strain_value_data
        ]

        total_weight = sum(weights)

        weighted_strain = [
            sum(row[i] * w for row, w in zip(strain_value_data, weights))
            / total_weight
            for i in range(2, 9)
        ] if total_weight > 0 else [float("nan")] * 7

        # --- Results Output ---

        cmd.sync()
        cmd.refresh()
        end_time = time.perf_counter()

        print(
            f"\nStrain results for {mutation} on {chain} "
            f"(run_time: {end_time - start_time:.2f}s, num_rotamers: {num_rotamers})"
        )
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
        print(
            f"{'Weighted':<8} | {'-':<10} | "
            + " | ".join(f"{v:<10.4f}" for v in weighted_strain)
        )
        print("=" * 111)

        if notes:
            for note in notes:
                print(f"[NOTE]: {note}")

        return strain_value_data, weighted_strain

# --- Register commands in PyMOL ---
model = StrainCalculator()

cmd.extend("calculate_strain", model.main)
cmd.extend("help", model.help)
cmd.extend("config", model.config)
