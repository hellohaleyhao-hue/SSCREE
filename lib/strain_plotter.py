# SSCREE Engine
# Copyright (c) 2026 Haley Hao. Licensed under the MIT License.

"""
Strain Plotter Module
---------------------

Automates batch steric strain calculations across protein variants using 
the SSCREE computational engine and renders comparative categorical 
beeswarm plots. Supports single/multi-chain inputs across PDB, MMCIF, 
and PyMOL session files.
"""

import os
import time
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D
import pandas as pd
import seaborn as sns
import lib.sscree_v1 as sc_v1
import lib.sscree_v2 as sc_v2

CATEGORY_MAP = {
    'total': (2, 'Total Strain', 'Total Steric Overlap Score'),
    'protein': (3, 'Protein Strain', 'Protein Steric Overlap Score'),
    'nucleic': (4, 'Nucleic Strain', 'Nucleic Steric Overlap Score'),
    'organic': (5, 'Organic Strain', 'Organic Steric Overlap Score'),
    'inorganic': (6, 'Inorganic Strain', 'Inorganic Steric Overlap Score'),
    'solvent': (7, 'Solvent Strain', 'Solvent Steric Overlap Score'),
    'other': (8, 'Other Strain', 'Other Steric Overlap Score'),
}


def parse_variant_line(line: str, default_chain: str = "chain A") -> tuple[str, str]:
    line = line.strip()
    if not line:
        return "", ""

    if "," in line:
        parts = [p.strip() for p in line.split(",", 1)]
        variant, raw_chain = parts[0], parts[1]
    else:
        parts = line.split()
        variant = parts[0]
        raw_chain = parts[1] if len(parts) > 1 else default_chain

    if not raw_chain.lower().startswith("chain"):
        chain = f"chain {raw_chain}"
    else:
        chain = raw_chain

    return variant, chain

def get_strain_data(
    variant_entries: list[str],
    col_idx: int,
    category_title: str,
    model,
    search_distance: float,
    buffer: float,
    include_hydrogen_atoms: bool,
    use_standard_radii: bool,
    max_sidechain_angle_change: float,
    bond_angle_increments: float,
    model_version: str = "v2",
    default_chain: str = "chain A"
) -> dict:
    strain_data = {}
    print()

    for entry in variant_entries:
        variant, chain = parse_variant_line(entry, default_chain=default_chain)
        if not variant:
            continue

        if model_version == "v1":

            results = model.calculate_strain_value(
                mutation=variant,
                chain=chain,
                search_distance=search_distance,
                buffer=buffer,
                include_hydrogen_atoms=include_hydrogen_atoms,
                use_standard_radii=use_standard_radii
            )

        elif model_version == "v2":

            results, weighted_strain = model.main(
                mutation=variant,
                chain=chain,
                max_sidechain_angle_change=max_sidechain_angle_change,
                bond_angle_increments=bond_angle_increments,
                search_distance=search_distance,
                buffer=buffer,
                include_hydrogen_atoms=include_hydrogen_atoms,
                use_standard_radii=use_standard_radii
            )
        strain_data[variant] = [[row[0], row[1], row[col_idx]] for row in results]

    print(f"\n{category_title} data for current variant chunk:")
    print("=" * 45)

    for variant, results in strain_data.items():
        print(f"\nVariant: {variant}")
        print(f"{'Rotamer':<8} | {'Frequency':<10} | {category_title:<15}")
        print("-" * 45)
        for row in results:
            print(f"{row[0]:<8} | {row[1]:<10} | {row[2]:<15.4f}")

    print("\n" + "=" * 45)
    print(f"{category_title} data collected successfully for this chunk.\n")

    return strain_data


def plot_strain_data(all_strain_data: list[dict], output_path: str, y_axis_label: str) -> dict:
    num_rows = len(all_strain_data)
    if num_rows == 0:
        return {}

    # Lock horizontal dimensions strictly to the number of variants
    max_chunk_vars = max(len(d) for d in all_strain_data)
    
    # Exactly 0.75 inches per variant + 2.5 inches for y-axis/legend margins
    fig_width = (max_chunk_vars * 0.75) + 2.5
    fig_height = max(4.0 * num_rows, 4.5)
    
    fig, axes = plt.subplots(num_rows, 1, figsize=(fig_width, fig_height), sharey=True)
    if num_rows == 1:
        axes = [axes]

    weighted_means = {}

    for row_idx, (strain_data, ax) in enumerate(zip(all_strain_data, axes)):
        show_legend = (row_idx == 0)
        rows = []

        for variant, rotamers in strain_data.items():
            for rotamer, frequency_str, strain_value in rotamers:
                rows.append([variant, rotamer, frequency_str, strain_value])

        if not rows:
            continue

        df = pd.DataFrame(rows, columns=["Variant", "Rotamer", "Frequency_Str", "Selected_Strain"])
        df["Is_NA"] = df["Frequency_Str"].astype(str).str.upper().str.contains("N/A")
        df["Frequency"] = pd.to_numeric(df["Frequency_Str"].str.rstrip("%"), errors="coerce").fillna(0.0) / 100

        ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda x, p: f'{x:g}'))
        ax.set_yscale("symlog", linthresh=0.001, linscale=0.3, subs=[2, 3, 4, 5, 6, 7, 8, 9])
        ax.set_yticks([0, 0.001, 0.01, 0.1, 1, 10, 100])
        ax.set_ylim(-0.0008, 150)

        sns.swarmplot(
            data=df, x="Variant", y="Selected_Strain", hue="Is_NA",
            palette={False: sns.color_palette()[0], True: sns.color_palette()[0]},
            size=6, edgecolor="black", linewidth=0.1, warn_thresh=0.01, ax=ax
        )

        if ax.get_legend() is not None:
            ax.get_legend().remove()

        min_size, max_size, na_fixed_size = 0, 500, 500
        df["MarkerSize"] = min_size + df["Frequency"] * (max_size - min_size)
        df.loc[df["Is_NA"], "MarkerSize"] = na_fixed_size

        variants = list(strain_data.keys())
        for collection, variant in zip(ax.collections, variants):
            variant_sizes = df.loc[df["Variant"] == variant, "MarkerSize"].to_numpy()
            collection.set_sizes(variant_sizes)

        fig.canvas.draw()
        curr_ylim = ax.get_ylim()
        ax.set_ylim(curr_ylim)
        
        # Force X-axis bounds to precisely match the max chunk size so scaling is identical
        ax.set_xlim(-0.5, max_chunk_vars - 0.5)
        ax.set_xticks(range(len(variants)))
        ax.set_xticklabels(variants, rotation=0, ha="center", fontsize=9)

        for idx, variant in enumerate(variants):
            sub_df = df[df["Variant"] == variant]
            weights = sub_df["Frequency"].where(~sub_df["Is_NA"], 1.0)
            total_weight = weights.sum()

            if total_weight > 0:
                weighted_mean = (sub_df["Selected_Strain"] * weights).sum() / total_weight
                weighted_means[variant] = weighted_mean

                ax.hlines(
                    y=weighted_mean, xmin=idx - 0.2, xmax=idx + 0.2,
                    colors="black", linewidth=1.5, alpha=1, zorder=5
                )

        ax.set_xlabel(None)
        ax.set_ylabel(f"{y_axis_label} ($\mathrm{{\AA}}^2$)")
        ax.grid(axis='y', linestyle='--', alpha=0.3, color='gray')
        ax.set_axisbelow(True)

        if show_legend:
            legend_frequencies = [0.05, 0.20, 0.40, 0.60]
            legend_handles = []

            for frequency in legend_frequencies:
                marker_size = min_size + frequency * (max_size - min_size)
                legend_handles.append(
                    Line2D(
                        [0], [0],
                        marker="o", linestyle="None",
                        markerfacecolor=sns.color_palette()[0],
                        markersize=marker_size ** 0.5,
                        label=f"{frequency:.0%}"
                    )
                )

            ax.legend(
                handles=legend_handles,
                title="Frequency",
                loc="upper right",
                borderaxespad=0.5,
                frameon=True,
                facecolor="white",
                framealpha=0.85
            )

    fig.subplots_adjust(left=0.08, right=0.88, top=0.93, bottom=0.08, hspace=0.13)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close(fig)

    return weighted_means


def run_pipeline(
    variant_file_path: str,
    structure_path: str,
    output_path: str,
    search_distance: float,
    buffer: float,
    include_hydrogen_atoms: bool,
    use_standard_radii: bool,
    max_sidechain_angle_change: float,
    bond_angle_increments: float,
    model_version: str = "v2",
    strain_category: str = "protein",
    default_chain: str = "chain A",
    max_variants_per_row: int = 15
) -> dict:

    if model_version == "v1":
        model = sc_v1.model
    elif model_version == "v2":
        model = sc_v2.model
    else:
        raise ValueError(f"Unsupported model version: {model_version}")

    model.config(structure_path)

    category_key = strain_category.lower()
    if category_key not in CATEGORY_MAP:
        raise ValueError(f"Invalid category '{strain_category}'. Options: {list(CATEGORY_MAP.keys())}")

    col_idx, category_title, y_axis_label = CATEGORY_MAP[category_key]

    start_time = time.perf_counter()

    with open(variant_file_path, "r") as file:
        variant_list = [line.strip() for line in file if line.strip()]

    all_strain_data = []
    
    for i in range(0, len(variant_list), max_variants_per_row):
        chunk = variant_list[i : i + max_variants_per_row]
        print(f"--- Processing Chunk {len(all_strain_data) + 1} ({len(chunk)} variants) ---")
        
        chunk_data = get_strain_data(
            variant_entries=chunk,
            col_idx=col_idx,
            category_title=category_title,
            default_chain=default_chain,
            search_distance=search_distance,
            buffer=buffer,
            include_hydrogen_atoms=include_hydrogen_atoms,
            use_standard_radii=use_standard_radii,
            model=model,
            model_version=model_version,
            max_sidechain_angle_change=max_sidechain_angle_change,
            bond_angle_increments=bond_angle_increments
        )
        all_strain_data.append(chunk_data)

    end_time = time.perf_counter()
    print("\n" + "=" * 40)
    print(f"Execution complete. Total time taken: {end_time - start_time:.2f} seconds\n")

    all_zero = all(
        row[2] == 0 for chunk_data in all_strain_data 
        for results in chunk_data.values() for row in results
    )

    if all_zero:
        print("=" * 80 + "\n")
        print(f"NOTICE: ALL CALCULATED {category_title.upper()} VALUES ARE ZERO ACROSS ALL VARIANTS AND ROTAMERS.")
        print("Skipping plot generation.\n" + "=" * 80 + "\n")
        return {}

    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
        
    weighted_means = plot_strain_data(all_strain_data, output_path, y_axis_label)
    return weighted_means
