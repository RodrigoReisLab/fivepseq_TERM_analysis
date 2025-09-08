import pandas as pd
import glob
import os
import re
from itertools import combinations

# --- Plotting Imports ---
# These are optional and only required for generating the plots.
try:
    import matplotlib.pyplot as plt
    import seaborn as sns
    from scipy.stats import f_oneway, ttest_ind
    PLOTTING_LIBRARIES_AVAILABLE = True
except ImportError:
    PLOTTING_LIBRARIES_AVAILABLE = False
# ------------------------


# --- Configuration ---
# This is the search pattern to find the target files.
# The `**` will search through directories recursively.
# This pattern looks for any top-level directory, then any replicate folder,
# then ANY subfolder, and finally the specific meta_counts_TERM.txt file.
search_pattern = '*/fivepseq_out/fivepseq_counts/*_rep*.markdup.sorted/*/meta_counts_TERM.txt'
output_filename = 'combined_meta_counts_TERM.tsv'
mean_output_filename = 'combined_meta_counts_TERM_mean100.tsv'
tsi_output_filename = 'combined_TerminationalStallingIndex.tsv'
tsi_per_sample_output_filename = 'combined_TerminationalStallingIndex_perSample.tsv'
# -------------------

def get_pairwise_stats(df, column_order):
    """Helper function to calculate all pairwise t-tests."""
    stats = []
    for col1, col2 in combinations(column_order, 2):
        data1 = df[col1].dropna()
        data2 = df[col2].dropna()
        if not data1.empty and not data2.empty:
            t_val, p_val = ttest_ind(data1, data2, equal_var=False)
            stats.append((col1, col2, p_val))
    return stats

def add_pairwise_annotations(ax, df, column_order, pairwise_stats):
    """Helper function to add pairwise t-test annotations to a plot."""
    column_indices = {col: i for i, col in enumerate(column_order)}
    
    all_pairs_with_indices = []
    for col1, col2, p_val in pairwise_stats:
        p_text = f'p = {p_val:.2g}'
        all_pairs_with_indices.append((column_indices[col1], column_indices[col2], p_text))

    if all_pairs_with_indices:
        all_pairs_with_indices.sort(key=lambda x: abs(x[0] - x[1]))
        y_max = df.stack().max()
        y_range = ax.get_ylim()[1] - ax.get_ylim()[0]
        level_heights = [y_max] * len(column_order)
        bar_spacing = y_range * 0.08
        text_offset = y_range * 0.01
        bar_thickness = y_range * 0.01

        for x1, x2, p_text in all_pairs_with_indices:
            if x1 > x2: x1, x2 = x2, x1
            level = max(level_heights[x1:x2+1]) + bar_spacing
            bar_height = level
            text_height = bar_height + text_offset
            ax.plot([x1, x1, x2, x2], [bar_height - bar_thickness, bar_height, bar_height, bar_height - bar_thickness], lw=1.2, c='k')
            ax.text((x1 + x2) * 0.5, text_height, p_text, ha='center', va='bottom', color='k', fontsize=9)
            for i in range(x1, x2 + 1):
                level_heights[i] = text_height
        ax.set_ylim(top=max(level_heights) + y_range * 0.05)


def generate_box_plots(per_sample_df):
    """
    Generates box plots for each column cluster, including one-way ANOVA statistics
    and all pairwise comparisons. Also generates plots and stats comparing each
    cluster to the 'coding' cluster.

    Args:
        per_sample_df (pd.DataFrame): The DataFrame containing per-sample TSI values.
    """
    if not PLOTTING_LIBRARIES_AVAILABLE:
        print("\nPlotting libraries (matplotlib, seaborn, scipy) not found.")
        print("Skipping plot generation. To enable plots, run: pip install matplotlib seaborn scipy")
        return

    print("\nGenerating box plots and statistics files for each sample cluster...")

    # Group columns by the cluster name (e.g., 'conservedStructure')
    plot_groups = {}
    for col in per_sample_df.columns:
        parts = col.rsplit('_', 1)
        if len(parts) == 2:
            cluster_name = parts[1]
            if cluster_name not in plot_groups:
                plot_groups[cluster_name] = []
            plot_groups[cluster_name].append(col)

    # Generate plots for each group
    for cluster_name, columns_in_group in plot_groups.items():
        if len(columns_in_group) < 2:
            print(f" - Skipping plot for '{cluster_name}': needs at least two samples for statistics.")
            continue

        group_df = per_sample_df[columns_in_group]
        stats_lines = []

        # --- Plot 1: One-way ANOVA with all pairwise comparisons ---
        plt.figure(figsize=(10, 7))
        ax = sns.boxplot(data=group_df)
        sns.stripplot(data=group_df, color=".25", size=3)
        
        # Calculate pairwise stats
        pairwise_stats = get_pairwise_stats(group_df, columns_in_group)
        for col1, col2, p_val in pairwise_stats:
            stats_lines.append(f"t-test\t{col1}\tvs\t{col2}\t{p_val:.4g}")
        
        # Add pairwise annotations to the plot
        add_pairwise_annotations(ax, group_df, columns_in_group, pairwise_stats)

        # Calculate, display, and store the overall ANOVA
        data_for_anova = [group_df[col].dropna() for col in columns_in_group]
        if len(data_for_anova) >= 2:
            f_val, p_val_anova = f_oneway(*data_for_anova)
            title_text = f'Pairwise Comparisons for "{cluster_name}"\nOverall ANOVA p = {p_val_anova:.2g}'
            stats_lines.insert(0, f"Overall ANOVA\t{cluster_name}\t-\t{p_val_anova:.4g}")
        else:
            title_text = f'Pairwise Comparisons for "{cluster_name}"'
        
        ax.set_title(title_text, fontsize=16)
        ax.set_ylabel("TSI (Fold Change over Mean)")
        ax.set_xlabel("Sample")
        plt.xticks(rotation=45, ha='right')

        # Save the plot
        plot_filename_anova = f'combined_meta_counts_TERM_{cluster_name}_OneWayANOVA.png'
        plt.tight_layout()
        plt.savefig(plot_filename_anova, dpi=300)
        plt.close()
        print(f" - Saved ANOVA plot to '{plot_filename_anova}'")

        # Save the statistics file
        stats_filename = f'combined_meta_counts_TERM_{cluster_name}_statistics.tsv'
        with open(stats_filename, 'w') as f:
            f.write("Test\tGroup1\tvs\tGroup2\tp-value\n")
            f.write('\n'.join(stats_lines))
        print(f" - Saved statistics to '{stats_filename}'")


    # --- Generate Plots Comparing Each Cluster to 'coding' ---
    if 'coding' in plot_groups:
        print("\nGenerating plots and statistics comparing each cluster to 'coding'...")
        coding_cols = plot_groups['coding']
        coding_data = per_sample_df[coding_cols]

        for cluster_name, columns_in_group in plot_groups.items():
            if cluster_name == 'coding':
                continue

            print(f" - Comparing '{cluster_name}' vs 'coding'...")
            cluster_df = per_sample_df[columns_in_group]
            comparison_df = pd.concat([cluster_df, coding_data], axis=1)
            stats_lines_vc = []

            # --- Plot vs coding: ANOVA with all pairwise comparisons ---
            plt.figure(figsize=(10, 7))
            ax = sns.boxplot(data=comparison_df)
            sns.stripplot(data=comparison_df, color=".25", size=3)
            
            pairwise_stats_vc = get_pairwise_stats(comparison_df, comparison_df.columns)
            for col1, col2, p_val in pairwise_stats_vc:
                stats_lines_vc.append(f"t-test\t{col1}\tvs\t{col2}\t{p_val:.4g}")
            
            add_pairwise_annotations(ax, comparison_df, comparison_df.columns, pairwise_stats_vc)
            
            data_for_anova_vc = [comparison_df[col].dropna() for col in comparison_df.columns]
            if len(data_for_anova_vc) >= 2:
                f_val_vc, p_val_anova_vc = f_oneway(*data_for_anova_vc)
                title_text_vc = f'Pairwise Comparisons for "{cluster_name}" vs "coding"\nOverall ANOVA p = {p_val_anova_vc:.2g}'
                stats_lines_vc.insert(0, f"Overall ANOVA\t{cluster_name}_vs_coding\t-\t{p_val_anova_vc:.4g}")
            else:
                title_text_vc = f'Pairwise Comparisons for "{cluster_name}" vs "coding"'
            
            ax.set_title(title_text_vc, fontsize=16)
            ax.set_ylabel("TSI (Fold Change over Mean)")
            ax.set_xlabel("Sample")
            plt.xticks(rotation=45, ha='right')

            plot_filename_anova_vc = f'combined_meta_counts_TERM_{cluster_name}_vs_coding_OneWayANOVA.png'
            plt.tight_layout()
            plt.savefig(plot_filename_anova_vc, dpi=300)
            plt.close()
            print(f"   - Saved plot to '{plot_filename_anova_vc}'")
            
            # Save the statistics file
            stats_filename_vc = f'combined_meta_counts_TERM_{cluster_name}_vs_coding_statistics.tsv'
            with open(stats_filename_vc, 'w') as f:
                f.write("Test\tGroup1\tvs\tGroup2\tp-value\n")
                f.write('\n'.join(stats_lines_vc))
            print(f"   - Saved statistics to '{stats_filename_vc}'")

    else:
        print("\n'coding' data not found, skipping comparison plots.")


def combine_second_columns(pattern, output_file, mean_output_file, tsi_output_file, tsi_per_sample_file):
    """
    Finds files matching a pattern, extracts the second column from each,
    prepends the first column from the first file found, and combines
    them into a single TSV file. Also calculates the mean of the first 100
    values, a terminational stalling index, and a per-sample stalling index.

    Args:
        pattern (str): A glob pattern to find the input text files.
        output_file (str): The name of the file to save the combined data to.
        mean_output_file (str): The name of the file to save the mean data to.
        tsi_output_file (str): The name of the file for the stalling index.
        tsi_per_sample_file (str): The name for the per-sample stalling index file.
    """
    # Find all file paths that match the specified pattern
    file_paths = glob.glob(pattern)

    if not file_paths:
        print(f"No files found matching the pattern: '{pattern}'")
        print("Please check if the script is in the correct parent directory.")
        return

    # Sort the file paths to ensure a consistent column order in the output.
    # Primary sort: subfolder name (e.g., "conservedStructure").
    # Secondary sort: replicate folder name (e.g., "wt_21_rep1...").
    file_paths.sort(key=lambda p: (os.path.normpath(p).split(os.sep)[-2], os.path.normpath(p).split(os.sep)[-3]))

    print(f"Found {len(file_paths)} files to process (sorted by subfolder, then replicate):")
    for path in file_paths:
        print(f" - {path}")

    # Extract the first column from the very first file to be used as the lead column.
    try:
        df_first = pd.read_csv(file_paths[0], sep='\t', header=None)
        if df_first.shape[1] < 1:
             print(f"Error: The first file '{file_paths[0]}' has no columns. Cannot proceed.")
             return
        position_column = df_first.iloc[:, 0]
        position_column.name = "Distance from first base of STOP codon (nt)"
    except Exception as e:
        print(f"Error reading the first file '{file_paths[0]}' to get the position column: {e}")
        return

    # A list to hold each data column (as a pandas Series)
    all_columns = []

    for file_path in file_paths:
        try:
            # Extract a meaningful name for the column header from the file path.
            path_parts = os.path.normpath(file_path).split(os.sep)
            replicate_part = path_parts[-3].replace('.markdup.sorted', '')
            structure_part = path_parts[-2]
            column_header = f"{replicate_part}_{structure_part}"

            # Read the text file using pandas.
            df = pd.read_csv(file_path, sep='\t', header=None)

            if df.shape[1] < 2:
                print(f"Warning: File '{file_path}' has fewer than two columns. Skipping.")
                continue

            second_column = df.iloc[:, 1]
            second_column.name = column_header
            all_columns.append(second_column)

        except Exception as e:
            print(f"Error processing file '{file_path}': {e}")
            continue

    if not all_columns:
        print("No data was processed. The output file will not be created.")
        return

    combined_data_df = pd.concat(all_columns, axis=1)
    final_df = pd.concat([position_column, combined_data_df], axis=1)

    final_df.to_csv(output_file, sep='\t', index=False)
    print(f"\nSuccessfully combined data into '{output_file}'")

    # --- Calculate and save the mean of the first 100 values ---
    mean_df = None
    numerical_df = final_df.drop(columns=[final_df.columns[0]])
    if len(numerical_df) >= 100:
        first_100_rows = numerical_df.head(100)
        mean_values = first_100_rows.mean()
        mean_df = mean_values.to_frame().T
        mean_df.to_csv(mean_output_file, sep='\t', index=False)
        print(f"Successfully saved mean values to '{mean_output_file}'")
    else:
        print(f"Warning: The file has fewer than 100 rows ({len(numerical_df)}). Cannot calculate the mean of the first 100 values.")

    # --- Calculate and save the Terminational Stalling Index ---
    tsi_df = None
    if mean_df is not None:
        print(f"\nCalculating Terminational Stalling Index...")
        # Find the rows where the position is -17 or -16
        stalling_rows = final_df[final_df.iloc[:, 0].isin([-17, -16])].copy()

        if not stalling_rows.empty:
            # Separate the position column from the numerical data
            pos_col_tsi = stalling_rows.iloc[:, 0]
            numerical_data_tsi = stalling_rows.iloc[:, 1:]

            # Divide the values at positions -17 and -16 by the corresponding mean values
            # .iloc[0] gets the single row of means as a Series
            tsi_values = numerical_data_tsi.div(mean_df.iloc[0])

            # Combine the position column back with the calculated index values
            tsi_df = pd.concat([pos_col_tsi.reset_index(drop=True), tsi_values.reset_index(drop=True)], axis=1)

            # Save the result to the new TSV file
            tsi_df.to_csv(tsi_output_file, sep='\t', index=False)
            print(f"Successfully saved Terminational Stalling Index to '{tsi_output_file}'")
        else:
            print("Warning: Could not find rows for positions -17 or -16. Stalling index file not created.")

    # --- Calculate and save the per-sample Terminational Stalling Index ---
    if tsi_df is not None:
        print(f"\nCalculating per-sample Terminational Stalling Index...")
        groups = {}
        # Group column headers by removing the replicate number
        for col in tsi_df.columns[1:]: # Skip the first column
            match = re.match(r'(.*)_rep\d+_(.*)', col)
            if match:
                group_name = f"{match.group(1)}_{match.group(2)}"
                if group_name not in groups:
                    groups[group_name] = []
                groups[group_name].append(col)

        all_new_cols = []
        for group_name, old_cols in groups.items():
            # For each group, concatenate the values from all replicate columns vertically
            combined_series = pd.concat([tsi_df[col] for col in old_cols], ignore_index=True)
            combined_series.name = group_name
            all_new_cols.append(combined_series)

        if all_new_cols:
            # Combine the new series into a single DataFrame
            # This handles cases where different samples have different numbers of replicates
            per_sample_df = pd.concat(all_new_cols, axis=1)
            per_sample_df.to_csv(tsi_per_sample_file, sep='\t', index=False)
            print(f"Successfully saved per-sample stalling index to '{tsi_per_sample_file}'")

            # --- Generate Box Plots ---
            generate_box_plots(per_sample_df)
        else:
            print("No replicate groups found. Per-sample stalling index file not created.")


if __name__ == "__main__":
    # Run the main function with the configured patterns and output files
    combine_second_columns(search_pattern,
                           output_filename,
                           mean_output_filename,
                           tsi_output_filename,
                           tsi_per_sample_output_filename)

