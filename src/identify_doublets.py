# Imports
import scanpy as sc #type: ignore silences pylance warning
import pandas as pd
import argparse
from anndata import AnnData #type: ignore silences pylance warning
import gc
from pathlib import Path

# Run scrublet to identify doublets in the merged adata object
def identify_doublets(adata: AnnData) -> AnnData:
    """
    Run scrublet to identify doublets in the merged adata object.
    
    Args:
        adata: AnnData object to identify doublets in

    Returns:
        AnnData object with doublets identified
    """
    # Run scrublet
    scrubbed_adata = sc.pp.scrublet(adata)

    # Print the number of doublets identified
    num_doublets = len(scrubbed_adata.obs[scrubbed_adata.obs['predicted_doublet'].is_true()])

    print(f"Identified {num_doublets} doublets out of {adata.n_obs} cells ({100*num_doublets/adata.n_obs:.1f}%)")

    return scrubbed_adata

# Main function to run the script
def main(args: argparse.Namespace):
    
    # Extract arguments
    sample_adata_files = Path(args.sample_adata_files)
    sample_col = args.sample_col
    adata_file_col = args.adata_file_col

    # Disable parallel computing
    sc.settings.n_jobs = 1

    # Load the sample adata files
    sample_adata_files_df = pd.read_table(sample_adata_files, sep='\t')

    # Initialize a list to hold the scrubbed adata file paths
    scrubbed_adata_file_paths = []

    # Process each region
    for idx, row in sample_adata_files_df.iterrows():
        sample = row[sample_col]
        print(f"[{idx}/{len(sample_adata_files_df)}] Processing sample {sample}")
        sample_adata_fp = Path(row[adata_file_col]) #type: ignore silences pylance warning
        print(f"[{idx}/{len(sample_adata_files_df)}] Loading adata from file {sample_adata_fp}")
        adata = sc.read(sample_adata_fp)
        print(f"[{idx}/{len(sample_adata_files_df)}] Loaded {sample_adata_fp} with {adata.n_obs} cells and {adata.n_vars} genes")
        print(f"[{idx}/{len(sample_adata_files_df)}] Identifying doublets for sample {sample}")
        scrubbed_adata = identify_doublets(adata)
        scrubbed_adata_fp = f"{sample_adata_fp.parent}/{sample_adata_fp.stem}.scrubbed.h5ad"
        scrubbed_adata.write(scrubbed_adata_fp)

        # Append the scrubbed adata file path to the list
        scrubbed_adata_file_paths.append(scrubbed_adata_fp)

    # Add the scrubbed adata file paths to the dataframe
    sample_adata_files_df['scrubbed_adata_file'] = scrubbed_adata_file_paths

    # Save the updated dataframe to a new file
    sample_adata_files_df.to_csv(f"{sample_adata_files.parent}/{sample_adata_files.stem}.scrubbed_paths.tsv", sep='\t', index=False)


if __name__ == "__main__":
    # Argument parsing
    parser = argparse.ArgumentParser(description="Identify doublets in merged adata object using scrublet.")
    parser.add_argument(
        "--sample-adata-files",
        type=str,
        required=True,
        help="Path to the file listing sample adata files (tab-separated)."
    )
    parser.add_argument(
        "--sample-col",
        type=str,
        required=True,
        help="Column name in the sample adata files that contains the sample labels."
    )
    parser.add_argument(
        "--adata-file-col",
        type=str,
        required=True,
        help="Column name in the sample adata files that contains the file paths for the adata objects."
    )
    args = parser.parse_args()
    
    main(args)