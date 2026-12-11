# Imports
import scanpy as sc #type: ignore silences pylance warning
import argparse
from anndata import AnnData #type: ignore silences pylance warning
import gc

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
    regions = args.regions.split()
    adata_input_prefix = args.adata_input_prefix
    adata_output_prefix = args.adata_output_prefix

    # Disable parallel computing
    sc.settings.n_jobs = 1

    # Process each region
    for region in regions:
        print(f"Processing region: {region}")
        fp = f"{adata_input_prefix}_{region}.h5ad"
        print(f"Loading adata for region {region} from file {fp}")
        adata = sc.read(fp)
        print(f"Loaded {fp} with {adata.n_obs} cells and {adata.n_vars} genes")
        print(f"Identifying doublets for region {region}")
        scrubbed_adata = identify_doublets(adata)
        scrubbed_adata.write(f"{adata_output_prefix}_{region}.h5ad")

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
    parser.add_argument(
        "--adata-output-prefix",
        type=str,
        default="merged_adata_chunk",
        help="Prefix for output merged AnnData files. The dataset name will be appended."
    )
    args = parser.parse_args()
    
    main(args)