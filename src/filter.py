# Imports
import scanpy as sc #type: ignore silences pylance warning
import pandas as pd
import numpy as np
import argparse
from anndata import AnnData #type: ignore silences pylance warning
import gc

# Filter the merged adata object based on QC metrics and doublet scores
def filter_adata(adata: AnnData, qc_metrics: list, qc_thresholds: list) -> AnnData:
    """
    Filter the merged adata object based on QC metrics
     - Uses backed mode to read the data in chunks and apply filters without loading the entire dataset into memory at once
     
    Args:
        adata: AnnData object to filter
        qc_metrics: List of QC metrics to filter on
        qc_thresholds: List of thresholds for each QC metric

    Returns:
        Filtered AnnData object

    """
    
    # Define filters based on QC metrics and doublet scores
    for i in range(len(qc_metrics)):
        metric = qc_metrics[i]
        threshold = qc_thresholds[i]

        # Ensure metric is comparable numerically
        metric_vals = pd.to_numeric(adata.obs[metric], errors="coerce")
        if metric_vals.isna().all():
            raise ValueError(f"Metric '{metric}' is non-numeric after coercion; cannot apply numeric threshold.")

        # Apply the filter based on the threshold
        if '-' in threshold:
            threshold = [float(x) for x in threshold.split('-')]
            print(f"Filter {i+1}: {threshold[0]} <= {metric} <= {threshold[1]}")
            keep_metric = (metric_vals >= threshold[0]) & (metric_vals <= threshold[1])
        else:
            threshold = float(threshold)
            print(f"Filter {i+1}: {metric} <= {threshold}")
            keep_metric = metric_vals <= threshold

        # Combine the current filter with the previous filters using logical AND
        if i == 0:
            keep_cells = keep_metric
        else:
            keep_cells &= keep_metric

    # Create a filtered slice of the input adata object using the boolean mask of cells to keep
    num_keep = keep_cells.sum()
    num_total = len(keep_cells)
    print(f"APPLY FILTER: Keeping {num_keep}/{num_total} cells ({100*num_keep/num_total:.1f}%)")
    keep_cells = np.asarray(keep_cells, dtype=bool)
    adata_filtered = adata[keep_cells].to_memory()
    print(f"Filtered adata has {adata_filtered.n_obs} cells and {adata_filtered.n_vars} genes")

    return adata_filtered

# Main function to handle argument parsing and processing
def main(args: argparse.Namespace):

    # Extract arguments
    regions = args.regions.split()
    adata_input_prefix = args.adata_input_prefix
    qc_metrics = args.metrics.split(", ")
    qc_thresholds = args.thresholds.split(", ")
    adata_output_prefix = args.adata_output_prefix

    # Disable parallel computing
    sc.settings.n_jobs = 1

    # 1. Filter data
    for region in regions:
        print(f"Filtering region: {region}")

        # Load data
        adata_fp = f"{adata_input_prefix}_{region}.h5ad"
        print(f"Loading adata for region {region} from file {adata_fp} in backed mode")
        adata = sc.read_h5ad(adata_fp, backed='r')
        print(f"Loaded {adata_fp} with {adata.n_obs} cells and {adata.n_vars} genes")

        # Filter adata
        adata_filtered = filter_adata(adata, qc_metrics, qc_thresholds)

        # Write the filtered adata to a new file in compressed format
        output_fp = f"{adata_output_prefix}_{region}.h5ad"
        print(f"Writing filtered adata to {output_fp}")
        adata_filtered.write_h5ad(output_fp)
        print(f"Wrote filtered adata to {output_fp}")

        # Step 4: Close the backed object to release file handles and free up memory
        del adata
        del adata_filtered
        gc.collect()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Filter")
    parser.add_argument(
        "--regions",
        type=str,
        required=True,
        help="Space-separated list of regions to process"
    )
    parser.add_argument(
        "--adata-input-prefix",
        type=str,
        required=True,
        help="Input file prefix to read AnnData object from",
    )
    parser.add_argument(
        "--metrics",
        type=str,
        required=True,
        help="Comma-separated list of QC metrics to compute, e.g., n_genes_by_counts, total_counts, pct_counts_mito, doublet_score"
    )
    parser.add_argument(
        "--thresholds",
        type=str,
        required=True,
        help="Comma-separated list of thresholds for each QC metric, e.g., 10, 0.2, [100, 100000], [100, 10000]"
    )
    parser.add_argument(
        "--adata-output-prefix",
        type=str,
        required=True,
        help="Output file prefix to save AnnData object to",
    )

    args = parser.parse_args()
    main(args)
