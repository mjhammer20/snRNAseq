# Imports
import os
import math
import sys
from pathlib import Path

# Get absolute path to workflows directory in order to import helper functions
SNAKEFILE_PATH = Path(workflow.snakefile).resolve()
WORKFLOW_ROOT = str(SNAKEFILE_PATH.parent.parent) if SNAKEFILE_PATH.parent.name == "modules" else str(SNAKEFILE_PATH.parent)

sys.path.insert(0, str(WORKFLOW_ROOT))
from src.helpers import parse_regions_file, total_bytes

# Configuration 
CONTAINER = config["container"]
STANDALONE = config["standalone"]
OUTPUT_DIR = config["output_dir"]
SAMPLE_ADATA_FILES = config["sample_adata_files"]
MERGED_ADATA_PREFIX = config["merged_adata_prefix"]
QC_PLOTS_DIR = config["qc_plots_dir"]
REGIONS_FILE = config["regions_file"]
QC_METRICS = config["qc_metrics"]
QC_THRESHOLDS = config["thresholds"]
FILTERED_ADATA_PREFIX = config["filtered_adata_prefix"]

# Rules
if STANDALONE:
    rule all:
        input:
            expand(f"{OUTPUT_DIR}/{QC_PLOTS_DIR}/violin_{{metric}}_{{region}}.png", metric=QC_METRICS.split(", "), region=parse_regions_file(f"{OUTPUT_DIR}/{REGIONS_FILE}")),
            expand(f"{OUTPUT_DIR}/{FILTERED_ADATA_PREFIX}_{{region}}.h5ad", region=parse_regions_file(f"{OUTPUT_DIR}/{REGIONS_FILE}"))

rule plot_qc_metrics:
    '''Merge preprocessed samples and generate QC plots'''
    input:
        f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_{{region}}.h5ad"

    output:
        expand(f"{OUTPUT_DIR}/{QC_PLOTS_DIR}/violin_{{metric}}_{{region}}.png", metric=QC_METRICS.split(", "), region=["{region}"]),

    params:
        workflow_root=WORKFLOW_ROOT,
        adata_input_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}",
        qc_metrics=QC_METRICS,
        qc_plots_dir=f"{OUTPUT_DIR}/{QC_PLOTS_DIR}"

    threads: 
        2

    resources:
        mem_mb = lambda wildcards, input: max(int((total_bytes(adata_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_", suffix=[wildcards.region]) / (1024 ** 3) * 18 + 20) * 1024), 131072),
        disk_mb = lambda wildcards, input: max(int((total_bytes(adata_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_", suffix=[wildcards.region]) / (1024 ** 3) * 2 + 5) * 1024), 10240),
        runtime=10800

    log:
        f"{OUTPUT_DIR}/logs/plot_qc_metrics_{{region}}.log"

    container:
        CONTAINER

    shell:
        '''
        set -euo pipefail
        
        # Run plot QC
        python3 -u {params.workflow_root}/src/plot_qc.py \
            --regions "{wildcards.region}" \
            --adata-input-prefix {params.adata_input_prefix} \
            --qc-plots-dir {params.qc_plots_dir} \
            --metrics "{params.qc_metrics}" \
            2>&1 | tee {log}
        '''

rule filter_adata:
    '''Filter merged AnnData object based on QC metrics and doublet scores'''
    input:
        f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_{{region}}.h5ad"

    output:
        f"{OUTPUT_DIR}/{FILTERED_ADATA_PREFIX}_{{region}}.h5ad"

    params:
        workflow_root=WORKFLOW_ROOT,
        adata_input_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}",
        qc_metrics=QC_METRICS,
        qc_thresholds=QC_THRESHOLDS,
        adata_output_prefix=f"{OUTPUT_DIR}/{FILTERED_ADATA_PREFIX}"

    threads:
        2

    resources:
        mem_mb = lambda wildcards, input: max(int((total_bytes(adata_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_", suffix=[wildcards.region]) / (1024 ** 3) * 18 + 20) * 1024), 131072),
        disk_mb = lambda wildcards, input: max(int((total_bytes(adata_prefix=f"{OUTPUT_DIR}/{MERGED_ADATA_PREFIX}_", suffix=[wildcards.region]) / (1024 ** 3) * 2 + 5) * 1024), 10240),
        runtime=10800

    log:
        f"{OUTPUT_DIR}/logs/filter_adata_{{region}}.log"

    container:
        CONTAINER

    shell:
        '''
        set -euo pipefail

        # Run filtering
        python3 -u {params.workflow_root}/src/filter.py \
            --regions "{wildcards.region}" \
            --adata-input-prefix {params.adata_input_prefix} \
            --metrics "{params.qc_metrics}" \
            --thresholds "{params.qc_thresholds}" \
            --adata-output-prefix {params.adata_output_prefix} \
            2>&1 | tee {log}
        '''
