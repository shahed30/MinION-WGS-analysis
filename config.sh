#!/bin/bash
# =============================================================================
#  config.sh - every path, parameter and version pin for the pipeline
#  EDIT THIS FILE ONLY. No step script contains a hard-coded path or parameter.
#  Re-running with the same config.sh on the same input gives the same result.
# =============================================================================

# ---- sample ----------------------------------------------------------------
SAMPLE="barcode22"                 # sample / barcode name, used in all filenames
RUN_LABEL="bc22_SS"                # free-text label for the sequencing run

# ---- top-level locations ---------------------------------------------------
PROJECT_DIR="/home/sshazib/SS_analysis/bc_22_SS"
RAW_DIR="${PROJECT_DIR}/1_RAW_files"          # the 19 per-barcode fastq.gz files
RESULTS_DIR="${PROJECT_DIR}/RESULTS_${SAMPLE}"  # every output folder lives here
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"  # this repo

# ---- conda -----------------------------------------------------------------
CONDA_MODULE="conda"                                              # `module load` name
ENV_MAIN="/home/sshazib/.conda/envs/2025.12-py313/flu_env"        # main tools
ENV_GENOFLU="/home/sshazib/.conda/envs/2025.12-py313/genoflu"     # genoflu only

# ---- slurm -----------------------------------------------------------------
SLURM_ACCOUNT="nelshafi"
SLURM_PARTITION="cpu"
THREADS=16                         # overridden by $SLURM_CPUS_PER_TASK when set

# ---- reproducibility -------------------------------------------------------
SEED=11                            # every random step (subsampling) uses this

# ---- step 2: QC ------------------------------------------------------------
QC_MIN_LEN=200                     # reads shorter than this are only reported, not removed

# ---- step 3: Flye de novo assembly ----------------------------------------
FLYE_FRACTION=0.10                 # fraction of reads kept (deep amplicon data confuses Flye)
FLYE_MINLEN=500                    # drop reads shorter than this before assembly
FLYE_MODE="--nano-hq"              # --nano-hq (Q20+ / SUP basecalls) or --nano-raw
FLYE_META="--meta"                 # meta mode copes with very uneven segment depth

# ---- step 4: IRMA ----------------------------------------------------------
IRMA_MODULE="FLU-minion"           # IRMA configuration module

# ---- step 5: reference (manual BLAST step, see docs/WORKFLOW.md) -----------
# FASTA of the 8 reference segments chosen from the IRMA top BLAST hit.
REF_FASTA="${PROJECT_DIR}/references/Ref_based_on_irma_top_search.fasta"
# Accessions of those same 8 segments, used to fetch the annotated GenBank file.
REF_ACCESSIONS="QB371820.1,QB371821.1,QB371822.1,QB371823.1,QB371824.1,QB371825.1,QB371826.1,QB371827.1"

# ---- step 6: mapping + consensus ------------------------------------------
MINIMAP_PRESET="map-ont"
CONS_MIN_DEPTH=20                  # samtools consensus -d : min depth to call a base
CONS_MIN_FRAC=0.5                  # samtools consensus -c : min fraction for the called base
CONS_MIN_MQ=20                     # min mapping quality
CONS_MIN_BQ=10                     # min base quality

# ---- step 8: genotyping ----------------------------------------------------
GENOFLU_PIDENT=98.0                # GenoFLU percent-identity threshold

# ---- step 10: phylogeny (run manually; see scripts/10_phylogeny.sh) --------
PHYLO_SEGMENT="HA"                 # segment to build the tree from
IQTREE_BOOTSTRAP=1000              # ultrafast bootstrap replicates
IQTREE_ALRT=1000                   # SH-aLRT replicates

# ---- output folder names (numbered; do not reorder) ------------------------
D_LOGS="00_logs"
D_RAW="01_raw"
D_QC="02_qc"
D_FLYE="03_assembly_flye"
D_IRMA="04_irma"
D_REF="05_references"
D_MAP="06_mapping"
D_CONS="07_consensus"
D_ANNOT="08_annotation"
D_GENO="09_genotype"
D_HA="10_ha_cleavage"
D_PHYLO="11_phylogeny"
D_REPORT="12_report"
