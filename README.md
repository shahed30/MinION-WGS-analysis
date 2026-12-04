# MinION-WGS-analysis
# Influenza whole-genome ONT pipeline (MinION, HPC)

A reproducible pipeline for a single barcoded ONT influenza sample, from raw
FASTQ to a final report. Written for the Gautschi cluster (Slurm + conda), but
nothing in it is site-specific beyond `config.sh`.

Re-running it with the same `config.sh` on the same input gives the same result:
every random step uses a fixed seed, every tool version is recorded, and every
input and output is checksummed.

---

## Quick start

```bash
# 1. put the pipeline somewhere stable
cd /home/sshazib/SS_analysis
tar -xzf SS_FLU_PIPELINE.tar.gz
cd SS_FLU_PIPELINE

# 2. edit the one file that holds every path and parameter
nano config.sh

# 3. check (and optionally install) dependencies
bash scripts/00_setup_env.sh              # report only
bash scripts/00_setup_env.sh --install    # install anything missing

# 4. run
sbatch run_pipeline.sh                    # everything automatic
# or interactively:
bash run_pipeline.sh
```

Useful variations:

```bash
bash run_pipeline.sh --list          # list the steps and stop
bash run_pipeline.sh 06 08 09        # run only those steps
bash run_pipeline.sh --from 06       # step 06 to the end
bash scripts/02_qc.sh                # run one step on its own
```

---

## Two steps need a decision from you

The pipeline stops short of guessing at the two places where a human judgement
belongs. Both are described in `docs/WORKFLOW.md`.

| Step | What you do | What the pipeline then does |
|---|---|---|
| **05 reference** | BLAST the IRMA segments at NCBI, pick the best genome, save its 8 segments as `REF_FASTA` and put the accessions in `REF_ACCESSIONS` | validates the reference, fetches the annotated GenBank records, records provenance |
| **11 phylogeny** | download context sequences into `11_phylogeny/context_<SEG>.fasta` | MAFFT → trimAl → ModelFinder → IQ-TREE with bootstraps |

A plain `run_pipeline.sh` skips step 05 if no reference is in place yet, and
never runs step 11. Run steps 01–04 first, do the BLAST, then run `--from 05`.

---

## Output layout

Everything lands under `RESULTS_<SAMPLE>/`, one numbered folder per stage:

```
RESULTS_barcode22/
├── 00_logs/              pipeline.log, pipeline.err, per-step logs, versions, checksums
├── 01_raw/               merged FASTQ + manifest of the files that went into it
├── 02_qc/                seqkit stats, NanoPlot, read-length/quality figures
├── 03_assembly_flye/     Flye contigs, contig table, length-vs-coverage figure
├── 04_irma/              IRMA output, per-segment summary, ambiguity figure
├── 05_references/        reference FASTA, refs.gb, provenance
├── 06_mapping/           BAMs, coverage, depth tables, coverage figures
├── 07_consensus/         consensus FASTA (full + renamed headers), consensus QC
├── 08_annotation/        orf_check.tsv, GFF3, protein FASTA
├── 09_genotype/          GenoFLU result
├── 10_ha_cleavage/       cleavage motif table and region FASTA
├── 11_phylogeny/         alignment, trimmed alignment, IQ-TREE output
└── 12_report/            final HTML + Markdown report, config used, versions
```

### Logs

| File | Holds |
|---|---|
| `00_logs/pipeline.log` | every line from every step, timestamped |
| `00_logs/pipeline.err` | **warnings and errors only** — read this first when something breaks |
| `00_logs/<step>.log` | one log per step |
| `00_logs/step_status.tsv` | OK / FAILED / SKIPPED and runtime per step |
| `00_logs/versions.tsv` | the exact version of every tool, as it ran |
| `00_logs/dependencies.tsv` | what is installed, what is missing, what each tool is for |
| `00_logs/checksums.md5` | md5 of every input and output, for comparing two runs |

A step that fails writes an `[ERROR]` line naming the script, the line number
and the command. If a prerequisite step (01, 05, 06) fails, the driver stops
rather than letting later steps fail in confusing ways.

---

## Files in this package

```
config.sh                         every path and parameter — the only file to edit
run_pipeline.sh                   master driver (bash or sbatch)
lib/common.sh                     logging, error trapping, version recording
lib/plotstyle.py                  one matplotlib style for every figure
scripts/00_setup_env.sh           dependency install + report
scripts/00b_export_env.sh         export conda environments for archiving
scripts/01_concatenate.sh         merge the per-barcode FASTQ files
scripts/02_qc.sh                  seqkit + NanoPlot
scripts/02b_qc_plots.py           read-length / quality figures
scripts/02c_triage_unknown.sh     optional: identify an unknown agent
scripts/03_flye.sh                de novo assembly
scripts/03b_flye_plot.py          contig length-vs-coverage figure
scripts/04_irma.sh                IRMA
scripts/04b_irma_summary.py       per-segment summary + ambiguity figure
scripts/05b_blast_helper.sh       optional: run the step-05 BLAST and rank the hits
scripts/05c_reference_plot.py     reference identity figure
scripts/05_reference.sh           validate reference, fetch GenBank, record provenance
scripts/06_mapping_consensus.sh   minimap2 + samtools consensus
scripts/06b_coverage_plots.py     depth and coverage figures
scripts/08_annotation.sh          ORF check + annotation wrapper
scripts/08b_orf_check_annotate.py ORF validation and annotation transfer
scripts/08c_orf_plot.py           ORF validation figure
scripts/09_genoflu.sh             GenoFLU genotyping
scripts/09b_genoflu_plot.py       per-segment identity figure
scripts/10_ha_cleavage.sh         HA cleavage wrapper
scripts/10_ha_cleavage.py         cleavage-site extraction
scripts/10b_ha_cleavage_plot.py   cleavage-site figure
scripts/11_phylogeny.sh           MAFFT → trimAl → IQ-TREE
scripts/11b_tree_plot.py          phylogenetic tree figure
scripts/12_report.sh              report wrapper
scripts/12_report.py              HTML + Markdown report generator
docs/WORKFLOW.md                  the full protocol, including the manual steps
```

---

## Running another barcode

Copy `config.sh`, change `SAMPLE` and `RAW_DIR`, and point `run_pipeline.sh` at
it — or simply keep one checkout per sample. Each sample writes to its own
`RESULTS_<SAMPLE>/`, so nothing is overwritten.
