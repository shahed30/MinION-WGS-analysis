# Workflow protocol — independent MinION whole-genome influenza analysis

This is the protocol the scripts implement, plus the two steps you do by hand
and the reasoning behind the choices. Read it once; after that `README.md` and
`bash run_pipeline.sh --list` are enough.

---

## 00 — Dependencies

```bash
bash scripts/00_setup_env.sh            # report what is present / missing
bash scripts/00_setup_env.sh --install  # install the missing ones
```

Writes `00_logs/dependencies.tsv`: every tool, the conda package that provides
it, what it is used for, which steps need it, and the installed version.

| Tool | Used for | Steps |
|---|---|---|
| seqkit | FASTA/FASTQ stats, filtering, subsampling | 02, 03, 10 |
| NanoPlot | ONT read-quality report | 02 |
| flye | de novo long-read assembly | 03 |
| IRMA | influenza-aware iterative assembly | 04 |
| minimap2 | long-read alignment | 06 |
| samtools (≥1.16) | BAM handling, coverage, consensus | 06 |
| blast | BLAST searches | 05, 09 |
| biopython | ORF check, annotation transfer | 08 |
| matplotlib | every figure | 02, 03, 04, 06 |
| genoflu | genotype assignment (own environment) | 09 |
| mafft, trimal, iqtree2 | phylogenetics | 11 |

GenoFLU lives in its own conda environment on purpose: installing it alongside
everything else can downgrade shared packages.

---

## Transferring data from Box to the server

Box has no native `scp`. Three options, best first:

**1. rclone (best for repeat transfers).** Configure once, then it works from
the login node:
```bash
conda install -c conda-forge rclone
rclone config          # choose "box", follow the browser authorisation
rclone copy box:path/to/run /home/sshazib/SS_analysis/bc_22_SS/1_RAW_files -P
```

**2. Box Drive / Box Sync on your laptop, then scp:**
```bash
scp /path/on/laptop/*.fastq.gz sshazib@gautschi.rcac.purdue.edu:/home/sshazib/SS_analysis/bc_22_SS/1_RAW_files/
```

**3. Globus**, if your site has an endpoint — the right choice for very large runs.

After any transfer, confirm nothing was truncated:
```bash
ls -l *.fastq.gz
for f in *.fastq.gz; do gzip -t "$f" || echo "CORRUPT: $f"; done
```
Step 01 records an md5 of every input file in `01_raw/input_manifest.tsv`, so a
later re-run can prove it used the same data.

---

## 01 — Concatenate

```bash
bash scripts/01_concatenate.sh
```
The per-barcode files are concatenated **in sorted order**, so the merged file
is byte-identical on every run. Concatenated gzip members are valid gzip, so
`cat *.fastq.gz > merged.fastq.gz` is correct; the script verifies it with
`gzip -t` afterwards.

Output: `01_raw/<SAMPLE>.fastq.gz`, `input_manifest.tsv`, `concat_summary.tsv`.

---

## 02 — Read QC

```bash
bash scripts/02_qc.sh
```
seqkit for the numbers, NanoPlot for the standard ONT report, and three figures
of our own. Per-read quality is averaged **over error probabilities**, not over
Phred values — averaging Phred directly overstates quality.

Output: `02_qc/seqkit_stats.tsv`, `qc_summary.tsv`, `nanoplot_raw/`,
`fig_read_length_hist.png`, `fig_read_quality_hist.png`,
`fig_length_vs_quality.png`.

What to look at: the read-length histogram should show one peak per amplicon
product. For a whole-genome flu kit, expect a short peak (NS, MP) and a long
one (PB2, PB1, PA). An unexpected peak is worth a BLAST.

---

## 03 — De novo assembly (Flye)

```bash
bash scripts/03_flye.sh
```
This is a **reference-free cross-check**, not the main result. Flye is built for
large genomes and copes badly with 100,000× amplicon coverage, so the script
length-filters (`FLYE_MINLEN`) and subsamples (`FLYE_FRACTION`) with a fixed
seed first.

Expect imperfection: Flye ignores reads below its minimum overlap, so NS
(~890 nt) and sometimes MP may not assemble, and you may get more contigs than
segments. `flye_contig_table.tsv` flags each contig as `ok`, `low-coverage`,
`over-length` (longer than the longest flu segment, ~2.4 kb) or `chimeric?`
(matches more than one segment). The figure plots length against coverage.

If step 05 has already run, the script also maps the contigs to the reference
and writes `contig_assignments.tsv`, which is what tells you which contig is
which segment.

---

## 04 — IRMA

```bash
bash scripts/04_irma.sh
```
IRMA is influenza-aware and refines its own reference over several rounds, so
it is the better assembly for flu. It also filters reads by quality and length
itself — one reason no separate trimming step is needed (see the last section).

Output: `04_irma/irma_<SAMPLE>/`, `<SAMPLE>_irma_segments.fasta` (all segments
in one file, the input to the manual BLAST), `irma_segment_summary.tsv`,
`fig_irma_segments.png`.

**Ambiguous bases are the number to check.** The summary counts N/R/Y/K/M/S/W/
B/D/H/V per segment. Zero across all eight means the consensus is fully
resolved and nothing is being hidden by low coverage.

---

## 05 — BLAST and reference acquisition — **MANUAL**

Choosing the reference is a judgement call, so the pipeline does not make it.

1. Take `04_irma/<SAMPLE>_irma_segments.fasta`.
2. BLAST it at <https://blast.ncbi.nlm.nih.gov> — Nucleotide BLAST, database
   **core_nt**, Organism **Influenza A virus (taxid:11320)**.
   From the command line, keeping the top 2 hits per segment:
   ```bash
   blastn -query irma_segments.fasta -db core_nt -remote \
     -entrez_query "Influenza A virus[Organism]" \
     -max_target_seqs 10 -max_hsps 1 -evalue 1e-10 \
     -outfmt "6 qseqid sseqid pident length evalue bitscore stitle" \
     -out all_hits.tsv
   sort -t$'\t' -k1,1 -k6,6gr all_hits.tsv | awk -F'\t' 'n[$1]++ < 2' > top2_hits.tsv
   ```
   `-max_target_seqs 2` on its own is **not** a safe way to get the two best
   hits: BLAST applies the limit during the search, so you can get two hits
   that are not the top-scoring ones. Keep more, then sort by bitscore.
3. Choose **one genome** whose segments are the closest overall match. Prefer a
   complete genome from a single isolate over a mix of best-matching segments
   from different isolates — a chimeric reference biases the consensus.
4. Download those 8 segments as FASTA, save them at the `REF_FASTA` path in
   `config.sh`, and put the 8 accessions in `REF_ACCESSIONS`.
5. Then:
   ```bash
   bash scripts/05_reference.sh
   ```
   which validates the reference, fetches the annotated GenBank records, and
   writes `reference_provenance.tsv` so the choice is on the record.

---

## 06 — Mapping and consensus

```bash
bash scripts/06_mapping_consensus.sh
```
Three stages: competitive mapping of all reads against the reference, extraction
of the reads on the reference segments, then the consensus.

Two details that matter:

- **The extracted BAM is re-sorted.** `samtools view` emits reads in the order
  the regions are listed, which need not match the header order. A BAM whose
  records are out of header order makes every later samtools step fail with
  *"The input is not sorted (chromosomes out of order)"*.
- **Consensus thresholds** come from `config.sh`: `-d 20` (min depth),
  `-c 0.5` (min fraction), `--min-MQ 20`, `--min-BQ 10`. Q20 mapping quality
  keeps ambiguously-placed reads out; min depth 20 means a position with too
  little support becomes N rather than a guess.

The consensus is written twice: with the full reference-derived headers
(`consensus_<SAMPLE>_final.fasta`, the one to archive — the header records which
reference each segment was built against) and with short segment names
(`consensus_<SAMPLE>_renamed.fasta`, which steps 08 and 09 need).

### 06a — Alignment evaluation

Read `06_mapping/coverage_summary.tsv` and `fig_depth_profile.png`:

- **Breadth** should be 100% on all 8 segments. Anything less means a gap.
- **Depth** should be comfortably above `CONS_MIN_DEPTH` everywhere. The depth
  profile marks any position below the threshold.
- **Mean MAPQ near 60** means reads place uniquely and confidently. A low MAPQ
  on one segment suggests reads that fit two references about equally — worth
  checking before trusting that segment.
- **Depth varies a lot between segments** in amplicon data (short segments
  amplify better). That is expected and not a fault.
- **Reads that mapped nowhere** are reported as `#reads_unmapped`. A large
  fraction points to something in the sample that is not in the reference.

---

## 07 — Consensus QC

Produced by step 06. `consensus_qc.tsv` gives the segment count, total length
and ambiguous-base count; `consensus_lengths.tsv` gives per-segment lengths,
which should match the reference segment lengths in `coverage_summary.tsv`.

Note that a reference of "complete cds" records gives a **coding-region
consensus**: the non-coding ends of each segment are not in it. That is fine for
typing and mutation calling, but a full-length submission needs the IRMA
sequences instead.

---

## 08 — Sequence validation and annotation

```bash
bash scripts/08_annotation.sh
```
Transfers the reference CDS coordinates onto the consensus by global pairwise
alignment, translates every product, and requires each to be full length, free
of internal stop codons and correctly terminated.

**This is the frameshift gate.** A 1-base insertion or deletion in a homopolymer
is the characteristic uncorrected ONT error, and it shows up here as a truncated
protein or an internal stop. The script writes the GFF3 and protein FASTA **only
if every product passes**; `--force` overrides that when you want to inspect a
failure.

If a product fails: find the position in IGV using `06_mapping/<SAMPLE>.bam`,
compare it with the IRMA consensus, and fix the cause rather than the symptom.

Output: `08_annotation/orf_check.tsv`, `consensus_annotation.gff3`,
`consensus_proteins.faa`.

For a GenBank submission, run NCBI's **VADR** as well — it validates flu
sequences in the format NCBI expects. This step is for your own analysis.

---

## 09 — Genotype

```bash
bash scripts/09_genoflu.sh
```
GenoFLU BLASTs each segment against a curated database of H5 clade 2.3.4.4b
references and assigns a genotype only when **all 8** segments match above
`GENOFLU_PIDENT`.

If a segment does not match, the result says "Not assigned" and lists the seven
that did. That is informative, not a failure: the per-segment columns give the
closest match and its percent identity for the segment that fell short. Before
drawing any conclusion from it:

1. re-run on the full-length IRMA consensus (a coding-region-only sequence can
   score lower);
2. BLAST that segment on its own at NCBI, independent of GenoFLU's database;
3. check you are on a current GenoFLU version — new genotypes are added over time.

**Amino-acid markers (manual).** GenoFLU gives the genotype, not the mutations that
matter clinically. Submit `08_annotation/consensus_proteins.faa` to FluSurver
(<https://flusurver.bii.a-star.edu.sg>), which flags known markers against a curated
list. The sites usually checked by hand are PB2 E627K and D701N (mammalian
adaptation), HA Q226L and G228S (receptor binding), NA H275Y (oseltamivir
resistance) and M2 S31N (adamantane resistance). Nextclade
(`nextclade run -d flu_h5n1_ha`) gives clade assignment and a mutation list for HA.

---

## 10 — HA cleavage site

```bash
bash scripts/10_ha_cleavage.sh
```
Rather than slicing fixed coordinates (which shift between strains), the script
finds the conserved HA2 N-terminus (`GLFGAIAGFIE…`) and reads the motif
immediately before it.

A run of basic residues (K/R) at that motif — for example `PQRERRRKKR|GLFGAIAGFIE`
— is the molecular marker associated with highly pathogenic avian influenza; a
single basic residue is the low-pathogenicity pattern. **This is a sequence-based
indicator only.** Pathotype is established by official laboratory assessment,
not by a script, and any finding here is reported through the appropriate
animal-health authority rather than acted on from the sequence alone.

---

## 11 — Phylogenetics — **you choose the context sequences**

```bash
# 1. collect background sequences for the segment you want a tree of
#    (NCBI Influenza Virus Database, or GISAID) and save them as:
#    11_phylogeny/context_HA.fasta
# 2. then:
bash scripts/11_phylogeny.sh HA
```

Choosing context sequences well matters more than any tool setting:

- same segment, same subtype;
- a spread of dates and places relevant to your question (for US cattle H5N1:
  2024–2026 B3.13 sequences, plus earlier 2.3.4.4b for context);
- an outgroup from a clearly different clade, to root the tree;
- 50–200 sequences is a practical range; thousands make the tree unreadable
  without improving it.

The script then runs:

| Stage | Tool | Why these settings |
|---|---|---|
| align | `mafft --auto` | picks the algorithm for the dataset size itself |
| trim | `trimal -automated1` | the heuristic intended for maximum-likelihood trees |
| model + tree | `iqtree2 -m MFP -B 1000 -alrt 1000 --seed $SEED` | ModelFinder picks the substitution model, then one search builds the tree; `--seed` makes it reproducible |

Support values: a branch is well supported with **UFBoot ≥ 95 and SH-aLRT ≥ 80**.
Read `<SEG>_tree.treefile` in FigTree or iTOL; your sample is labelled
`<SAMPLE>_<SEG>_QUERY`.

---

## 12 — Report

```bash
bash scripts/12_report.sh
```
Collects every table and figure into `12_report/<SAMPLE>_report.html` (and a
Markdown copy), together with the exact `config.sh` used and the recorded tool
versions. Steps that have not run are listed as "not run" rather than silently
omitted.

---

## Why there is no trimming, contamination or host-screening step

These are deliberate omissions, not oversights.

**Adapter and barcode trimming.** Dorado and MinKNOW remove adapters and
barcodes during basecalling and demultiplexing unless explicitly told not to
(`--no-trim`). On top of that, minimap2 soft-clips whatever does not align, so
leftover adapter does not reach the consensus. IRMA does its own read filtering.
If you ever basecall with `--no-trim`, add `porechop_abi` before step 03.

**Quality / length filtering.** The consensus already filters at the point it
matters: `--min-BQ 10` discards poor bases and `--min-MQ 20` discards poorly
placed reads. Filtering the FASTQ up front would only discard data the consensus
caller already ignores. Flye is the exception — it uses every base it is given,
so step 03 filters and subsamples before assembly.

**Contamination and host screening.** The competitive mapping in step 06 is the
screen: reads that belong to something else do not map to the flu reference, and
`#reads_unmapped` in `coverage_summary.tsv` counts them. If that fraction is
large, or a length peak in step 02 is unexplained, BLAST a sample of reads
before going further. A dedicated host-depletion step would only be worth adding
for a metagenomic protocol — for a targeted flu amplicon panel there is little
host material to remove.

**When to reinstate them:** a new or unknown agent, a sample where the step-02
length histogram shows a peak you cannot account for, a low mapped fraction, or
any protocol change away from targeted amplicons.
