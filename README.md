# Fusion_TX

Fusion gene filtering pipeline for long-read transcriptome sequencing.
This pipeline provides characteristic features of fusion transcripts.

## Requirements

- Python 3.12
- minimap2 2.17
- samtools [check version]

## Python scripts

- `step1_get_annot.py`
- `step2_get_reference_seq.py`
- `step3_fix_fg_orientation.py`
- `step4_find_SHS_align_repeat.py`

## Input files for each step

**Step 1: `step1_get_annot.py`**

1. `.fastq.fusion` file from SPLICE analysis
2. `.conv2.annot2` (intermediate) output file from SPLICE analysis
3. `Gencode_v44_reference_transcript.fa`

**Step 2: `step2_get_reference_seq.py`**

1. Step 1 output `.txt`
2. `hg38.fa`

**Step 3: `step3_fix_fg_orientation.py`**

1. Step 2 output `.txt`
2. `.fastq` file
3. `.conv2.annot2` (intermediate) output file from SPLICE analysis

**Step 4: `step4_find_SHS_align_repeat.py`**

1. Step 3 output `.txt`
2. `.repeatmasker.out` file

## Example input file

- `SRR28589557_500.fastq`: first 500 reads of SRR28589557 (NCBI SRA; RNA-Seq, MinION)
