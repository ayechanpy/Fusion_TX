# Fusion_TX
Fusion gene filtering pipeline for long-read transcriptome sequencing. This pipeline provide characteristic features of fusion transcripts.

#Requirement

- Python 3.17
- minimap2 2.17
- samtools 0.16

#Python scripts
- get_annotation.py
- get_consensus.py
- 5'3'_orientation.py
- analysis .py


#Files
- Input files:
- Step 1: get_annotation.py
  (1) .fastq.fusion file from SPLICE analysis
  (2) .conv2.annot2 (intermediate) output file from SPLICE analysis
  (3) Gencode_v44_reference_transcript.fa
- Step 2: get_consensus.py
  (1) Step 1 output.txt
  (2) hg38.fa
- Step 3: 5' 3'' orientation.py
  (1) Step 2 output.txt
  (2) .fastq file
  (3) .conv2.annot2 (intermediate) output file from SPLICE analysis
- Step 4: analysis.py
  (1) Step 3 output.txt
  (2) .repeatmasker.out file

#Example input file
- SRR28589557_500.fastq (first 500 reads of SRR28589557 (Homo sapiens; Mus musculus; RNA-Seq, MinION )
  
