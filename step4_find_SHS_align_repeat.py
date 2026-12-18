#!/usr/bin/env python3

import sys

step2_output_file         = sys.argv[1]
repeatmasker_file         = sys.argv[2]
step3_output_file         = sys.argv[3]

print("Starting pipeline...")

def count_mismatches(seq1, seq2):
    mismatches = 0
    for i in range(len(seq1)):
        if seq1[i] != seq2[i]:
            mismatches += 1
    return mismatches

def find_homology(sequence, n_stretch="nnnnnnnnnn", min_homology_length=5, max_mismatches=1):
    sequence_lower = sequence.lower()
    n_stretch_lower = n_stretch.lower()
    parts = sequence_lower.split(n_stretch_lower)

    if len(parts) != 2:
        return "Not Found"

    before_n = parts[0]
    after_n = parts[1]
    before_segment = before_n[-20:]
    after_segment = after_n[:20]

    for length in range(min(len(before_segment), len(after_segment)), min_homology_length - 1, -1):
        fragment_before = before_segment[-length:]
        fragment_after = after_segment[:length]

        mismatches = count_mismatches(fragment_before, fragment_after)

        if mismatches <= max_mismatches:
            if mismatches == 0:
                return f"Found: {fragment_before.upper()}"
            else:
                return f"Found: {fragment_before.upper()}|{fragment_after.upper()}({mismatches}mm)"

    return "Not Found"

print("Reading fusion genes...")
filtered_genes = []
with open(step2_output_file, 'r') as input_file:
    for line in input_file:
        line = line.strip()
        if not line:
            continue

        if '#' in line:
            line = line.split('#')[0].strip()

        columns = line.split()
        if len(columns) < 2:
            continue

        try:
            support_read_count = float(columns[0])
            if support_read_count >= 2:
                filtered_genes.append(line)
        except ValueError:
            filtered_genes.append(line)

print(f"Found {len(filtered_genes)} fusion genes to process")

print("Loading RepeatMasker data...")
repeatmasker_scores = {}
with open(repeatmasker_file, 'r') as rm_file:
    for line in rm_file:
        line = line.strip()
        if not line or line.startswith("SW") or line.startswith("score"):
            continue

        columns = line.split()
        if len(columns) < 5:
            continue

        sw_score = float(columns[0])
        query_seq_id = columns[4]

        if query_seq_id not in repeatmasker_scores:
            repeatmasker_scores[query_seq_id] = []
        repeatmasker_scores[query_seq_id].append(sw_score)

print(f"Loaded RepeatMasker data for {len(repeatmasker_scores)} sequences")

print("Processing fusion genes...")
annotated_genes = []
processed_count = 0

for fusion_line in filtered_genes:
    columns = fusion_line.split()

    homology_result = "Insufficient data"
    rm_annotation = "No RepeatMasker data"

    if len(columns) < 10:
        annotated_genes.append((fusion_line, homology_result, rm_annotation))
        continue

    sequence = columns[9]
    homology_result = find_homology(sequence)

    if len(columns) >= 9:
        if '|' in columns[8]:
            seq_id = columns[8].split('|')[0]
        else:
            seq_id = columns[8]

        if seq_id in repeatmasker_scores:
            scores = repeatmasker_scores[seq_id]
            max_score = max(scores) if scores else 0
            rm_annotation = f"RepeatMasker score: {max_score}"

    annotated_genes.append((fusion_line, homology_result, rm_annotation))

    processed_count += 1
    if processed_count % 100 == 0:
        print(f"Processed {processed_count}/{len(filtered_genes)} fusion genes...")

print("Writing results...")
with open(step3_output_file, "w") as f:
    f.write("Full_Fusion_Gene\tHomology\tRepeatMasker\n")
    for fusion_line, homology, repeatmasker in annotated_genes:
        f.write(f"{fusion_line}\t{homology}\t{repeatmasker}\n")

print(f"Pipeline completed! Results written to: {step3_output_file}")
print(f"Processed {len(annotated_genes)} fusion genes total")
