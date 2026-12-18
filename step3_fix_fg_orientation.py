import sys

step1_output_file = sys.argv[1]
fastq_file = sys.argv[2]
intermed_annot_file = sys.argv[3]       #.conv2.annot2 file from intermediate file of SPLICE output
step2_output_file = sys.argv[4]

#Create sequence index to find readID from .fastq file
def create_sequence_index(fastq_file, needed_ids):
    sequence_index = {}
    
    with open(fastq_file) as f:
        while True:
            header = f.readline()
            if not header:
                break
                
            sequence = f.readline()
            plus_line = f.readline()
            quality = f.readline()
            
            if not all([header, sequence, plus_line, quality]):
                break
            
            seq_id = header.strip().split()[0][1:]
            
            if seq_id in needed_ids:
                sequence_index[seq_id] = sequence.strip()
                needed_ids.remove(seq_id)
                
                if len(needed_ids) == 0:
                    break
    
    if len(needed_ids) > 0:
        print(f"Warning: {len(needed_ids)} sequence IDs not found in FASTQ file")
    
    return sequence_index

#Search fusion gene's representative readID from consensus_file
def get_needed_sequence_ids(step1_output_file):
    needed_ids = set()
    
    with open(step1_output_file) as f:
        for line_num, line in enumerate(f):
            line = line.strip()
            if not line:
                continue
                
            parts = line.split('\t')
            if len(parts) < 9:
                continue
                
            ninth_column = parts[8]
            segments = ninth_column.split('|')
            if len(segments) > 0:
                seq_id = segments[0]
                needed_ids.add(seq_id)
    
    return needed_ids

#If fusion gene's representative read is reverse strand, perform reverse complement
def reverse_complement(sequence):
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 
                 'a': 't', 't': 'a', 'g': 'c', 'c': 'g', 'N': 'N', 'n': 'n'}
    
    reversed_seq = sequence[::-1]
    
    result = ""
    for base in reversed_seq:
        result += complement.get(base, base)
    
    return result

#Adjust the fusion gene annotation data from consensus_file, by swaping from "GeneB/GeneA" to "GeneA/GeneB" after fixing read orientation
def swap_segment_data(segment_value):
    if '/' not in segment_value:
        return segment_value
    
    original_value = segment_value
    
    trailing_slash = segment_value.endswith('/')
    if trailing_slash:
        segment_value = segment_value.rstrip('/')
    
    parts = segment_value.split('/')
    if len(parts) != 2:
        return original_value
    
    swapped = f"{parts[1]}/{parts[0]}"
    
    if trailing_slash:
        swapped += '/'
    
    return swapped

def handle_strand_info(strand_segment):
    strand_info = strand_segment.strip()
    
    if strand_info == "-/-":
        return "+/+"
    elif strand_info == "+/+":
        return "-/-"
    elif strand_info == "+/-" or strand_info == "-/+":
        return strand_info
    else:
        return strand_info

def process_column9_for_polyT(ninth_column):
    segments = ninth_column.split('|')
    
    for i in range(2, len(segments)):
        if i >= 16:
            break
            
        if i == 8:
            segments[i] = handle_strand_info(segments[i])
        else:
            segments[i] = swap_segment_data(segments[i])
    
    processed_column9 = '|'.join(segments)
    return processed_column9

def get_fusion_name_from_segment12(ninth_column):
    segments = ninth_column.split('|')
    
    if len(segments) > 11:
        fusion_segment = segments[11]
        fusion_name = fusion_segment.rstrip('/')
        return fusion_name
    
    return None

def get_seq_from_fastq(read_id, fastq_file):
    """Get sequence for specific read ID from FASTQ file"""
    try:
        with open(fastq_file) as f:
            while True:
                header = f.readline()
                if not header:
                    break
                    
                sequence = f.readline()
                plus_line = f.readline()
                quality = f.readline()
                
                if not all([header, sequence, plus_line, quality]):
                    break
                
                seq_id = header.strip().split()[0][1:]
                
                if seq_id == read_id:
                    return sequence.strip()
        
        return None
    except:
        return None

def get_fg_from_intermed_annot_file(read_id, intermed_annot_file):
    """Get fusion gene from conv2 file column 12"""
    try:
        with open(intermed_annot_file) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                parts = line.split('\t')
                if len(parts) >= 12 and parts[0] == read_id:
                    return parts[11]  # column 12 (0-indexed)
        
        return None
    except:
        return None

def swap_fusion_gene(fg):
    """Swap gene order: GENE1/GENE2/ -> GENE2/GENE1/"""
    fg_clean = fg.rstrip('/')
    if '/' in fg_clean:
        parts = fg_clean.split('/')
        if len(parts) == 2:
            return f"{parts[1]}/{parts[0]}/"
    return fg


#If fusion gene's representative readID show no polyT or polyA signal, find the another read of that fusion gene by using readID index
def get_sequence2_fg(read_ids_str, fastq_file, intermed_annot_file):
    """Get fusion gene from other sequences to use as signal"""
    read_ids = read_ids_str.split(',')
    
    for read_id in read_ids:
        read_id = read_id.strip()
        
        seq = get_seq_from_fastq(read_id, fastq_file)
        if not seq:
            continue
            
        is_polyT = seq.startswith("TTTTTTTTTT")
        is_polyA = seq.endswith("AAAAAAAAAA")
        
        if is_polyA or is_polyT:
            fg = get_fg_from_intermed_annot_file(read_id, intermed_annot_file)
            if fg:
                if is_polyT:
                    fg = swap_fusion_gene(fg)
                return fg
    
    return None

def process_line(line, sequence_index, fastq_file, intermed_annot_file):
    parts = line.split('\t')
    if len(parts) < 12:
        return line
    
    ninth_column = parts[8]
    segments = ninth_column.split('|')
    if len(segments) == 0:
        return line
    
    seq_id = segments[0]
    
    sequence = sequence_index.get(seq_id)
    if not sequence:
        return line
    
    is_polyT = sequence.startswith("TTTTTTTTTT")
    is_polyA = sequence.endswith("AAAAAAAAAA")
    
    new_parts = parts.copy()
    
    # --- Transformation Logic ---
    perform_polyT_transformation = False
    
    if is_polyT:
        perform_polyT_transformation = True
    elif not is_polyA:
        sequence2_fg = get_sequence2_fg(parts[5], fastq_file, intermed_annot_file)
        if sequence2_fg:
            target_fg = get_fusion_name_from_segment12(parts[8])
            if target_fg:
                sequence2_fg_clean = sequence2_fg.rstrip('/')
                target_fg_clean = target_fg.rstrip('/')
                
                if sequence2_fg_clean != target_fg_clean:
                    perform_polyT_transformation = True

    if perform_polyT_transformation:
        new_parts[9] = reverse_complement(parts[9])
        new_parts[8] = process_column9_for_polyT(ninth_column)
        
        if '/' in parts[6]:
            new_parts[6] = swap_segment_data(parts[6])
        
        if len(new_parts) > 11:
            column_11 = new_parts[10]
            column_12 = new_parts[11]
            new_parts[10] = column_12
            new_parts[11] = column_11
            
    # --- Final Correction Logic ---
    corrected_fusion_name = get_fusion_name_from_segment12(new_parts[8])
    if corrected_fusion_name:
        if parts[2] != corrected_fusion_name:
            new_parts[2] = corrected_fusion_name
            if '/' in parts[3]:
                new_parts[3] = swap_segment_data(parts[3])
            if '/' in parts[4]:
                new_parts[4] = swap_segment_data(parts[4])
    
    return '\t'.join(new_parts)

def main():
    if len(sys.argv) != 5:
        print("Usage: python script.py consensus_file fastq_file conv2_file output_file")
        sys.exit(1)
    
    with open(step1_output_file) as f:
        lines = f.readlines()
    
    needed_ids = get_needed_sequence_ids(step1_output_file)
    sequence_index = create_sequence_index(fastq_file, needed_ids)
    
    results = []
    
    for line in lines:
        line = line.strip()
        if not line:
            results.append(line)
            continue
        
        result_line = process_line(line, sequence_index, fastq_file, intermed_annot_file)
        results.append(result_line)
    
    with open(step2_output_file, 'w') as f:
        for line in results:
            f.write(line + '\n')

if __name__ == "__main__":
    main()
