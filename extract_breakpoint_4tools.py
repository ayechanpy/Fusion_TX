#extract_breakpoint_4tools.py

# extract breakpoint of fusion calls from 4 tools, merge into ONE table: one row per detection.
#   - gene order follows SPLICE (orientation fix)
#   - two breakpoints are added; swap accordingly to 5' and 3' gene
#
# Usage:
#   python extract_breakpoint_4tools.py  SPLICE_FILE  FS_DIR  LGF_DIR  JFL_DIR  OUTPUT_FILE
#


import csv                                   
import os                                    
import sys                                   


# ---------------------------------------------------------------
# The orientation rule (written ONCE, used for FS, LGF and JFL)
# ---------------------------------------------------------------
def orient(gene1, gene2, bp1, bp2, splice_pairs, tool):
    if (gene1, gene2) in splice_pairs:                        # SPLICE has the same order
        return gene1, gene2, bp1, bp2, "FROM_SPLICE", "NO"    #   -> keep
    if (gene2, gene1) in splice_pairs:                        # SPLICE has only the reverse order
        return gene2, gene1, bp2, bp1, "FROM_SPLICE", "YES"   #   -> flip genes AND breakpoints
    return gene1, gene2, bp1, bp2, "ORIGINAL_" + tool, "NO"   # SPLICE has neither -> keep


# ---------------------------------------------------------------
# 0. Command-line arguments
# ---------------------------------------------------------------
splice_file = sys.argv[1]                    
fs_dir      = sys.argv[2]                    
lgf_dir     = sys.argv[3]                    
jfl_dir     = sys.argv[4]                    
output_file = sys.argv[5]                    

all_rows     = []                            
splice_pairs = set()                         


# ---------------------------------------------------------------
# 1. SPLICE  
# ---------------------------------------------------------------
with open(splice_file, 'r') as f:
    reader = csv.reader(f, delimiter='\t')                    
    header = next(reader)                                     

    i_sample  = header.index('Sample')                        
    i_gene_a  = header.index("Gene A (5' gene)")
    i_gene_b  = header.index("Gene B (3' gene)")
    i_support = header.index('Support Read')
    i_chr_a   = header.index('Chromosome (GeneA)')
    i_chr_b   = header.index('Chromosome (GeneB)')
    i_bp_a    = header.index('Breakpoint (GeneA)')
    i_bp_b    = header.index('Breakpoint (GeneB)')

    for row in reader:                                        
        sample_num = row[i_sample].split('_')[1]              
        gene_a     = row[i_gene_a].strip()                    
        gene_b     = row[i_gene_b].strip()
        support    = row[i_support].strip()
        bp_a       = row[i_chr_a].strip() + ":" + row[i_bp_a].strip()   
        bp_b       = row[i_chr_b].strip() + ":" + row[i_bp_b].strip()

        all_rows.append([f"Pancreas_{sample_num}", "SPLICE", gene_a, gene_b, support,
                         "SPLICE_FIXED", bp_a, bp_b, "NO"])   
        splice_pairs.add((gene_a, gene_b))                    


# ---------------------------------------------------------------
# 2. FusionSeeker  
# ---------------------------------------------------------------
for filename in sorted(os.listdir(fs_dir)):                   
    if not filename.endswith('_fusionseeker.txt'):            
        continue
    sample_num = filename.replace('_fusionseeker.txt', '').replace('P', '')   

    with open(os.path.join(fs_dir, filename), 'r') as f:
        for row in csv.DictReader(f, delimiter='\t'):         
            gene1   = row['Gene1'].strip()
            gene2   = row['Gene2'].strip()
            support = row['NumSupp'].strip()
            bp1     = row['Chrom1'].strip() + ":" + row['Breakpoint1'].strip()   
            bp2     = row['Chrom2'].strip() + ":" + row['Breakpoint2'].strip()   

            a, b, bp_a, bp_b, source, flipped = orient(gene1, gene2, bp1, bp2, splice_pairs, "FS")
            all_rows.append([f"Pancreas_{sample_num}", "FS", a, b, support, source, bp_a, bp_b, flipped])


# ---------------------------------------------------------------
# 3. LongGF  
# ---------------------------------------------------------------
for filename in sorted(os.listdir(lgf_dir)):
    if not filename.endswith('_SumGF'):
        continue
    sample_num = filename.replace('_SumGF', '').replace('P', '')

    with open(os.path.join(lgf_dir, filename), 'r') as f:
        for line in f:
            parts = line.strip().split()                      
            if len(parts) < 3:                                
                continue
            gene_fusion = parts[1].strip()                    
            support     = parts[2].strip()
            if len(parts) >= 5:                               
                bp1 = parts[3].strip()                        
                bp2 = parts[4].strip()                        
            else:
                bp1 = "NA"                                    
                bp2 = "NA"
            if ':' not in gene_fusion:                        
                continue
            gene1, gene2 = gene_fusion.split(':', 1)          
            gene1 = gene1.strip()
            gene2 = gene2.strip()

            a, b, bp_a, bp_b, source, flipped = orient(gene1, gene2, bp1, bp2, splice_pairs, "LGF")
            all_rows.append([f"Pancreas_{sample_num}", "LGF", a, b, support, source, bp_a, bp_b, flipped])


# ---------------------------------------------------------------
# 4. JAFFAL  
# ---------------------------------------------------------------
for filename in sorted(os.listdir(jfl_dir)):
    if not filename.endswith('_jaffal_filtered.txt'):
        continue
    sample_num = filename.replace('_jaffal_filtered.txt', '').replace('P', '')

    with open(os.path.join(jfl_dir, filename), 'r') as f:
        for row in csv.DictReader(f, delimiter=','):
            gene_fusion = row['fusion genes'].strip()         
            support     = row['spanning reads'].strip()
            bp1         = row['chrom1'].strip() + ":" + row['base1'].strip()     
            bp2         = row['chrom2'].strip() + ":" + row['base2'].strip()     
            if ':' not in gene_fusion:                        
                continue
            gene1, gene2 = gene_fusion.split(':', 1)
            gene1 = gene1.strip()
            gene2 = gene2.strip()

            a, b, bp_a, bp_b, source, flipped = orient(gene1, gene2, bp1, bp2, splice_pairs, "JFL")
            all_rows.append([f"Pancreas_{sample_num}", "JFL", a, b, support, source, bp_a, bp_b, flipped])


# ---------------------------------------------------------------
# 5. Write the output table
# ---------------------------------------------------------------
header = ["Sample", "Tool", "GeneA", "GeneB", "Support_Reads",
          "Orientation_Source", "BreakpointA", "BreakpointB", "Flipped"]

with open(output_file, 'w', newline='') as f:
    writer = csv.writer(f, delimiter='\t', lineterminator='\n')   
    writer.writerow(header)
    writer.writerows(all_rows)


# ---------------------------------------------------------------
# 6. Print counts per tool (must equal the raw input files)
# ---------------------------------------------------------------
print("Raw detection counts:")
print(f"SPLICE: {sum(1 for r in all_rows if r[1] == 'SPLICE')}")
print(f"FusionSeeker: {sum(1 for r in all_rows if r[1] == 'FS')}")
print(f"LongGF: {sum(1 for r in all_rows if r[1] == 'LGF')}")
print(f"JAFFAL: {sum(1 for r in all_rows if r[1] == 'JFL')}")
print(f"Total detections: {len(all_rows)}")
print(f"Output saved: {output_file}")
