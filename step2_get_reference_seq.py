#!/usr/bin/env python3

import sys
import subprocess
import re

def get_seq(ref_seq, chr, start, end):
    start = str(start)
    end = str(end)
    cmd = samtools + " faidx " + ref_seq + " " + chr + ":" + start + "-" + end
    contents = subprocess.Popen(cmd, stdout=subprocess.PIPE, shell=True).communicate()[0]
    contents = str(contents)
    contents = contents.replace("b\'", "")
    contents = contents.replace("\'", "")
    contents_l = re.split("\\\\n", contents)
    seq = ""
    for tmp in contents_l:
        if len(tmp) == 0 or tmp[0] == ">":
            continue
        seq += tmp.upper()
    return seq

def rev_com(seq):
    rev_com_d = {"A":"T", "T":"A", "G":"C", "C":"G"}
    seq_rc = ""
    for base in seq:
        seq_rc += rev_com_d.get(base, 'N')
    return seq_rc[::-1]

# reference files
samtools = "samtools version 0.1.6"
ref_seq = "GRCh38.fa"

f = open(sys.argv[1])     #Step 1 output file
for line in f:
    line = line.replace("\n", "")
    line_l = line.split("\t")
    
    # Check if line_l has enough columns to avoid IndexError
    if len(line_l) < 9:
        print(f"Skipping line due to insufficient columns: {line_l}")
        continue
    
    try:
        read_info = line_l[8].split('|')
        chr_l = read_info[3].split("/")
        start_l = read_info[6].split("/")
        start_l_1 = start_l[0].split(",")
        start_l_2 = start_l[1].split(",")
        end_l = read_info[7].split("/")
        end_l_1 = end_l[0].split(",")
        end_l_2 = end_l[1].split(",")
        strand_l = read_info[8].split("/")
        gene_l = read_info[11].split("/")
        
        # get sequence 1
        seq1 = ""
        for i in range(len(start_l_1)):
            seq = get_seq(ref_seq, chr_l[0], start_l_1[i], end_l_1[i])
            seq1 += seq
        
        if strand_l[0] == "-":
            seq1 = rev_com(seq1)
        
        # get sequence 2
        seq2 = ""
        for i in range(len(start_l_2)):
            seq = get_seq(ref_seq, chr_l[1], start_l_2[i], end_l_2[i])
            seq2 += seq
        
        if strand_l[1] == "-":
            seq2 = rev_com(seq2)
        
        # Create fusion sequence 
        fusion_seq = seq1 + "nnnnnnnnnn" + seq2
        
        # Calculate sequence lengths
        seq1_len = len(seq1)         # Length of first part
        seq2_len = len(seq2)         # Length of second part (new)
        total_len = len(fusion_seq)  # Total length including linker
        
        # Print all three lengths
        print(line, fusion_seq, seq1_len, seq2_len, total_len, sep="\t")
        
    except IndexError as e:
        print(f"Error processing line: {line_l}. Error: {e}")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

f.close()
