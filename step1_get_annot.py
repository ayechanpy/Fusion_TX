import re
import sys

# Open fusion file and collect read names
fusion_f = open(sys.argv[1])    #.fastq.fusion file from SPLICE output
read_name_d = {}
for line in fusion_f:
    line = line.replace("\n", "")
    line_l = line.split("\t")
    read_l = line_l[5].split(",")
    for tmp in read_l:
        read_name_d[tmp] = 1
#fusion_f.close()

# Open annotation file and map read names to their lines
annot2_f = open(sys.argv[2])     #.conv2.annot2 file from intermediate file of SPLICE output
gene_d = {}
for line in annot2_f:
    line = line.replace("\n", "")
    line_l = line.split("\t")
    if line_l[0] in read_name_d:
        read_name_d[line_l[0]] = line_l
    mRNA_id_l = re.split('[,/]', line_l[-2])
    gene_id_l = re.split('[,/]', line_l[-5])
    for tmp in gene_id_l:
        gene_d[tmp] = []
#annot2_f.close()

# Open reference gene info file and map to gene dictionary
gene_info_f = open(sys.argv[3])    #GENCODE v44 transcriptome reference file
for line in gene_info_f:
    line = line.replace("\n", "")
    line_l = line.split("\t")
    if line_l[12] in gene_d:
        gene_d[line_l[12]].append(line_l)
#gene_info_f.close()

# Process fusion file for final output
fusion_f = open(sys.argv[1])
fusion_gene_read_d = {}
for line in fusion_f:
    line = line.replace("\n", "")
    line_l = line.split("\t")
    read_l = line_l[5].split(",")
    
    max_mapped_length = 0
    max_mapped_read = []
    for tmp in read_l:
        read_l = read_name_d[tmp]
        start_l = read_l[4].split("/")
        if len(start_l) > 1:
            start_l1 = start_l[0].split(",")
            start_l2 = start_l[1].split(",")
        else:
            start_l1 = start_l[0].split(",")
            start_l2 = []
        end_l = read_l[5].split("/")
        if len(end_l) > 1:
            end_l1 = end_l[0].split(",")
            end_l2 = end_l[1].split(",")
        else:
            end_l1 = end_l[0].split(",")
            end_l2 = []
        if end_l2 and start_l1:
            mapped_length = int(end_l2[-1]) - int(start_l1[0]) + 1
        else:
            mapped_length = None
        if mapped_length is not None and mapped_length > max_mapped_length:
            max_mapped_read = read_l
            max_mapped_length = mapped_length

    if max_mapped_read:
        chr1 = max_mapped_read[2].split("/")[0]
        chr2 = max_mapped_read[2].split("/")[1]
        g_start_l = max_mapped_read[6].split("/")
        g_start_l1 = g_start_l[0].split(",")
        g_start_l2 = g_start_l[1].split(",")
        g_end_l = max_mapped_read[7].split("/")
        g_end_l1 = g_end_l[0].split(",")
        g_end_l2 = g_end_l[1].split(",")
        gene_id_l = re.split('[,/]', max_mapped_read[-5])
    else:
        print("No read data met the criteria for maximum mapped length. Cannot proceed with extracting chromosome data.")
        continue

    CDS_found1 = "NC"
    overlapped_CDS_exon1                    = [gene_id_l[0]]
    for tmp_l in gene_d[gene_id_l[0]]:
        CDS_start = int(tmp_l[6])
        CDS_end   = int(tmp_l[7])
        for j in range(len(g_start_l1)):
            if CDS_start <= int(g_start_l1[j]) <= CDS_end:
               CDS_found1 = "CDS"
               overlapped_CDS_exon1.append(f"{g_start_l1[j]}-{g_start_l1[j]}")
            elif CDS_start <= int(g_end_l1[j]) <= CDS_end:
                 CDS_found1 = "CDS"                       
                 overlapped_CDS_exon1.append(f"{g_end_l1[j]}-{g_end_l1[j]}")
                

    CDS_found2  =  "NC"
    overlapped_CDS_exon2 = [gene_id_l[1]]
    for tmp_l in gene_d[gene_id_l[1]]:
        CDS_start = int(tmp_l[6])
        CDS_end   = int(tmp_l[7])
        for j in range(len(g_start_l2)):
            if CDS_start <= int(g_start_l2[j]) <= CDS_end:
               CDS_found2  = "CDS"
               overlapped_CDS_exon2.append(f"{g_start_l2[j]}-{g_start_l2[j]}")
            elif CDS_start <= int(g_end_l2[j]) <= CDS_end:
                 CDS_found2 = "CDS"
                 overlapped_CDS_exon2.append(f"{g_end_l2[j]}-{g_end_l2[j]}")             


    # Print fusion gene with annotation
    print(
        line,
        CDS_found1 + "/" + CDS_found2,
        ",".join(overlapped_CDS_exon1) + "/" + ",".join(overlapped_CDS_exon2),
        "|".join(max_mapped_read),
        sep="\t"
    )
fusion_f.close()
