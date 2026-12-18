

# fusion_calls_match.py   (breakpoint matching)
# Find the SAME fusion across tools
#   same fusion (= one event) = same sample + both breakpoints within WINDOW bp (either order)
#

#
# Usage:
#   python fusion_calls_match.py  BP_FILE  UPSET_TABLE.tsv  25
#     BP_FILE          = output of extract_breakpoint_4tools.py
#     UPSET_TABLE.tsv  = output for R 
#     25               = window in bp (breakpoint basepair variation among 4 tools)
#

import csv                                   
import sys                                   



# Tool_ 1: "chr12:100-105" -> ("chr12", 100, 105) ;  "chr6:200" -> ("chr6", 200, 200)

def parse_bp(bp):
    chrom, pos = bp.rsplit(':', 1)                    
    if '-' in pos:                                    
        start, end = pos.split('-')
    else:                                             
        start = pos
        end = pos
    return (chrom, int(start), int(end))             



# Tool_2: distance between two breakpoints (0 if they overlap, None if different chromosomes)

def bp_distance(x, y):
    if x[0] != y[0]:                                  
        return None
    return max(0, y[1] - x[2], x[1] - y[2])           



# Tool_3: distance between two calls; both sides must be close; try both gene orders (match between 2 calls)

def call_distance(call1, call2):
    best = None
    for other_a, other_b in [(call2[0], call2[1]), (call2[1], call2[0])]:   # same order, then crossed order
        d1 = bp_distance(call1[0], other_a)
        d2 = bp_distance(call1[1], other_b)
        if d1 is not None and d2 is not None:
            d = max(d1, d2)                           
            if best is None or d < best:              
                best = d
    return best



# 0. Command-line arguments 

input_file  = sys.argv[1]
output_file = sys.argv[2]
window      = int(sys.argv[3])

tool_names = {"SPLICE": "SPLICE", "FS": "FusionSeeker", "LGF": "LongGF", "JFL": "JAFFAL"}   
tool_order = ["SPLICE", "FusionSeeker", "LongGF", "JAFFAL"]                                



# 1. Read every count of fusion gene (one row per tool call)

rows = []
with open(input_file, 'r') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        row['call'] = (parse_bp(row['BreakpointA']), parse_bp(row['BreakpointB']))   # both breakpoints as numbers
        rows.append(row)



# 2. Group rows: same sample + same chromosome pair (sorted, so chr1-chr12 and chr12-chr1 are one group)
#    (only rows on the same two chromosomes can possibly have matching breakpoints)

groups = {}
for i in range(len(rows)):
    chroms = tuple(sorted([rows[i]['call'][0][0], rows[i]['call'][1][0]]))   # ("chr1", "chr12") for both orders
    key = (rows[i]['Sample'], chroms)
    if key not in groups:
        groups[key] = []
    groups[key].append(i)                                         # store the row number



# 3. Inside each group: rows within the window become one event
#    (if A is close to B, and B is close to C, then A, B, C are one event)

events = []
for key in sorted(groups):                                        
    members = groups[key]
    used = set()                                                  
    for start in members:
        if start in used:
            continue
        event = [start]                                           
        used.add(start)
        to_check = [start]                                        
        while to_check:
            current = to_check.pop()
            for other in members:
                if other in used:
                    continue
                d = call_distance(rows[current]['call'], rows[other]['call'])
                if d is not None and d <= window:                 
                    used.add(other)
                    event.append(other)
                    to_check.append(other)
        events.append(event)



# 4. Write the UpSet table (for R)

match_distances = []                                              
wide_events = 0                                                   
items = 0                                                        
marks = {t: 0 for t in tool_order}                               
combo_rows = 0                                                    

header = ["Event_ID", "Sample", "Fusion", "BreakpointA", "BreakpointB"] + tool_order + ["N_rows", "Span_bp", "All_names"]

with open(output_file, 'w', newline='') as f:
    writer = csv.writer(f, delimiter='\t', lineterminator='\n')  
    writer.writerow(header)

    for n, event in enumerate(events, start=1):                   
        event_id = f"E{n:05d}"                                    

        # 4a. representative row (name + breakpoints shown in the table)
        rep = event[0]
        for i in event:
            if rows[i]['Tool'] == "SPLICE":
                rep = i
                break

        # 4b. span = largest distance between any two rows of this event
        span = 0
        for a in event:
            for b in event:
                if a < b:                                        
                    d = call_distance(rows[a]['call'], rows[b]['call'])
                    if d > span:
                        span = d
                    if rows[a]['Tool'] != rows[b]['Tool']:
                        match_distances.append(d)
        if span > window:
            wide_events += 1

        # 4c. rows per tool in this event
        rows_per_tool = {t: 0 for t in tool_order}
        for i in event:
            rows_per_tool[tool_names[rows[i]['Tool']]] += 1
        copies = max(rows_per_tool.values())                     

        # 4d0. every gene-pair name used in this event 
        all_names = "; ".join(sorted(set(rows[i]['GeneA'] + ":" + rows[i]['GeneB'] for i in event)))

        # 4d. write the copies
        for k in range(copies):                                   
            presence = [1 if rows_per_tool[t] > k else 0 for t in tool_order]   
            out = [f"{event_id}_{k + 1}",
                   rows[rep]['Sample'],
                   rows[rep]['GeneA'] + ":" + rows[rep]['GeneB'],
                   rows[rep]['BreakpointA'],
                   rows[rep]['BreakpointB']]
            out += presence                                       
            out += [len(event), span, all_names]                
            writer.writerow(out)
            items += 1
            combo_rows += sum(presence)
            for t, p in zip(tool_order, presence):
                marks[t] += p



# 5. Report

print(f"Window: {window} bp")
print(f"Input rows: {len(rows)}")
print(f"Fusion events (junctions): {len(events)}")
print("Junctions per tool (info only, NOT the plot numbers):")
for t in tool_order:
    count = sum(1 for event in events if t in set(tool_names[rows[i]['Tool']] for i in event))
    print(f"  {t}: {count}")
print(f"Events wider than the window (chaining): {wide_events}")
print("Distance between matched breakpoints of different tools:")
for low, high in [(0, 0), (1, 5), (6, 10), (11, 15), (16, 20), (21, window)]:
    count = sum(1 for d in match_distances if low <= d <= high)
    print(f"  {low}-{high} bp: {count}")

print("Check against input rows (plot numbers):")
for t in tool_order:
    input_count = sum(1 for row in rows if tool_names[row['Tool']] == t)
    status = "OK" if input_count == marks[t] else "MISMATCH"
    print(f"  {t}: input rows {input_count} | 1s in table {marks[t]} | {status}")
print(f"  Total input rows: {len(rows)} | sum of (bar x dots): {combo_rows} | {'OK' if combo_rows == len(rows) else 'MISMATCH'}")
print(f"  Unique fusion items (= sum of top bars in UpSet plot): {items}")
print(f"Output for R:        {output_file}")
