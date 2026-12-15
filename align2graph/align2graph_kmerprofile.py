#!/usr/bin/env python3

# Aligns arbitrary DNA sequences to a gmap+PHG pangenome in up to 2 steps:
# i) hierarchically gmap input sequences to included genomes, starting from reference,
# ii) queries PHG haplotypes to obtain precomputed matches in other included genomes
# If --kmer-presorting is set, using the ropebwt3 index given in the graph YAML (keys ropebwt_fmd, ropebwt_len and ropebwt_ssa), genomes are sorted for each query by k-mer similarity to the graph haplotypes in the PHGv2 rope-bwt index (the one built for imputation), counting the query k-mers found in each genome (--kmer_mode kmer, default) or the bases covered by maximal exact matches (--kmer_mode mem, faster). GMAP then visits the most similar genome first instead of using one global genome order.
# With --kmer-presorting or --single_genome, matches in non-reference genomes get exact reference coordinates by aligning the query (minimap2) to the reference haplotype of the matched range (--no_ref_refine to turn off).
# Returns 1-based reference-based coordinates of matched sequence
#
#
# J Sarria, B Contreras-Moreira
# Copyright [2024-26] Estacion Experimental de Aula Dei-CSIC

# %%

# ==========================================================
# GLOBAL VARIABLES
# ==========================================================
MINIMAP2_N_DEFAULT = 20
# Default number of secondary alignments for minimap2
# This is actually used for minimap2 sam building (anno genes on Morex) that anchorwave needs
# to build the graph. Keeping it also for aligning to ranges.
PADDING_PERCENT_DEFAULT = 0.05
MIN_PADDING_DEFAULT = 1000
KMER_SIZE_DEFAULT = 31       # k-mer size and min MEM length, ropebwt3 mem -l (fixed)
KMER_STEP_DEFAULT = 1        # step between consecutive query k-mers (kmer mode)
KMER_MODE_DEFAULT = 'kmer'   # kmer: count shared sliding k-mers; mem: bp covered by MEMs of whole query
KMER_MAX_HITS_DEFAULT = 500  # ropebwt3 mem -p; k-mers with more hits are ignored as repetitive

def parse_fasta_file(fasta, verbose=False):
    """Takes a FASTA filename and parses sequence names before 1st space.
    Returns: i) list of sequence names in input order, 
    ii) dictionary with sequence names as keys"""

    if verbose == True:
        print("# INFO(parse_fasta_names) parsing FASTA file:", fasta)

    names = []
    sequences = {}
    name = ''

    try:
        file = open(fasta)
    except OSError as error:
        print("# ERROR(parse_fasta_names): cannot open/read file:", fasta, error)
        return [],{}

    for line in file:
        header = re.search(r"^>", line)
        if header:
            seq_name_match = re.search(r"^>(\S+)", line)
            if seq_name_match:
                name = seq_name_match.group(1)
                names.append(name)
            else:
                print("# ERROR(parse_fasta_names): cannot parse header:", header)
        else:
            if name in sequences:
                sequences[name] = sequences[name] + line
            else:
                sequences[name] = line
                
    return names, sequences


# %%
def check_gmap_version(gmap_path):
    """Returns version of GMAP binary/executable."""

    version_exe = '?'
    command = f"{gmap_path} --version"
    try:
        result = subprocess.run(command,
                                shell=True,text=True,
                                stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL)

        #Part of GMAP package, version 2024-11-20
        data = result.stdout.splitlines()
        version_exe = data[2].split()[5]

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(check_gmap_version): {e.cmd} failed: {e.stderr}')

    return version_exe

# %%
def write_temp_fasta_file(names, seqs, prefix_string="temp",
                     temp_path="/tmp/", suffix_string=".fna",
                     verbose=False):
    """Takes up to 5 strings + 1 Boolean: 
    i) list if sequence names, ii) dictionary of sequences, 
    iii) temp prefix, iv) temp path, v) temp suffix/extension, 
    vi) verbose
    Creates a temporary FASTA file with passed sequences.
    Returns path to created temp file."""
   
    with tempfile.NamedTemporaryFile(prefix=prefix_string,suffix=suffix_string,
                                     dir=temp_path,delete=False) as temp:
        for name in names:
            temp.write(b">" + name.encode() + b"\n" + seqs[name].encode() + b"\n") 
        temp.close()

    file_path = Path(temp.name)
    if file_path.exists() and file_path.stat().st_size > 0:
        if verbose == True:
            print(f"# INFO(get_temp_fasta_file) created {temp.name}")
        return temp.name
    else:
        print("# ERROR(get_temp_fasta_file): cannot write temp file")
        return ''

# %%
def valid_matches(gff_file, genome_name, query_sequences, min_identity, min_coverage, verbose=False):
    """Checks if GFF3 contains gene & mRNA features with required identity and coverage.
    Assumes 1st match is best, but counts all matches satisfying identity and coverage.
    Returns dictionary of lists with sequence names as 1ary key and the following 2ary keys:
    i) genome (string),
    ii) sequences (dictionary),
    iii) ident (float), 
    iv) cover (float), 
    v) chrom (string),
    vi) start (int),
    vii) end (int),
    viii) strand (string)"""

    matches = {}
    pattern1 = r'coverage=([^;]+);identity=([^;]+)'
    pattern2 = r'identity=([^;]+);coverage=([^;]+)'
    pattern3 = r'Name=([^;]+)'

    if not os.path.isfile(gff_file):
        print(f"# ERROR(valid_matches): file {gff_file} does not exist")
        return matches
    
    else:
        with open (gff_file) as f:
            for line in f:
                if not line.startswith('#'):
                             
                    fields = line.split("\t")
                    
                    if fields[2] == "mRNA":
                    #gmap-2024-11-20
                    #ID=query.mrna1;Name=name;Parent=genome.path1;Dir=na;coverage=100.0;identity=98.9;
                    #gmap-2013-08-31
                    #ID=m84096...mrna1;Name=m84096..;Parent=m84096...path1;coverage=38.1;identity=99.3

                        match1 = re.search(pattern1, fields[-1])
                        if match1:
                            coverage = float(match1.group(1))
                            identity = float(match1.group(2))

                        else: # try other order
                            match2 = re.search(pattern2, fields[-1])
                            if match2: 
                                identity = float(match2.group(1))
                                coverage = float(match2.group(2)) 
                            else:
                                coverage = -1.0
                                identity = -1.0
                                if verbose == True: 
                                    print(f"# ERROR(valid_matches): cannot parse coverage/identity: {fields[-1]}")                               

                        if identity >=0 and identity >= min_identity and coverage >= min_coverage:
                            
                            match3 = re.search(pattern3, fields[-1])
                            if match3:
                                seqname = match3.group(1)
                                if seqname not in matches:
                                    matches[seqname] = []
                                    
                                matches[seqname].append({
                                    'genome':genome_name,
                                    'sequence':query_sequences.get(seqname, ''),
                                    'ident':identity,
                                    'cover':coverage,
                                    'chrom':fields[0],
                                    'start':int(fields[3]),
                                    'end':int(fields[4]),
                                    'strand':fields[6]
                                })
                                if verbose == True:                    
                                    print("#",line)
                                               
    return matches


# %%
def get_rank(range_str, ranked_genomes):
    """
    Helper function to determine the rank of a range string based on a sorted genome list.
    range_str format is typically: chr2H@GDB_136:452737005-452738007(+)
    """
    if not ranked_genomes:
        return 0

    # extract genome: GDB_136
    match = re.search(r"@([^:]+):", range_str)
    if match:
        genome = match.group(1)
        try:
            return ranked_genomes.index(genome)
        except ValueError:
            return 99999    # Send it to the end if genome not found in the ranked list
    return 99999


def parse_graph_range_string(range_str):
    match = re.search(r"^(\S+)@(\S+):(\d+)-(\d+)\(([+-])\)$", range_str)
    if not match:
        return None
    return {
        'chrom': match.group(1),
        'genome': match.group(2),
        'start': int(match.group(3)),
        'end': int(match.group(4)),
        'strand': match.group(5)
    }


def merge_wider_range(range_a, range_b):
    parsed_a = parse_graph_range_string(range_a)
    parsed_b = parse_graph_range_string(range_b)
    if not parsed_a or not parsed_b:
        return range_a

    if (parsed_a['chrom'] == parsed_b['chrom'] and
        parsed_a['genome'] == parsed_b['genome'] and
        parsed_a['strand'] == parsed_b['strand']):

        wider_start = min(parsed_a['start'], parsed_b['start'])
        wider_end = max(parsed_a['end'], parsed_b['end'])
        return f"{parsed_a['chrom']}@{parsed_a['genome']}:{wider_start}-{wider_end}({parsed_a['strand']})"

    len_a = parsed_a['end'] - parsed_a['start']
    len_b = parsed_b['end'] - parsed_b['start']
    return range_a if len_a >= len_b else range_b


# %%
def align_sequence_to_ranges(agc_path, agc_db_path, gmap_path, 
                             sequence, agc_ranges, ranked_genomes=None, 
                             aligner_tool='gmap', minimap_path='minimap2', 
                             min_identity=0.0,
                             verbose=False):
    """
    Calls agc to cut genome fragments corresponding to list of ranges in appropriate agc format.
    Then aligns input sequence to these ranges using either GMAP (pairwise) or Minimap2 (splice).
    If aligner_tool is GMAP and min_identity > 0, ranges below this identity are filtered out.
    Returns alignment-corrected ranges in CSV string.
    """

    aligned_ranges  = []
    range_seqnames  = []
    range_sequences = {}
    name = ''
    seq  = ''

    if verbose:
        print(f"# INFO(align_sequence_to_ranges): agc_ranges: {agc_ranges} using {aligner_tool}")

    # --- Step 1: Cut sequences from AGC database and save in temp file ---
    # agc is called on chunks of ranges: repetitive queries can overlap thousands of ranges and a
    # single command would exceed the OS limit for one argument (Errno 7, Argument list too long)
    agc_chunk = 500
    try:
        agc_stdout = ''
        for c in range(0, len(agc_ranges), agc_chunk):
            command = f"{agc_path} getctg -p {agc_db_path} {' '.join(agc_ranges[c:c + agc_chunk])}"
            result = subprocess.run(command,
                                    shell=True, check=True, text=True,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.DEVNULL)
            agc_stdout += result.stdout

        for line in agc_stdout.splitlines():
            header = re.search(r"^>", line)
            if header:
                name = line.replace('>','')
                name = name.replace(' ','_')
                range_seqnames.append(name)
                range_sequences[name] = ''
            else:
                range_sequences[name] = range_sequences[name] + line    

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(align_sequence_to_ranges): agc failed, return unchecked ranges')
        return ";".join(agc_ranges)

    def keep_non_overlapping_ranges(range_results):
        """Keep only non-overlapping ranges while preserving the original order.
        Overlap is checked only within the same chromosome and genome, and when two intervals overlap the first one is kept.
        This avoids redundant nearby hits in `graph_ranges` after re-alignment."""

        kept = []
        kept_parsed = []

        for range_result in range_results:
            parsed = parse_graph_range_string(range_result)
            if not parsed:
                continue

            overlaps = False
            for kp in kept_parsed:
                if parsed['chrom'] != kp['chrom']:
                    continue
                if parsed['genome'] != kp['genome']:
                    continue

                # overlap if intervals intersect
                if not (parsed['end'] < kp['start'] or parsed['start'] > kp['end']):
                    overlaps = True
                    break

            if not overlaps:
                kept.append(range_result)
                kept_parsed.append(parsed)

        return kept

    def align_single_range_minimap(seqname, query_temp_file_name):
        ref_temp_file_name = write_temp_fasta_file([seqname], {seqname:range_sequences[seqname]})
        range_results = []
        seen_ranges = set()

        command = [minimap_path, "-ax", "splice", "-N", str(MINIMAP2_N_DEFAULT), ref_temp_file_name, query_temp_file_name]
        try:
            result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=True)

            if verbose:
                print(f"# INFO(align_sequence_to_ranges): minimap2 finished for {seqname}")

            for line in result.stdout.splitlines():
                if line.startswith("@"):
                    continue

                cols = line.split("\t")
                if len(cols) < 6:
                    continue

                flag = int(cols[1])
                if flag & 4:
                    continue

                pos = int(cols[3])
                cigar = cols[5]

                aligned_bases = 0
                for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                    if op in "MIDX=":
                        aligned_bases += int(length)

                minimap_identity = None
                nm_tag = None
                for field in cols[11:]:
                    if field.startswith("NM:i:"):
                        try:
                            nm_tag = int(field.split(":")[-1])
                        except ValueError:
                            nm_tag = None
                        break

                if aligned_bases > 0 and nm_tag is not None:
                    minimap_identity = (1.0 - (nm_tag / aligned_bases)) * 100.0

                if minimap_identity is None and min_identity > 0:
                    if verbose:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, cannot parse minimap identity and min_identity={min_identity}")
                    continue

                if minimap_identity is not None and minimap_identity < min_identity:
                    if verbose:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, minimap identity {minimap_identity:.2f} < min_identity {min_identity}")
                    continue

                ref_len = 0
                for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                    if op in "MDN=X":
                        ref_len += int(length)

                rangematch = re.search(r"(chr\d[a-zA-Z])_sampleName=([^:]+):(\d+)-(\d+)", seqname)
                if rangematch:
                    contig = rangematch.group(1)
                    genome = rangematch.group(2)
                    chunk_start = int(rangematch.group(3))

                    final_start = chunk_start + pos
                    final_end = final_start + ref_len - 1
                    strand = '-' if (flag & 16) else '+'
                    range_result = f'{contig}@{genome}:{final_start}-{final_end}({strand})'
                    if range_result not in seen_ranges:
                        seen_ranges.add(range_result)
                        range_results.append(range_result)

            raw_hits = len(range_results)
            range_results = keep_non_overlapping_ranges(range_results)
            if verbose:
                print(f"# INFO(align_sequence_to_ranges): {seqname} minimap kept {len(range_results)} non-overlapping hit(s) in this range (raw={raw_hits})")

        except subprocess.CalledProcessError:
            print(f'# ERROR(align_sequence_to_ranges): minimap2 failed')

        finally:
            os.remove(ref_temp_file_name)

        return range_results

    def align_single_range_gmap(seqname):
        range_results = []
        seen_ranges = set()
        range_start = 0
        range_end = 0
        range_strand = '+'

        temp_file_name = write_temp_fasta_file([seqname,'query'],
                                               {seqname:range_sequences[seqname], 'query':sequence})

        # empty range sequences are skipped before this call (see Step 2 loop): gmap -2 aborts on them
        # (SIGABRT in Sequence_fulllength, ~8,700 core dumps in the Dec 2026 validation runs).
        # The same call in align2graph.py still lacks that check.
        command = f"cat {temp_file_name} | {gmap_path} -t 1 -n 1 -2"
        try:
            result = subprocess.run(command,
                                    shell=True, check=False, text=True,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE)

            if result.returncode != 0:
                if verbose:
                    stderr_txt = (result.stderr or '').strip()
                    if stderr_txt:
                        print(f"# WARN(align_sequence_to_ranges): gmap pairwise exited {result.returncode} for {seqname}: {stderr_txt}")
                    else:
                        print(f"# WARN(align_sequence_to_ranges): gmap pairwise exited {result.returncode} for {seqname} (no stderr)")
                return []

            if verbose == True:
                print(f"# INFO(align_sequence_to_ranges): gmap result for {seqname}:\n{result.stdout}")

            paths = re.search(r"Paths \([123456789]+", result.stdout)
            if paths:
                gmap_identity = None
                identity_match = re.search(r"Percent identity:\s*([\d.]+)", result.stdout)
                if not identity_match:
                    identity_match = re.search(r"Identity:\s*([\d.]+)%", result.stdout)
                if identity_match:
                    gmap_identity = float(identity_match.group(1))

                if gmap_identity is None and min_identity > 0:
                    if verbose == True:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, cannot parse GMAP identity and min_identity={min_identity}")
                    return []

                if gmap_identity is not None and gmap_identity < min_identity:
                    if verbose == True:
                        print(f"# INFO(align_sequence_to_ranges): skip {seqname}, identity {gmap_identity:.2f} < min_identity {min_identity}")
                    return []

                rangematch = re.search(r"(chr\d[a-zA-Z])_sampleName=([^:]+):(\d+)-(\d+)", seqname)
                if rangematch:
                    range_prefix = f'{rangematch.group(1)}@{rangematch.group(2)}'
                    range_start = int(rangematch.group(3))
                    range_end = int(rangematch.group(4))
                else:
                    return []

                pos_matches = re.findall(r"Genomic pos: ([\d,]+)..([\d,]+) \(([+-])", result.stdout)
                for pos_match in pos_matches:
                    gmap_start = int(pos_match[0].replace(',',''))
                    gmap_end = int(pos_match[1].replace(',',''))
                    gmap_strand = pos_match[2]
                    range_strand = '+'
                    if gmap_strand == '-':
                        range_strand = '-'
                        gmap_start, gmap_end = gmap_end, gmap_start

                    final_start = range_start + gmap_start
                    final_end = final_start + (gmap_end - gmap_start)
                    range_result = f'{range_prefix}:{final_start}-{final_end}({range_strand})'
                    if range_result not in seen_ranges:
                        seen_ranges.add(range_result)
                        range_results.append(range_result)

                raw_hits = len(range_results)
                range_results = keep_non_overlapping_ranges(range_results)
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} gmap kept {len(range_results)} non-overlapping hit(s) in this range (raw={raw_hits})")
                return range_results

            if verbose == True:
                print(f"# INFO(align_sequence_to_ranges): no valid alignment for {seqname}")

        except Exception as e:
            print(f'# ERROR(align_sequence_to_ranges): gmap pairwise exception for {seqname}: {e}')

        finally:
            os.remove(temp_file_name)

        return []

    # --- Step 2: Align using selected tool ---
    if aligner_tool in ('minimap', 'both'):
        query_temp_file_name = write_temp_fasta_file(['query'], {'query':sequence})
    else:
        query_temp_file_name = ''

    for seqname in range_seqnames:
        minimap_ranges = []
        gmap_ranges = []

        # agc returns an empty sequence when the range starts past the end of the contig, which
        # happens when a genome's .h.bed has blocks beyond its assembly in the agc database
        # (e.g. HOR_10350, Barke, Hockett, HOR_21599 near chromosome ends). gmap -2 aborts
        # (SIGABRT, core dump) on an empty genomic sequence and minimap2 finds no hit, so skip it
        if not range_sequences[seqname]:
            if verbose:
                print(f"# WARN(align_sequence_to_ranges): empty agc sequence for {seqname}, range beyond contig end, skipped")
            continue

        if aligner_tool in ('minimap', 'both'):
            minimap_ranges = align_single_range_minimap(seqname, query_temp_file_name)

        if aligner_tool in ('gmap', 'both'):
            gmap_ranges = align_single_range_gmap(seqname)

        if aligner_tool == 'both':
            # If both tools produced at most one hit, keep old behavior: merge to wider range
            if len(gmap_ranges) <= 1 and len(minimap_ranges) <= 1:
                if gmap_ranges and minimap_ranges:
                    aligned_ranges.append(merge_wider_range(gmap_ranges[0], minimap_ranges[0]))
                elif gmap_ranges:
                    aligned_ranges.extend(gmap_ranges)
                elif minimap_ranges:
                    aligned_ranges.extend(minimap_ranges)
            # If any tool produced multiple hits, keep only tool with higher number of hits
            elif len(gmap_ranges) >= len(minimap_ranges):
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} multi-hit decision in BOTH mode -> keep GMAP ({len(gmap_ranges)} hits) over minimap ({len(minimap_ranges)} hits)")
                aligned_ranges.extend(gmap_ranges)
            else:
                if verbose:
                    print(f"# INFO(align_sequence_to_ranges): {seqname} multi-hit decision in BOTH mode -> keep minimap ({len(minimap_ranges)} hits) over GMAP ({len(gmap_ranges)} hits)")
                aligned_ranges.extend(minimap_ranges)
        elif aligner_tool == 'gmap':
            if gmap_ranges:
                aligned_ranges.extend(gmap_ranges)
        else:
            if minimap_ranges:
                aligned_ranges.extend(minimap_ranges)

    if query_temp_file_name:
        os.remove(query_temp_file_name)

    # Sort aligned ranges using the global get_rank function
    if ranked_genomes:
        aligned_ranges.sort(key=lambda x: get_rank(x, ranked_genomes))

    return ";".join(aligned_ranges)


# %%
def filter_nested_agc_ranges(agc_ranges):
    """Filter out AGC ranges that are nested inside other ranges for the same genome.
    Keeps only non-nested (containing) ranges to avoid redundant overlapping alignments.
    Args: list of agc_range strings like 'chr4H@Du_Li_Huang:605310496-605441755'
    Returns: filtered list with only non-nested ranges
    """
    if len(agc_ranges) <= 1:
        return agc_ranges
    
    # Parse AGC ranges by genome
    ranges_by_genome = {}
    for agc_range in agc_ranges:
        try:
            # Format: chr_locus@genome:start-end
            parts = agc_range.split('@')
            if len(parts) != 2:
                continue
            genome = parts[1].split(':')[0]
            coords = parts[1].split(':')[1]
            start, end = map(int, coords.split('-'))
            
            if genome not in ranges_by_genome:
                ranges_by_genome[genome] = []
            ranges_by_genome[genome].append((start, end, agc_range))
        except (ValueError, IndexError):
            # If parsing fails, keep the range as-is
            pass
    
    # Filter nested ranges within each genome
    filtered = []
    for genome, ranges in ranges_by_genome.items():
        non_nested = []
        for i, (start_i, end_i, range_i) in enumerate(ranges):
            is_nested = False
            for j, (start_j, end_j, _) in enumerate(ranges):
                if i != j:
                    # Check if range i is nested inside range j
                    if start_i >= start_j and end_i <= end_j:
                        is_nested = True
                        break
            if not is_nested:
                non_nested.append(range_i)
        filtered.extend(non_nested)
    
    return filtered if filtered else agc_ranges


# %%
# ==========================================================
# IN-MEMORY GREP / BEDTOOLS INTERSECT
# ==========================================================
# Each query used to run `grep hapID file` and `bedtools intersect` subprocesses on
# hapIDrange.tsv (~64k lines) and the .h.bed files (~60k lines each). These files are now
# loaded once per process and queried in memory, with the same output as the commands.
_GREP_INDEX = {}  # path -> {hapID: [lines]}
_BED_INDEX = {}   # path -> {chrom: (starts, prefix_max_ends, ends, line_numbers, lines)}
_GREP_RE = None
_BEDTOOLS_RE = None


def _grep_index(path):
    """Returns dictionary with the 32-char hex keys (hapIDs) of a file and the lines
    containing each, in file order, as `grep key file` would print them."""
    if path not in _GREP_INDEX:
        index = {}
        with open(path) as fh:
            for line in fh:
                line = line.rstrip('\n')
                for key in set(re.findall(r'[0-9a-f]{32}', line)):
                    index.setdefault(key, []).append(line)
        _GREP_INDEX[path] = index
    return _GREP_INDEX[path]


def _bed_index(path):
    """Returns per-chromosome arrays of a BED-like file sorted by start (header '#' lines skipped)."""
    if path not in _BED_INDEX:
        per_chrom = {}
        with open(path) as fh:
            for line_number, line in enumerate(fh):
                if line.startswith('#') or not line.strip():
                    continue
                line = line.rstrip('\n')
                cols = line.split('\t', 3)
                per_chrom.setdefault(cols[0], []).append((int(cols[1]), int(cols[2]), line_number, line))
        index = {}
        for chrom, rows in per_chrom.items():
            rows.sort(key=lambda r: (r[0], r[2]))
            starts = [r[0] for r in rows]
            ends = [r[1] for r in rows]
            prefix_max, current = [], -1
            for e in ends:
                current = max(current, e)
                prefix_max.append(current)
            index[chrom] = (starts, prefix_max, ends, [r[2] for r in rows], [r[3] for r in rows])
        _BED_INDEX[path] = index
    return _BED_INDEX[path]


def _intersect_lines(path, chrom, start, end, frac_a, frac_b):
    """Lines of BED file path (A) overlapping interval chrom:start-end (B), as
    `bedtools intersect -a path -b stdin -e -f frac_a -F frac_b` (v2.30) prints them:
    overlap covers >= frac_a of the A feature or >= frac_b of B, and the start/end columns
    of each reported A line are replaced by the overlapping region. Zero-length features
    are widened to [start-1, start+1), as bedtools does."""
    import bisect
    if chrom not in _bed_index(path):
        return []
    starts, prefix_max, ends, line_numbers, lines = _bed_index(path)[chrom]
    b_start, b_end = (start - 1, end + 1) if end == start else (start, end)
    b_len = b_end - b_start
    hits = []
    i = bisect.bisect_left(starts, b_end + 1) - 1
    while i >= 0 and prefix_max[i] + 1 > b_start:
        a_start, a_end = starts[i], ends[i]
        if a_end == a_start:
            a_start, a_end = a_start - 1, a_end + 1
        overlap = min(a_end, b_end) - max(a_start, b_start)
        if overlap > 0 and (overlap / (a_end - a_start) >= frac_a or overlap / b_len >= frac_b):
            cols = lines[i].split('\t')
            cols[1], cols[2] = str(max(a_start, b_start)), str(min(a_end, b_end))
            hits.append((line_numbers[i], '\t'.join(cols)))
        i -= 1
    return [line for _, line in sorted(hits)]


def cached_lookup_run(command, input=None, **kwargs):
    """Drop-in for subprocess.run(command, shell=True, check=True, ...) for the two kinds
    of lookups used by align2graph: `GREP KEY FILE` and `BEDTOOLS intersect -a FILE -b stdin
    -nonamecheck -e -F X -f Y -sorted` with one interval as input. Both are answered from
    in-memory indexes; any other command, or unexpected input, runs as a subprocess.
    Like the commands, raises CalledProcessError when grep finds nothing."""
    global _GREP_RE, _BEDTOOLS_RE
    if _GREP_RE is None:
        _GREP_RE = re.compile(r'^\s*(\S*grep)\s+([0-9a-f]{32})\s+(\S+)\s*$')
        _BEDTOOLS_RE = re.compile(r'^\s*\S*bedtools\s+intersect\s+-a\s+(\S+)\s+-b\s+stdin\s+'
                                  r'-nonamecheck\s+-e\s+-F\s+(\S+)\s+-f\s+(\S+)\s+-sorted\s*$')
    try:
        grep_match = _GREP_RE.match(command)
        if grep_match and os.path.isfile(grep_match.group(3)):
            lines = _grep_index(grep_match.group(3)).get(grep_match.group(2), [])
            if not lines:
                raise subprocess.CalledProcessError(1, command, output='', stderr='')
            return subprocess.CompletedProcess(command, 0, stdout='\n'.join(lines) + '\n', stderr='')

        bed_match = _BEDTOOLS_RE.match(command)
        if bed_match and os.path.isfile(bed_match.group(1)) and input is not None:
            fields = input.strip().split('\t')
            if len(fields) == 3 and '\n' not in input.strip():
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                if 0 <= start <= end:
                    lines = _intersect_lines(bed_match.group(1), chrom, start, end,
                                             float(bed_match.group(3)), float(bed_match.group(2)))
                    out = '\n'.join(lines) + '\n' if lines else ''
                    return subprocess.CompletedProcess(command, 0, stdout=out, stderr='')
    except (ValueError, OSError):
        pass
    return subprocess.run(command, input=input, **kwargs)


# %%
def get_overlap_ranges_reference(gmap_match,hapIDranges,genomes,bed_folder_path,
                                coverage=0.75,mult_mappings='No',all_graph_matches=False,
                                aligner_tool='gmap',
                                bedtools_path='bedtools',grep_path='grep',
                                agc_path='agc', agc_db_path='', 
                                gmap_path='gmap', minimap_path='minimap',
                                ranked_genomes=None,
                                min_identity=0.0,
                                verbose=False):

    """Retrieves PHG keys for ranges overlapping gmap match in reference genome.
    Passed coverage is used to intersect ranges and match. Overlap does not consider strandness. 
    Note: agc & gmap only used when all_graph_matches=True to confirm range matches.
    Returns: string with matched coords in TSV format.
    Column order in TSV: ref_chr, ref_start, ref_end, ref_strand (. if absent in ref), 
    match_genome, match_chr, match_start, match_end, match_strand, 
    match_identity,match_coverage,other_matches (Yes/No),graph_ranges."""

    keys = {}   # Allows storing multiple keys 
    match_tsv = ''
    all_ranges = '.'
    best_match = None
    best_num_ranges = 0
    best_ref_coords = None
    best_range_width = 0

    chrom = gmap_match['chrom']
    genome = gmap_match['genome']
    start = gmap_match['start']
    end = gmap_match['end']
    strand = gmap_match['strand']
    ident = gmap_match['ident']
    cover = gmap_match['cover']

    if verbose == True:
        print(f"# Checking match for {chrom}:{start}-{end} within reference")

    # Clean up path to avoid double slashes
    bed_folder_path = bed_folder_path.rstrip('/')

    # prepare bedtools intersect command to find overlapping range, no strand check,
    # assume input coords are sorted to avoid getBin errors with chroms > 512MB,
    # see https://bedtools.readthedocs.io/en/latest
    command = f"{bedtools_path} intersect -a {hapIDranges} -b stdin -nonamecheck -e -F {coverage} -f {coverage} -sorted"             

    # BED-format interval of gmap match
    match_interval = f'{chrom}\t{start}\t{end}'

    # actually run the bedtools command   
    try:
        result = cached_lookup_run(command,
                                shell=True,check=True,text=True,input=match_interval,
                                stdout=subprocess.PIPE,stderr=subprocess.PIPE)
                        
        intersections = result.stdout.splitlines()
        if verbose == True:
            print(f"# INFO(get_overlap_ranges_reference): {result.stdout}")

        if(len(intersections) == 0):
            match_tsv = f'.\t.\t.\t.\t{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t'
            return match_tsv + all_ranges

        elif len(intersections) > 1:
            print(f"# WARN(get_overlap_ranges_reference): several overlaps. Checking ranges (even if you didn't ask for) to pick most accurate reference coords.")

        # Only evaluate when: (1) add_ranges requested OR (2) multiple intersections to choose between
        should_evaluate = aligner_tool or len(intersections) > 1
        
        # If only 1 intersection and no add_ranges, just use it without evaluation
        if not should_evaluate and len(intersections) == 1:
            feature = str(intersections[0]).split("\t")
            feature[-1] = feature[-1].strip()
            ref_chr = feature[0]
            ref_start = int(feature[1])
            ref_end = int(feature[2])
            best_ref_coords = (ref_chr, ref_start, ref_end)
            best_match = ""
        else:
            # Evaluate each bedtools result to pick the best one
            for intersection_idx, feature_str in enumerate(intersections):
                feature = str(feature_str).split("\t")
                feature[-1] = feature[-1].strip()
                ref_chr = feature[0]
                ref_start = int(feature[1])
                ref_end = int(feature[2])
                range_width = ref_end - ref_start
                
                # Extract keys from this intersection
                keys_for_this = {}
                for c in range(0, len(genomes)):
                    k = feature[c+3]
                    if k == ".":
                        continue
                    else:
                        clean_k = k[1:-1]  # remove <>
                        if clean_k not in keys_for_this:
                            keys_for_this[clean_k] = set()
                        keys_for_this[clean_k].add(genomes[c])
                
                # Retrieve ranges for this intersection
                agc_ranges = []
                for k in keys_for_this:
                    for gen in keys_for_this[k]:
                        range_bedfile = f"{bed_folder_path}/{gen}.h.bed"
                        command = f"{grep_path} {k} {range_bedfile}"
                        try:
                            result = cached_lookup_run(command,
                                    shell=True, check=True, text=True,
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE)
                            for b in result.stdout.splitlines():
                                bed_data = b.split("\t")
                                if len(bed_data) > 4:
                                    bstart = int(bed_data[1])
                                    bend = int(bed_data[2])
                                    block_length = bend - bstart
                                    padding = int(block_length * PADDING_PERCENT_DEFAULT)
                                    padding = max(padding, MIN_PADDING_DEFAULT)
                                    padded_start = max(0, bstart - padding)
                                    padded_end = bend + padding
                                    agc_range = f'{bed_data[0]}@{gen}:{padded_start}-{padded_end}'
                                    agc_ranges.append(agc_range)
                        except subprocess.CalledProcessError:
                            pass
                
                # Evaluate this intersection
                if agc_ranges:
                    agc_ranges = list(set(agc_ranges))
                    agc_ranges = filter_nested_agc_ranges(agc_ranges)
                    # Always use gmap for evaluation, regardless of add_ranges setting
                    eval_aligner_tool = aligner_tool if aligner_tool else 'gmap'
                    aligned_ranges = align_sequence_to_ranges(agc_path, agc_db_path, gmap_path,
                                                                    gmap_match['sequence'], agc_ranges,
                                                                    ranked_genomes=ranked_genomes,
                                                                    aligner_tool=eval_aligner_tool,
                                                                    minimap_path=minimap_path,
                                                                    min_identity=min_identity,
                                                                    verbose=verbose)
                    
                    # Count matches in aligned_ranges
                    num_ranges = len([x for x in aligned_ranges.split(';') if x.strip()]) if aligned_ranges.strip() else 0
                    
                    # Pick best: most matches, or wider if tied
                    if num_ranges > best_num_ranges or (num_ranges == best_num_ranges and range_width > best_range_width):
                        best_num_ranges = num_ranges
                        best_match = aligned_ranges
                        best_ref_coords = (ref_chr, ref_start, ref_end)
                        best_range_width = range_width
                        best_keys = keys_for_this
                        if verbose:
                            print(f"# INFO(get_overlap_ranges_reference): intersection {intersection_idx} has {num_ranges} matched ranges (width={range_width}bp)")
        
        # Use the best match for output
        if best_ref_coords:
            ref_chr, ref_start, ref_end = best_ref_coords
            match_tsv = (
                f'{ref_chr}\t{ref_start}\t{ref_end}\t{strand}\t'
                f'{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t')
            # Only return graph ranges if add_ranges was requested
            all_ranges = best_match if (best_match and aligner_tool) else "."
        else:
            match_tsv = f'.\t.\t.\t.\t{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t'
            all_ranges = ""

    except subprocess.CalledProcessError as e:
        print(f'# ERROR(get_overlap_ranges_reference): {e.cmd} failed: {e.stderr}')

    return match_tsv + all_ranges


# %%
def sort_genomes_by_range_number(hap_table_file, verbose=False):
    """Sorts the genomes in graph by number of ranges after parsing hap_table_file (max to min). 
    Returns list with genome names (without extension)."""

    # count how many ranges are supported by each genome contributing haplotypes
    hapnum = {}
    with open(hap_table_file) as hap:
        for line in hap:
            cols = line.split("\t")
            for g in cols[1].strip().split(","):
                if not g in hapnum:
                    hapnum[g] = 1
                else:
                    hapnum[g] += 1
    hap.close()
    
    # sort genomes
    if verbose == True:
        print("\n# genomes sorted by number of ranges:")

    pangenome_genomes = []
    for g in sorted(hapnum, key=hapnum.get, reverse=True):
        pangenome_genomes.append(g)
        if verbose == True:
            print(f'# {g} {hapnum[g]}')

    return pangenome_genomes


def genomes_from_graph(hapIDranges_filename):
    """Reads hapIDranges file and returns list of genomes in pangenome graph.
    Assumes that the 1st line starts with # and contains genome names."""

    genomes = []
    with open(hapIDranges_filename) as f:
        for line in f:
            if line.startswith('#'):
                genomes = line.split("\t")
                genomes = genomes[3:]  # skip first 3 columns
                genomes[-1] = genomes[-1].strip()  # remove newline
                break
    f.close()

    return genomes


# %%
def has_graph_overlap(match, reference_name, hapIDranges, hvcf_bed,
                      bedtools_path='bedtools', coverage=0.75):
    """Returns True if match overlaps any graph haplotype range."""

    chrom = match['chrom']
    start = match['start']
    end = match['end']
    genome = match['genome']
    match_interval = f'{chrom}\t{start}\t{end}'

    if genome == reference_name:
        bed_source = hapIDranges
    else:
        bed_source = f"{hvcf_bed}/{genome}.h.bed"

    command = f"{bedtools_path} intersect -a {bed_source} -b stdin -nonamecheck -e -F {coverage} -f {coverage} -sorted"
    try:
        result = cached_lookup_run(command,
                                shell=True, check=True, text=True,
                                input=match_interval,
                                stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE)
        return len(result.stdout.splitlines()) > 0
    except subprocess.CalledProcessError:
        return False


# %%
def run_gmap_genomes(pangenome_genomes, gmap_path, gmap_db, fasta_filename, 
                         min_identity, min_coverage,
                         cores=4, prefix='temp', path='/tmp/', 
                         genomic=False,
                         reference_name='', hapIDranges='', hvcf_bed='',
                         bedtools_path='bedtools', min_coverage_range=75.0,
                         verbose=False):
    """Iteratively gmaps input FASTA file against list of genomes.
    Returns dictionary with GMAP matches with sequence names as 1ary keys.
    For each input sequence the following 2ary keys are created: 
    i) integer with number of matches (default 0),    
    ii) string with matched genome name (default ''), 
    iii to viii) strings with chromosome, start, end, strand, identity, cover
    """

    # regexes to parse gmap stderr
    pattern0 = r'Problem with sequence (\S+)'
    pattern1 = r'SIGSEGV'
    pattern2 = r'For big genomes of more than'
    pattern3 = r'This is a large genome of more than'

    gmap_matches = {}

    # parse sequences and init dictionary of matches
    seqnames, sequences = parse_fasta_file(fasta_filename)
    for seqname in seqnames:
        gmap_matches[seqname] = [] 
     
    pending_seqnames = set(seqnames)

    # loop over genomes hierarchically
    for genome in pangenome_genomes:

        # only gmap sequences that still have no in-graph hit
        g_seqnames = [seqname for seqname in seqnames if seqname in pending_seqnames]
        g_sequences = {seqname: sequences[seqname] for seqname in g_seqnames}

        if len(g_seqnames) == 0:
            if verbose == True:
                print(f"# INFO(run_gmap_genomes): all sequences already have at least one in-graph hit\n")
            break

        if verbose == True:
            print(f"\n# INFO(run_gmap_genomes): gmap {len(g_seqnames)} sequences against {genome}")

        # create temp FASTA file with sequences to gmap        
        g_prefix = uuid.uuid4().hex
        g_fasta_filename = write_temp_fasta_file(g_seqnames, g_sequences, g_prefix, path) 

        g_gff_filename = f"{path}/{genome}.{g_prefix}.gff3"
        
        # try default gmap 
        gmap_command = (
            f"{gmap_path} -D {gmap_db} -d {genome} -t {cores} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
        if genomic == True:
            gmap_command = (
                f"{gmap_path} --nosplicing -D {gmap_db} -d {genome} -t {cores} {g_fasta_filename} -f gff3_gene > {g_gff_filename}") 
        if verbose == True:
            print(f'# {gmap_command}')

        try:
            result = subprocess.run(gmap_command, shell=True, check=True, 
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if verbose == True:
                print(result.stdout.decode())

        except subprocess.CalledProcessError as e:

            # long reads ie m84096_250523_032626_s1/247992835/ccs might fail unless splicing is disabled,
            # sometimes this warning is never printed, only SIGSEGV occurs
            match0 = re.search(pattern0, e.stderr.decode())
            if match0:
                print(f"# WARN: {match0.group(0)} ({genome}), consider using --genomic to disable splicing") 
            elif re.search(pattern1, e.stderr.decode()):
                print(f"# WARN: SIGSEGV detected ({genome}), consider using --genomic to disable splicing")

            else:
                # regexes to decide whether gmapl is needed (genomes > 4Gbp)
                match2 = re.search(pattern2, e.stderr.decode())
                match3 = re.search(pattern3, e.stderr.decode())

                # try gmapl instead
                if match2 or match3:
                    if verbose == True:
                        print(f"# Running gmapl for {genome}")

                    gmap_command = (
                        f"{gmap_path}l -D {gmap_db} -d {genome} -t {cores} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
                    if genomic == True:
                        gmap_command = (
                            f"{gmap_path}l --nosplicing -D {gmap_db} -d {genome} -t {cores} {g_fasta_filename} -f gff3_gene > {g_gff_filename}")
                    
                    try:
                        result = subprocess.run(gmap_command, shell=True, check=True, 
                                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                        if verbose == True:
                            print(result.stdout.decode())

                    except subprocess.CalledProcessError as e:
                        print(f"\nERROR(run_gmap_genomes): '{e.cmd}' (gmapl) returned non-zero exit status {e.returncode}.")

                else:
                    print(f"\nERROR(run_gmap_genomes): '{e.cmd}' (gmap) returned non-zero exit status {e.returncode}.")

        genome_matches = valid_matches(g_gff_filename,genome,sequences,min_identity,min_coverage,verbose=verbose)
        for seqname in genome_matches:
            gmap_matches[seqname].extend(genome_matches[seqname])

            # stop iterating this sequence only when at least one match overlaps graph ranges
            for match in genome_matches[seqname]:
                has_overlap = has_graph_overlap(
                    match,
                    reference_name,
                    hapIDranges,
                    hvcf_bed,
                    bedtools_path=bedtools_path,
                    coverage=min_coverage_range/100)
                if has_overlap:
                    pending_seqnames.discard(seqname)
                    break

        # clean up temp files
        os.remove(g_gff_filename)
        os.remove(g_fasta_filename)
        
    return gmap_matches

# %%
def get_overlap_ranges_pangenome(gmap_match,hapIDranges,genomes,bedfile,bed_folder_path,
                                coverage=0.75,mult_mappings='No',all_graph_matches=False,
                                aligner_tool='gmap',
                                bedtools_path='bedtools',grep_path='grep',
                                agc_path='agc', agc_db_path='', 
                                gmap_path='gmap', minimap_path='minimap',
                                ranked_genomes=None,
                                min_identity=0.0,
                                verbose=False):
    """Retrieves PHG keys for ranges overlapping gmap match in 1st matched pangenome assembly.
    BED file is usually a .h.bed file with sorted ranges extracted from PHG .h.vcf.gz files.
    Passed coverage is used to intersect ranges and match. Overlap does not consider strandness.
    Note: If a sequence is more than once mapped in a genome, only the 1st match is used.
    Note: agc & gmap only used when all_graph_matches=True to confirm range matches. # Now this should not be true
    Returns: string with matched coords in TSV format.
    Column order in TSV: ref_chr, ref_start, ref_end, ref_strand (. if absent in ref), 
    match_genome, match_chr, match_start, match_end, match_strand, 
    match_identity,match_coverage,other_matches (Yes/No),graph_ranges."""

    keys = {}
    match_tsv = ''
    graph_keys = []
    aligned_ranges = '.'
    best_match = ""
    best_num_ranges = 0
    best_ref_coords = None
    best_range_width = 0
    
    # Clean up path to avoid double slashes
    # Alredy happened to me in the past :')
    bed_folder_path = bed_folder_path.rstrip('/')
    
    chrom = gmap_match['chrom']
    genome = gmap_match['genome']
    start = gmap_match['start']
    end = gmap_match['end']
    strand = gmap_match['strand']
    ident = gmap_match['ident']
    cover = gmap_match['cover']

    if verbose == True:
        print(f"# Checking match for {chrom}:{start}-{end} at {bedfile}")

    # prepare bedtools intersect command to find overlapping range, no strand check,
    # see also https://github.com/arq5x/bedtools2/issues/679,
    # bedfile should contain lines like this:
    # chr1H	975076	975705	+	3e9613a955ec342330fd2138f652fddc	HOR_13942	chr1H	76744	77373	35451ad1b65dd5ff4d940f914c21dbe1
    command = f"{bedtools_path} intersect -a {bedfile} -b stdin -nonamecheck -e -F {coverage} -f {coverage} -sorted "

    # BED-format interval of gmap match
    match_interval = f'{chrom}\t{start}\t{end}'

    # actually call bedtools
    try:
        result = cached_lookup_run(command,
                                shell=True,check=True,text=True,input=match_interval,
                                stdout=subprocess.PIPE,stderr=subprocess.PIPE)
                        
        intersections = result.stdout.splitlines()
        if verbose == True:
            print(f"# INFO(get_overlap_ranges_pangenome):\n# chrom\tstart\tend\tstrand\tchecksum\tgenome\tref_chr\tref_start\tref_end\tref_checksum\n{result.stdout}")


        if(len(intersections) == 0):
            match_tsv = f'.\t.\t.\t.\t{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t'
            return match_tsv + aligned_ranges

        elif len(intersections) > 1:
            print(f"# WARN(get_overlap_ranges_pangenome): > several overlaps.  Checking ranges (even if you didn't ask for) to pick most accurate reference coords.")

        # Only evaluate when: (1) add_ranges requested OR (2) multiple intersections to choose between
        should_evaluate = aligner_tool or len(intersections) > 1
        
        # If only 1 intersection and no add_ranges, just use it without evaluation
        if not should_evaluate and len(intersections) == 1:
            feature = str(intersections[0]).split("\t")
            feature[-1] = feature[-1].replace("\n", "")
            ref_chr = feature[6]
            ref_start = int(feature[7])
            ref_end = int(feature[8])
            best_ref_coords = (ref_chr, ref_start, ref_end)
            best_match = ""
        else:
            # Evaluate each bedtools result to pick the best one
            for intersection_idx, feature_str in enumerate(intersections):
                feature = str(feature_str).split("\t")
                feature[-1] = feature[-1].replace("\n", "")
                ref_chr = feature[6]
                ref_start = int(feature[7])
                ref_end = int(feature[8])
                range_width = ref_end - ref_start
                
                # Collect keys from this intersection
                graph_keys_for_this = [feature[4]]
                
                # Look up graph ranges from hapIDranges
                keys_for_ranges = {}
                for graph_key in graph_keys_for_this:
                    command = f"{grep_path} {graph_key} {hapIDranges}"
                    try:
                        result = cached_lookup_run(command,
                                        shell=True, check=True, text=True, input=match_interval,
                                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                        graph_data = result.stdout.splitlines()
                        
                        if len(graph_data) > 0:
                            for graph_line in graph_data:
                                gfeature = graph_line.split("\t")
                                gfeature[-1] = gfeature[-1].strip()
                                for c in range(0, len(genomes)):
                                    k = gfeature[c+3]
                                    if k != ".":
                                        clean_k = k[1:-1]
                                        if clean_k not in keys_for_ranges:
                                            keys_for_ranges[clean_k] = set()
                                        keys_for_ranges[clean_k].add(genomes[c])
                    except subprocess.CalledProcessError:
                        pass
                
                # Retrieve AGC ranges for this intersection
                agc_ranges = []
                for k in keys_for_ranges:
                    for key_genome in keys_for_ranges[k]:
                        range_bedfile = f"{bed_folder_path}/{key_genome}.h.bed"
                        command = f"{grep_path} {k} {range_bedfile}"
                        try:
                            result = cached_lookup_run(command,
                                            shell=True, check=True, text=True, input=match_interval,
                                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                            for b in result.stdout.splitlines():
                                bed_data = b.split("\t")
                                if len(bed_data) > 4:
                                    bstart = int(bed_data[1])
                                    bend = int(bed_data[2])
                                    block_length = bend - bstart
                                    padding = int(block_length * PADDING_PERCENT_DEFAULT)
                                    # same minimum padding as get_overlap_ranges_reference, otherwise
                                    # queries longer than short blocks (e.g. UTRs) are clipped at block ends
                                    padding = max(padding, MIN_PADDING_DEFAULT)
                                    padded_start = max(0, bstart - padding)
                                    padded_end = bend + padding
                                    padded_range = f'{bed_data[0]}@{key_genome}:{padded_start}-{padded_end}'
                                    agc_ranges.append(padded_range)
                        except subprocess.CalledProcessError:
                            pass
                
                # Evaluate this intersection
                if agc_ranges:
                    agc_ranges = sorted(set(agc_ranges))
                    agc_ranges = filter_nested_agc_ranges(agc_ranges)
                    # Always use gmap for evaluation, regardless of add_ranges setting
                    eval_aligner_tool = aligner_tool if aligner_tool else 'gmap'
                    aligned_ranges_result = align_sequence_to_ranges(agc_path, agc_db_path, gmap_path,
                                                                gmap_match['sequence'], agc_ranges,
                                                                ranked_genomes=ranked_genomes,
                                                                aligner_tool=eval_aligner_tool,
                                                                minimap_path=minimap_path,
                                                                min_identity=min_identity,
                                                                verbose=verbose)
                    
                    # Count matches 
                    num_ranges = len([x for x in aligned_ranges_result.split(';') if x.strip()]) if aligned_ranges_result.strip() else 0
                    
                    # Pick best: most matches, or wider if tied
                    if num_ranges > best_num_ranges or (num_ranges == best_num_ranges and range_width > best_range_width):
                        best_num_ranges = num_ranges
                        best_match = aligned_ranges_result
                        best_ref_coords = (ref_chr, ref_start, ref_end)
                        best_range_width = range_width
                        if verbose:
                            print(f"# INFO(get_overlap_ranges_pangenome): intersection {intersection_idx} has {num_ranges} matched ranges (width={range_width}bp)")
        
        # Use best match for output
        if best_ref_coords:
            ref_chr, ref_start, ref_end = best_ref_coords
            match_tsv = (
                f'{ref_chr}\t{ref_start}\t{ref_end}\t.\t'
                f'{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t')
        else:
            match_tsv = f'.\t.\t.\t.\t{genome}\t{chrom}\t{start}\t{end}\t{strand}\t{ident}\t{cover}\t{mult_mappings}\t'

    except subprocess.CalledProcessError as e:
        print(f'ERROR(get_overlap_ranges_pangenome): {e.cmd} failed: {e.stderr}')
    
    # Only return graph ranges if add_ranges was requested, otherwise return empty
    final_ranges = best_match if aligner_tool else '.'
    
    return match_tsv + final_ranges


# %%
# ==========================================================
# K-MER PRESORTING
# ==========================================================
def check_ropebwt_index(config, yaml_file):
    """Takes the parsed graph YAML. Returns path to the ropebwt3 FMD index (prefix.fmd) given by
    keys ropebwt_fmd, ropebwt_len and ropebwt_ssa, after checking that the index files exist.
    ropebwt3 reads prefix.fmd.len.gz (sequence names) and prefix.fmd.ssa (hit positions) next to
    the FMD, so both must be named after the FMD. Returns an error message instead of the path on failure."""
    missing_keys = [k for k in ('ropebwt_fmd', 'ropebwt_len', 'ropebwt_ssa') if not config.get(k)]
    if missing_keys:
        return None, (f"--kmer-presorting needs the ropebwt3 index of the graph in {yaml_file}, "
                      f"missing key(s): {', '.join(missing_keys)} (e.g. ropebwt_fmd: prefix.fmd, "
                      f"ropebwt_len: prefix.fmd.len.gz, ropebwt_ssa: prefix.fmd.ssa, "
                      f"from `phg rope-bwt-index`)")
    fmd_file = str(config['ropebwt_fmd'])
    for key, ext in (('ropebwt_fmd', ''), ('ropebwt_len', '.len.gz'), ('ropebwt_ssa', '.ssa')):
        path = str(config[key])
        if not os.path.isfile(path):
            return None, f"cannot find ropebwt3 index file {path} ({key} in {yaml_file})"
        if ext and os.path.realpath(path) != os.path.realpath(fmd_file + ext):
            return None, (f"{key} must be the {ext} file of ropebwt_fmd ({fmd_file}{ext}), "
                          f"found {path} in {yaml_file}")
    return fmd_file, ''


def run_ropebwt3_kmers(ropebwt3_path, fmd_file, seqnames, sequences,
                       kmer_size=KMER_SIZE_DEFAULT, kmer_step=KMER_STEP_DEFAULT,
                       max_hits=KMER_MAX_HITS_DEFAULT, cores=4, temp_path='/tmp/',
                       verbose=False):
    """Splits each query in overlapping k-mers (size kmer_size, every kmer_step bases)
    and looks up each k-mer as an exact match in the FMD with ropebwt3 mem (-M, -l kmer_size).
    Unlike MEMs of the whole query, every k-mer is looked up independently, so a genome
    with a few SNPs still shares most k-mers and gets a graded score.
    K-mers with N, without hits or with more than max_hits hits (repetitive) are ignored.
    Each distinct k-mer (canonical: k-mer or its reverse complement, as the FMD holds both
    strands) is looked up once, even if it occurs in several queries or positions.
    Returns two dictionaries with query names as keys:
    i) lists of informative k-mers, each a tuple (qstart, qend, [hapIDs]),
    ii) k-mer counts: total, with_N, no_hit, repetitive, informative."""

    kmers = {seqname: [] for seqname in seqnames}
    stats = {seqname: dict(total=0, with_N=0, no_hit=0, repetitive=0, informative=0)
             for seqname in seqnames}

    # 1) distinct canonical k-mers, each with the (query, position) pairs where it occurs
    revcomp = str.maketrans('ACGT', 'TGCA')
    kmer_ids = {}     # canonical k-mer -> index
    occurrences = []  # index -> [(seqname, qstart), ...]
    for seqname in seqnames:
        seq = re.sub(r'\s+', '', sequences[seqname]).upper()
        for pos in range(0, len(seq) - kmer_size + 1, kmer_step):
            kmer = seq[pos:pos + kmer_size]
            stats[seqname]['total'] += 1
            if any(base not in 'ACGT' for base in kmer):
                stats[seqname]['with_N'] += 1
                continue
            rc = kmer.translate(revcomp)[::-1]
            canonical = kmer if kmer <= rc else rc
            idx = kmer_ids.get(canonical)
            if idx is None:
                idx = kmer_ids[canonical] = len(occurrences)
                occurrences.append([])
            occurrences[idx].append((seqname, pos))

    temp_file = tempfile.NamedTemporaryFile(mode='w', prefix='kmers.', suffix='.fa',
                                            dir=temp_path, delete=False)
    with temp_file:
        for canonical, idx in kmer_ids.items():
            temp_file.write(f">{idx}\n{canonical}\n")

    command = [ropebwt3_path, 'mem', '-M', '-t', str(cores),
               '-l', str(kmer_size), '-p', str(max_hits), fmd_file, temp_file.name]
    if verbose:
        n_total = sum(st['total'] for st in stats.values())
        print(f"# INFO(run_ropebwt3_kmers): {n_total} {kmer_size}-mers (step {kmer_step}) "
              f"from {len(seqnames)} sequences, {len(kmer_ids)} distinct looked up")
        print(f"# INFO(run_ropebwt3_kmers): {' '.join(command)}")

    # 2) exact lookup of all k-mers in one call
    t0 = time.time()
    try:
        result = subprocess.run(command, check=True, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    finally:
        os.remove(temp_file.name)
    if verbose:
        print(f"# INFO(run_ropebwt3_kmers): ropebwt3 finished in {time.time() - t0:.1f}s, "
              f"{len(result.stdout.splitlines())} k-mers with hits")

    # line format: qname qstart qend interval_size n_reported hapID:strand:pos ...
    found = {seqname: 0 for seqname in seqnames}
    for line in result.stdout.splitlines():
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 5:
            continue
        interval_size, n_reported = int(cols[3]), int(cols[4])
        repetitive = interval_size > n_reported or len(cols) < 6
        hap_ids = None if repetitive else [hit.split(':')[0] for hit in cols[5:]]
        for seqname, qstart in occurrences[int(cols[0])]:
            found[seqname] += 1
            if repetitive:
                stats[seqname]['repetitive'] += 1
                continue
            kmers[seqname].append((qstart, qstart + kmer_size, hap_ids))
            stats[seqname]['informative'] += 1
    for seqname in seqnames:
        kmers[seqname].sort(key=lambda x: x[0])

    for seqname in seqnames:
        st = stats[seqname]
        st['no_hit'] = st['total'] - st['with_N'] - found[seqname]
        if verbose:
            print(f"# INFO(run_ropebwt3_kmers): {seqname} {st['total']} k-mers: "
                  f"{st['informative']} informative, {st['no_hit']} without hits, "
                  f"{st['repetitive']} repetitive (>{max_hits} hits), {st['with_N']} with N")

    return kmers, stats


def run_ropebwt3_mem(ropebwt3_path, fmd_file, seqnames, fasta_filename,
                     min_mem=KMER_SIZE_DEFAULT, max_hits=KMER_MAX_HITS_DEFAULT,
                     cores=4, verbose=False):
    """Runs ropebwt3 mem with the FMD memory-mapped (-M) on whole queries (--kmer_mode mem).
    Only maximal exact matches (MEMs, at least min_mem long) are reported, so a genome whose
    match is contained in a longer match of another genome gets no hit there. Faster than
    kmer mode, but scores of genomes other than the best ones are less informative.
    MEMs with more than max_hits hits are skipped as repetitive.
    Returns two dictionaries with query names as keys:
    i) lists of MEMs, each a tuple (qstart, qend, [hapIDs]),
    ii) MEM counts: total, repetitive, informative."""

    mems = {seqname: [] for seqname in seqnames}
    stats = {seqname: dict(total=0, repetitive=0, informative=0) for seqname in seqnames}
    command = [ropebwt3_path, 'mem', '-M', '-t', str(cores),
               '-l', str(min_mem), '-p', str(max_hits), fmd_file, fasta_filename]
    if verbose:
        print(f"# INFO(run_ropebwt3_mem): {' '.join(command)}")

    t0 = time.time()
    result = subprocess.run(command, check=True, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if verbose:
        print(f"# INFO(run_ropebwt3_mem): ropebwt3 finished in {time.time() - t0:.1f}s, "
              f"{len(result.stdout.splitlines())} MEM lines")

    # line format: qname qstart qend interval_size n_reported hapID:strand:pos ...
    for line in result.stdout.splitlines():
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 5 or cols[0] not in stats:
            continue
        qname = cols[0]
        qstart, qend = int(cols[1]), int(cols[2])
        interval_size, n_reported = int(cols[3]), int(cols[4])
        stats[qname]['total'] += 1
        if interval_size > n_reported or len(cols) < 6:
            stats[qname]['repetitive'] += 1
            if verbose:
                print(f"# INFO(run_ropebwt3_mem): {qname} MEM [{qstart},{qend}) len={qend - qstart} "
                      f"hits={interval_size} > max_hits {max_hits}: skipped as repetitive")
            continue
        hap_ids = [hit.split(':')[0] for hit in cols[5:]]
        mems[qname].append((qstart, qend, hap_ids))
        stats[qname]['informative'] += 1

    if verbose:
        for qname in seqnames:
            st = stats[qname]
            print(f"# INFO(run_ropebwt3_mem): {qname} {st['total']} MEMs: {st['informative']} kept, "
                  f"{st['repetitive']} skipped as repetitive")

    return mems, stats


def hap_ids_to_genomes(hap_table_file, hap_ids, verbose=False):
    """Streams hapIDtable (hapID<TAB>genome1,genome2,...) and returns dictionary
    with the genomes of each passed hapID. Only requested hapIDs are kept in memory."""

    hap2genomes = {}
    with open(hap_table_file) as hap:
        for line in hap:
            cols = line.rstrip('\n').split('\t')
            if len(cols) > 1 and cols[0] in hap_ids:
                hap2genomes[cols[0]] = cols[1].split(',')

    if verbose:
        missing = sorted(set(hap_ids) - set(hap2genomes))
        print(f"# INFO(hap_ids_to_genomes): {len(hap_ids)} hapIDs in k-mer hits, "
              f"{len(hap2genomes)} found in {hap_table_file}, {len(missing)} missing")
        if missing:
            print(f"# INFO(hap_ids_to_genomes): missing hapIDs: {','.join(missing)}")
    return hap2genomes


def covered_bases(intervals):
    """Returns number of bases in the union of half-open intervals [start,end)."""
    total = 0
    cur_start, cur_end = None, None
    for start, end in sorted(intervals):
        if cur_end is None or start > cur_end:
            if cur_end is not None:
                total += cur_end - cur_start
            cur_start, cur_end = start, end
        else:
            cur_end = max(cur_end, end)
    if cur_end is not None:
        total += cur_end - cur_start
    return total


def kmer_profile_genomes(hits, hap2genomes, genomes, mode=KMER_MODE_DEFAULT):
    """Takes list of hits (qstart, qend, [hapIDs]) of a query, k-mers or MEMs.
    Returns dictionary with genome names as keys and scores as values:
    mode kmer: number of query k-mers found in haplotypes of that genome (each k-mer
    counted once per genome, even if it hits several haplotypes or copies);
    mode mem: number of query bases covered by MEMs to haplotypes of that genome.
    Restricted to passed genomes."""

    allowed = set(genomes)
    intervals = {}
    for qstart, qend, hap_ids in hits:
        hit_genomes = set()
        for hap_id in hap_ids:
            for g in hap2genomes.get(hap_id, []):
                if g in allowed:
                    hit_genomes.add(g)
        for g in hit_genomes:
            intervals.setdefault(g, []).append((qstart, qend))

    if mode == 'mem':
        return {g: covered_bases(iv) for g, iv in intervals.items()}
    return {g: len(iv) for g, iv in intervals.items()}


def sort_genomes_by_kmer_profile(profile, base_order, reference_name=''):
    """Sorts genomes by k-mer support (max to min). Ties are broken by base_order
    (genomes sorted by number of ranges), with the reference always first in a tie."""
    rank = {g: i for i, g in enumerate(base_order)}
    return sorted(base_order,
                  key=lambda g: (-profile.get(g, 0), g != reference_name, rank[g]))


def print_kmer_profile(seqname, query_len, hits, stats, hap2genomes, profile, order, base_order,
                       reference_name='', mode=KMER_MODE_DEFAULT):
    """Prints, for verbose output, the k-mer/MEM hits of a query with their haplotypes and genomes,
    and the complete order of genomes with scores (shared k-mers or bp covered by MEMs),
    % of query, base rank and ties."""

    if mode == 'mem':
        denom = query_len
        print(f"\n# INFO(kmer_profile): {seqname} length={query_len} MEMs={stats['total']} "
              f"kept={stats['informative']} repetitive={stats['repetitive']}")
        for qstart, qend, hap_ids in sorted(hits):
            genomes = sorted({g for h in hap_ids for g in hap2genomes.get(h, ['?'])})
            print(f"# INFO(kmer_profile):   MEM [{qstart},{qend}) len={qend - qstart} "
                  f"hits={len(hap_ids)} hapIDs={len(set(hap_ids))} genomes={','.join(genomes)}")
        score_label = 'bp covered by MEMs, % query'
    else:
        denom = stats['total']
        print(f"\n# INFO(kmer_profile): {seqname} length={query_len} k-mers={stats['total']} "
              f"informative={stats['informative']} no_hit={stats['no_hit']} "
              f"repetitive={stats['repetitive']} with_N={stats['with_N']}")
        score_label = 'shared k-mers, % query k-mers'

    hap_scores = {}
    for qstart, qend, hap_ids in hits:
        for h in set(hap_ids):
            hap_scores.setdefault(h, []).append((qstart, qend))
    hap_scores = {h: covered_bases(iv) if mode == 'mem' else len(iv) for h, iv in hap_scores.items()}
    print(f"# INFO(kmer_profile): {seqname} {len(hap_scores)} hapIDs hit "
          f"(hapID, {score_label}, genomes):")
    for h, n in sorted(hap_scores.items(), key=lambda x: (-x[1], x[0])):
        pct = 100.0 * n / denom if denom else 0.0
        print(f"# INFO(kmer_profile):   {h}\t{n}\t{pct:.1f}%\t"
              f"{','.join(sorted(hap2genomes.get(h, ['?'])))}")

    base_rank = {g: i + 1 for i, g in enumerate(base_order)}

    print(f"# INFO(kmer_profile): {seqname} genome order "
          f"(rank, genome, {score_label}, rank by ranges):")
    for i, g in enumerate(order, 1):
        n = profile.get(g, 0)
        pct = 100.0 * n / denom if denom else 0.0
        ref = ' (reference)' if g == reference_name else ''
        print(f"# INFO(kmer_profile):   {i:3d} {g}{ref}\t{n}\t{pct:.1f}%\t"
              f"{base_rank[g]}")


def run_gmap_genomes_kmer(pangenome_genomes, kmer_settings,
                          gmap_path, gmap_db, fasta_filename,
                          min_identity, min_coverage,
                          cores=4, prefix='temp', path='/tmp/',
                          genomic=False,
                          reference_name='', hapIDranges='', hvcf_bed='',
                          bedtools_path='bedtools', min_coverage_range=75.0,
                          verbose=False):
    """Like run_gmap_genomes, but each query follows its own genome order from k-mer presorting.
    Works in rounds: in each round every pending query is grouped with the next genome
    in its own order and each group is GMAPped in one batch (run_gmap_genomes with a single
    genome). A query stops once one of its matches overlaps graph ranges.
    Falls back to run_gmap_genomes with the default order if ropebwt3 fails.
    Returns dictionary with GMAP matches with sequence names as keys."""

    seqnames, sequences = parse_fasta_file(fasta_filename)

    # 1) k-mer profile of each query against graph haplotypes
    mode = kmer_settings.get('mode', KMER_MODE_DEFAULT)
    t0 = time.time()
    try:
        if mode == 'mem':
            kmers, kstats = run_ropebwt3_mem(kmer_settings['ropebwt3'], kmer_settings['fmd'],
                                             seqnames, fasta_filename,
                                             min_mem=kmer_settings['kmer_size'],
                                             max_hits=kmer_settings['max_hits'],
                                             cores=cores, verbose=verbose)
        else:
            kmers, kstats = run_ropebwt3_kmers(kmer_settings['ropebwt3'], kmer_settings['fmd'],
                                               seqnames, sequences,
                                               kmer_size=kmer_settings['kmer_size'],
                                               kmer_step=kmer_settings['kmer_step'],
                                               max_hits=kmer_settings['max_hits'],
                                               cores=cores, temp_path=path, verbose=verbose)
    except (subprocess.CalledProcessError, OSError) as e:
        stderr = getattr(e, 'stderr', '') or str(e)
        print(f"# WARN(kmer_presorting): ropebwt3 failed, using default genome order: {stderr.strip()}")
        return run_gmap_genomes(pangenome_genomes, gmap_path, gmap_db, fasta_filename,
                                min_identity, min_coverage, cores, prefix, path, genomic,
                                reference_name, hapIDranges, hvcf_bed, bedtools_path,
                                min_coverage_range, verbose=verbose)

    hap_ids = {h for qkmers in kmers.values() for _, _, hs in qkmers for h in hs}
    hap2genomes = hap_ids_to_genomes(kmer_settings['hapIDtable'], hap_ids, verbose=verbose)
    missing = len(hap_ids) - len(hap2genomes)
    if hap_ids and missing > 0.05 * len(hap_ids):
        print(f"# WARN(kmer_presorting): {missing}/{len(hap_ids)} hapIDs in k-mer hits are not "
              f"in hapIDtable, is the index built from this graph?")

    seq_orders = {}
    for seqname in seqnames:
        seq_kmers = kmers.get(seqname, [])
        profile = kmer_profile_genomes(seq_kmers, hap2genomes, pangenome_genomes, mode=mode)
        full_order = sort_genomes_by_kmer_profile(profile, pangenome_genomes, reference_name)
        order = full_order
        seq_orders[seqname] = order

        if verbose:
            # all genomes, with details
            query_len = len(re.sub(r'\s+', '', sequences[seqname]))
            print_kmer_profile(seqname, query_len, seq_kmers, kstats[seqname], hap2genomes,
                               profile, full_order,
                               pangenome_genomes, reference_name, mode=mode)
        else:
            top = ','.join(f"{g}:{profile.get(g, 0)}" for g in order[:5])
            if mode == 'mem':
                query_len = len(re.sub(r'\s+', '', sequences[seqname]))
                print(f"# kmer_order {seqname} (bp covered by MEMs of {query_len}, top 5): {top}")
            else:
                print(f"# kmer_order {seqname} (shared k-mers of {kstats[seqname]['total']}, top 5): {top}")

        if not seq_kmers:
            print(f"# WARN(kmer_presorting): {seqname} has no informative {'MEMs' if mode == 'mem' else 'k-mers'}, "
                  "default genome order is used")

    print(f"\n# kmer_presorting time: {time.time() - t0:.1f}s for {len(seqnames)} sequences\n")

    # 2) GMAP in rounds, each query following its own genome order
    gmap_matches = {seqname: [] for seqname in seqnames}
    pending = list(seqnames)
    next_idx = {seqname: 0 for seqname in seqnames}
    base_rank = {g: i for i, g in enumerate(pangenome_genomes)}
    gmap_calls = 0
    round_num = 0

    while pending:
        groups = {}
        for seqname in pending:
            if next_idx[seqname] < len(seq_orders[seqname]):
                genome = seq_orders[seqname][next_idx[seqname]]
                next_idx[seqname] += 1
                groups.setdefault(genome, []).append(seqname)
        if not groups:
            break

        round_num += 1
        if verbose:
            print(f"\n# INFO(kmer_presorting): GMAP round {round_num}, {len(pending)} pending "
                  f"sequences in {len(groups)} genome batch(es):")
            for genome in sorted(groups, key=base_rank.get):
                print(f"# INFO(kmer_presorting):   {genome} <- {','.join(groups[genome])}")

        resolved = set()
        for genome in sorted(groups, key=base_rank.get):
            g_seqnames = groups[genome]
            g_fasta = write_temp_fasta_file(
                g_seqnames, {s: sequences[s] for s in g_seqnames},
                prefix_string=f"{prefix}.kmer.", temp_path=path)
            try:
                g_matches = run_gmap_genomes(
                    [genome], gmap_path, gmap_db, g_fasta,
                    min_identity, min_coverage, cores, prefix, path, genomic,
                    reference_name, hapIDranges, hvcf_bed, bedtools_path,
                    min_coverage_range, verbose=verbose)
            finally:
                os.remove(g_fasta)
            gmap_calls += 1

            for seqname, matches in g_matches.items():
                gmap_matches[seqname].extend(matches)
                in_graph = None
                for match in matches:
                    if has_graph_overlap(match, reference_name, hapIDranges, hvcf_bed,
                                         bedtools_path=bedtools_path,
                                         coverage=min_coverage_range / 100):
                        resolved.add(seqname)
                        in_graph = match
                        break

                if verbose:
                    if in_graph:
                        print(f"# INFO(kmer_presorting): {seqname} round {round_num} {genome}: "
                              f"{len(matches)} match(es), in graph at {in_graph['chrom']}:"
                              f"{in_graph['start']}-{in_graph['end']}({in_graph['strand']}) "
                              f"ident={in_graph['ident']} cover={in_graph['cover']} -> done")
                    elif matches:
                        print(f"# INFO(kmer_presorting): {seqname} round {round_num} {genome}: "
                              f"{len(matches)} match(es), none overlaps graph ranges -> next genome")
                    else:
                        print(f"# INFO(kmer_presorting): {seqname} round {round_num} {genome}: "
                              f"no match passing --minident/--mincover -> next genome")

        pending = [s for s in pending
                   if s not in resolved and next_idx[s] < len(seq_orders[s])]

    if verbose:
        unresolved = [s for s in seqnames if not gmap_matches[s]]
        print(f"\n# INFO(kmer_presorting): {gmap_calls} GMAP batch calls in {round_num} round(s)")
        for seqname in seqnames:
            genomes_tried = seq_orders[seqname][:next_idx[seqname]]
            print(f"# INFO(kmer_presorting):   {seqname}: {len(genomes_tried)} genome(s) GMAPped "
                  f"({','.join(genomes_tried)}), {len(gmap_matches[seqname])} match(es)")
        if unresolved:
            print(f"# INFO(kmer_presorting): no GMAP match for {','.join(unresolved)}")

    return gmap_matches


# %%
# ==========================================================
# REFERENCE REFINEMENT
# ==========================================================
def refine_reference_coords(sequence, ref_chr, ref_start, ref_end, reference_name,
                            agc_path, agc_db_path, minimap_path,
                            min_identity, min_coverage,
                            genomic=False, temp_path='/tmp/', verbose=False):
    """Aligns query to the reference haplotype of a graph range to get exact coordinates.
    The range (BED, 0-based start) is padded, cut from AGC and aligned with minimap2
    (-x splice, or -x asm20 for genomic queries). The best alignment must reach
    min identity and coverage (%), as GMAP matches do.
    Returns tuple (start, end, strand) with 1-based reference coordinates, or None."""

    padding = max(int((ref_end - ref_start) * PADDING_PERCENT_DEFAULT), MIN_PADDING_DEFAULT)
    agc_start = max(0, ref_start - padding)
    agc_end = ref_end + padding
    agc_range = f"{ref_chr}@{reference_name}:{agc_start}-{agc_end}"
    sequence = re.sub(r'\s+', '', sequence)

    result = subprocess.run([agc_path, 'getctg', '-p', agc_db_path, agc_range],
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    if result.returncode != 0 or not result.stdout.startswith('>'):
        if verbose:
            print(f"# WARN(refine_reference_coords): agc failed for {agc_range}")
        return None
    range_seq = ''.join(result.stdout.splitlines()[1:])

    ref_fa = write_temp_fasta_file(['range'], {'range': range_seq},
                                   prefix_string='refine.ref.', temp_path=temp_path)
    qry_fa = write_temp_fasta_file(['query'], {'query': sequence},
                                   prefix_string='refine.qry.', temp_path=temp_path)
    preset = 'asm20' if genomic else 'splice'
    try:
        result = subprocess.run([minimap_path, '-c', '-x', preset, ref_fa, qry_fa],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    finally:
        os.remove(ref_fa)
        os.remove(qry_fa)

    # PAF: qname qlen qstart qend strand tname tlen tstart tend matches block_len mapq
    best = None
    for line in result.stdout.splitlines():
        cols = line.split('\t')
        if len(cols) < 12:
            continue
        qlen, qstart, qend = int(cols[1]), int(cols[2]), int(cols[3])
        tstart, tend = int(cols[7]), int(cols[8])
        matches, block_len = int(cols[9]), int(cols[10])
        cover = 100.0 * (qend - qstart) / qlen
        ident = 100.0 * matches / block_len if block_len else 0.0
        if cover < min_coverage or ident < min_identity:
            continue
        if best is None or matches > best[0]:
            # agc range start is 0-based, PAF target coords are 0-based half-open
            best = (matches, agc_start + tstart + 1, agc_start + tend, cols[4], ident, cover)

    if best is None:
        if verbose:
            print(f"# INFO(refine_reference_coords): no alignment passing filters in {agc_range}, keep range bounds")
        return None
    if verbose:
        print(f"# INFO(refine_reference_coords): {agc_range} -> {ref_chr}:{best[1]}-{best[2]}"
              f"({best[3]}) ident={best[4]:.1f} cover={best[5]:.1f}")
    return best[1], best[2], best[3]


# %%
def main():

    parser = argparse.ArgumentParser(
        description="Map sequences within pangenome graph, returns 1-based coordinates.\n",
        epilog=f"Version: {__version__} {__versiondate__}\n"+
            "Citation: see https://github.com/eead-csic-compbio/barleygraph\n",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument(
        "fasta_file",
        help="path to FASTA file with sequences to map (required)"
    )

    parser.add_argument(
        "--graph_yaml",
        default="graph.yaml",
        help="path to YAML file with pangenome config, dafault: graph.yaml"
    )

    parser.add_argument(
        "--tmp_path",
        default='/tmp/',
        help="path to writable folder for temporary files, default: /tmp"
    )

    parser.add_argument(
        "--bedtools_exe",
        default='bedtools',
        help="path to bedtools executable, default: bedtools"
    )

    parser.add_argument(
        "--agc_exe",
        default='agc',
        help=f"path to agc executable, default: agc"
    )

    parser.add_argument(
        "--minimap_exe",
        default='minimap2',
        help=f"path to minimap executable, default: minimap2"
    )

    parser.add_argument(
        "--cor", 
        default=4, 
        help="number of cores for gmap, default: 4"
    )

    parser.add_argument(
        "--minident",
        default=98.0,
        help="min %%identity of gmap matches, default: 98.0"
    )

    parser.add_argument(
        "--mincover",
        default=95.0,
        help="min %%coverage of gmap matches, default: 95.0"
    )

    parser.add_argument(
        "--mincover_range",
        default=75.0,
        help="min %%coverage of gmap matches and pangenome ranges, default: 75.0"
    ) 

    parser.add_argument(
        "--single_genome",
        default='',
        help="selected genome to be scanned with GMAP, must be part of graph, default: all genomes. Note that --add_ranges may not work properly with this option.",
    )   # If used together with add_ranges a warning is printed

    parser.add_argument(
        '--verb', 
        action='store_true', 
        help='Increase verbosity in output'
    )
    
    parser.add_argument(
        '--genomic', 
        action='store_true', 
        help='Input sequences are genomic, turn off splicing'
    )
    
    parser.add_argument('--add_ranges', 
        type=str,
        choices=['gmap', 'minimap', 'both'],
        help='Add all pangenome ranges matching input sequences using specified tool (gmap, minimap, or both)'
    )
    
    parser.add_argument('--force_ranges',
        action='store_true',
        help='When no graph overlap is found, search across all genomes using gmap to find ranges'
    )

    parser.add_argument('--kmer-presorting', '--kmer_presorting',
        dest='kmer_presorting', action='store_true',
        help='before GMAP, sort genomes for each query by k-mer similarity, using the ropebwt3 index '
             'of graph haplotypes (`phg rope-bwt-index`) given in the graph YAML with keys '
             'ropebwt_fmd (prefix.fmd), ropebwt_len (prefix.fmd.len.gz) and ropebwt_ssa (prefix.fmd.ssa), default: off'
    )

    parser.add_argument('--ropebwt3_exe',
        default='ropebwt3',
        help='path to ropebwt3 executable, default: ropebwt3 in your PATH'
    )

    parser.add_argument('--kmer_mode',
        choices=['kmer', 'mem'], default=None,
        help='only with --kmer-presorting: kmer scores genomes by shared sliding k-mers of the query '
             '(graded scores, slower); mem by bp covered by maximal exact matches of the whole query '
             '(faster; only the genomes with the best, longest exact matches are scored, all other '
             f'genomes keep the default order), default: {KMER_MODE_DEFAULT}'
    )

    parser.add_argument('--kmer_step',
        type=int, default=KMER_STEP_DEFAULT,
        help=f'kmer mode only: the query is cut into {KMER_SIZE_DEFAULT}-mers starting every STEP bp '
             f'(1 = every position), so a query of length L gives ~L/STEP k-mers, each one index lookup. '
             f'Keep 1 for genes/cDNAs; use 5-20 for long genomic queries (tens-hundreds of kb) '
             f'to run faster with a sampled score, default: {KMER_STEP_DEFAULT}'
    )

    parser.add_argument('--kmer_max_hits',
        type=int, default=KMER_MAX_HITS_DEFAULT,
        help=f'k-mers with more hits are ignored as repetitive (ropebwt3 mem -p), default: {KMER_MAX_HITS_DEFAULT}'
    )

    parser.add_argument('--no_ref_refine',
        action='store_true',
        help='only with --kmer-presorting or --single_genome: for matches in non-reference genomes report bounds of the '
             'reference range, instead of exact coordinates from aligning the query to the reference '
             'haplotype of that range (minimap2)'
    )

    args = parser.parse_args()

    # Sequential execution for now, parallelization could be implemented later if needed
    process_sequences_serial(args)


def process_sequences_serial(args):
    """Main processing logic for sequences (called by main or parallel workers)"""
    
    grep_exe = 'grep' # supposed to be available in PATH
    
    # required params
    fasta_file = args.fasta_file

    # parse graph YAML file
    chr_syns = {}
    try:
        f = open(args.graph_yaml, "r")
    except FileNotFoundError:
        print(f'# ERROR: cannot read file {args.graph_yaml}, please correct --graph_yaml')
        sys.exit(-1)
    else:
        with f:        
            config = yaml.load(f, Loader=yaml.FullLoader)

            hvcf_bed = config['hvcf_bed']
            agc_db = config['agc_assemblies']            
            gmap_db = config['gmap_db']
            reference_name = config['reference_name']
            hapIDtable  = config['hapIDtable']
            hapIDranges = config['hapIDranges']
            gmap_exe = config['gmap_exe']

            if 'chr_syns' in config:
                # if chr_syns is present, it is a dictionary with chromosome synonyms
                # e.g. {'chr1H': 'chr1H_LR890096.1', 'chr2H': 'chr2H_LR890097.1', ...}
                chr_syns = config['chr_syns']

    # get other optional params
    bedtools_exe  = args.bedtools_exe
    agc_exe       = args.agc_exe
    minimap_exe   = args.minimap_exe
    ncores        = int(args.cor)
    min_identity  = float(args.minident)
    min_coverage  = float(args.mincover)
    min_coverage_range = float(args.mincover_range)
    temp_path     = args.tmp_path
    verbose_out   = args.verb
    genomic       = args.genomic

    # Logic for add_ranges
    aligner_tool  = args.add_ranges
    do_add_ranges = (aligner_tool is not None)
    force_ranges  = args.force_ranges
    
    single_genome = args.single_genome

    # reference refinement only makes sense with k-mer presorting or --single_genome: otherwise
    # the reference is the first genome scanned by GMAP and its matches already have exact coordinates
    refine_applies = bool(args.kmer_presorting) or single_genome != ''
    ref_refine = refine_applies and not args.no_ref_refine
    if args.no_ref_refine and not refine_applies:
        print("# WARNING: --no_ref_refine has no effect without --kmer-presorting or --single_genome")

    if args.kmer_mode is not None and not args.kmer_presorting:
        print("# WARNING: --kmer_mode has no effect without --kmer-presorting")
    kmer_mode = args.kmer_mode or KMER_MODE_DEFAULT

    kmer_settings = None
    if args.kmer_presorting:
        fmd_file, error = check_ropebwt_index(config, args.graph_yaml)
        if fmd_file is None:
            print(f"# ERROR: {error}")
            sys.exit(-3)

        # ropebwt3 from user's PATH unless passed with --ropebwt3_exe
        ropebwt3_exe = shutil.which(args.ropebwt3_exe)
        if ropebwt3_exe is None:
            print(f"# ERROR: cannot find ropebwt3 executable '{args.ropebwt3_exe}', "
                  "add it to your PATH or pass it with --ropebwt3_exe")
            sys.exit(-4)

        if args.kmer_step < 1:
            print(f"# ERROR: --kmer_step must be >= 1")
            sys.exit(-5)

        kmer_settings = {
            'fmd': fmd_file,
            'ropebwt3': ropebwt3_exe,
            'hapIDtable': hapIDtable,
            'mode': kmer_mode,
            'kmer_size': KMER_SIZE_DEFAULT,
            'kmer_step': args.kmer_step,
            'max_hits': args.kmer_max_hits,
        }

    ######################################################

    gmap_version = check_gmap_version(gmap_exe)

    print(f"# version: {__version__} {__versiondate__}")
    print(f"# GMAP version: {gmap_version}")
    print(f"# config_file: {args.graph_yaml}")
    print(f"# fasta_file: {fasta_file}")
    print(f"# minimum identity %: {min_identity}")
    print(f"# minimum coverage %: {min_coverage}")
    print(f"# minimum coverage range %: {min_coverage_range}")
    print(f"# add_ranges: {do_add_ranges} (Tool: {aligner_tool if do_add_ranges else 'None'})")
    print(f"# force_ranges: {force_ranges}")
    print(f"# genomic: {genomic}")
    if kmer_settings:
        mode_desc = (f"mode mem, min MEM {KMER_SIZE_DEFAULT}" if kmer_mode == 'mem'
                     else f"mode kmer, k={KMER_SIZE_DEFAULT}, step {args.kmer_step}")
        print(f"# kmer_presorting: {kmer_settings['fmd']} ({mode_desc}, "
              f"max hits {args.kmer_max_hits})")
        print(f"# ropebwt3: {kmer_settings['ropebwt3']}")
    else:
        print(f"# kmer_presorting: False")
    if refine_applies:
        print(f"# ref_refine: {ref_refine}")
    print("# citation: Sarria J et al (2026) bioRxiv 2026.08.06.741139; doi: https://doi.org/10.64898/2026.08.06.741139");

    if single_genome != '' and do_add_ranges:
        print(f"# WARNING: --add_ranges may not work properly when --single_genome is used")
        print(f"# because only ranges with exactly same haplotype are considered, not surfing through whole pangenome\n")

    # order of genes to be hierarchically scanned with GMAP
    ranked_pangenome_genomes = sort_genomes_by_range_number(
        hapIDtable, 
        verbose=verbose_out) 

    if single_genome == '':
        print(f"# ranked pangenome genomes: {', '.join(ranked_pangenome_genomes)}\n")    
    elif single_genome in ranked_pangenome_genomes: 
        ranked_pangenome_genomes = [ single_genome ]
        print(f"# single genome to be scanned with GMAP: {single_genome}\n") 

    # check GMAP indices are in place
    for genome in ranked_pangenome_genomes:
        gmap_index_file = f"{gmap_db}/{genome}/{genome}.ref153positions"        
        if not os.path.isfile(gmap_index_file):
            print(f"# ERROR: missing GMAP index for {genome}, please index")
            sys.exit(-2)

    graph_pangenome_genomes = genomes_from_graph(hapIDranges)   
    
    # define prefix for temp & output files
    temp_prefix = uuid.uuid4().hex
        
    # match all sequences, each with its own genome order if k-mer presorting is on
    if kmer_settings and len(ranked_pangenome_genomes) > 1:
        gmap_matches = run_gmap_genomes_kmer(
            ranked_pangenome_genomes, kmer_settings,
            gmap_exe, gmap_db,
            fasta_file,
            min_identity, min_coverage,
            ncores,
            temp_prefix, temp_path,
            genomic,
            reference_name,
            hapIDranges,
            hvcf_bed,
            bedtools_exe,
            min_coverage_range,
            verbose=verbose_out)
    else:
        # match all sequences in one batch
        gmap_matches = run_gmap_genomes(
          ranked_pangenome_genomes,
          gmap_exe, gmap_db,
          fasta_file, 
          min_identity, min_coverage,
          ncores, 
          temp_prefix, temp_path,
          genomic,
          reference_name,
          hapIDranges,
          hvcf_bed,
          bedtools_exe,
          min_coverage_range,
          verbose=verbose_out)
      
    # Track which genomes were actually gmapped (have results in gmap_matches)
    # These should NOT be re-searched by force_ranges
    genomes_already_gmapped = set()
    for seqname in gmap_matches:
        for match in gmap_matches[seqname]:
            genomes_already_gmapped.add(match['genome'])
    


    # print header
    print(f'#query\tref_chr\t\tref_start\tref_end\t\tref_strand\tgenome\t'
          'chr\tstart\tend\tstrand\tperc_ident\tperc_cover\tmultmaps\tgraph_ranges')
    
    # Store main output line for each sequence
    seq_output_lines = {}
    
    # compute graph coordinates for matched sequences
    for seqname in gmap_matches:

        genome_match_counts = {}
        for match in gmap_matches[seqname]:
            gname = match['genome']
            if gname not in genome_match_counts:
                genome_match_counts[gname] = 0
            genome_match_counts[gname] += 1

        in_graph_rows = []
        out_graph_rows = []
        in_graph_genomes = set()
        out_graph_genomes = set()

        for match in gmap_matches[seqname]:

            # multmaps refers only to the genome shown in column 6
            mult_maps = 'Yes' if genome_match_counts.get(match['genome'], 0) > 1 else 'No'

            if(match['genome'] == reference_name):

                matched_coords = get_overlap_ranges_reference(
                    match,
                    hapIDranges,
                    graph_pangenome_genomes,
                    hvcf_bed,
                    coverage=min_coverage_range/100,
                    mult_mappings=mult_maps,
                    all_graph_matches=do_add_ranges,
                    aligner_tool=aligner_tool,
                    bedtools_path=bedtools_exe,
                    grep_path=grep_exe,
                    agc_path=agc_exe,
                    agc_db_path=agc_db,
                    gmap_path=gmap_exe,
                    minimap_path=minimap_exe,
                    ranked_genomes=ranked_pangenome_genomes,
                    min_identity=min_identity,
                    verbose=verbose_out)

            else:
                matched_coords = get_overlap_ranges_pangenome(
                    match,
                    hapIDranges,
                    graph_pangenome_genomes,
                    f"{hvcf_bed}/{match['genome']}.h.bed",
                    hvcf_bed,
                    coverage=min_coverage_range/100,
                    mult_mappings=mult_maps,
                    all_graph_matches=do_add_ranges,
                    aligner_tool=aligner_tool,
                    bedtools_path=bedtools_exe,
                    grep_path=grep_exe,
                    agc_path=agc_exe,
                    agc_db_path=agc_db,
                    gmap_path=gmap_exe,
                    minimap_path=minimap_exe,
                    ranked_genomes=ranked_pangenome_genomes,
                    min_identity=min_identity,
                    verbose=verbose_out)

                # replace bounds of reference range with exact coords of query in reference
                coords = matched_coords.split("\t")
                if ref_refine and coords[0] != '.':
                    refined = refine_reference_coords(
                        match.get('sequence', ''),
                        coords[0], int(coords[1]), int(coords[2]),
                        reference_name, agc_exe, agc_db, minimap_exe,
                        min_identity, min_coverage,
                        genomic=genomic, temp_path=temp_path, verbose=verbose_out)
                    if refined:
                        coords[1], coords[2], coords[3] = str(refined[0]), str(refined[1]), refined[2]
                        matched_coords = "\t".join(coords)

            outTSV = matched_coords.split("\t")
            matched_tail = "\t".join(outTSV[1:])

            if outTSV[0] in chr_syns:
                ref_chr = chr_syns[outTSV[0]]
            else:
                ref_chr = outTSV[0]

            row = f"{seqname}\t{ref_chr}\t{matched_tail}"

            # outTSV[0] is ref_chr; dot means no overlap with graph ranges
            if outTSV[0] == '.':
                if verbose_out:
                    print(f"# INFO(process_sequences_serial): match has no graph coordinates for {seqname} in genome {match['genome']} ({match['chrom']}:{match['start']}-{match['end']} {match['strand']})")
                
                # For matches without graph overlap, output with simple chr@genome:start-end(strand) range
                simple_range = f"{match['chrom']}@{match['genome']}:{match['start']}-{match['end']}({match['strand']})"
                
                # Reconstruct row with simple range
                parts = row.split("\t")
                parts[-1] = simple_range
                row = "\t".join(parts)
                
                out_graph_rows.append(row)
                out_graph_genomes.add(match['genome'])
            else:
                in_graph_rows.append(row)
                in_graph_genomes.add(match['genome'])

        # Store main output line (prefer in_graph over out_graph)
        if len(in_graph_rows) > 0:
            seq_output_lines[seqname] = in_graph_rows[0]
        elif len(out_graph_rows) > 0:
            seq_output_lines[seqname] = out_graph_rows[0]

    # Post-processing: if force_ranges enabled, collect additional ranges with * marker
    force_ranges_results = {}  # {seqname: [range1*, range2*, ...]}
    
    if force_ranges and do_add_ranges and single_genome == '':
        # Extract all genomes that appear in graph_ranges columns of already-output lines
        genomes_in_graph_ranges = set()
        
        for seqname, output_line in seq_output_lines.items():
            parts = output_line.split("\t")
            if len(parts) > 13:  # Last column is graph_ranges
                ranges_str = parts[-1]
                if ranges_str and ranges_str != '.':
                    for range_item in ranges_str.split(';'):
                        if '@' in range_item:
                            # Extract genome from "chr4H@genome:start-end(strand)"
                            genome = range_item.split('@')[1].split(':')[0]
                            genomes_in_graph_ranges.add(genome)
        
        for seqname in gmap_matches:
            if not gmap_matches[seqname]:
                continue
            
            sequence = gmap_matches[seqname][0].get('sequence', '')
            if not sequence:
                continue
            
            force_ranges_results[seqname] = []
            
            # Case A: Handle genomes already searched by hierarchy but with no graph coordinates
            # These have matches in gmap_matches but don't appear in graph_ranges output
            already_searched_no_ranges = genomes_already_gmapped - genomes_in_graph_ranges
            
            for genome_to_check in sorted(already_searched_no_ranges):
                # Find if this genome has a match in gmap_matches for this sequence
                matching_result = None
                for match in gmap_matches[seqname]:
                    if match['genome'] == genome_to_check:
                        matching_result = match
                        break
                
                if matching_result:
                    # Try to find graph coordinates for this existing match (don't re-run gmap)
                    # This would require calling get_overlap_ranges_* functions
                    # For now, just output the basic match range with * marker
                    range_with_star = f"{matching_result['chrom']}@{genome_to_check}:{matching_result['start']}-{matching_result['end']}({matching_result['strand']})*"
                    force_ranges_results[seqname].append(range_with_star)
                    
                    if verbose_out:
                        print(f"# INFO(force_ranges): reusing match from {genome_to_check} for {seqname} (already searched, no graph coords)")
            
            # Case B: Search genomes never searched by hierarchy (not in genomes_already_gmapped)
            never_searched = set(graph_pangenome_genomes) - genomes_already_gmapped - genomes_in_graph_ranges
            
            if never_searched:
                if verbose_out:
                    print(f"# INFO(force_ranges): searching new genomes for {seqname}: {', '.join(sorted(never_searched))}")
                
                # For each never-searched genome, run gmap and add simple chr:start-end(strand)* range
                for missing_genome in sorted(never_searched):
                    try:
                        # Write temp FASTA
                        temp_fasta = os.path.join(temp_path, f"{temp_prefix}_{missing_genome}_{seqname}.fa")
                        with open(temp_fasta, 'w') as out_f:
                            out_f.write(f">{seqname}\n{sequence}\n")
                        
                        # Run gmap
                        gmap_cmd = [gmap_exe, '-d', missing_genome, '-D', gmap_db, '-f', 'gff3_gene', temp_fasta,
                                   '-n', '1', '--min-intronlength', '20', '-t', str(ncores)]
                        if genomic:
                            gmap_cmd.append('--nosplicing')
                        
                        result = subprocess.run(gmap_cmd, capture_output=True, text=True, timeout=300)
                        
                        if result.returncode == 0 and result.stdout:
                            # Parse GFF3 to extract match info
                            temp_gff = os.path.join(temp_path, f"{temp_prefix}_{missing_genome}_{seqname}.gff3")
                            with open(temp_gff, 'w') as gff_f:
                                gff_f.write(result.stdout)
                            
                            matches = valid_matches(temp_gff, missing_genome, {seqname: sequence}, min_identity, min_coverage, verbose=False)
                            
                            if matches and seqname in matches:
                                # Take first match, add range with * marker
                                m = matches[seqname][0]
                                range_with_star = f"{m['chrom']}@{missing_genome}:{m['start']}-{m['end']}({m['strand']})*"
                                force_ranges_results[seqname].append(range_with_star)
                                
                                if verbose_out:
                                    print(f"# INFO(force_ranges): found match in {missing_genome} for {seqname}")
                            
                            os.remove(temp_gff)
                    except subprocess.TimeoutExpired:
                        if verbose_out:
                            print(f"# WARN(force_ranges): gmap timeout for {missing_genome}")
                    except Exception as e:
                        if verbose_out:
                            print(f"# WARN(force_ranges): error for {missing_genome}: {e}")
                    finally:
                        try:
                            os.remove(temp_fasta)
                        except:
                            pass
    
    # Print output lines with force_ranges appended to graph_ranges column
    for seqname in seq_output_lines:
        output_line = seq_output_lines[seqname]
        
        # Append force_ranges results to graph_ranges column if any
        if seqname in force_ranges_results and force_ranges_results[seqname]:
            parts = output_line.split("\t")
            # Last column is graph_ranges
            if parts[-1] == '.':
                parts[-1] = ";".join(force_ranges_results[seqname])
            else:
                parts[-1] = parts[-1] + ";" + ";".join(force_ranges_results[seqname])
            output_line = "\t".join(parts)
        
        print(output_line)


# %%
if __name__ == "__main__":

    import argparse
    import subprocess
    import os
    from pathlib import Path
    import sys
    import re
    import tempfile
    import uuid
    import time
    import yaml
    import shutil
    from version import __version__ , __versiondate__

    start_time = time.time()
    main()
