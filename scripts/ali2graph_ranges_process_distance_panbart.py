#!/usr/bin/env python3

# Fork of ali2graph_ranges_process_distance.py to work with PanBart pangenome
# Uses a bridge file to connect the Panbart code to Horvu genomes

import argparse
import sys
import os
import re
from multiprocessing import Pool, Manager
from functools import partial
from tqdm import tqdm

# Path to the HORVU gene mapping TSV file
HORVU_MAPPING_FILE = "/agave/compbio/references/barley/panbart/panbart20.HORVU.tsv"

# Defined Genome Lists
MED13_GENOMES = [
    "MorexV3", "HOR_10892", "HOR_2830", "HOR_14121", "HOR_1168", 
    "HOR_21599", "HOR_3474", "HOR_2779", "HOR_12184", "HOR_13942", 
    "HOR_3365", "HOR_21595", "GDB_136"
]

PAN20_GENOMES = [
    "Akashinriki", "B1K-04-12", "Barke", "Chiba", "Du_Li_Huang", 
    "GoldenPromise", "Hockett", "HOR_10350", "HOR_13821", "HOR_13942", 
    "HOR_21599", "HOR_3081", "HOR_3365", "HOR_7552", "HOR_8148", 
    "HOR_9043", "Igri", "MorexV3", "OUN333", "Planet"
]

# Mapping List Name -> FASTA Header Name
GENOTYPE_ALIASES = {
    "Chiba": "ZDM02064",
    "Du_Li_Huang": "ZDM01467",
    "Planet": "RGT_Planet"
}

GRAPH_RANGE_RE = re.compile(r"([^:]+):(\d+)-(\d+)\(([+-])\)")
COORD_RANGE_RE = re.compile(r"(\d+)-(\d+)\(([+-])\)")

def parse_ranges_string(ranges_str):
    """
    Parses the semicolon-separated range string into a dictionary.
    Input: "chr7H@MorexV3:574...;chr7H@HOR_10892:572..."
    Output: {'MorexV3': 'chr7H:574...', 'HOR_10892': 'chr7H:572...', ...}
    """
    range_dict = {}
    ranges_str = ranges_str.strip()
    
    if not ranges_str or ranges_str == ".":
        return range_dict

    parts = ranges_str.split(';')
    
    for part in parts:
        if not part: continue
        try:
            if "@" in part and ":" in part:
                chrom_part, rest = part.split('@', 1)
                genome_name, coords = rest.split(':', 1)
                range_dict[genome_name] = f"{chrom_part}:{coords}"
        except ValueError:
            continue
            
    return range_dict

def normalize_name(name):
    """Removes underscores and converts to uppercase for comparison."""
    return name.replace('_', '').upper()

def load_horvu_mapping(mapping_file):
    """
    Load the TSV mapping file that converts gene names to HORVU identifiers.
    Returns a dictionary: {original_gene_name: horvu_gene_name}
    Only includes entries where the HORVU name starts with 'HORVU.MOREX'
    """
    mapping = {}
    try:
        with open(mapping_file, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) >= 2:
                    original_name = parts[0]
                    horvu_name = parts[1]
                    # Only include HORVU.MOREX entries
                    if horvu_name.startswith('HORVU.MOREX'):
                        mapping[original_name] = horvu_name
        return mapping
    except FileNotFoundError:
        print(f"Warning: HORVU mapping file not found: {mapping_file}", file=sys.stderr)
        return {}

def convert_gene_to_horvu(gene_name, horvu_mapping, verbose=False):
    """
    Convert a gene name to its HORVU equivalent using the mapping.
    Returns a tuple: (converted_name, was_found)
    If not found, returns the original gene name with was_found=False.
    Strips common prefixes like 'PanBaRT20_' before lookup.
    """
    # Strip common prefixes before lookup
    lookup_name = gene_name
    if lookup_name.startswith("PanBaRT20_"):
        lookup_name = lookup_name[10:]  # Remove "PanBaRT20_"
    
    if lookup_name in horvu_mapping:
        converted = horvu_mapping[lookup_name]
        if verbose:
            print(f"# [INFO] Converted gene {gene_name} to HORVU: {converted}")
        return (converted, True)

    # Fallback: derive a canonical HORVU.MOREX.r3.<nHGxxxxx> id from gene text
    core_match = re.search(r'(\dHG\d+)', gene_name)
    if core_match:
        converted = f"HORVU.MOREX.r3.{core_match.group(1)}"
        if verbose:
            print(f"# [INFO] Gene {gene_name} not found in mapping; fallback to {converted}")
        return (converted, True)

    # Last resort: keep original gene id and continue processing
    if verbose:
        print(f"# [INFO] Gene {gene_name} not found in mapping and no HG core; using original name")
    return (gene_name, True)


def parse_graph_range(range_value):
    """Parse a graph range like chr1H:49583-50427(+) into chromosome and coordinates."""
    match = GRAPH_RANGE_RE.fullmatch(range_value)
    if not match:
        return None

    return {
        "chrom": match.group(1),
        "start": int(match.group(2)),
        "end": int(match.group(3)),
        "strand": match.group(4),
    }


def format_chr_mismatch(matrix_chr, header_chr):
    return f"[chr-mismatch:{matrix_chr}!={header_chr}]"


def select_best_comparison(matrix_range, header_entries):
    """Pick the best header entry for one genome, preferring same-chromosome matches."""
    if not matrix_range:
        return "?"

    best_same_chr = None
    mismatch_markers = []

    for header_chr, header_coords in header_entries:
        header_match = COORD_RANGE_RE.fullmatch(header_coords)
        if not header_match:
            continue

        if matrix_range["chrom"] != header_chr:
            mismatch_markers.append(format_chr_mismatch(matrix_range["chrom"], header_chr))
            continue

        h_start = int(header_match.group(1))
        h_end = int(header_match.group(2))
        start_diff = matrix_range["start"] - h_start
        end_diff = matrix_range["end"] - h_end
        score = abs(start_diff) + abs(end_diff)
        candidate = (score, start_diff, end_diff)

        if best_same_chr is None or candidate < best_same_chr:
            best_same_chr = candidate

    if best_same_chr is not None:
        _, start_diff, end_diff = best_same_chr
        return f"({start_diff},{end_diff})"

    if mismatch_markers:
        unique_markers = []
        for marker in mismatch_markers:
            if marker not in unique_markers:
                unique_markers.append(marker)
        return unique_markers[0]

    return "?"


def process_line(args_tuple):
    """
    Process a single line from the input file.
    Returns the output row as a string, or None if line should be skipped.
    """
    line, horvu_mapping, target_genomes, header_coords_dict, verbose = args_tuple
    
    line = line.strip()
    if line.startswith("#") or not line:
        return None
    
    if verbose:
        print(f"# [INFO] Processing line: {line}")
    
    cols = line.split()
    if len(cols) < 2:
        return None
    
    gene_name = cols[0]
    ranges_raw = cols[-1]
    ranges_map = parse_ranges_string(ranges_raw)
    
    # Convert gene name to HORVU equivalent for output
    horvu_gene_name, was_found = convert_gene_to_horvu(gene_name, horvu_mapping, verbose)
    
    # Keep line with fallback conversion even when mapping lookup fails
    if not was_found:
        return None
    
    row = [horvu_gene_name]
    
    # Build row for this gene
    checked_row = []
    for genome in target_genomes:
        val = ranges_map.get(genome, ".")
        
        # 1. Check if this genome has an alias (e.g., Chiba -> ZDM02064)
        effective_name = GENOTYPE_ALIASES.get(genome, genome)
        
        # 2. Normalize the effective name for dictionary lookup
        norm_genome = normalize_name(effective_name)
        
        if val == ".":
            diff_str = "."
        elif norm_genome not in header_coords_dict:
            # Genome from list (or its alias) not found in FASTA headers
            diff_str = "?"
            if verbose:
                print(f"# [INFO] Genome {genome} (alias: {effective_name}) not found in FASTA headers.")
        else:
            # Genome found, keep only the best coordinate comparison for this genome
            matrix_range = parse_graph_range(val)
            diff_str = select_best_comparison(matrix_range, header_coords_dict[norm_genome])
        
        checked_row.append(val + diff_str if val != "." else ".")
    
    return "\t".join([row[0]] + checked_row)


def build_header_coords_dict(fasta_file):
    """Parse a cdna FASTA file and return coordinates by normalized genotype name."""
    header_coords_dict = {}

    if not fasta_file or not os.path.isfile(fasta_file):
        return header_coords_dict

    with open(fasta_file, 'r') as ffa:
        for fline in ffa:
            if not fline.startswith('>'):
                continue

            f_header = fline.strip()
            coord_match = re.search(r'(chr\dH|chrUn):([0-9]+-[0-9]+\([+-]\))', f_header)
            geno_match = re.search(r'\[([^\[\]]+)\]', f_header)

            if coord_match and geno_match:
                header_chr = coord_match.group(1)
                header_coords = coord_match.group(2)
                raw_geno = geno_match.group(1)
                norm_geno = normalize_name(raw_geno)

                if norm_geno not in header_coords_dict:
                    header_coords_dict[norm_geno] = []
                header_coords_dict[norm_geno].append((header_chr, header_coords))

    return header_coords_dict


def main():
    parser = argparse.ArgumentParser(description="Convert align2graph output to Genotype TSV Matrix.")
    parser.add_argument("input_file", help="Path to the align2graph output file")
    parser.add_argument("--verb", action="store_true", help="Print verbose info for each step")
    parser.add_argument("--processes", type=int, default=None, help="Number of worker processes to use")

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--Med13", action="store_true", help="Use Med13 genome list")
    group.add_argument("--Pan20", action="store_true", help="Use Pan20 genome list")

    args = parser.parse_args()

    # Select genome list
    if args.Med13:
        target_genomes = MED13_GENOMES
    elif args.Pan20:
        target_genomes = PAN20_GENOMES

    # Load HORVU gene name mapping
    horvu_mapping = load_horvu_mapping(HORVU_MAPPING_FILE)

    fasta_folder = "/genoma/nfs/pangenes/barley22_BPGv2/barley22_BPGv2_pangenes/MorexV3_highrep_0taxa_2neigh_algMmap_split_/MorexV3/"
    
    try:
        input_base = os.path.basename(args.input_file)
        if input_base.endswith('.log'):
            input_base = input_base[:-4]

        fasta_file = os.path.join(fasta_folder, input_base)
        if not os.path.isfile(fasta_file):
            # fallback: try same name with explicit .cdna.fna extension
            if not input_base.endswith('.cdna.fna'):
                fasta_file = os.path.join(fasta_folder, f"{input_base}.cdna.fna")

        header_coords_dict = build_header_coords_dict(fasta_file)
        
        with open(args.input_file, 'r') as fin:
            # Print Header
            header = ["Gene"] + target_genomes
            print("\t".join(header))
            
            # Read all lines
            lines = fin.readlines()
        
        # Prepare arguments for each line
        process_args = [
            (line, horvu_mapping, target_genomes, header_coords_dict, args.verb)
            for line in lines
        ]
        
        # Process lines in parallel with progress bar
        env_processes = os.getenv("A2G_PROCESSES")
        if args.processes is not None:
            num_processes = args.processes
        elif env_processes is not None:
            try:
                num_processes = int(env_processes)
            except ValueError:
                num_processes = os.cpu_count() or 1
        else:
            num_processes = os.cpu_count() or 1

        if num_processes < 1:
            num_processes = 1

        if num_processes == 1:
            results = tqdm(
                map(process_line, process_args),
                total=len(process_args),
                desc="Processing genes",
                unit="gene"
            )
            results_list = list(results)
        else:
            with Pool(num_processes) as pool:
                results = tqdm(
                    pool.imap_unordered(process_line, process_args),
                    total=len(process_args),
                    desc="Processing genes",
                    unit="gene"
                )
                results_list = list(results)
        
        # Print results
        for result in results_list:
            if result is not None:
                print(result)

    except FileNotFoundError:
        print(f"Error: File {args.input_file} not found.", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()