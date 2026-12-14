#!/usr/bin/env python3
import os
import argparse
import subprocess
import glob
from concurrent.futures import ProcessPoolExecutor, as_completed
import time
import sys

def run_sample(fasta_path, script_path, yaml_path, output_dir, 
               minident, mincover, add_ranges, cores_per_job):
    """
    Runs align2graph.py for a single FASTA file.
    """
    try:
        # Construct the command
        # Note: align2graph.py likely outputs to stdout or a file based on input name.
        # We redirect stdout/stderr to a specific log file for this sample to avoid console spam.
        
        basename = os.path.basename(fasta_path)
        log_file = os.path.join(output_dir, "logs", f"{basename}.log")
        
        cmd = [
            "python3", script_path,
            fasta_path,
            "--graph_yaml", yaml_path,
            "--minident", str(minident),
            "--mincover", str(mincover),
            "--cor", str(cores_per_job)
        ]

        if add_ranges:
            cmd.extend(["--add_ranges", add_ranges])

        # Execute
        with open(log_file, "w") as log:
            process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
            
        if process.returncode == 0:
            return (basename, "SUCCESS")
        else:
            return (basename, "FAILED")

    except Exception as e:
        return (os.path.basename(fasta_path), f"ERROR: {str(e)}")

def main():
    parser = argparse.ArgumentParser(description="Batch runner for align2graph.py")
    
    # Input / Output
    parser.add_argument("--input_dir", required=True, help="Directory containing .cdna.fna files")
    parser.add_argument("--script_path", required=True, help="Path to align2graph.py")
    parser.add_argument("--output_dir", required=True, help="Directory to save logs and results")
    
    # Tool Config
    parser.add_argument("--graph_yaml", default="/scratch/PHG_barleymap/Pan20_esplandian.yaml", help="Path to YAML config")
    parser.add_argument("--minident", type=float, default=98.0, help="Min identity (default: 98.0)")
    parser.add_argument("--mincover", type=float, default=95.0, help="Min coverage (default: 95.0)")
    parser.add_argument("--add_ranges", choices=["gmap", "minimap2"], help="Add pangenome ranges using gmap or minimap2")
    
    # Parallelization Config
    parser.add_argument("--parallel_jobs", type=int, default=10, help="Number of FASTA files to process simultaneously")
    parser.add_argument("--cores_per_job", type=int, default=1, help="Cores assigned to GMAP inside each job (passed to --cor)")
    
    args = parser.parse_args()

    # 1. Setup Directories
    log_dir = os.path.join(args.output_dir, "logs")
    os.makedirs(log_dir, exist_ok=True)
    
    # 2. List Files
    print(f"Scanning {args.input_dir} for *cdna.fna files...")
    # Using glob might be slow for 140k files, but usually acceptable. 
    # If too slow, os.scandir is better, but let's stick to standard glob for simplicity first.
    input_files = glob.glob(os.path.join(args.input_dir, "*cdna.fna"))
    
    if not input_files:
        print("No files found! Check input directory.")
        sys.exit(1)
        
    print(f"Found {len(input_files)} files. Starting batch processing...")
    print(f"Parallel Jobs: {args.parallel_jobs} | Cores per Job: {args.cores_per_job}")
    
    # 3. Create List of Basenames
    list_file_path = os.path.join(args.output_dir, "processed_files_list.txt")
    with open(list_file_path, "w") as f:
        for p in input_files:
            f.write(os.path.basename(p) + "\n")
    print(f"Saved file list to: {list_file_path}")

    # 4. Run Parallel Processing
    successful = 0
    failed = 0
    
    # Create a Master Log
    master_log_path = os.path.join(args.output_dir, "batch_run_summary.log")
    
    start_time = time.time()
    
    with open(master_log_path, "w") as master_log:
        with ProcessPoolExecutor(max_workers=args.parallel_jobs) as executor:
            # Submit all jobs
            futures = {
                executor.submit(
                    run_sample, 
                    f, 
                    args.script_path, 
                    args.graph_yaml, 
                    args.output_dir, 
                    args.minident, 
                    args.mincover, 
                    args.add_ranges, 
                    args.cores_per_job
                ): f for f in input_files
            }
            
            # Monitor completion
            for i, future in enumerate(as_completed(futures)):
                basename, status = future.result()
                
                # Write to master log
                master_log.write(f"{basename}\t{status}\n")
                
                if status == "SUCCESS":
                    successful += 1
                else:
                    failed += 1
                    print(f"  [Warning] {basename} FAILED. See {os.path.join(log_dir, basename + '.log')}")
                
                # Progress bar equivalent
                if (i + 1) % 100 == 0:
                    elapsed = time.time() - start_time
                    rate = (i + 1) / elapsed
                    print(f"Processed {i + 1}/{len(input_files)} ({rate:.2f} files/sec) - Success: {successful} Fail: {failed}")

    print(f"\nBatch processing complete.")
    print(f"Total: {len(input_files)}")
    print(f"Successful: {successful}")
    print(f"Failed: {failed}")
    print(f"Logs saved in: {log_dir}")

if __name__ == "__main__":
    main()
