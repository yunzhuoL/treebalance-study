import os
import subprocess
import logging
import shutil
from pathlib import Path
from multiprocessing import Pool, cpu_count
import tarfile
import datetime
import signal
import json
import sys
import argparse

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s")
base_folder_path = "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data"
CHECKPOINT_FILE = os.path.join(base_folder_path, "checkpoint-iqtree.json")

THREADS_TO_USE = 4

should_exit = False  # shutdown signal

def parse_arguments():
    parser = argparse.ArgumentParser(description='Run IQTREE on a subset of folders for parallel processing')
    parser.add_argument('--partition', type=int, required=True, 
                       help='Current partition number (1-based)')
    parser.add_argument('--total-partitions', type=int, required=True, 
                       help='Total number of partitions')
    parser.add_argument('--base-path', type=str, default=base_folder_path,
                       help='Base path to search for folders (default: %(default)s)')
    return parser.parse_args()


def signal_handler(signum, frame):
    global should_exit
    logging.info(f"Received signal {signum}, shutting down...")
    should_exit = True


def save_checkpoint(processed_files):
    try:
        checkpoint_data = {
            "processed_files": list(processed_files),
            "timestamp": datetime.datetime.now().isoformat(),
        }
        with open(CHECKPOINT_FILE, "w") as f:
            json.dump(checkpoint_data, f)
        logging.info(f"Checkpoint saved: {len(processed_files)} files processed")
    except Exception as e:
        logging.error(f"Error saving checkpoint: {str(e)}")


def load_checkpoint():
    try:
        if os.path.exists(CHECKPOINT_FILE):
            with open(CHECKPOINT_FILE, "r") as f:
                checkpoint_data = json.load(f)
            logging.info(
                f"Loaded checkpoint with {len(checkpoint_data['processed_files'])} processed files"
            )
            return set(checkpoint_data["processed_files"])
    except Exception as e:
        logging.error(f"Error loading checkpoint: {str(e)}")
    return set()


def run_methods(file_path):
    try:
        # os.chdir(file_path)
        raw_seq_folder = os.path.join(file_path, "raw_sequences")
        species_tree_dir = os.path.join(file_path, "estimated-species-trees")
        os.makedirs(species_tree_dir, exist_ok=True)
        os.chdir(species_tree_dir)
        log_dir = os.path.join(file_path, "logs")
        os.makedirs(log_dir, exist_ok=True)
        output_log_path = os.path.join(log_dir, "iqtree2.log")

        with open(output_log_path, "w") as log_file:
            cmd = [
                "/fs/cbcb-lab/ekmolloy/yliu1276/iqtree_compile/iqtree2/build/iqtree2",
                "-p",
                raw_seq_folder,
                "-m",
                "GTR+F+G4+MERGE",
                "-T",
                str(THREADS_TO_USE),
                "--prefix",
                "full_seq"
        

            ] 
            logging.info(f"Running command in {species_tree_dir}: {' '.join(cmd)}")

            result = subprocess.run(
                cmd,
                check=True,
                text=True,
                stdout=log_file,
                stderr=log_file,
            )
        logging.info(f"Successfully processed: {file_path}")
        return True

    except subprocess.CalledProcessError as e:
        logging.error(f"Error running IQTREE2 on {file_path}:")
        logging.error(f"Exit code: {e.returncode}")
        logging.error(f"Error output: {e.stderr}")
        return False

    except Exception as e:
        logging.error(f"Unexpected error processing {file_path}: {str(e)}")
        return False

    # finally:
    #     # os.chdir(original_dir)
    #     pass


def traverse_and_process(base_path, partition, total_partitions):
    processed_files = load_checkpoint()

    folders_to_process = []
    for root, dirs, _ in os.walk(base_path):
        if "raw_sequences" in dirs:
            # print(root)
            folders_to_process.append(root)
    
    folders_to_process.sort()
    
    total_folders = len(folders_to_process)
    folders_per_partition = total_folders // total_partitions
    remainder = total_folders % total_partitions
    
    start_idx = (partition - 1) * folders_per_partition + min(partition - 1, remainder)
    end_idx = start_idx + folders_per_partition + (1 if partition <= remainder else 0)
    
    partition_folders = folders_to_process[start_idx:end_idx]
    
    logging.info(f"Partition {partition}/{total_partitions}: Processing folders {start_idx+1}-{end_idx} out of {total_folders} total folders")
    logging.info(f"Total number of files to process in this partition: {len(partition_folders)}")
    
    global CHECKPOINT_FILE
    CHECKPOINT_FILE = os.path.join(base_path, f"checkpoint-iqtree-full_seq-partition-{partition}.json")
    
    processed_files = load_checkpoint()

    if not partition_folders:
        logging.info("No files to process in this partition")
        return

    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpus:
        total_cpus = int(slurm_cpus)
    else:  # local run
        total_cpus = max(1, cpu_count() - 1)

    num_processes = max(1, total_cpus // THREADS_TO_USE)
    logging.info(
        f"Using {num_processes} parallel processes (each using {THREADS_TO_USE} threads)"
    )

    with Pool(processes=num_processes) as pool:
        results = pool.imap_unordered(run_methods, partition_folders)

        processed_count = 0
        successes = 0
        failures = 0

        for i, result in enumerate(results, 1):
            if should_exit:
                logging.info("Received shutdown signal, stopping processing...")
                pool.terminate()
                save_checkpoint(processed_files)
                sys.exit(0)

            if result:
                successes += 1
                processed_files.add(str(partition_folders[i - 1]))
                save_checkpoint(processed_files)
            else:
                failures += 1

            processed_count += 1
            logging.info(
                f"Progress: {processed_count}/{len(partition_folders)} files processed (Success: {successes}, Failures: {failures})"
            )

    logging.info(
        f"Processing complete. Successfully processed: {successes} files, Failed: {failures} files"
    )


def main():
    signal.signal(signal.SIGTERM, signal_handler)
    signal.signal(signal.SIGINT, signal_handler)

    args = parse_arguments()
    
    if not os.path.exists(args.base_path):
        logging.error(f"Base path does not exist: {args.base_path}")
        return

    logging.info(f"Starting traversal from: {args.base_path}")
    logging.info(f"Running partition {args.partition} of {args.total_partitions}")

    traverse_and_process(args.base_path, args.partition, args.total_partitions)

    logging.info("Traversal complete")


if __name__ == "__main__":
    main()
