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

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s")
base_folder_path = "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data"
CHECKPOINT_FILE = os.path.join(base_folder_path, "checkpoint-wastral.json")

THREADS_TO_USE = 16

should_exit = False  # shutdown signal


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
        file_dir = file_path.parent
        original_dir = os.getcwd()
        os.chdir(file_dir)

        species_tree_dir = os.path.join(file_dir.parent, "estimated-species-trees")
        os.makedirs(species_tree_dir, exist_ok=True)
        log_dir = os.path.join(file_dir.parent, "logs")
        os.makedirs(log_dir, exist_ok=True)
        output_tree_path = os.path.join(species_tree_dir, "wastral.tree")
        output_log_path = os.path.join(log_dir, "wastral.log")
        # print(file_path.name)
        # print(output_tree_path)

        with open(output_log_path, "w") as log_file:
            cmd = [
                "/fs/cbcb-lab/ekmolloy/yliu1276/ASTER/bin/astral-hybrid",
                "--bayes",
                "-u",
                "0",
                "-t",
                str(THREADS_TO_USE),
                "-i",
                file_path.name,
                "-o",
                output_tree_path
            ] 
            logging.info(f"Running command in {file_dir}: {' '.join(cmd)}")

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
        logging.error(f"Error running wASTRAL on {file_path}:")
        logging.error(f"Exit code: {e.returncode}")
        logging.error(f"Error output: {e.stderr}")
        return False

    except Exception as e:
        logging.error(f"Unexpected error processing {file_path}: {str(e)}")
        return False

    finally:
        os.chdir(original_dir)


def traverse_and_process(base_path):
    processed_files = load_checkpoint()  # continue from checkpoint

    files_to_process = []
    for root, dirs, _ in os.walk(base_path):
        if "estimated-gene-trees" in dirs:
            path_with_iqtree_res = os.path.join(root, "estimated-gene-trees")
            tree_files = list(Path(path_with_iqtree_res).glob("*.tree"))
            for tree_file in tree_files:
                if str(tree_file) not in processed_files:
                    files_to_process.append(tree_file)

    total_files = len(files_to_process)
    logging.info(f"Total number of files remaining to process: {total_files}")
    # print(files_to_process)

    if not files_to_process:
        logging.info("No files to process")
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

    # Run in parallel
    with Pool(processes=num_processes) as pool:
        results = pool.imap_unordered(run_methods, files_to_process)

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
                processed_files.add(str(files_to_process[i - 1]))
                save_checkpoint(processed_files)
            else:
                failures += 1

            processed_count += 1
            logging.info(
                f"Progress: {processed_count}/{total_files} files processed (Success: {successes}, Failures: {failures})"
            )

    logging.info(
        f"Processing complete. Successfully processed: {successes} files, Failed: {failures} files"
    )


def main():
    signal.signal(signal.SIGTERM, signal_handler)
    signal.signal(signal.SIGINT, signal_handler)

    if not os.path.exists(base_folder_path):
        logging.error(f"Base path does not exist: {base_folder_path}")
        return

    logging.info(f"Starting traversal from: {base_folder_path}")

    traverse_and_process(base_folder_path)

    logging.info("Traversal complete")


if __name__ == "__main__":
    main()
