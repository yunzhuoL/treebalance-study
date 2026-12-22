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
IQTREE_THREADS = 1

# Output directory for tree files in compute node
OUTPUT_BASE_DIR = "/scratch1/yliu1276/125bp_filtered_random_out"

# Destination for compressed output
DESTINATION_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/iqtree_out"
CHECKPOINT_FILE = os.path.join(OUTPUT_BASE_DIR, "checkpoint.json")

should_exit = False


def signal_handler(signum, frame):
    """Handle SLURM signals for preemption"""
    global should_exit
    logging.info(f"Received signal {signum}, initiating graceful shutdown...")
    should_exit = True


def save_checkpoint(processed_files):
    try:
        checkpoint_data = {
            "processed_files": list(
                processed_files
            ),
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


def compress_and_copy_output():
    try:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        output_name = f"iqtree_results_{timestamp}"

        output_path = Path(OUTPUT_BASE_DIR)
        tar_path = Path(DESTINATION_DIR) / f"{output_name}.tar.gz"

        os.makedirs(DESTINATION_DIR, exist_ok=True)

        logging.info(f"Compressing output directory to: {tar_path}")

        with tarfile.open(tar_path, "w:gz") as tar:
            tar.add(output_path, arcname=output_name)

        logging.info(f"Successfully compressed and copied to: {tar_path}")
        return True

    except Exception as e:
        logging.error(f"Error compressing and copying output: {str(e)}")
        import traceback

        logging.error(traceback.format_exc())
        return False


def copy_treefile(phy_file, output_base_dir):
    try:
        input_base = Path("/fs/cbcb-lab/ekmolloy/yliu1276/125bp")
        file_types = [
            ".phy.treefile",
            ".phy.log",
            ".phy.ckp.gz",
            ".phy.bionj",
            ".phy.mldist",
            ".phy.iqtree",
        ]
        success = True

        rel_path = phy_file.relative_to(input_base)

        for suffix in file_types:
            source_file = phy_file.with_suffix(suffix)
            if not source_file.exists():
                logging.warning(f"File not found: {source_file}")
                continue

            output_path = Path(output_base_dir) / rel_path.parent / source_file.name
            output_path.parent.mkdir(parents=True, exist_ok=True)

            shutil.move(source_file, output_path)
            logging.info(f"Moved file to: {output_path}")

        return success

    except Exception as e:
        logging.error(f"Error moving files for {phy_file}: {str(e)}")
        return False


def run_iqtree(file_path):
    try:
        file_dir = file_path.parent

        original_dir = os.getcwd()
        os.chdir(file_dir)

        cmd = [
            "/nfshomes/yliu1276/iqtree_gen/iqtree2",
            "-s",
            file_path.name,
            "-m",
            "GTR+F+G4",
            "-abayes",
            "-T",
            str(IQTREE_THREADS),
        ]
        logging.info(f"Running command in {file_dir}: {' '.join(cmd)}")

        result = subprocess.run(
            cmd,
            check=True,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        logging.info(f"Successfully processed: {file_path}")

        copy_treefile(file_path, OUTPUT_BASE_DIR)

        return True

    except subprocess.CalledProcessError as e:
        logging.error(f"Error running IQ-TREE2 on {file_path}:")
        logging.error(f"Exit code: {e.returncode}")
        logging.error(f"Error output: {e.stderr}")
        return False

    except Exception as e:
        logging.error(f"Unexpected error processing {file_path}: {str(e)}")
        return False

    finally:
        os.chdir(original_dir)


def traverse_and_process(base_path, target_folders=None):
    processed_files = load_checkpoint()

    files_to_process = []
    for root, dirs, _ in os.walk(base_path):
        if root == base_path:
            if target_folders:
                dirs[:] = [d for d in dirs if d in target_folders]

        if "1" in dirs:
            path_with_1 = os.path.join(root, "1")
            phy_files = list(Path(path_with_1).glob("*.phy"))
            for phy_file in phy_files:
                if str(phy_file) not in processed_files:
                    files_to_process.append(phy_file)

    total_files = len(files_to_process)
    logging.info(f"Total number of files remaining to process: {total_files}")

    if not files_to_process:
        logging.info("No files to process")
        return

    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpus:
        total_cpus = int(slurm_cpus)
    else:
        total_cpus = max(1, cpu_count() - 1)

    num_processes = max(1, total_cpus // IQTREE_THREADS)
    logging.info(
        f"Using {num_processes} parallel processes (each using {IQTREE_THREADS} threads)"
    )

    with Pool(processes=num_processes) as pool:
        results = pool.imap_unordered(run_iqtree, files_to_process)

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

    base_folder_path = "/fs/cbcb-lab/ekmolloy/yliu1276/125bp"

    target_folders = [
        "0.0-0.15"
        "0.15-0.30",
        "0.30-0.45",
        "0.45-0.60",
        "SimPhy"
    ]

    if not os.path.exists(base_folder_path):
        logging.error(f"Base path does not exist: {base_folder_path}")
        return

    os.makedirs(OUTPUT_BASE_DIR, exist_ok=True)

    logging.info(f"Starting traversal from: {base_folder_path}")
    if target_folders:
        logging.info(f"Processing only the following folders: {target_folders}")
    traverse_and_process(base_folder_path, target_folders)

    logging.info("Compressing and copying output...")
    if compress_and_copy_output():
        logging.info("Successfully compressed and copied output")
        if os.path.exists(CHECKPOINT_FILE):
            os.remove(CHECKPOINT_FILE)
    else:
        logging.error("Failed to compress and copy output")

    logging.info("Traversal complete")


if __name__ == "__main__":
    main()
