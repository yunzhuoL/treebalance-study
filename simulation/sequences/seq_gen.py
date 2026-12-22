# generate control file and run indelible
import os
import subprocess
import logging
from multiprocessing import Pool, cpu_count
from functools import partial

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s")


def process_folder(root, dirs):
    try:
        if "1" in dirs:
            command1 = [
                "perl",
                "/nfshomes/yliu1276/seq_gen/astral-sim.pl", # perl script path
                root,
                "4",
            ]
            logging.info(f"Executing command in {root}: {' '.join(command1)}")
            result = subprocess.run(command1, capture_output=True, text=True)
            if result.returncode != 0:
                logging.error(f"Error in command1: {result.stderr}")
                logging.error(f"Output: {result.stdout}")

            path_with_1 = os.path.join(root, "1")
            logging.info(f"Changing directory to: {path_with_1}")

            original_dir = os.getcwd()

            try:
                os.chdir(path_with_1)
                if not os.path.exists("control.txt"):
                    logging.error(f"control.txt not found in {path_with_1}")
                    return

                command2 = [
                    "/nfshomes/yliu1276/seq_gen/indelible", # indelible path
                    "control.txt",
                ]
                logging.info(
                    f"Executing command in {path_with_1}: {' '.join(command2)}"
                )
                result = subprocess.run(
                    command2,
                    capture_output=True,
                    text=True,
                    cwd=path_with_1,
                    shell=False,
                )
                if result.returncode != 0:
                    logging.error(
                        f"Error in command2 (return code {result.returncode})"
                    )
                    logging.error(f"stderr: {result.stderr}")
                    logging.error(f"stdout: {result.stdout}")
            finally:
                os.chdir(original_dir)

    except Exception as e:
        logging.error(f"Error processing folder {root}: {str(e)}")
        import traceback

        logging.error(traceback.format_exc())


def process_folder_wrapper(args):
    root, dirs = args
    process_folder(root, dirs)
    return root


def traverse_and_execute_command(base_path):
    folders_to_process = []
    for root, dirs, _ in os.walk(base_path):
        if "1" in dirs:
            folders_to_process.append((root, dirs))

    total_folders = len(folders_to_process)
    logging.info(f"Total number of folders to process: {total_folders}")

    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpus:
        num_processes = int(slurm_cpus)
    else:
        num_processes = max(1, cpu_count() - 1)

    logging.info(f"Using {num_processes} processes")

    with Pool(processes=num_processes) as pool:
        results = pool.imap_unordered(process_folder_wrapper, folders_to_process)

        processed_count = 0
        for result in results:
            processed_count += 1
            logging.info(f"Completed {processed_count}/{total_folders} folders")

    logging.info(f"All {total_folders} folders processed")


def main():
    base_folder_path = "/fs/nexus-scratch/yliu1276/trees_with_outgroup_filtered_random"

    if not os.path.exists(base_folder_path):
        logging.error(f"Base path does not exist: {base_folder_path}")
        return

    logging.info(f"Starting traversal from: {base_folder_path}")
    traverse_and_execute_command(base_folder_path)
    logging.info("Traversal complete")


if __name__ == "__main__":
    main()
