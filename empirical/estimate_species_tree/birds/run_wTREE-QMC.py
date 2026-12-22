#!/usr/bin/env python3
import os
import subprocess
import logging

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s")

BASE_DIR = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data"
# DATASETS = ["birds", "fish", "frogs", "lepi", "plants"]
DATASETS = ["birds"]
INPUT_FILE = "cleaned_gene_trees.trees"

METHOD_NAME = "wtree-qmc"
CMD_TEMPLATE = [
    "/fs/cbcb-lab/ekmolloy/yliu1276/TREE-QMC/tree-qmc",
    "-w",
    "h",
    "--bayes",
    "-i",
    "{input}",
    "-o",
    "{output}",
    "--support",
    "--root", "Struthio_camelus,Casuarius_casuarius,Apteryx_owenii,Rhea_americana,Nothoprocta_ornata,Nothoprocta_pentlandii"
]


def main():
    for dataset in DATASETS:
        dataset_dir = os.path.join(BASE_DIR, dataset)
        input_path = os.path.join(dataset_dir, INPUT_FILE)

        if not os.path.exists(input_path):
            logging.warning(f"[{dataset}] Input not found: {input_path}, skipping")
            continue

        out_dir = os.path.join(dataset_dir, "estimated-species-trees")
        os.makedirs(out_dir, exist_ok=True)

        output_tree = os.path.join(out_dir, f"{METHOD_NAME}.tree")
        output_log = os.path.join(out_dir, f"{METHOD_NAME}.log")

        cmd = [c.format(input=input_path, output=output_tree) for c in CMD_TEMPLATE]
        logging.info(f"[{dataset}] Running: {' '.join(cmd)}")

        with open(output_log, "w") as log_file:
            try:
                subprocess.run(cmd, check=True, stdout=log_file, stderr=log_file)
                logging.info(f"[{dataset}] Success -> {output_tree}")
            except subprocess.CalledProcessError as e:
                logging.error(
                    f"[{dataset}] FAILED (exit {e.returncode}), see {output_log}"
                )

    logging.info("All done.")


if __name__ == "__main__":
    main()
