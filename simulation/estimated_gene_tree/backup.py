import os
import shutil
from pathlib import Path

base_output = "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data"

configs = [
    ("SimPhy/2M",      "model.yule"),
    ("0.0-0.15/2M",    "model.fordalpha-colless-bin-0.15"),
    ("0.15-0.30/2M",   "model.fordalpha-colless-bin-0.30"),
    ("0.30-0.45/2M",   "model.fordalpha-colless-bin-0.45"),
    ("0.45-0.60/2M",   "model.fordalpha-colless-bin-0.60"),
]

for input_dir, output_name in configs:
    output_dir = os.path.join(base_output, output_name)
    os.makedirs(output_dir, exist_ok=True)

    replicates = sorted(
        [d for d in os.listdir(input_dir) if os.path.isdir(os.path.join(input_dir, d))]
    )

    with open(os.path.join(output_dir, "mapping_g_tree_s_tree.txt"), "w") as mapfile:
        for idx, rep_folder in enumerate(replicates, start=1):
            model_id = f"{idx:02d}"
            mapfile.write(f"{model_id} -> {rep_folder}\n")

    for idx, rep_folder in enumerate(replicates, start=1):
        model_id = f"{idx:02d}"
        model_dir = os.path.join(output_dir, model_id)

        gene_dir = os.path.join(model_dir, "true-gene-trees")
        species_dir = os.path.join(model_dir, "true-species-tree")

        os.makedirs(gene_dir, exist_ok=True)
        os.makedirs(species_dir, exist_ok=True)

        subfolder_path = os.path.join(input_dir, rep_folder, "1")

        # --- Concatenate first 3000 g_trees*.trees ---
        gene_tree_files = sorted(
            f for f in os.listdir(subfolder_path)
            if f.startswith("g_trees") and f.endswith(".trees")
        )[:3000]
        with open(os.path.join(gene_dir, "gene_trees.tree"), "w") as outfile:
            for file in gene_tree_files:
                with open(os.path.join(subfolder_path, file)) as infile:
                    shutil.copyfileobj(infile, outfile)

        # --- Copy s_tree.trees to species_tree.tree ---
        shutil.copy(
            os.path.join(subfolder_path, "s_tree.trees"),
            os.path.join(species_dir, "species_tree.tree"),
        )
