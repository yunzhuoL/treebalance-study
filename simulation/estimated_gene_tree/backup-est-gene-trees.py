import os
import shutil

base_output = "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/3000_full_seq_data"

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

    replicates = sorted([
        d for d in os.listdir(input_dir)
        if os.path.isdir(os.path.join(input_dir, d))
    ])

    with open(os.path.join(output_dir, "mapping_est_gene_tree.txt"), "w") as mapfile:
        for idx, rep_folder in enumerate(replicates, start=1):
            model_id = f"{idx:02d}"
            mapfile.write(f"{model_id} -> {rep_folder}\n")

    for idx, rep_folder in enumerate(replicates, start=1):
        model_id = f"{idx:02d}"
        model_dir = os.path.join(output_dir, model_id)

        gene_dir = os.path.join(model_dir, "estimated-gene-trees")

        os.makedirs(gene_dir, exist_ok=True)

        subfolder_path = os.path.join(input_dir, rep_folder, "1")

        # --- Concatenate first 3000 .treefile files ---
        tree_files = sorted(
            f for f in os.listdir(subfolder_path)
            if f.endswith(".treefile")
        )[:3000]
        with open(os.path.join(gene_dir, "estimated_gene_trees.tree"), "w") as outfile:
            for file in tree_files:
                with open(os.path.join(subfolder_path, file)) as infile:
                    shutil.copyfileobj(infile, outfile)
