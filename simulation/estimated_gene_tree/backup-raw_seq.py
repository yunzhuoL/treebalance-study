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

    replicates = sorted([
        d for d in os.listdir(input_dir)
        if os.path.isdir(os.path.join(input_dir, d))
    ])

    with open(os.path.join(output_dir, "mapping_raw_seq.txt"), "w") as mapfile:
        for idx, rep_folder in enumerate(replicates, start=1):
            model_id = f"{idx:02d}"
            mapfile.write(f"{model_id} -> {rep_folder}\n")
            
    with open(os.path.join(output_dir, "mapping_seq.txt"), "w") as mapfile:
        for idx, rep_folder in enumerate(replicates, start=1):
            model_id = f"{idx:02d}"
            mapfile.write(f"{model_id} -> {rep_folder}\n")
            
    for idx, rep_folder in enumerate(replicates, start=1):
        model_id = f"{idx:02d}"
        model_dir = os.path.join(output_dir, model_id)

        sequence_dir = os.path.join(model_dir, "raw_sequences")
        concat_sequence_dir = os.path.join(model_dir, "sequences")
        os.makedirs(sequence_dir, exist_ok=True)
        os.makedirs(concat_sequence_dir, exist_ok=True)
        
        subfolder_path = os.path.join(input_dir, rep_folder, "1")

        # --- Copy first 3000 .phy files to raw_sequences ---
        phy_files = sorted(
            f for f in os.listdir(subfolder_path)
            if f.endswith(".phy")
            and not f.endswith(".uniqueseq.phy")
        )[:3000]
        for file_name in phy_files:
            shutil.copy(
                os.path.join(subfolder_path, file_name),
                os.path.join(sequence_dir, file_name),
            )
        
         # --- Concatenate first 3000 .phy files (e.g. 0001_TRUE.phy) ---
        phy_files = sorted(
            f for f in os.listdir(subfolder_path)
            if f.endswith(".phy")
            and not f.endswith(".uniqueseq.phy")
        )[:3000]
        with open(os.path.join(concat_sequence_dir, "all_sequences.phy"), "w") as phy_out:
            for file_name in phy_files:
                with open(os.path.join(subfolder_path, file_name)) as phy_in:
                    phy_out.writelines(phy_in.readlines())
