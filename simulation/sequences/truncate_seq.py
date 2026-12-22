# script for truncating sequences
from Bio import SeqIO
from pathlib import Path
import os

def truncate_phylip(input_file, output_file, length=125):
    try:
        records = []
        for record in SeqIO.parse(input_file, "phylip"):
            record.seq = record.seq[:length]
            records.append(record)

        os.makedirs(os.path.dirname(output_file), exist_ok=True)
        SeqIO.write(records, output_file, "phylip-sequential")
        return True
    except Exception as e:
        print(f"Error processing {input_file}: {str(e)}")
        return False


def process_directory(input_root, output_root):
    input_path = Path(input_root)
    output_path = Path(output_root)

    folders_processed = 0
    files_processed = 0
    folders_skipped = 0
    files_skipped = 0

    print(f"Starting processing from: {input_path}")
    print(f"Output will be saved to: {output_path}")

    for range_folder in input_path.iterdir():
        if not range_folder.is_dir():
            print(f"Skipping non-directory: {range_folder}")
            continue

        print(f"Processing range folder: {range_folder}")
        for sub_folder in range_folder.iterdir():
            if not sub_folder.is_dir():
                print(f"Skipping non-directory: {sub_folder}")
                continue

            print(f"Processing subfolder: {sub_folder}")
            for tree_folder in sub_folder.iterdir():
                if not tree_folder.is_dir():
                    print(f"Skipping non-directory: {tree_folder}")
                    continue

                print(f"Processing tree folder: {tree_folder}")
                folder_1 = tree_folder / "1"
                if not folder_1.is_dir():
                    print(f"Warning: '1' folder not found in {tree_folder}")
                    folders_skipped += 1
                    continue

                phy_files = sorted(
                    (
                        f
                        for f in folder_1.glob("*.phy")
                        if not f.name.endswith(".uniqueseq.phy")
                    ),
                    key=lambda p: p.name,
                )
                if not phy_files:
                    print(f"Warning: No .phy files found in {folder_1}")
                    folders_skipped += 1
                    continue

                folders_processed += 1

                for phy_file in phy_files:
                    rel_path = phy_file.relative_to(input_path)

                    output_file = output_path / rel_path

                    print(f"Processing: {phy_file}")
                    if truncate_phylip(phy_file, output_file):
                        files_processed += 1
                        print(f"Saved to: {output_file}")
                    else:
                        files_skipped += 1

    print("\nProcessing Summary:")
    print(f"Folders processed: {folders_processed}")
    print(f"Folders skipped: {folders_skipped}")
    print(f"Files processed: {files_processed}")
    print(f"Files skipped: {files_skipped}")


input_root = "/fs/nexus-scratch/yliu1276/trees_with_outgroup_filtered_random"
output_root = "/fs/cbcb-lab/ekmolloy/yliu1276/125bp"

process_directory(input_root, output_root)
