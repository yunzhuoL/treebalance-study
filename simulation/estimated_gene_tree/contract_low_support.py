# contract low support branches for astral-iii
import os
import treeswift
import sys

def contract_low_support(tree, threshold=0.4):
    """
    Contract all internal edges with support < threshold.
    """
    for node in tree.traverse_postorder():
        if not node.is_leaf() and node != tree.root:
            try:
                print(f"Node label: {node.label}")
                support = float(node.label)
                print(f"Support: {support}")
            except (TypeError, ValueError):
                print(f"Error: {node.label} is not a float")
                sys.exit(1)
            if support < threshold:
                # print(f"Contracting edge with support {support}")
                node.contract()
    return tree


def process_tree_file(infile, outfile, threshold=0.4):
    trees = list(treeswift.read_tree_newick(infile))
    contracted_trees = []
    for tree in trees:
        contracted_tree = contract_low_support(tree, threshold)
        contracted_trees.append(contracted_tree)
    with open(outfile, "w") as f:
        for tree in contracted_trees:
            f.write(tree.newick() + ";\n")
    print(f"Processed and saved: {outfile}")


def process_all_trees(root_dir):
    for model_folder in os.listdir(root_dir):
        model_path = os.path.join(root_dir, model_folder)
        if not os.path.isdir(model_path):
            continue
        print(f"\nProcessing model folder: {model_folder}")
        for dirpath, dirnames, filenames in os.walk(model_path):
            if dirpath.endswith("estimated-gene-trees"):
                infile = os.path.join(dirpath, "estimated_gene_trees.tree")
                if os.path.exists(infile):
                    parent_dir = os.path.dirname(dirpath)
                    contracted_dir = os.path.join(
                        parent_dir, "estimated-gene-trees-contracted"
                    )
                    os.makedirs(contracted_dir, exist_ok=True)
                    outfile = os.path.join(contracted_dir, "estimated_gene_trees.tree")
                    process_tree_file(infile, outfile)
                else:
                    print(f"File not found: {infile}")


if __name__ == "__main__":
    root_dir = "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data/"
    process_all_trees(root_dir)
    print("\nAll trees have been processed and contracted!")
