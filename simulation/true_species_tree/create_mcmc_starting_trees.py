from io import StringIO
from Bio import Phylo
import os

# Set the desired total height for the leaf paths.
terminal_edge_height = 1
desired_height = 2000000 - 1


def make_ultrametric(tree):
    max_distance = 0
    for leaf in tree.get_terminals():
        distance = tree.distance(leaf)
        if distance > max_distance:
            max_distance = distance

    for leaf in tree.get_terminals():
        current_distance = tree.distance(leaf)
        if current_distance < max_distance:
            leaf.branch_length += max_distance - current_distance

    return tree


def process_tree(input_file, output_file):
    tree = Phylo.read(input_file, "newick")

    leaf_paths = {}
    next_edge_id = [1]

    def traverse(clade, current_path):
        if clade.is_terminal():
            name = clade.name if clade.name else f"Leaf_{len(leaf_paths) + 1}"
            leaf_paths[name] = current_path.copy()
        else:
            for child in clade.clades:
                new_path = current_path.copy()
                if not child.is_terminal():
                    edge_id = f"e{next_edge_id[0]}"
                    next_edge_id[0] += 1
                    new_path.append(edge_id)
                traverse(child, new_path)

    traverse(tree.root, [])

    edge_heights = {}

    for paths in leaf_paths.values():
        for edge in paths:
            if edge not in edge_heights:
                edge_heights[edge] = 0

    sorted_paths = sorted(leaf_paths.items(), key=lambda x: len(x[1]), reverse=True)

    for leaf, path in sorted_paths:
        current_height = sum(edge_heights[edge] for edge in path)
        if current_height < desired_height:
            zero_edges = [edge for edge in path if edge_heights[edge] == 0]
            if zero_edges:
                height_difference = desired_height - current_height
                height_per_edge = height_difference / len(zero_edges)
                for edge in zero_edges:
                    edge_heights[edge] = height_per_edge
                    
    def assign_edge_lengths(clade, current_path=[]):
        if clade.is_terminal():
            clade.branch_length = terminal_edge_height
        else:
            for child in clade.clades:
                new_path = current_path.copy()
                if not child.is_terminal():
                    edge_id = f"e{next_edge_id[0]}"
                    next_edge_id[0] += 1
                    new_path.append(edge_id)
                    child.branch_length = edge_heights.get(edge_id, 0.0)
                assign_edge_lengths(child, new_path)

    next_edge_id[0] = 1
    assign_edge_lengths(tree.root)

    tree = make_ultrametric(tree)

    Phylo.write(tree, output_file, "newick")


if __name__ == "__main__":
    folder_pairs = [
        {
            "input": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees/0.0-0.15",
            "output": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/0.0-0.15",
        },
        {
            "input": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees/0.15-0.30",
            "output": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/0.15-0.30",
        },
        {
            "input": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees/0.30-0.45",
            "output": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/0.30-0.45",
        },
        {
            "input": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees/0.45-0.60",
            "output": "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/0.45-0.60",
        }
    ]

    for pair in folder_pairs:
        input_folder = pair["input"]
        output_folder = pair["output"]

        os.makedirs(output_folder, exist_ok=True)

        print(f"\nProcessing folder: {input_folder}")
        print(f"Output folder: {output_folder}")

        for file in os.listdir(input_folder):
            if file.endswith(".trees"):
                input_file_path = os.path.join(input_folder, file)
                output_file_path = os.path.join(output_folder, "adjusted_" + file)
                process_tree(input_file_path, output_file_path)
