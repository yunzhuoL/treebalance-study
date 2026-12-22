import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path
import treeswift

TERMINAL_EDGE_HEIGHT = 1

REV_TEMPLATE = """moves = VectorMoves()
monitors = VectorMonitors()
T <- readTrees("{start}")[1]
timetree ~ dnBirthDeath(lambda={speciation}, mu={extinction}, rho=1, rootAge=T.rootAge(), samplingStrategy="uniform", condition="time", taxa=T.taxa())
timetree.setValue(T)
moves.append(mvNodeTimeSlideUniform(timetree, weight=30.0))
monitors.append(mnFile(filename="{trees}", printgen=50000, timetree))
mymcmc = mcmc(model(timetree), moves, monitors)
mymcmc.run(generations=50000)
q()
"""


def make_ultrametric(tree):
    distances = dict(tree.distances_from_root(leaves=True, internal=False, unlabeled=True))
    max_distance = max(distances.values())

    for leaf, current_distance in distances.items():
        if current_distance < max_distance:
            leaf.edge_length = (leaf.edge_length or 0.0) + (max_distance - current_distance)

    return tree


def process_tree(tree, desired_height):
    for node in tree.traverse_preorder():
        node.edge_length = None
        if not node.is_leaf():
            node.label = None

    edge_ids = {}
    next_id = 1
    for node in tree.traverse_postorder():
        if not node.is_root() and not node.is_leaf():
            edge_ids[node] = f"e{next_id}"
            next_id += 1

    leaf_paths = {}
    for i, leaf in enumerate(tree.traverse_leaves(), start=1):
        name = leaf.label if leaf.label else f"Leaf_{i}"
        path = []
        curr = leaf.parent
        while curr is not None and not curr.is_root():
            path.append(edge_ids[curr])
            curr = curr.parent
        leaf_paths[name] = list(reversed(path))

    edge_heights = {edge: 0.0 for path in leaf_paths.values() for edge in path}
    sorted_paths = sorted(leaf_paths.items(), key=lambda x: len(x[1]), reverse=True)

    for _, path in sorted_paths:
        current_height = sum(edge_heights[edge] for edge in path)
        if current_height < desired_height:
            zero_edges = [edge for edge in path if edge_heights[edge] == 0.0]
            if zero_edges:
                height_per_edge = (desired_height - current_height) / len(zero_edges)
                for edge in zero_edges:
                    edge_heights[edge] = height_per_edge

    for node in tree.traverse_preorder():
        if node.is_leaf():
            node.edge_length = TERMINAL_EDGE_HEIGHT
        elif not node.is_root():
            node.edge_length = edge_heights.get(edge_ids[node], 0.0)

    return make_ultrametric(tree)


def attach_outgroup(newick_str, ratio, outgroup_name="OUT"):
    if ratio <= 0:
        raise ValueError("Outgroup ratio must be strictly positive.")

    tree = treeswift.read_tree_newick(newick_str)
    distances = dict(tree.distances_from_root(leaves=True, internal=False, unlabeled=True))
    ingroup_height = max(distances.values())

    stem_length = ingroup_height * ratio
    outgroup_length = ingroup_height + stem_length

    old_root = tree.root
    old_root.edge_length = stem_length

    outgroup_node = treeswift.Node(label=outgroup_name, edge_length=outgroup_length)
    new_root = treeswift.Node()
    new_root.add_child(old_root)
    new_root.add_child(outgroup_node)
    tree.root = new_root

    return tree.newick()


def parse_args():
    parser = argparse.ArgumentParser(
        description="Fitting branch lengths to a tree under the BD model",
        add_help=False,
    )
    parser.add_argument("-i", "--input", required=True, help="Input Newick string or file path for the tree")
    parser.add_argument("-h", "--height", required=True, type=float, help="Ingroup species tree height")
    parser.add_argument("-r", "--speciation", required=True, type=float, help="Speciation rate (lambda)")
    parser.add_argument("-e", "--extinction", default=0.0, type=float, help="Extinction rate (mu, default: 0.0)")
    parser.add_argument(
        "-g", "--outgroup-ratio", default=None, type=float,
        help="Outgroup stem length as a fraction of the ingroup height, as in SimPhy -so (0.25 in the study). "
             "Omit for no outgroup."
    )
    parser.add_argument("--outgroup-name", default="OUT", help="Taxon label for the attached outgroup (default: OUT)")
    parser.add_argument("-o", "--output", default=None, help="Output Newick file path (prints to stdout if omitted)")
    parser.add_argument("--help", action="help", help="Show this help message and exit")
    return parser.parse_args()


def main():
    args = parse_args()
    desired_height = args.height - TERMINAL_EDGE_HEIGHT

    tree = treeswift.read_tree_newick(args.input)
    tree = process_tree(tree, desired_height)

    with tempfile.TemporaryDirectory() as tmp:
        start, trees, script = (Path(tmp, name) for name in ("start.tree", "mcmc.trees", "mcmc.rev"))
        tree.write_tree_newick(str(start))

        script.write_text(
            REV_TEMPLATE.format(
                start=start,
                trees=trees,
                speciation=args.speciation,
                extinction=args.extinction,
            )
        )
        subprocess.run(["rb", str(script)], check=True, stdout=sys.stderr)

        final_newick = re.sub(r"\[&.*?\]", "", trees.read_text().strip().splitlines()[-1].split("\t")[-1])

        if args.outgroup_ratio is not None:
            final_newick = attach_outgroup(final_newick, args.outgroup_ratio, args.outgroup_name)

        if args.output:
            Path(args.output).write_text(final_newick + "\n")
        else:
            print(final_newick)


if __name__ == "__main__":
    main()

