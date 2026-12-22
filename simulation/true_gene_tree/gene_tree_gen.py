import os
import subprocess
import re

#Set population size here
Ne = 200000


def strip_zero_branch(newick_str: str) -> str:
    return re.sub(r":0+(\.0+)?(?=;)", "", newick_str)


def run_simphy(base_dir):
    if not os.path.isdir(base_dir):
        print(f"The directory {base_dir} does not exist.")
        return

    subdirs = [
        os.path.join(base_dir, d)
        for d in os.listdir(base_dir)
        if os.path.isdir(os.path.join(base_dir, d))
    ]

    for subdir in subdirs:
        output_dir = os.path.join(subdir, length)
        os.makedirs(output_dir, exist_ok=True)

        tree_files = [
            f for f in os.listdir(subdir) if f.endswith(".trees") or f.endswith(".tree")
        ]
        seed_list = [
            4101001490,
            739400717,
            1152690129,
            1706787942,
            2476384550,
            3649613600,
            3720858913,
            2905289116,
            2367000813,
            3988768846,
            2016607751,
            1177032069,
            3817353971,
            2778236098,
            1813091835,
            2799651389,
            458373600,
            2232413850,
            1591854836,
            3063099831,
            776514689,
            3072882181,
            1812412324,
            4209987102,
            1121081042,
            590784655,
            1897125381,
            1118457663,
            2880070944,
            1704298417,
            3153455460,
            1632255502,
            2593301495,
            1174796139,
            2654137742,
            1872616976,
            2546837038,
            26941714,
            3883565947,
            4179852368,
            1624422785,
            4019094115,
            808364857,
            272279623,
            324778423,
            2048161442,
            1854654123,
            4130444672,
            1844179517,
            2147360958,
        ]
        # seed_list = [
        #     4101001490,
        #     739400717,
        #     1152690129,
        #     1706787942,
        #     2476384550,
        #     3649613600,
        #     3720858913,
        #     2905289116,
        #     2367000813,
        #     3988768846,
        #     2016607751,
        #     1177032069,
        #     3817353971,
        #     2778236098,
        #     1813091835,
        #     2799651389,
        #     458373600,
        #     2232413850,
        #     1591854836,
        #     3063099831,
        #     776514689,
        #     3072882181,
        #     1812412324,
        #     4209987102,
        #     1121081042,
        #     590784655,
        #     1897125381,
        #     1118457663,
        #     2880070944,
        #     1704298417,
        #     3153455460,
        #     1632255502,
        #     2593301495,
        #     1174796139,
        #     2654137742,
        #     1872616976,
        #     2546837038,
        #     26941714,
        #     3883565947,
        #     4179852368,
        #     1624422785,
        #     4019094115,
        #     808364857,
        #     272279623,
        #     324778423,
        #     2048161442,
        #     1854654123,
        #     4130444672,
        #     1844179517,
        #     2147360958,
        #     1366878259,
        #     1223640742,
        #     168583815,
        #     2761195285,
        #     518754185,
        #     2149285569,
        #     3127254507,
        #     2405130688,
        #     3562962212,
        #     961551221,
        #     743416829,
        #     873230203,
        #     1937121347,
        #     2591354389,
        #     3383197010,
        #     3600911338,
        #     2604442775,
        #     2020864597,
        #     1914421057,
        #     3549964800,
        #     3128951936,
        #     1825806507,
        #     2305742694,
        #     1813724168,
        #     2108176279,
        # ]

        if len(seed_list) < len(tree_files):
            raise Exception("Need to increase number of seeds!")

        for i, tree_file in enumerate(tree_files):
            tree_path = os.path.join(subdir, tree_file)
            with open(tree_path, "r") as file:
                tree_content = file.read()
            tree_content = strip_zero_branch(tree_content)
            simphy_command = [
                "simphy",
                "-s",
                tree_content,
                "-rl",
                "f:5000",
                "-rg",
                "1",
                "-sp",
                f"f:{Ne}",  # population size from Ne parameter
                "-hs",
                "ln:1.5,1",
                "-hl",
                "ln:1.2,1",
                "-hg",
                "ln:1.4,1",
                "-su",
                "e:10000000",
                "-cs",
                str(seed_list[i]),
                "-o",
                os.path.join(output_dir, tree_file),
            ]

            try:
                subprocess.run(
                    simphy_command, input=tree_content, text=True, check=True
                )
                print(f"Processed {tree_file} for {length}.")
            except subprocess.CalledProcessError as e:
                print(f"Error processing {tree_file} for {length}: {e}")


if __name__ == "__main__":
    length = "2M"
    base_directory = "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup" # point to folder contains species tree with branch length
    run_simphy(base_directory)
