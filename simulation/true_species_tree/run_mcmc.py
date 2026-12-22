import glob
import os
import tempfile
import subprocess
from Bio import Phylo
from io import StringIO
import re

input_base  = '/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree' # point to starting trees folder
output_base = '/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/output'

trees_files = glob.glob(os.path.join(input_base, '**', '*.trees'), recursive=True)

for f in trees_files:
    rel_path = os.path.relpath(f, input_base)
    rel_dir  = os.path.dirname(rel_path)
    out_dir  = os.path.join(output_base, rel_dir)
    
    os.makedirs(out_dir, exist_ok=True)

    base_name  = os.path.splitext(os.path.basename(f))[0]
    out_trees  = os.path.join(out_dir, f"{base_name}.yule.trees")
    out_log    = os.path.join(out_dir, f"{base_name}.yule.log")

    revbayes_script = f"""
moves = VectorMoves()
monitors = VectorMonitors()

T <- readTrees("{f}")[1]

n_taxa <- T.ntips()
taxa   <- T.taxa()

timetree ~ dnBirthDeath(lambda=1e-6, mu=0, rho=1,
                        rootAge=T.rootAge(), samplingStrategy="uniform",
                        condition="time", taxa=taxa)
timetree.setValue(T)

moves.append(mvNodeTimeSlideUniform(timetree, weight=30.0))

mymodel = model(timetree)

monitors.append( mnFile(filename="{out_trees}", printgen=50000, timetree) )
monitors.append( mnModel(filename="{out_log}",   printgen=100) )

mymcmc = mcmc(mymodel, moves, monitors)
mymcmc.run(generations=50000)
q()
"""
    with tempfile.NamedTemporaryFile('w+', delete=False) as tmp:
        tmp.write(revbayes_script)
        script_path = tmp.name

    subprocess.run(['rb', '--file', script_path], check=True)
    os.remove(script_path)
    print(f"processed {f!r} → outputs in {out_dir!r}")

yule_files = glob.glob(os.path.join(output_base, '**', '*.yule.trees'), recursive=True)

for yt in yule_files:
    with open(yt) as fh:
        lines = [L.strip() for L in fh if L.strip()]
    last_line  = lines[-1]
    newick_col = last_line.split('\t')[-1]
    newick_str = re.sub(r'\[&.*?\]', '', newick_col)

    tree = Phylo.read(StringIO(newick_str), 'newick')
    base = os.path.splitext(os.path.basename(yt))[0]
    out_final = os.path.join(os.path.dirname(yt), f"yule_{base}.tree")
    Phylo.write(tree, out_final, 'newick')
    print(f"[OK] wrote {out_final!r}")

for ext in ('*.yule.trees', '*.yule.log'):
    for path in glob.glob(os.path.join(output_base, '**', ext), recursive=True):
        os.remove(path)
