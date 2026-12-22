library(ape)
library(poweRbal)
library(treebalance)


# Plants
plant_tree <- read.tree("plants/plants_100taxa_concatenation_rooted.tre")
plant_cci <- collessI(plant_tree, method = "corrected")

# Birds
bird_tree <- read.tree("birds/birds_100taxa_concatenation_rooted.tre")
bird_cci <- collessI(bird_tree, method = "corrected")
bird_sackin <- sackinI(bird_tree)
bird_sn <- symNodesI(bird_tree)

# Frogs
frog_tree <- read.tree("frogs/frogs_100taxa.tre")
frog_cci <- collessI(frog_tree, method = "corrected")

# Fish
fish_tree <- read.tree("fish/fish_100taxa.tre")
fish_cci <- collessI(fish_tree, method = "corrected")

# Butterflies and Moths
lepi_tree <- read.tree("lepi/lepi_100taxa.tre")
lepi_cci <- collessI(lepi_tree, method = "corrected")

print(round(plant_cci, 3), 2)
print(round(bird_cci, 3), 2)
print(round(frog_cci, 3), 2)
print(round(fish_cci, 3), 2)
print(round(lepi_cci, 3), 2)

#[1] 0.25
#[1] 0.22
#[1] 0.21
#[1] 0.19
#[1] 0.32

