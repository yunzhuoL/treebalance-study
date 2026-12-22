library(ape)

tree <- read.tree("plants_100taxa_concatenation.tre")

tree <- root(tree, outgroup = c("ASZK", "DBYD", "IRZA"), resolve.root = TRUE)

write.tree(tree, "plants_100taxa_concatenation_rooted.tre")