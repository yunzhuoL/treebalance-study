library(ape)

tree <- read.tree("birds_100taxa_concatenation.tre")

# root on an ingroup taxon first
tree <- root(tree, outgroup = "Alectura_lathami", resolve.root = TRUE, edgelabel = TRUE)
# root at outgroups
tree <- root(tree, outgroup = c("Struthio_camelus", "Casuarius_casuarius", "Apteryx_owenii",
                                "Rhea_americana", "Nothoprocta_ornata", "Nothoprocta_pentlandii"),
                                 resolve.root = TRUE, edgelabel = TRUE)

write.tree(tree, "birds_100taxa_concatenation_rooted.tre")