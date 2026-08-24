# your path
setwd('\\Supplementary Data')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-MCMC.R')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-Phylogenetic signal.R')
################## import data ##############################################
tree <- read.nexus('Supplementary_Data_1.tre')
tree <- force.ultrametric(tree, method = 'extend')
tree.label <- tree$tip.label
tree.list <- lapply(1:10, function(i){
  sub.tree <- keep.tip(tree, sample(tree.label, 200, replace = F))
  sub.tree$edge.length <- sub.tree$edge.length/max(sub.tree$edge.length)
  return(sub.tree)
})
plot(tree.list[[1]])
