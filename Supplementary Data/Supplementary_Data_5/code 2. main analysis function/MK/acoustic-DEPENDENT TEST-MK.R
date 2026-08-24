# your path
setwd('/Supplementary Data')
# source('RAW FUNCTION.R')
source('Supplementary_Data_5/code 1. raw function/RAW FUNCTION_MCMC_BPDM.R')
source('Supplementary_Data_5/code 1. raw function/RAW FUNCTION-Phylogenetic signal.R')
################## import data ##############################################
tree <- read.nexus('Supplementary_Data_1.tre')
tree <- force.ultrametric(tree, method = 'extend')
tree.trait <- read.csv2('Supplementary_Data_3.csv', sep = ',')
tree.trait.2 <- read.csv2('Supplementary_Data_4.csv', sep = ',')
sub.tree.trait.2 <- tree.trait.2[,c(1, 7)]
sub.tree.trait.1 <- tree.trait[,c(1,5)]
merge.tree.trait <- merge(sub.tree.trait.1, sub.tree.trait.2, by = 'Species')
co.trait <- sapply(1:nrow(merge.tree.trait), function(i){
  paste(merge.tree.trait[i,c(2,3)], collapse = '|')
})
merge.tree.trait$co.trait <- co.trait
# signal
signal <- D.stat.func(merge.tree.trait, tree, c('0|0', '1|0', '0|1', '1|1'))
###############################################################
###################### AS ##################################### 
###############################################################
######################## phylodynamics test ################################
parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = merge.tree.trait, mod.type = 'MK')
set.seed(0)
rlt <- gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, parms_init = parms_init, ode.predict.tmax = 600, mod.type = 'MK', mcmc.n = 10000)


################ select best model ########################
optim.rlt <- optimal.mod.func.dependent(rlt, merge.tree.trait, mod.type = 'MK', max.times = 500)
ggplot.phylodynamics.dependent(optim.rlt, ratio = 300, tree = tree, merge.tree.trait = merge.tree.trait, legend.pos = c(1,0.6), text.pos = c(80, 0.4),mapping = T)
pre.list <- extract.CI.func(rlt, optim.rlt, merge.tree.trait)
ggplot.parm.dependent.bar(pre.list)

