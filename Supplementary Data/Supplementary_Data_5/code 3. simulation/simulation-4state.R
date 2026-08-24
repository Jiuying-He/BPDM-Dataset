# your path
setwd('\\Supplementary Data')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-MCMC.R')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-Phylogenetic signal.R')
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
################## simulation ######################
set.seed(0)
sim.func <- function(pi, lambda = 1, tree,  sim.n = 200){
  pi1 <- pi[1]
  pi2 <- pi[2]
  pi3 <- pi[3]
  pi4 <- pi[4]
  R <- lambda*cbind(c(pi1-1, pi1, pi1, pi1), c(pi2, pi2-1, pi2, pi2), c(pi3, pi3, pi3-1, pi3), c(pi4, pi4, pi4, pi4-1))
  sim.data <- do.call('cbind', lapply(1:sim.n, function(i){
    sim.d <- as.character(rTraitDisc(tree, model = R, freq = pi, root.value = 3, states = c('0|0', '1|0', '0|1', '1|1')))
  }))
  rownames(sim.data) <- tree$tip.label
  sim.rlt.list.4state <- lapply(1:ncol(sim.data), function(i){
    tree.trait$co.trait <- sim.data[,i]
    parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = tree.trait, mod.type = 'AS')
    rlt <- gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = tree.trait, parms_init = parms_init, ode.predict.tmax = 600, mod.type = 'AS', mcmc.n = 10000)
    optim.rlt <- optimal.mod.func.dependent(rlt, tree.trait, mod.type = 'AS', max.times = 500)
    return(list(rlt, optim.rlt))
  })
}
# varying across pi and lambda
delta.x <- c(0.01,0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15)
pi.dat <- as.data.frame(do.call('cbind', lapply(delta.x, function(i){
   x <- 1/4 - 6/4*i
   pi3 <- x
   pi1 <- x + i
   pi4 <- x + 2*i
   pi2 <- x + 3*i
   return(c(pi1, pi2, pi3, pi4))
})))
lambda <- c(0.1, 0.5, 1, 5, 10)

rlt.varing.pi <- lapply(pi.dat, function(i){
  sim.rlt <- sim.func(i, tree = tree)
})

# rlt.varing.lambda <- lapply(lambda, function(i){
#   sim.rlt <- sim.func(lambda = i, pi = pi.dat[,1], tree = tree)
# })

# plot dynamics and boxplot
# plt.ribbon(sim.rlt.list.4state.100, sub.tree, nstate = 4, low.quantile = 0.025, high.quantile = 0.975)
# ggplt.fitness.boxplot(sim.rlt.list.4state.100, ylim = c(0,0.08), tip.length = 0.01, p.pose = c(0.06, 0.065, 0.07,0.055), n.state = 4)
# ggplt.ancestral.boxplot(sim.rlt.list.4state.100, ylim = c(0,1.1), tip.length = 0.01, p.pose = c(1, 0.9, 1.05, 0.95), n.state = 4)









