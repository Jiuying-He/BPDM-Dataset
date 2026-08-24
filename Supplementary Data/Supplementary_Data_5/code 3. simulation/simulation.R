# your path
setwd('\\Supplementary Data')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-MCMC.R')
source('Supplementary_Data_5\\code 1. raw function\\RAW FUNCTION-Phylogenetic signal.R')
# ################## simulation ######################
# sim.func <- function(pi, lambda = 1, tree,  sim.n = 200){
#   pi1 <- pi[1]
#   pi2 <- pi[2]
#   pi3 <- pi[3]
#   pi4 <- pi[4]
#   R <- lambda*cbind(c(pi1-1, pi1, pi1, pi1), c(pi2, pi2-1, pi2, pi2), c(pi3, pi3, pi3-1, pi3), c(pi4, pi4, pi4, pi4-1))
#   sim.data <- do.call('cbind', lapply(1:sim.n, function(i){
#     sim.d <- as.character(rTraitDisc(tree, model = R, freq = pi, root.value = 3, states = c('0|0', '1|0', '0|1', '1|1')))
#   }))
#   rownames(sim.data) <- tree$tip.label
#   sim.rlt.list.4state <- lapply(1:ncol(sim.data), function(i){
#     merge.tree.trait <- data.frame(Species = rownames(sim.data), co.trait = sim.data[,i])
#     parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = merge.tree.trait, mod.type = 'AS')
#     rlt <- gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, parms_init = parms_init, ode.predict.tmax = 600, mod.type = 'AS', mcmc.n = 10000)
#     optim.rlt <- optimal.mod.func.dependent(rlt, merge.tree.trait, mod.type = 'AS', max.times = 500)
#     return(list(rlt, optim.rlt))
#   })
# }
sim.func <- function(pi, lambda = 1, tree,  sim.n = 200){
  pi1 <- pi[1]
  pi2 <- pi[2]
  pi3 <- pi[3]
  pi4 <- pi[4]
  R <- lambda*cbind(c(pi1-1, pi1, pi1, pi1), c(pi2, pi2-1, pi2, pi2), c(pi3, pi3, pi3-1, pi3), c(pi4, pi4, pi4, pi4-1))
  sim.rlt.list.4state <- lapply(1:sim.n, function(i){
    sim.data <- as.character(rTraitDisc(tree, model = R, freq = pi, root.value = 3, states = c('0|0', '1|0', '0|1', '1|1')))
    names(sim.data) <- tree$tip.label
    merge.tree.trait <- data.frame(Species = names(sim.data), co.trait = sim.data)
    parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = merge.tree.trait, mod.type = 'AS')
    rlt <- tryCatch({gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, parms_init = parms_init, ode.predict.tmax = 600, mod.type = 'AS', mcmc.n = 10000)}, error = function(i) NULL) 
    k <- 1
    while (is.null(rlt) & k < 10){
      k <- k + 1
      sim.data <- as.character(rTraitDisc(tree, model = R, freq = pi, root.value = 3, states = c('0|0', '1|0', '0|1', '1|1')))
      names(sim.data) <- tree$tip.label
      merge.tree.trait <- data.frame(Species = names(sim.data), co.trait = sim.data)
      parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = merge.tree.trait, mod.type = 'AS')
      rlt <- tryCatch({gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, parms_init = parms_init, ode.predict.tmax = 600, mod.type = 'AS', mcmc.n = 10000)}, error = function(i) NULL) 
    }
    optim.rlt <- tryCatch({optimal.mod.func.dependent(rlt, merge.tree.trait, mod.type = 'AS', max.times = 500)}, error = function(i) NULL) 
    return(list(rlt, optim.rlt))
  })
}
# varying across tree, pi and lambda
# parametric settings
delta.x <- seq(0.01, 0.15, 0.02)
pi.dat <- as.data.frame(do.call('cbind', lapply(delta.x, function(i){
   x <- 1/4 - 6/4*i
   pi3 <- x
   pi1 <- x + i
   pi4 <- x + 2*i
   pi2 <- x + 3*i
   return(c(pi1, pi2, pi3, pi4))
})))
lambda <- c(0.1, 0.5, 1, 5, 10)
set.seed(0)
tree.list <- lapply(1:400, function(i)force.ultrametric(rtree(400), method = 'extend'))
# varying across tree, pi and lambda
set.seed(0)
rlt.varing.pi <- lapply(pi.dat, function(i){
  sim.rlt <- sim.func(pi = i, tree = tree.list[[1]])
})
set.seed(0)
rlt.varing.lambda <- lapply(lambda, function(i){
  sim.rlt <- sim.func(lambda = i, pi = pi.dat[,1], tree = tree.list[[1]])
})
set.seed(0)
rlt.varing.tree <- lapply(tree.list, function(i){
  sim.rlt <- sim.func(pi = pi.dat[,1], tree = i)
})
# rlt.varing.pi <- lapply(pi.dat, function(i){
#   k <- 1
#   sim.rlt <- tryCatch({sim.func(pi = i, tree = tree.list[[k]])}, error = function(i) NULL)
#   while (is.null(sim.rlt)) {
#     k <- k + 1
#     sim.rlt <- tryCatch({sim.func(pi = i, tree = tree.list[[k]])}, error = function(i) NULL)
#   }
# })
# rlt.varing.lambda <- lapply(lambda, function(i){
#   k <- 1
#   sim.rlt <- tryCatch({sim.func(lambda = i, pi = pi.dat[,1], tree = tree.list[[k]])}, error = function(i) NULL)
#   while (is.null(sim.rlt)) {
#     k <- k + 1
#     sim.rlt <- tryCatch({sim.func(lambda = i, pi = pi.dat[,1], tree = tree.list[[k]])}, error = function(i) NULL)
#   }
# })
# rlt.varing.tree <- lapply(tree.list, function(i){
#   sim.rlt <- tryCatch({sim.func(pi = pi.dat[,1], tree = i)}, error = function(i) NULL)
# })
# plot dynamics and boxplot
# plt.ribbon(sim.rlt.list.4state.100, sub.tree, nstate = 4, low.quantile = 0.025, high.quantile = 0.975)
# ggplt.fitness.boxplot(sim.rlt.list.4state.100, ylim = c(0,0.08), tip.length = 0.01, p.pose = c(0.06, 0.065, 0.07,0.055), n.state = 4)
# ggplt.ancestral.boxplot(sim.rlt.list.4state.100, ylim = c(0,1.1), tip.length = 0.01, p.pose = c(1, 0.9, 1.05, 0.95), n.state = 4)

load('Supplementary_Data_5//code 3. simulation//scriplt//sim.rlt.pi.4.lambda.1-m.RData')
sim.rlt.list.4state[[1]][[1]][[3]]

dist.fitness <- do.call('rbind', lapply(sim.rlt.list.4state, function(i){
  tryCatch({exp(i[[2]][['parms']])}, error = function(i) NULL)
}))

dist.initial <- do.call('rbind', lapply(sim.rlt.list.4state, function(i){
  (i[[2]][['init.value']])
}))

boxplot(dist.fitness)
boxplot(dist.initial)




