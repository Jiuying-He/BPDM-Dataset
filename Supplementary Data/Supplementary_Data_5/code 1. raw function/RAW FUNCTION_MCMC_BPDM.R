library("rcolgem")
library("ape")
library("phytools")
library("future.apply")
library("adaptMCMC")
library("ggplot2")
library("broom")
library("stringr")
library(fmcmc)
####################################################
#
# model structure
#
#               beta12
#   I1 0,0 -------------- 1,0 I2
#       |      beta21      |
#       |                  |
#       |                  |
# beta13|           beta24 |
#       |beta31            |beta42
#       |     beta34       |
#   I3 0,1 -------------- 1,1 I4
#             beta43
# in this study 0|0, 1|0, 0|1, and 1|1 are coded as 1,2,3,4 for convenience
##################################################
# parameter description:
# 'AS' denotes to the adaptation model
# 'MK' denotes to the Pagel's model
####################################################
# data form of variable merge.tree.trait
#
# must have name ??co-trait?? and ??Species??
#
####################################################
#
# code application sample:
#
# parms_init <- parms.init.func.dependent(tree = tree, merge.tree.trait = merge.tree.trait, mod.type = 'AS')
#
# rlt <- gloable.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, parms_init = parms_init, ode.predict.tmax = 500, mod.type = 'AS')
#
# optim.rlt <- optimal.mod.func.dependent(rlt, merge.tree.trait, mod.type = 'AS', max.times = 500)
#
# ggplot.phylodynamics.dependent(optim.rlt, ratio = 400, tree = tree, merge.tree.trait = merge.tree.trait, legend.pos = c(1,1))

####################################################
####################
# calculate the sample size of each state in the binary-coded bivariate trait
####################

my_binaryDatedTree <- function(phylo, sampleTimes, sampleStates = NULL, sampleStatesAnnotations = NULL) {
  if (length(phylo$tip.label) < 2) {
    stop(sprintf("Object class phylo must have >=2 tips; got %d. Check upstream pruning and name matching.", length(phylo$tip.label)))
  }
  if (phylo$Nnode != length(phylo$tip.label) - 1) {
    # Attempt to resolve polytomies or singleton nodes before aborting
    phylo <- tryCatch(
      {
        multi2di(phylo)
      },
      error = function(e) phylo
    )
    phylo <- tryCatch(
      {
        collapse.singles(phylo)
      },
      error = function(e) phylo
    )
  }
  if (phylo$Nnode != length(phylo$tip.label) - 1) {
    stop(
      sprintf(
        "Object class phylo is not a binary tree (ntips=%d, Nnode=%d).",
        length(phylo$tip.label),
        phylo$Nnode
      )
    )
  }
  if (is.null(names(sampleTimes))) {
    stop("sampleTimes vector must have names of tip labels")
  }
  # Ensure sampleTimes covers all tips
  missing_nms <- setdiff(phylo$tip.label, names(sampleTimes))
  if (length(missing_nms) > 0) {
    stop(sprintf(
      "sampleTimes missing %d tip labels; e.g.: %s",
      length(missing_nms), paste(head(missing_nms, 5), collapse = ", ")
    ))
  }
  if (is.null(sampleStates) & !is.null(sampleStatesAnnotations)) {
    sampleStates <- .infer.sample.states.from.annotation(
      phylo,
      sampleStatesAnnotations
    )
  }
  if (is.null(sampleStates) & is.null(sampleStatesAnnotations)) {
    sampleStates <- t(t(rep(1, length(phylo$tip.label))))
    rownames(sampleStates) <- phylo$tip.label
  }
  if (is.null(rownames(sampleStates))) {
    stop("sampleStates matrix must have row names of tip labels")
  }
  if (!all(is.na(sampleStates))) {
    if (!is.matrix(sampleStates)) {
      stop("sampleStates must be a matrix (not a data.frame)")
    }
  }
  phylo$sampleTimes <- sampleTimes[phylo$tip.label]
  phylo$sampleStates <- sampleStates[phylo$tip.label, ]
  if (is.vector(phylo$sampleStates)) {
    phylo$sampleStates <- t(t(phylo$sampleStates))
  }
  calculate_heights <- getFromNamespace(".calculate.heights", "rcolgem")
  calculate_edgemap <- getFromNamespace(".calculate.edgemap", "rcolgem")
  initialize_states <- getFromNamespace(".initialize.states", "rcolgem")
  phylo <- calculate_heights(phylo)
  phylo <- calculate_edgemap(phylo)
  phylo <- initialize_states(phylo)
  phylo$coalescentRates <- rep(0, (phylo$Nnode + length(phylo$tip.label)))
  phylo$coalescentSurvivalProbability <- rep(0, (phylo$Nnode +
    length(phylo$tip.label)))
  phylo$logCoalescentSurvivalProbability <- rep(-Inf, (phylo$Nnode +
    length(phylo$tip.label)))
  inodes <- (length(phylo$tip.label) + 1):length(phylo$heights)
  inodes <- (length(phylo$tip.label) + 1):length(phylo$heights)
  # protect against pathological trees causing infinite/very long loops
  iter <- 0L
  max_iter <- 1e05
  cond_fun <- function() {
    any(phylo$heights[inodes] < phylo$heights[phylo$daughters[inodes, 1]]) | any(phylo$heights[inodes] < phylo$heights[phylo$daughters[inodes, 2]])
  }
  while (cond_fun() && iter <= max_iter) {
    iter <- iter + 1L
    phylo$heights[inodes] <- sapply(inodes, function(alpha) {
      max(
        phylo$heights[alpha],
        phylo$heights[phylo$daughters[alpha, ]]
      )
    })
  }
  if (iter > max_iter) {
    warning(sprintf("my_binaryDatedTree: reached max_iter=%d while adjusting heights; tree may be pathological. Proceeding with current heights.", max_iter))
  }
  for (i in 1:nrow(phylo$edge)) {
    phylo$edge.length[i] <- phylo$heights[phylo$edge[i, 1]] -
      phylo$heights[phylo$edge[i, 2]]
  }
  phylo$n <- length(phylo$tip.label)
  class(phylo) <- c("binaryDatedTree", "phylo")
  return(phylo)


  binaryDatedTree(tree, sampleTimes, sampleStates, sampleStatesAnnotations)
}
assignInNamespace("binaryDatedTree", my_binaryDatedTree, ns = "rcolgem")


sample.I1.I2.I3.I4.func.dependent <- function(merge.tree.trait) {
  sample <- sapply(c("0|0", "1|0", "0|1", "1|1"), function(i) {
    length(which(merge.tree.trait$co.trait == i))
  })
}
####################
# permutation test of the information the each state contains
####################
permute.sample.cdf <- function(merge.tree.trait, sample.times = 1000) {
  co.trait <- merge.tree.trait$co.trait
  split.co.trait <- do.call("rbind", lapply(co.trait, function(i) {
    unlist(strsplit(i, split = "|"))[-2]
  }))
  cdf <- do.call("rbind", lapply(1:sample.times, function(j) {
    permut.merge.tree.trait <- merge.tree.trait
    trait1.permut <- sample(split.co.trait[, 1], length(split.co.trait[, 1]), F)
    trait2.permut <- sample(split.co.trait[, 2], length(split.co.trait[, 2]), F)
    co.trait.permut <- paste(trait1.permut, trait2.permut, sep = "|")
    permut.merge.tree.trait$co.trait <- co.trait.permut
    cdf <- sample.I1.I2.I3.I4.func.dependent(permut.merge.tree.trait)
    cdf <- cdf / sum(cdf)
  }))
  state.freq <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait)
  state.freq <- state.freq / sum(state.freq)
  p.value <- sapply(1:ncol(cdf), function(i) {
    p.value <- length(which(cdf[, i] > state.freq[i])) / nrow(cdf)
  })
  return(list(cdf, p.value))
}
####################
# internal function called by co.trait.evol.phylodynamics.dependent
# prune the phylogenetic tree to get the subtree only containing the given tip nodes
####################
tree.pruning.func <- function(tree, remaining) {
  remaining <- unique(remaining)
  remaining <- intersect(remaining, tree$tip.label)
  if (length(remaining) < 2) {
    stop(sprintf(
      "tree.pruning.func: after matching, only %d tip(s) remain. Check Species names vs tree tip labels.",
      length(remaining)
    ))
  }
  keep.tip(tree, remaining)
}
###################
# internal function called by co.trait.evol.phylodynamics.dependent
# convert the phylogenetic tree to the form of the binaryDatedTree
###################
conver.bdt.func <- function(pruned.tree) {
  if (!inherits(pruned.tree, "phylo")) {
    stop(sprintf(
      "conver.bdt.func: input must be 'phylo'; got class: %s",
      paste(class(pruned.tree), collapse = ", ")
    ))
  }
  if (length(pruned.tree$tip.label) < 2) {
    stop(sprintf("conver.bdt.func: need >=2 tips; got %d. Upstream pruning likely too strict.", length(pruned.tree$tip.label)))
  }
  pruned.tree <- tryCatch(ape::multi2di(pruned.tree), error = function(e) pruned.tree)
  pruned.tree <- tryCatch(ape::collapse.singles(pruned.tree), error = function(e) pruned.tree)
  # robust tree height
  tree_height <- tryCatch({
    max(ape::branching.times(pruned.tree))
  }, error = function(e) {
    max(ape::node.depth.edgelength(pruned.tree))
  })
  sampleTimes <- setNames(rep(tree_height, length(pruned.tree$tip.label)), pruned.tree$tip.label)
  # Use the patched version to avoid sampleStates NA-length issue across sessions
  bdt <- my_binaryDatedTree(pruned.tree, sampleTimes = sampleTimes, sampleStates = NULL, sampleStatesAnnotations = NULL)
  return(bdt)
}
##################
# core function
# calculate initial values for iterations of the model parameters
#################
parms.init.func.dependent <- function(AS.parm = c(s1 = NULL, s2 = NULL, s3 = NULL, s4 = NULL),
                                      MK.parm = c(beta12 = 1e-4, beta21 = 1e-4, beta13 = 1e-4, beta31 = 1e-4, beta24 = 1e-4, beta42 = 1e-4, beta34 = 1e-4, beta43 = 1e-4),
                                      HMM.parm = c(
                                        beta12 = 0.01, beta13 = 0.01, beta24 = 0.01, beta34 = 0.01,
                                        delta12 = 0.01, delta13 = 0.01, delta24 = 0.01, delta34 = 0.01,
                                        k1 = 0.5, k2 = 0.5, k3 = 0.5, k4 = 0.5
                                      ),
                                      ode.init = c(I1 = NULL, I2 = NULL, I3 = NULL, I4 = NULL),
                                      t0 = 0, tree, merge.tree.trait, mod.type = "AS") {
  sample.I1.I2.I3.I4 <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait)
  N <- length(tree$tip.label)
  if (sum(ode.init) == 0) {
    tip.data <- merge.tree.trait$co.trait
    names(tip.data) <- merge.tree.trait$Species
    as <- ace(tip.data, tree, type = "discrete")
    frac <- as$lik.anc[1, ]
    I1.num <- N * frac[which(names(frac) == "0|0")]
    I2.num <- N * frac[which(names(frac) == "1|0")]
    I3.num <- N * frac[which(names(frac) == "0|1")]
    I4.num <- N * frac[which(names(frac) == "1|1")]
    init <- unname(c(I1.num, I2.num, I3.num, I4.num))
  } else {
    I1.num <- ode.init[1]
    I2.num <- ode.init[2]
    I3.num <- ode.init[3]
    I4.num <- N - I1.num - I2.num - I3.num
    init <- unname(c(I1.num, I2.num, I3.num, I4.num))
  }

  if (mod.type == "AS") {
    if (sum(AS.parm) == 0) {
      parm.mod <- 0.1 * unname(c(
        s1 = sample.I1.I2.I3.I4[1] / sum(sample.I1.I2.I3.I4),
        s2 = sample.I1.I2.I3.I4[2] / sum(sample.I1.I2.I3.I4),
        s3 = sample.I1.I2.I3.I4[3] / sum(sample.I1.I2.I3.I4),
        s4 = sample.I1.I2.I3.I4[4] / sum(sample.I1.I2.I3.I4)
      ))
    } else {
      parm.mod <- AS.parm
    }
    parms <- list(
      s1 = parm.mod[1], s2 = parm.mod[2], s3 = parm.mod[3], s4 = parm.mod[4],
      I1 = init[1], I2 = init[2], I3 = init[3], I4 = init[4], t0 = t0
    )
  }
  if (mod.type == "MK") {
    parms <- list(
      beta12 = MK.parm[1], beta21 = MK.parm[2], beta13 = MK.parm[3], beta31 = MK.parm[4],
      beta24 = MK.parm[5], beta42 = MK.parm[6], beta34 = MK.parm[7], beta43 = MK.parm[8],
      init[1], I2 = init[2], I3 = init[3], I4 = init[4], t0 = t0
    )
  }
  if (mod.type == "HMM") {
    parms <- list(
      beta12 = HMM.parm[1], beta13 = HMM.parm[2], beta24 = HMM.parm[3], beta34 = HMM.parm[4],
      delta12 = HMM.parm[5], delta13 = HMM.parm[6], delta24 = HMM.parm[7], delta34 = HMM.parm[8],
      k1 = HMM.parm[9], k2 = HMM.parm[10], k3 = HMM.parm[11], k4 = HMM.parm[12],
      I1 = init[1], I2 = init[2], I3 = init[3], I4 = init[4], t0 = t0
    )
  }


  return(parms)
}
########################
# internal function called by co.trait.evol.phylodynamics.dependent and predict.ode.dependent
# select the ith equations in the model. This equation is applied to the subtree i
########################
DemeDynamics.output.func.dependent <- function(index, mod.type = "HMM", merge.tree.trait) {
  N <- nrow(merge.tree.trait)

  if (mod.type == "AS") {
    beta21 <- paste0(paste0("parms$s1*(I1/", N, ")*(1-I1/", N, ")"))
    beta31 <- paste0(paste0("parms$s1*(I1/", N, ")*(1-I1/", N, ")"))
    beta12 <- paste0(paste0("parms$s2*(I2/", N, ")*(1-I2/", N, ")"))
    beta13 <- paste0(paste0("parms$s3*(I3/", N, ")*(1-I3/", N, ")"))
    beta34 <- paste0(paste0("parms$s4*(I4/", N, ")*(1-I4/", N, ")"))
    beta24 <- paste0(paste0("parms$s4*(I4/", N, ")*(1-I4/", N, ")"))
    beta43 <- paste0(paste0("parms$s3*(I3/", N, ")*(1-I3/", N, ")"))
    beta42 <- paste0(paste0("parms$s2*(I2/", N, ")*(1-I2/", N, ")"))


    ode.dynamics <- c(
      I1 = paste0(paste0("I2*", beta21), paste0("+I3*", beta31), paste0(paste0(" - I1*(", paste(beta13, beta12, sep = "+")), ")")),
      I2 = paste0(paste0("I1*", beta12), paste0("+I4*", beta42), paste0(paste0(" - I2*(", paste(beta21, beta24, sep = "+")), ")")),
      I3 = paste0(paste0("I1*", beta13), paste0("+I4*", beta43), paste0(paste0(" - I3*(", paste(beta31, beta34, sep = "+")), ")")),
      I4 = paste0(paste0("I2*", beta24), paste0("+I3*", beta34), paste0(paste0(" - I4*(", paste(beta42, beta43, sep = "+")), ")"))
    )
  }

  if (mod.type == "MK") {
    ode.dynamics <- c(
      I1 = "parms$beta12*I3+parms$beta21*I2 - (parms$beta12*I1+parms$beta13*I1)",
      I2 = "parms$beta42*I4+parms$beta12*I1 - (parms$beta21*I2+parms$beta24*I2)",
      I3 = "parms$beta13*I1+parms$beta43*I4 - (parms$beta31*I3+parms$beta34*I3)",
      I4 = "parms$beta24*I2+parms$beta34*I3 - (parms$beta42*I4+parms$beta43*I4)"
    )
  }

  if (mod.type == "HMM") {
    ode.dynamics <- c(
      I1 = "parms$beta12*I2+parms$delta12*parms$k2*I2+parms$beta13*I3+parms$delta13*parms$k3*I3 - (parms$beta12*I1+parms$beta13*I1+parms$delta12*parms$k1*I1+parms$delta13*parms$k1*I1)",
      I2 = "parms$beta12*I1+parms$delta12*parms$k1*I1+parms$beta24*I4+parms$delta24*parms$k4*I4 - (parms$beta12*I2+parms$beta24*I2+parms$delta12*parms$k2*I2+parms$delta24*parms$k2*I2)",
      I3 = "parms$beta13*I1+parms$delta13*parms$k1*I1+parms$beta34*I4+parms$delta34*parms$k4*I4 - (parms$beta13*I3+parms$beta34*I3+parms$delta13*parms$k3*I3+parms$delta34*parms$k3*I3)",
      I4 = "parms$beta24*I2+parms$delta24*parms$k2*I2+parms$beta34*I3+parms$delta34*parms$k3*I3 - (parms$beta34*I4+parms$beta24*I4+parms$delta24*parms$k4*I4+parms$delta34*parms$k4*I4)"
    )
  }
  split.dyna <- unlist(strsplit(ode.dynamics[index], split = " - "))
  deaths <- split.dyna[-1]
  names(deaths) <- paste("I", index, sep = "")
  births <- split.dyna[1]
  names(births) <- paste("I", index, sep = "")
  nonDemeDynamics <- ode.dynamics[-index]
  return(list(births = births, deaths = deaths, nonDemeDynamics = nonDemeDynamics))
}
##########################
# select the index of the corresponding state
##########################
state.denote.func.dependent <- function(i) {
  if (i == 1) {
    return("0|0")
  }
  if (i == 2) {
    return("1|0")
  }
  if (i == 3) {
    return("0|1")
  }
  if (i == 4) {
    return("1|1")
  }
}
########################
# restore the values of the parameters from their 'log' type
#######################
parm.func <- function(fit, n.keep = 500) {
  # defensive indexing: avoid negative or zero indices when fit has fewer rows than n.keep
  if (is.null(fit)) stop("parm.func: 'fit' is NULL")
  fit_mat <- as.matrix(fit)
  nr <- nrow(fit_mat)
  if (is.na(nr) || nr == 0) stop("parm.func: 'fit' has zero rows")
  start_row <- max(1, nr - n.keep + 1)
  sub <- fit_mat[start_row:nr, , drop = FALSE]
  vec <- exp(colMeans(sub))
  names.vec <- sapply(names(vec), function(i) {
    unlist(strsplit(i, split = "ln"))[2]
  })
  vec <- lapply(vec, function(i) {
    unname(i)
  })
  names(vec) <- names.vec
  return(vec)
}

#########################
# internal function called by gloable.trait.evol.phylodynamics.dependent
# parametric estimation for adaptation or Pagel's model based on the given subtree
#
# input:
# tree                      phylogenetic tree used in the study
# merge.tree.trait          data frame contains the samples of the phylogenetic tree
# index                     choose which subtree for parametric estimation ? index = 1,2,3,4
# parms_init                iniital values for iterations of the model parameters
# fgyResolution             Determines timestep of ODEs (larger values gives smaller time step) see detail in package 'rcolgem'
# method                    choose which methods for optimization see details in package 'bbmle'
# optimizer                 choose which optimization function to use see details in package 'bbmle'
# trace                     Logical: print parameter values tested? see details in package 'bbmle'
# reltol                    see details in package 'bbmle'
# mod type                  choose which evolution model? 'AS' = adaptation model 'MK' = Pagel's model

# output:
#
# fit                       the result of the parametric estimation calculated based on funticon 'mle2' in package 'bbmle'
#########################
co.trait.evol.phylodynamics.dependent <- function(tree, merge.tree.trait, index, parms_init, mcmc.n = 3000, mod.type = "AS", fgyResolution = 1000, n.keep = 500, progress.file = NULL) {
  sample.I1.I2.I3.I4 <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait)
  N <- length(tree$tip.label)
  remaining.inde <- merge.tree.trait[which(merge.tree.trait[, "co.trait"] == state.denote.func.dependent(index)), "Species"]
  # if pruned subtree has fewer than 2 tips, cannot fit parametric model reliably
  if (length(remaining.inde) < 2) {
    warning(sprintf("co.trait: index %d has <2 tips (n=%d); returning NULL fit", index, length(remaining.inde)))
    return(list(fit = NULL, loglike = NA))
  }
  pruned.tree <- tree.pruning.func(tree, remaining.inde)
  if (!inherits(pruned.tree, "phylo")) {
    stop(sprintf(
      "co.trait.evol.phylodynamics.dependent: pruned.tree is not 'phylo' (class=%s)",
      paste(class(pruned.tree), collapse = ", ")
    ))
  }
  bdt <- conver.bdt.func(pruned.tree)
  DemeDynamics.output.list <- DemeDynamics.output.func.dependent(index, mod.type, merge.tree.trait)
  births <- DemeDynamics.output.list[["births"]]
  deaths <- DemeDynamics.output.list[["deaths"]]
  nonDemeDynamics <- DemeDynamics.output.list[["nonDemeDynamics"]]
  t0 <- ceiling(bdt$maxSampleTime) - max(bdt$heights) - 1


  if (mod.type == "AS") {
    obj_fun <- function(par) {
      par <- unname(par)
      ._res <- tryCatch(
        {
          s1 <- exp(par[1])
          s2 <- exp(par[2])
          s3 <- exp(par[3])
          s4 <- exp(par[4])
          I2 <- exp(par[5])
          I3 <- exp(par[6])
          I4 <- exp(par[7])
          I1 <- N - I2 - I3 - I4
          if (I1 < 0) {
            I1 <- 0
          }
          parms <- parms_init
          parms$I4 <- I4
          parms$I1 <- I1
          parms$I2 <- I2
          parms$I3 <- I3
          parms$s1 <- s1
          parms$s2 <- s2
          parms$s3 <- s3
          parms$s4 <- s4
          x0 <- c(I1 = I1, I2 = unname(I2), I3 = unname(I3), I4 = unname(I4))
          x0 <- x0[c(index, c(1:4)[-index])]
          mll <- coalescent.log.likelihood(
            bdt,
            births, deaths, nonDemeDynamics,
            t0, x0,
            parms = parms,
            fgyResolution = fgyResolution,
            integrationMethod = "rk4"
          )
          ode.rlt <- solve.model.unstructured(
            t0, bdt$maxSampleTime, x0,
            births,
            deaths,
            nonDemeDynamics, parms
          )
          sum.num <- sum(ode.rlt[nrow(ode.rlt), 2] + ode.rlt[nrow(ode.rlt), 3] +
            ode.rlt[nrow(ode.rlt), 4] + ode.rlt[nrow(ode.rlt), 5])
          P.vec <- sapply(2:5, function(i) {
            ode.rlt[nrow(ode.rlt), i] / sum.num
          })
          sample.I1.I2.I3.I4.sort <- sample.I1.I2.I3.I4[c(index, c(1:4)[-index])]
          # P.vec[which((P.vec < 0))] <- 0
          logP <- log(P.vec)
          logP[which(is.nan(logP))] <- -Inf
          lik <- mll + sum(unname(sample.I1.I2.I3.I4.sort) * logP) - sum(I1 <= 0) * 1e+10
          lik
        },
        error = function(e) {
          diag <- list(type = "obj_fun_AS_error", par = par, error = conditionMessage(e), time = Sys.time(), index = index)
          fn <- file.path(tempdir(), paste0("mcmc_objfun_AS_err_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
          try(saveRDS(diag, file = fn), silent = TRUE)
          return(-1e20)
        }
      )
      if (!is.finite(._res) || is.nan(._res)) {
        diag <- list(type = "obj_fun_AS_nan", par = par, res = ._res, time = Sys.time(), index = index)
        fn2 <- file.path(tempdir(), paste0("mcmc_objfun_AS_nan_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
        try(saveRDS(diag, file = fn2), silent = TRUE)
        return(-1e20)
      }
      return(._res)
    }
    # Batched MCMC with per-step progress printing (avoid nsteps=1 vs thin constraint)
    ker <- fmcmc::kernel_ram()
    current <- c(
      lns1 = log(parms_init$s1), lns2 = log(parms_init$s2), lns3 = log(parms_init$s3), lns4 = log(parms_init$s4),
      lnI2 = log(parms_init$I2), lnI3 = log(parms_init$I3), lnI4 = log(parms_init$I4)
    )
    chain <- NULL
    .__done <- 0L

    print.every <- 5L
    while (.__done < mcmc.n) {
      .__remain <- as.integer(mcmc.n - .__done)
      if (.__remain == 1L) {
        .__nsteps <- 2L
        .__thin <- 2L
      } else {
        # use print.every as batch size so we print once per batch (every 5 steps)
        .__nsteps <- min(print.every, .__remain)
        .__thin <- 1L
      }
      MCMC.batch <- fmcmc::MCMC(obj_fun, initial = current, nsteps = .__nsteps, kernel = ker, thin = .__thin)
      .__k <- min(nrow(MCMC.batch), .__remain)
      if (is.null(chain)) chain <- MCMC.batch[seq_len(.__k), , drop = FALSE] else chain <- rbind(chain, MCMC.batch[seq_len(.__k), , drop = FALSE])
      current <- MCMC.batch[nrow(MCMC.batch), ]
      # Print once per batch (so output appears during the run after each batch completes)
      last_step <- .__done + .__k
      if ((last_step %% print.every) == 0L || last_step == mcmc.n) {
        msg <- paste0("[state ", index, "] step ", last_step, "/", mcmc.n)
        if (!is.null(progress.file)) {
          # overwrite file with latest progress
          try(writeLines(msg, con = progress.file), silent = TRUE)
        } else {
          cat("\r", msg, "\n", sep = "")
          flush.console()
        }
      }
      .__done <- .__done + .__k
    }
    fit <- chain
    fit_mat <- as.matrix(fit)
    nr <- nrow(fit_mat)
    start_row <- max(1, nr - n.keep + 1)
    sub_mat <- fit_mat[start_row:nr, , drop = FALSE]
    par <- colMeans(sub_mat)
    loglike <- obj_fun(par)
  }

  if (mod.type == "MK") {
    obj_fun <- function(par) {
      par <- unname(par)
      ._res <- tryCatch(
        {
          beta12 <- exp(par[1])
          beta21 <- exp(par[2])
          beta13 <- exp(par[3])
          beta31 <- exp(par[4])
          beta24 <- exp(par[5])
          beta42 <- exp(par[6])
          beta34 <- exp(par[7])
          beta43 <- exp(par[8])
          I2 <- exp(par[9])
          I3 <- exp(par[10])
          I4 <- exp(par[11])
          I1 <- N - I2 - I3 - I4
          parms <- parms_init
          parms$I4 <- I4
          parms$I1 <- I1
          parms$I2 <- I2
          parms$I3 <- I3
          parms$beta12 <- beta12
          parms$beta21 <- beta21
          parms$beta13 <- beta13
          parms$beta31 <- beta31
          parms$beta24 <- beta24
          parms$beta42 <- beta42
          parms$beta34 <- beta34
          parms$beta43 <- beta43
          x0 <- c(I1 = I1, I2 = unname(I2), I3 = unname(I3), I4 = unname(I4))
          x0 <- x0[c(index, c(1:4)[-index])]
          mll <- coalescent.log.likelihood(
            bdt,
            births, deaths, nonDemeDynamics,
            t0, x0,
            parms = parms,
            fgyResolution = fgyResolution,
            integrationMethod = "rk4"
          )

          ode.rlt <- solve.model.unstructured(
            t0, bdt$maxSampleTime, x0,
            births,
            deaths,
            nonDemeDynamics, parms
          )

          sum.num <- sum(ode.rlt[nrow(ode.rlt), 2] + ode.rlt[nrow(ode.rlt), 3] +
            ode.rlt[nrow(ode.rlt), 4] + ode.rlt[nrow(ode.rlt), 5])

          P.vec <- sapply(2:5, function(i) {
            ode.rlt[nrow(ode.rlt), i] / sum.num
          })
          sample.I1.I2.I3.I4.sort <- sample.I1.I2.I3.I4[c(index, c(1:4)[-index])]
          # P.vec[which((P.vec < 0))] <- 0
          logP <- log(P.vec)
          logP[which(is.nan(logP))] <- -Inf
          lik <- mll + sum(unname(sample.I1.I2.I3.I4.sort) * logP) - sum(I1 <= 0) * 1e+10
          lik
        },
        error = function(e) {
          diag <- list(type = "obj_fun_MK_error", par = par, error = conditionMessage(e), time = Sys.time(), index = index)
          fn <- file.path(tempdir(), paste0("mcmc_objfun_MK_err_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
          try(saveRDS(diag, file = fn), silent = TRUE)
          return(-1e20)
        }
      )
      if (!is.finite(._res) || is.nan(._res)) {
        diag <- list(type = "obj_fun_MK_nan", par = par, res = ._res, time = Sys.time(), index = index)
        fn2 <- file.path(tempdir(), paste0("mcmc_objfun_MK_nan_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
        try(saveRDS(diag, file = fn2), silent = TRUE)
        return(-1e20)
      }
      return(._res)
    }
    # Batched MCMC with per-step progress printing (avoid nsteps=1 vs thin constraint)
    ker <- fmcmc::kernel_ram()
    current <- c(
      lnbeta12 = log(parms_init$beta12), lnbeta21 = log(parms_init$beta21), lnbeta13 = log(parms_init$beta13), lnbeta31 = log(parms_init$beta31),
      lnbeta24 = log(parms_init$beta24), lnbeta42 = log(parms_init$beta42), lnbeta34 = log(parms_init$beta34), lnbeta43 = log(parms_init$beta43),
      lnI2 = log(parms_init$I2), lnI3 = log(parms_init$I3), lnI4 = log(parms_init$I4)
    )
    chain <- NULL

    print.every <- 5L
    while (.__done < mcmc.n) {
      .__remain <- as.integer(mcmc.n - .__done)
      if (.__remain == 1L) {
        .__nsteps <- 2L
        .__thin <- 2L
      } else {
        # use print.every as batch size so we print once per batch (every 5 steps)
        .__nsteps <- min(print.every, .__remain)
        .__thin <- 1L
      }
      MCMC.batch <- fmcmc::MCMC(obj_fun, initial = current, nsteps = .__nsteps, kernel = ker, thin = .__thin)
      .__k <- min(nrow(MCMC.batch), .__remain)
      if (is.null(chain)) chain <- MCMC.batch[seq_len(.__k), , drop = FALSE] else chain <- rbind(chain, MCMC.batch[seq_len(.__k), , drop = FALSE])
      current <- MCMC.batch[nrow(MCMC.batch), ]
      # Print once per batch (so output appears during the run after each batch completes)
      last_step <- .__done + .__k
      if ((last_step %% print.every) == 0L || last_step == mcmc.n) {
        msg <- paste0("[state ", index, "] step ", last_step, "/", mcmc.n)
        if (!is.null(progress.file)) {
          try(writeLines(msg, con = progress.file), silent = TRUE)
        } else {
          cat("\r", msg, "\n", sep = "")
          flush.console()
        }
      }
      .__done <- .__done + .__k
    }
    fit <- chain
    fit_mat <- as.matrix(fit)
    nr <- nrow(fit_mat)
    start_row <- max(1, nr - n.keep + 1)
    sub_mat <- fit_mat[start_row:nr, , drop = FALSE]
    par <- colMeans(sub_mat)
    loglike <- obj_fun(par)
  }

  if (mod.type == "HMM") {
    obj_fun <- function(par) {
      par <- unname(par)
      ._res <- tryCatch(
        {
          beta12 <- exp(par[1])
          beta13 <- exp(par[2])
          beta24 <- exp(par[3])
          beta34 <- exp(par[4])
          delta12 <- exp(par[5])
          delta13 <- exp(par[6])
          delta24 <- exp(par[7])
          delta34 <- exp(par[8])
          k1 <- exp(par[9])
          k2 <- exp(par[10])
          k3 <- exp(par[11])
          k4 <- exp(par[12])
          I2 <- exp(par[13])
          I3 <- exp(par[14])
          I4 <- exp(par[15])
          I1 <- N - I2 - I3 - I4
          if (I1 < 0) {
            I1 <- 0
          }
          parms <- parms_init
          parms$I4 <- I4
          parms$I1 <- I1
          parms$I2 <- I2
          parms$I3 <- I3
          parms$beta12 <- beta12
          parms$beta13 <- beta13
          parms$beta24 <- beta24
          parms$beta34 <- beta34
          parms$delta12 <- delta12
          parms$delta13 <- delta13
          parms$delta24 <- delta24
          parms$delta34 <- delta34
          parms$k1 <- k1
          parms$k2 <- k2
          parms$k3 <- k3
          parms$k4 <- k4
          x0 <- c(I1 = I1, I2 = unname(I2), I3 = unname(I3), I4 = unname(I4))
          x0 <- x0[c(index, c(1:4)[-index])]
          mll <- coalescent.log.likelihood(
            bdt,
            births, deaths, nonDemeDynamics,
            t0, x0,
            parms = parms,
            fgyResolution = fgyResolution,
            integrationMethod = "rk4"
          )

          ode.rlt <- solve.model.unstructured(
            t0, bdt$maxSampleTime, x0,
            births,
            deaths,
            nonDemeDynamics, parms
          )

          sum.num <- sum(ode.rlt[nrow(ode.rlt), 2] + ode.rlt[nrow(ode.rlt), 3] +
            ode.rlt[nrow(ode.rlt), 4] + ode.rlt[nrow(ode.rlt), 5])

          P.vec <- sapply(2:5, function(i) {
            ode.rlt[nrow(ode.rlt), i] / sum.num
          })
          sample.I1.I2.I3.I4.sort <- sample.I1.I2.I3.I4[c(index, c(1:4)[-index])]
          # P.vec[which((P.vec < 0))] <- 0
          logP <- log(P.vec)
          logP[which(is.nan(logP))] <- -Inf
          lik <- mll + sum(unname(sample.I1.I2.I3.I4.sort) * logP) - sum(I1 <= 0) * 1e+10 - sum(k1 >= 1) * 1e+10 - sum(k2 >= 1) * 1e+10 - sum(k3 >= 1) * 1e+10 - sum(k4 >= 1) * 1e+10
          lik
        },
        error = function(e) {
          diag <- list(type = "obj_fun_HMM_error", par = par, error = conditionMessage(e), time = Sys.time(), index = index)
          fn <- file.path(tempdir(), paste0("mcmc_objfun_HMM_err_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
          try(saveRDS(diag, file = fn), silent = TRUE)
          return(-1e20)
        }
      )
      if (!is.finite(._res) || is.nan(._res)) {
        diag <- list(type = "obj_fun_HMM_nan", par = par, res = ._res, time = Sys.time(), index = index)
        fn2 <- file.path(tempdir(), paste0("mcmc_objfun_HMM_nan_idx", index, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
        try(saveRDS(diag, file = fn2), silent = TRUE)
        return(-1e20)
      }
      return(._res)
    }
    # Batched MCMC with per-step progress printing (avoid nsteps=1 vs thin constraint)
    ker <- fmcmc::kernel_ram()
    current <- c(
      lnbeta12 = log(parms_init$beta12), lnbeta13 = log(parms_init$beta13), lnbeta24 = log(parms_init$beta24), lnbeta34 = log(parms_init$beta34),
      lndelta12 = log(parms_init$delta12), lndelta13 = log(parms_init$delta13), lndelta24 = log(parms_init$delta24), lndelta34 = log(parms_init$delta34),
      lnk1 = log(parms_init$k1), lnk2 = log(parms_init$k2), lnk3 = log(parms_init$k3), lnk4 = log(parms_init$k4),
      lnI2 = log(parms_init$I2), lnI3 = log(parms_init$I3), lnI4 = log(parms_init$I4)
    )
    chain <- NULL
    .__done <- 0L

    print.every <- 5L
    while (.__done < mcmc.n) {
      .__remain <- as.integer(mcmc.n - .__done)
      if (.__remain == 1L) {
        .__nsteps <- 2L
        .__thin <- 2L
      } else {
        # use print.every as batch size so we print once per batch (every 5 steps)
        .__nsteps <- min(print.every, .__remain)
        .__thin <- 1L
      }
      MCMC.batch <- fmcmc::MCMC(obj_fun, initial = current, nsteps = .__nsteps, kernel = ker, thin = .__thin)
      .__k <- min(nrow(MCMC.batch), .__remain)
      if (is.null(chain)) chain <- MCMC.batch[seq_len(.__k), , drop = FALSE] else chain <- rbind(chain, MCMC.batch[seq_len(.__k), , drop = FALSE])
      current <- MCMC.batch[nrow(MCMC.batch), ]
      # Print once per batch (so output appears during the run after each batch completes)
      last_step <- .__done + .__k
      if ((last_step %% print.every) == 0L || last_step == mcmc.n) {
        msg <- paste0("[state ", index, "] step ", last_step, "/", mcmc.n)
        if (!is.null(progress.file)) {
          try(writeLines(msg, con = progress.file), silent = TRUE)
        } else {
          cat("\r", msg, "\n", sep = "")
          flush.console()
        }
      }
      .__done <- .__done + .__k
    }
    fit <- chain
    fit_mat <- as.matrix(fit)
    nr <- nrow(fit_mat)
    start_row <- max(1, nr - n.keep + 1)
    sub_mat <- fit_mat[start_row:nr, , drop = FALSE]
    par <- colMeans(sub_mat)
    loglike <- obj_fun(par)
  }

  return(list(fit = fit, loglike = loglike))
}
##################################
# internal function called by gloable.trait.evol.phylodynamics.dependent
# reconstruct the evolutionary dynamics of each state. It is Based on the estimated parameters to calculate the state frequencies at different timepoints
##################################
predict.ode.dependent <- function(fit, tree, merge.tree.trait, index, parms_init, ode.predict.tmax = NULL, mod.type = "AS", n.keep = 500) {
  N <- length(tree$tip.label)
  remaining.inde <- merge.tree.trait[which(merge.tree.trait[, "co.trait"] == state.denote.func.dependent(index)), "Species"]
  if (length(remaining.inde) < 2 || is.null(fit) || is.null(fit[[1]])) {
    # Return a placeholder 1-row matrix: time=0, zero frequencies
    placeholder <- cbind(time = 0, I1 = 0, I2 = 0, I3 = 0, I4 = 0)
    return(placeholder)
  }
  pruned.tree <- tree.pruning.func(tree, remaining.inde)
  bdt <- conver.bdt.func(pruned.tree)
  t0 <- ceiling(bdt$maxSampleTime) - max(bdt$heights) - 1
  DemeDynamics.output.list <- DemeDynamics.output.func.dependent(index, mod.type, merge.tree.trait)
  births <- DemeDynamics.output.list[["births"]]
  deaths <- DemeDynamics.output.list[["deaths"]]
  nonDemeDynamics <- DemeDynamics.output.list[["nonDemeDynamics"]]
  para.value <- parm.func(fit[[1]], n.keep = n.keep)
  parms <- parms_init


  if (mod.type == "AS") {
    parms$s1 <- para.value$s1
    parms$s2 <- para.value$s2
    parms$s3 <- para.value$s3
    parms$s4 <- para.value$s4
    parms$I1 <- N - para.value$I4 - para.value$I2 - para.value$I3
    parms$I4 <- para.value$I4
    parms$I2 <- para.value$I2
    parms$I3 <- para.value$I3
  }


  if (mod.type == "MK") {
    parms$beta12 <- para.value$beta12
    parms$beta21 <- para.value$beta21
    parms$beta13 <- para.value$beta13
    parms$beta31 <- para.value$beta31
    parms$beta24 <- para.value$beta24
    parms$beta42 <- para.value$beta42
    parms$beta34 <- para.value$beta34
    parms$beta43 <- para.value$beta43
    parms$I1 <- N - para.value$I4 - para.value$I2 - para.value$I3
    parms$I4 <- para.value$I4
    parms$I2 <- para.value$I2
    parms$I3 <- para.value$I3
  }


  if (mod.type == "HMM") {
    parms$beta12 <- para.value$beta12
    parms$beta13 <- para.value$beta13
    parms$beta24 <- para.value$beta24
    parms$beta34 <- para.value$beta34
    parms$delta12 <- para.value$delta12
    parms$delta13 <- para.value$delta13
    parms$delta24 <- para.value$delta24
    parms$delta34 <- para.value$delta34
    parms$k1 <- para.value$k1
    parms$k2 <- para.value$k2
    parms$k3 <- para.value$k3
    parms$k4 <- para.value$k4

    parms$I1 <- N - para.value$I4 - para.value$I2 - para.value$I3
    parms$I4 <- para.value$I4
    parms$I2 <- para.value$I2
    parms$I3 <- para.value$I3
  }
  tmax <- sum(is.null(ode.predict.tmax)) * bdt$maxSampleTime + (1 - sum(is.null(ode.predict.tmax))) * sum(ode.predict.tmax)
  x00 <- c(
    I1 = N - unname(parms$I4) - unname(parms$I2) - unname(parms$I3),
    I2 = unname(parms$I2), I3 = unname(parms$I3), I4 = unname(parms$I4)
  )
  x00 <- x00[c(index, c(1:4)[-index])]
  o.ind <- solve.model.unstructured(
    t0, tmax, x00,
    births,
    deaths,
    nonDemeDynamics, parms
  )
  new.order <- append(c(1, 3, 4, 5), 2, after = index)
  o.ind <- o.ind[, new.order]
  o.ind <- cbind(o.ind[, 1], o.ind[, -1] / N)
  return(o.ind)
}
##############################
# plot the evolutionary dynamics of each state
##############################
plot.phylodynamics.dependent <- function(fit = NULL, ode.rlt, ylim = c(0, 1), location = c(200, 0.5), index = NULL, mod.type = "AS") {
  par(pin = c(8, 5))
  plot(ode.rlt[, 1], ode.rlt[, 2], col = "red", type = "l", xlab = "time", ylab = "population", ylim = ylim, xlim = c(0, max(ode.rlt[, 1])), lwd = 2, main = paste0("co-trait evolution: ", mod.type))
  lines(ode.rlt[, 1], ode.rlt[, 3], col = "green", lwd = 2)
  lines(ode.rlt[, 1], ode.rlt[, 4], col = "blue", lwd = 2)
  lines(ode.rlt[, 1], ode.rlt[, 5], col = "orange", lwd = 2)
  legend("topright", c("0|0", "1|0", "0|1", "1|1"), col = c("red", "green", "blue", "orange"), pch = c(15, 15, 15, 15), cex = 1.2)
  if (!(is.null(fit))) {
    text(x = location[1], y = location[2], labels = paste(paste(index, "LogLik", sep = "-"), paste(round(fit[[2]]), 4), sep = ":"))
  }
}
#########################
# core function
# parametric estimation for adaptation or Pagel's model
#
# input:
# tree                      phylogenetic tree used in the study
# merge.tree.trait          data frame contains the samples of the phylogenetic tree
# parms_init                iniital values for iterations of the model parameters
# fgyResolution             Determines timestep of ODEs (larger values gives smaller time step) see detail in package 'rcolgem'
# method                    choose which methods for optimization see details in package 'bbmle'
# optimizer                 choose which optimization function to use see details in package 'bbmle'
# trace                     Logical: print parameter values tested? see details in package 'bbmle'
# reltol                    see details in package 'bbmle'
# mod type                  choose which evolution model? 'AS' = adaptation model 'MK' = Pagel's model

# output:
#
# out                       the result of the parametric estimation calculated based on funticon 'mle2' in package 'bbmle'
# ode.rlt                   the state frequency of each state in different timepoints
# loglik                    the log type of the likelihood of the model
#########################
gloable.trait.evol.phylodynamics.dependent <- function(tree, merge.tree.trait, parms_init, ode.predict.tmax = NULL, mod.type = "AS", mcmc.n = 3000, fgyResolution = 1000, n.keep = 50, parallel = FALSE, workers = NULL) {
  # parallel: if TRUE, use future.apply::future_lapply to run independent index computations in parallel
  # Ensure legacy code that references 'phy' finds the current tree
  try(
    {
      if (!exists("phy", envir = .GlobalEnv) || !inherits(get("phy", envir = .GlobalEnv), "phylo")) assign("phy", tree, envir = .GlobalEnv)
    },
    silent = TRUE
  )
  if (parallel) {
    if (!requireNamespace("future.apply", quietly = TRUE)) stop("Package 'future.apply' is required for parallel=TRUE. Install it first.")
    # if workers provided, temporarily set a multisession plan; otherwise, rely on the user's plan
    plan_changed <- FALSE
    old_plan <- NULL
    if (!is.null(workers)) {
      old_plan <- future::plan()
      future::plan(future::multisession, workers = workers)
      plan_changed <- TRUE
    }
    old_opts <- options()
    options(future.globals.maxSize = max(getOption("future.globals.maxSize", 0), 2 * 1024^3))
    # Launch one future per state and poll progress files so we can show live progress
    if (!requireNamespace("future", quietly = TRUE)) stop("Package 'future' is required for parallel=TRUE. Install it first.")
    prog_files <- vapply(1:4, function(i) {
      f <- file.path(tempdir(), paste0("gloable_progress_state", i, ".txt"))
      if (file.exists(f)) try(file.remove(f), silent = TRUE)
      # create empty file
      file.create(f)
      f
    }, character(1))

    futures <- lapply(1:4, function(i) {
      future::future(
        {
          # inside worker: run co.trait and write progress to its progress file
          out <- co.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, index = i, parms_init = parms_init, mcmc.n = mcmc.n, mod.type = mod.type, fgyResolution = fgyResolution, n.keep = n.keep, progress.file = prog_files[i])
          if (is.null(out$fit)) {
            ode.rlt <- cbind(time = 0, I1 = 0, I2 = 0, I3 = 0, I4 = 0)
            loglik <- Inf
          } else {
            ode.rlt <- predict.ode.dependent(out, tree, merge.tree.trait, i, parms_init, ode.predict.tmax = ode.predict.tmax, mod.type, n.keep = n.keep)
            loglik <- out[[2]]
          }
          list(out, ode.rlt, loglik)
        },
        packages = c("rcolgem", "ape", "deSolve", "inline", "phytools", "fmcmc", "adaptMCMC"),
        seed = TRUE
      )
    })

    # poll progress files and print updates until all futures resolved
    last_msgs <- rep("", 4)
    repeat {
      done_flags <- vapply(futures, future::resolved, logical(1))
      for (i in seq_along(prog_files)) {
        f <- prog_files[i]
        if (file.exists(f)) {
          txt <- try(readLines(f, warn = FALSE), silent = TRUE)
          if (!inherits(txt, "try-error") && length(txt) > 0) {
            msg <- tail(txt, 1)
            if (!identical(msg, last_msgs[i])) {
              cat(msg, "\n")
              last_msgs[i] <- msg
            }
          }
        }
      }
      if (all(done_flags)) break
      Sys.sleep(0.5)
    }

    # collect results
    out.ode.list <- lapply(futures, future::value)
    # cleanup progress files
    for (f in prog_files) if (file.exists(f)) try(file.remove(f), silent = TRUE)
    if (plan_changed) future::plan(old_plan)
    options(old_opts)
    return(out.ode.list)
  } else {
    out.ode.list <- lapply(1:4, function(i) {
      out <- co.trait.evol.phylodynamics.dependent(tree, merge.tree.trait = merge.tree.trait, index = i, parms_init = parms_init, mcmc.n = mcmc.n, mod.type = mod.type, fgyResolution = fgyResolution, n.keep = n.keep)
      if (is.null(out$fit)) {
        ode.rlt <- cbind(time = 0, I1 = 0, I2 = 0, I3 = 0, I4 = 0)
        loglik <- Inf
      } else {
        ode.rlt <- predict.ode.dependent(out, tree, merge.tree.trait, i, parms_init, ode.predict.tmax = ode.predict.tmax, mod.type, n.keep = n.keep)
        loglik <- out[[2]]
      }
      return(list(out, ode.rlt, loglik))
    })
    return(out.ode.list)
  }
}
############################
# internal function called by optimal.mod.func.dependent
# summary the output given by the co.trait.evol.phylodynamics.dependent
############################
opti.rlt.func.summary.dependent <- function(rlt, merge.tree.trait, mod.type = "AS", n.keep = 500) {
  init <- rlt[[1]][[2]][1, ]
  comb.Loglik <- rlt[[1]][[3]]
  # robustly compute comb.parm from the tail of the chain matrix
  tmp_chain <- tryCatch(as.matrix(rlt[[1]][[1]][[1]]), error = function(e) NULL)
  if (is.null(tmp_chain) || nrow(tmp_chain) == 0) {
    comb.parm <- rep(NA, ifelse(mod.type == "AS", 4, ifelse(mod.type == "MK", 8, 12)))
  } else {
    nr <- nrow(tmp_chain)
    start_row <- max(1, nr - n.keep + 1)
    tail_mat <- tmp_chain[start_row:nr, , drop = FALSE]
    vals <- exp(colMeans(tail_mat))
    if (mod.type == "AS") comb.parm <- vals[1:4]
    if (mod.type == "MK") comb.parm <- vals[1:8]
    if (mod.type == "HMM") comb.parm <- vals[1:12]
  }
  name.vec <- sapply(names(comb.parm), function(i) {
    unlist(strsplit(i, split = "ln"))[2]
  })
  k <- sum(mod.type == "AS") * 7 + sum(mod.type == "MK") * 11 + sum(mod.type == "HMM") * 15
  names(comb.parm) <- name.vec
  # compute dist.parm robustly as well
  dist_parm <- tryCatch(as.matrix(rlt[[1]][[1]][[1]]), error = function(e) NULL)
  # if dist_parm is NULL or empty, return a NA vector whose length depends on model type
  if (is.null(dist_parm) || (is.matrix(dist_parm) && nrow(dist_parm) == 0)) {
    expected_len <- ifelse(mod.type == "AS", 4, ifelse(mod.type == "MK", 8, 12))
    dist_parm_res <- rep(NA, expected_len)
  } else {
    nr2 <- nrow(dist_parm)
    start_row2 <- max(1, nr2 - n.keep + 1)
    dist_parm_res <- colMeans(dist_parm[start_row2:nr2, , drop = FALSE])
  }
  return(list(fitted.parm = comb.parm, ode.rlt = rlt[[1]][[2]], init_state = init, Loglik = comb.Loglik, AIC = 2 * k - 2 * comb.Loglik, dist.parm = dist_parm_res))
}
#################
# core function
# plot the evolutionary dynamics
##################
ggplot.phylodynamics.dependent <- function(optim.rlt, ratio = 0.2, tree, merge.tree.trait, legend.pos = c(1, 1), text.pos = c(300, 0.7), mapping = F) {
  ode.rlt <- optim.rlt$ode.value
  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime
  ode.rlt[, 1] <- ode.rlt[, 1] - sample.times
  sample.I1.I2.I3.I4 <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait) / nrow(merge.tree.trait)
  cols <- c("0|0" = "red", "1|0" = "green", "0|1" = "blue", "1|1" = "orange")
  v1 <- as.data.frame(ode.rlt[, c(1, 2)])
  names(v1) <- c("time", "I")
  v2 <- as.data.frame(ode.rlt[, c(1, 3)])
  names(v2) <- c("time", "I")
  v3 <- as.data.frame(ode.rlt[, c(1, 4)])
  names(v3) <- c("time", "I")
  v4 <- as.data.frame(ode.rlt[, c(1, 5)])
  names(v4) <- c("time", "I")
  sample.times <- 0
  pf <- ggplot(as.data.frame(ode.rlt), aes(x = time, y = I)) +
    geom_vline(xintercept = sample.times, linetype = "solid", colour = "black", size = 0.3) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[1], colour = "red", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[2], colour = "green", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[3], colour = "blue", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[4], colour = "orange", size = 5, shape = 17) +
    geom_line(data = v1, size = 1.5, aes(colour = "0|0")) +
    geom_line(data = v2, size = 1.5, aes(colour = "1|0")) +
    geom_line(data = v3, size = 1.5, aes(colour = "0|1")) +
    geom_line(data = v4, size = 1.5, aes(colour = "1|1")) +
    xlab("Million years") +
    ylab("State frequency") +
    labs(title = "Coevoluationary dynamics") +
    theme_set(theme_bw()) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      legend.position = legend.pos,
      legend.justification = legend.pos,
      legend.title = element_text(size = 20, face = "bold"),
      legend.text = element_text(size = 20, face = "bold"),
      plot.margin = unit(rep(4, 4), "line"),
    ) +
    annotate("text", x = text.pos[1], y = text.pos[2], label = paste0("Loglik: ", as.numeric(optim.rlt$loglik)), size = 6, fontface = "bold") +
    annotate("text", x = text.pos[1], y = text.pos[2] - 0.1, label = paste0("BIC: ", as.numeric(optim.rlt$BIC)), size = 6, fontface = "bold") +
    coord_fixed(ratio = ratio) +
    scale_colour_manual(name = str_wrap("State: Aco|Noc", width = 7), values = cols) +
    scale_x_continuous(limits = c(-351, 149), breaks = seq(-350, 145, 50))
  if (mapping == F) {
    pf + geom_vline(xintercept = ode.rlt[1, 1], linetype = "solid", colour = "black", size = 0.3)
  } else {
    pf +
      geom_vline(xintercept = sample.times - 65, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 65, y = 0.5, label = str_wrap(paste0(sample.times - 65, " Cretaceous-Paleogene Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 201, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 201, y = 0.5, label = str_wrap(paste0(sample.times - 201, " Triassic-Jurassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 252, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 252, y = 0.5, label = str_wrap(paste0(sample.times - 252, " Permian-Triassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 210, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 210, y = 0.75, label = str_wrap(paste0(sample.times - 210, " Mammals"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 310, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 310, y = 0.75, label = str_wrap(paste0(sample.times - 310, " Reptiles"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 150, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 150, y = 0.75, label = str_wrap(paste0(sample.times - 150, " Birds"), width = 60), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - bdt$maxSampleTime, linetype = "solid", colour = "black", size = 0.3) + annotate("text", x = sample.times - bdt$maxSampleTime, y = 0.75, label = str_wrap(paste0(sample.times - bdt$maxSampleTime, " Amphibians"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 238, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 238, y = 0.85, label = str_wrap(paste0(sample.times - 238, " Lepidosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 247, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 247, y = 0.7, label = str_wrap(paste0(sample.times - 247, " Archosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey")
  }
}


pre.comb.ode.dependent <- function(comb.rlt, merge.tree.trait, max.times = 600, mod.type = "AS") {
  t0 <- comb.rlt$init_state[1]
  index <- 1
  parms <- c()
  DemeDynamics.output.list <- DemeDynamics.output.func.dependent(index, mod.type, merge.tree.trait)
  births <- DemeDynamics.output.list[["births"]]
  deaths <- DemeDynamics.output.list[["deaths"]]
  nonDemeDynamics <- DemeDynamics.output.list[["nonDemeDynamics"]]
  if (mod.type == "AS") {
    parms$s1 <- comb.rlt$fitted.parm[1]
    parms$s2 <- comb.rlt$fitted.parm[2]
    parms$s3 <- comb.rlt$fitted.parm[3]
    parms$s4 <- comb.rlt$fitted.parm[4]
    parms$I1 <- unname(comb.rlt$init_state[2]) * nrow(merge.tree.trait)
    parms$I4 <- unname(comb.rlt$init_state[5]) * nrow(merge.tree.trait)
    parms$I2 <- unname(comb.rlt$init_state[3]) * nrow(merge.tree.trait)
    parms$I3 <- unname(comb.rlt$init_state[4]) * nrow(merge.tree.trait)
  }
  if (mod.type == "MK") {
    parms$beta12 <- comb.rlt$fitted.parm[1]
    parms$beta21 <- comb.rlt$fitted.parm[2]
    parms$beta13 <- comb.rlt$fitted.parm[3]
    parms$beta31 <- comb.rlt$fitted.parm[4]
    parms$beta24 <- comb.rlt$fitted.parm[5]
    parms$beta42 <- comb.rlt$fitted.parm[6]
    parms$beta34 <- comb.rlt$fitted.parm[7]
    parms$beta43 <- comb.rlt$fitted.parm[8]
    parms$I1 <- unname(comb.rlt$init_state[2]) * nrow(merge.tree.trait)
    parms$I4 <- unname(comb.rlt$init_state[5]) * nrow(merge.tree.trait)
    parms$I2 <- unname(comb.rlt$init_state[3]) * nrow(merge.tree.trait)
    parms$I3 <- unname(comb.rlt$init_state[4]) * nrow(merge.tree.trait)
  }
  if (mod.type == "HMM") {
    parms$beta12 <- comb.rlt$fitted.parm[1]
    parms$beta13 <- comb.rlt$fitted.parm[2]
    parms$beta24 <- comb.rlt$fitted.parm[3]
    parms$beta34 <- comb.rlt$fitted.parm[4]
    parms$delta12 <- comb.rlt$fitted.parm[5]
    parms$delta13 <- comb.rlt$fitted.parm[6]
    parms$delta24 <- comb.rlt$fitted.parm[7]
    parms$delta34 <- comb.rlt$fitted.parm[8]
    parms$k1 <- comb.rlt$fitted.parm[9]
    parms$k2 <- comb.rlt$fitted.parm[10]
    parms$k3 <- comb.rlt$fitted.parm[11]
    parms$k4 <- comb.rlt$fitted.parm[12]
    parms$I1 <- unname(comb.rlt$init_state[2]) * nrow(merge.tree.trait)
    parms$I4 <- unname(comb.rlt$init_state[5]) * nrow(merge.tree.trait)
    parms$I2 <- unname(comb.rlt$init_state[3]) * nrow(merge.tree.trait)
    parms$I3 <- unname(comb.rlt$init_state[4]) * nrow(merge.tree.trait)
  }


  x00 <- c(
    I1 = unname(parms$I1),
    I2 = unname(parms$I2), I3 = unname(parms$I3), I4 = unname(parms$I4)
  )
  x00 <- x00[c(index, c(1:4)[-index])]
  o.ind <- solve.model.unstructured(
    t0, 0, x00,
    births,
    deaths,
    nonDemeDynamics, parms
  )
  new.order <- append(c(1, 3, 4, 5), 2, after = index)
  o.ind <- o.ind[, new.order]
  new.init.state <- o.ind[nrow(o.ind), ]
  x000 <- new.init.state[-1]
  x000 <- x000[c(index, c(1:4)[-index])]
  parms$I1 <- unname(new.init.state[2])
  parms$I4 <- unname(new.init.state[5])
  parms$I2 <- unname(new.init.state[3])
  parms$I3 <- unname(new.init.state[4])
  o.ind <- solve.model.unstructured(
    0, max.times, x000,
    births,
    deaths,
    nonDemeDynamics, parms
  )
  new.order <- append(c(1, 3, 4, 5), 2, after = index)
  o.ind <- o.ind[, new.order]
  o.ind <- cbind(o.ind[, 1], o.ind[, -1] / nrow(merge.tree.trait))
  #
  return(o.ind)
}
#########
# calculate the R squared value to examine the fit of th goodness of the model
##########
calc.R2.func.dependent <- function(comb.rlt, merge.tree.trait, tree, mod.type = "AS") {
  sample.I1.I2.I3.I4 <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait) / nrow(merge.tree.trait)
  bdt <- conver.bdt.func(tree)
  mm <- pre.comb.ode.dependent(comb.rlt, merge.tree.trait, max.times = bdt$maxSampleTime, mod.type = mod.type)
  fit.I1.I2.I3.I4 <- mm[nrow(mm), -1]
  R2 <- sum((fit.I1.I2.I3.I4 - sample.I1.I2.I3.I4)^2)
  return(R2)
}
#########
# internal function called by optimal.mod.func.dependent
# choose the best-fitted set of parameters based BIC value
#########
optimal.rlt.dependent <- function(rlt, merge.tree.trait) {
  sample <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait)
  small.sample.index <- which(sample < 14)
  p.value <- permute.sample.cdf(merge.tree.trait)[[2]]
  n <- which(p.value < 0.05)
  delt.index <- intersect(small.sample.index, n)
  BIC.value <- sapply(1:length(rlt), function(i) {
    -2 * rlt[[i]][[3]] + 7 * log(sample[i])
  })
  names(BIC.value) <- 1:length(BIC.value)
  index <- as.numeric(names(BIC.value[which.min(BIC.value[which(!(c(1:length(rlt)) %in% delt.index))])]))
  return(list(rlt[[index]], BIC.value[index], index))
}
##############################
# core function
# select the best fitted set of parameters derived from the subtrees and reconstruct the evolutionary dynamics
#
# input:
# rlt                the output of the gloable.trait.evol.phylodynamics.dependent
# merge.tree.trait   data frame contains the samples of the phylogenetic tree
# mod.type           choose which evolution model?
# max.times          the maximum time of the prediction of the state frequency
#
# output:
# parms              the log value of the model parameters
# init.value         the ancestral state distribution
# loglik             the log of the likelihood of the model
# BIC                the BIC value of the model
# ode.value          the state frequencies at different timepoints
# R.square           the R.square of the model
###############################
optimal.mod.func.dependent <- function(rlt, merge.tree.trait, mod.type = "AS", max.times = 500, n.keep = 500) {
  rlt.opti <- optimal.rlt.dependent(rlt, merge.tree.trait)
  tmp_mat <- tryCatch(as.matrix(rlt.opti[[1]][[1]][[1]]), error = function(e) NULL)
  # fallback length (covers HMM's larger parameter vector); used only when tmp_mat is missing
  fallback_len <- 15
  if (is.null(tmp_mat) || (is.matrix(tmp_mat) && nrow(tmp_mat) == 0)) {
    parms <- rep(NA, fallback_len)
  } else {
    nr <- nrow(tmp_mat)
    start_row <- max(1, nr - n.keep + 1)
    parms <- colMeans(tmp_mat[start_row:nr, , drop = FALSE])
  }
  loglik <- rlt.opti[[1]][[3]]
  BIC.value <- rlt.opti[[2]]
  comb.rlt <- opti.rlt.func.summary.dependent(rlt.opti, merge.tree.trait = merge.tree.trait, mod.type = mod.type, n.keep = n.keep)
  mm <- pre.comb.ode.dependent(comb.rlt, max.times = max.times, merge.tree.trait, mod.type = mod.type)
  init.value <- mm[1, -1]
  R.square <- calc.R2.func.dependent(comb.rlt, merge.tree.trait, tree, mod.type = mod.type)
  if (is.null(tmp_mat) || nrow(tmp_mat) == 0) {
    dist.parm <- matrix(NA, nrow = 0, ncol = 0)
  } else {
    nr2 <- nrow(tmp_mat)
    start_row2 <- max(1, nr2 - n.keep + 1)
    dist.parm <- exp(as.matrix(tmp_mat[start_row2:nr2, , drop = FALSE]))
  }
  names.vec <- sapply(colnames(dist.parm), function(i) {
    unlist(strsplit(i, split = "ln"))[2]
  })
  colnames(dist.parm) <- names.vec
  return(list(parms = parms[-c((length(parms) - 2):length(parms))], init.value = init.value, loglik = loglik, BIC = as.numeric(BIC.value), ode.value = mm, R.square = R.square, dist.parm = dist.parm))
}

#############
# the coevolution test
#############
dependent.v.s.independent.comb.func <- function(tree, optim.rlt.dependent, optim.rlt.independent.1, optim.rlt.independent.2, text.pos.1 = c(300, 0.5), legend.pos.1 = "right", text.pos.2 = c(300, 0.5), legend.pos.2 = "right") {
  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime
  ode.rlt <- optim.rlt.dependent$ode.value
  ode.rlt[, 1] <- ode.rlt[, 1] - sample.times
  optim.rlt.independent.1$ode.value[, 1] <- optim.rlt.independent.1$ode.value[, 1] - sample.times
  optim.rlt.independent.2$ode.value[, 1] <- optim.rlt.independent.2$ode.value[, 1] - sample.times
  trait.1.I1.plus.I3 <- ode.rlt[, 2] + ode.rlt[, 4]
  trait.2.I1.plus.I2 <- ode.rlt[, 2] + ode.rlt[, 3]
  p.cdf.1.rank <- sapply(1:1000, function(i) glance(wilcox.test(jitter(trait.1.I1.plus.I3, amount = 0), jitter(optim.rlt.independent.1$ode.value[, 2], amount = 0), paired = T))$p.value)
  p.cdf.2.rank <- sapply(1:1000, function(i) glance(wilcox.test(jitter(trait.2.I1.plus.I2, amount = 0), jitter(optim.rlt.independent.2$ode.value[, 2], amount = 0), paired = T))$p.value)
  rank.dependent.v.s.indepent.1 <- sum(length(which(p.cdf.1.rank > 0.05)):1) / length(p.cdf.1.rank)
  rank.dependent.v.s.indepent.2 <- sum(length(which(p.cdf.2.rank > 0.05)):1) / length(p.cdf.2.rank)
  p.cdf.1.ks <- sapply(1:1000, function(i) glance(ks.test(jitter(trait.1.I1.plus.I3, amount = 0), jitter(optim.rlt.independent.1$ode.value[, 2], amount = 0), paired = T))$p.value)
  p.cdf.2.ks <- sapply(1:1000, function(i) glance(ks.test(jitter(trait.2.I1.plus.I2, amount = 0), jitter(optim.rlt.independent.2$ode.value[, 2], amount = 0), paired = T))$p.value)
  ks.dependent.v.s.indepent.1 <- sum(length(which(p.cdf.1.ks > 0.05)):1) / length(p.cdf.1.ks)
  ks.dependent.v.s.indepent.2 <- sum(length(which(p.cdf.2.ks > 0.05)):1) / length(p.cdf.2.ks)
  list.test <- list(
    list(rank.dependent.v.s.indepent.1 = rank.dependent.v.s.indepent.1, rank.dependent.v.s.indepent.2 = rank.dependent.v.s.indepent.2),
    list(ks.dependent.v.s.indepent.1 = ks.dependent.v.s.indepent.1, ks.dependent.v.s.indepent.2 = ks.dependent.v.s.indepent.2)
  )
  names(list.test) <- c("rank.sum.test", "KS.test")
  par(pin = c(8, 5))
  plot(x = ode.rlt[, 1], y = trait.1.I1.plus.I3, col = "red", type = "l", main = "Trait 1: Evolution of state 0", ylim = c(0, 1), xlab = "Time", ylab = "State frequency", lwd = 2, cex.main = 1.8, cex.axis = 1.6, cex.lab = 1.6)
  lines(x = optim.rlt.independent.1$ode.value[, 1], y = optim.rlt.independent.1$ode.value[, 2], col = "blue", lwd = 3)
  grid(lwd = 1.5)
  legend(legend.pos.1, c("Dependent model", "Independent model"), col = c("red", "blue"), pch = c(15, 15), cex = 1.2)
  text(x = text.pos.1[1], y = text.pos.1[2], paste0("KS.p-value: ", ks.dependent.v.s.indepent.1, cex = 10))
  plot(x = ode.rlt[, 1], y = trait.2.I1.plus.I2, col = "red", type = "l", main = "Trait 2: Evolution of state 0", ylim = c(0, 1), xlab = "Time", ylab = "State frequency", lwd = 2, cex.main = 1.8, cex.axis = 1.6, cex.lab = 1.6)
  lines(x = optim.rlt.independent.2$ode.value[, 1], y = optim.rlt.independent.2$ode.value[, 2], col = "blue", lwd = 3)
  grid(lwd = 1.5)
  legend(legend.pos.2, c("Dependent model", "Independent model"), col = c("red", "blue"), pch = c(15, 15), cex = 1.2)
  text(x = text.pos.2[1], y = text.pos.2[2], paste0("KS.p-value: ", ks.dependent.v.s.indepent.2, cex = 10))
  return(list.test)
}


#################
# calcluate the evolutionary rate of each state at different timepoints
# imput:
# optim.rlt.de         the output of the optimal.mod.func.dependent

# output:
# rate.dat             the evolutionary rate of each state in different time points
#################
evolutionay.rate.func <- function(optim.rlt.de, mod.type = "HMM") {
  if (mod.type == "AS") {
    s1 <- exp(optim.rlt.de$parms)[1]
    s2 <- exp(optim.rlt.de$parms)[2]
    s3 <- exp(optim.rlt.de$parms)[3]
    s4 <- exp(optim.rlt.de$parms)[4]

    I1 <- optim.rlt.de$ode.value[, 2]
    I2 <- optim.rlt.de$ode.value[, 3]
    I3 <- optim.rlt.de$ode.value[, 4]
    I4 <- optim.rlt.de$ode.value[, 5]

    I1.rate <- eval(parse(text = "s1*I1*(I2+I3) - I1*(s2*I2 + s3*I3)"))
    I2.rate <- eval(parse(text = "s2*I2*(I1+I4) - I2*(s1*I1 + s4*I4)"))
    I3.rate <- eval(parse(text = "s3*I3*(I1+I4) - I3*(s1*I1 + s4*I4)"))
    I4.rate <- eval(parse(text = "s4*I4*(I2+I3) - I4*(s2*I2 + s3*I3)"))
  }
  if (mod.type == "HMM") {
    beta12 <- exp(optim.rlt.de$parms)[1]
    beta13 <- exp(optim.rlt.de$parms)[2]
    beta24 <- exp(optim.rlt.de$parms)[3]
    beta34 <- exp(optim.rlt.de$parms)[4]
    delta12 <- exp(optim.rlt.de$parms)[5]
    delta13 <- exp(optim.rlt.de$parms)[6]
    delta24 <- exp(optim.rlt.de$parms)[7]
    delta34 <- exp(optim.rlt.de$parms)[8]
    k1 <- exp(optim.rlt.de$parms)[9]
    k2 <- exp(optim.rlt.de$parms)[10]
    k3 <- exp(optim.rlt.de$parms)[11]
    k4 <- exp(optim.rlt.de$parms)[12]


    I1 <- optim.rlt.de$ode.value[, 2]
    I2 <- optim.rlt.de$ode.value[, 3]
    I3 <- optim.rlt.de$ode.value[, 4]
    I4 <- optim.rlt.de$ode.value[, 5]
    I1.rate <- eval(parse(text = "beta12*I2+delta12*k2*I2+beta13*I3+delta13*k3*I3 - (beta12*I1+beta13*I1+delta12*k1*I1+delta13*k1*I1)"))
    I2.rate <- eval(parse(text = "beta12*I1+delta12*k1*I1+beta24*I4+delta24*k4*I4 - (beta12*I2+beta24*I2+delta12*k2*I2+delta24*k2*I2)"))
    I3.rate <- eval(parse(text = "beta13*I1+delta13*k2*I1+beta34*I4+delta34*k4*I4 - (beta13*I3+beta34*I3+delta13*k3*I3+delta34*k3*I3)"))
    I4.rate <- eval(parse(text = "beta24*I2+delta24*k2*I2+beta34*I3+delta34*k3*I3 - (beta34*I4+beta24*I4+delta24*k4*I4+delta34*k4*I4)"))
  }

  rate.dat <- data.frame(time = optim.rlt.de$ode.value[, 1], I1.rate = I1.rate, I2.rate = I2.rate, I3.rate = I3.rate, I4.rate = I4.rate)
  return(rate.dat)
}


###################
# plot the evolutionary rate dynamics
# input
# ode.rlt              the output of the evolutionay.rate.func
# tree                 the phylogenetic tree used in this study
##################
ggplot.evolutionary.rate.dependent <- function(ode.rlt, tree, ratio = 30000, legend.pos = c(1, 0.95), text.pos = c(300, 0.005), mapping = F) {
  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime
  ode.rlt[, 1] <- ode.rlt[, 1] - sample.times

  cols <- c("0|0" = "red", "1|0" = "green", "0|1" = "blue", "1|1" = "orange")

  v1 <- as.data.frame(ode.rlt[, c(1, 2)])
  names(v1) <- c("time", "I")
  v2 <- as.data.frame(ode.rlt[, c(1, 3)])
  names(v2) <- c("time", "I")
  v3 <- as.data.frame(ode.rlt[, c(1, 4)])
  names(v3) <- c("time", "I")
  v4 <- as.data.frame(ode.rlt[, c(1, 5)])
  names(v4) <- c("time", "I")


  sample.times <- 0
  pf <- ggplot(as.data.frame(ode.rlt), aes(x = time, y = I)) +
    geom_vline(xintercept = sample.times, linetype = "solid", colour = "black", size = 0.3) +
    geom_line(data = v1, size = 1.5, aes(colour = "0|0")) +
    geom_line(data = v2, size = 1.5, aes(colour = "1|0")) +
    geom_line(data = v3, size = 1.5, aes(colour = "0|1")) +
    geom_line(data = v4, size = 1.5, aes(colour = "1|1")) +
    xlab("Million years") +
    ylab("State evolutionary rate") +
    labs(title = "Coevolutionary rate") +
    theme_set(theme_bw()) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 24, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      legend.position = legend.pos,
      legend.justification = legend.pos,
      legend.title = element_text(size = 20, face = "bold"),
      legend.text = element_text(size = 20, face = "bold"),
      plot.margin = unit(rep(4, 4), "line"),
    )

  if (mapping == F) {
    pf
  } else {
    sample.times <- 0
    pf +
      coord_fixed(ratio = ratio) + scale_colour_manual(name = str_wrap("State: Aco|Noc", width = 7), values = cols) + scale_x_continuous(limits = c(-351, 149), breaks = seq(-350, 145, 50)) +
      geom_vline(xintercept = sample.times - 65, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 65, y = 0.003, label = str_wrap(paste0(sample.times - 65, " Cretaceous-Paleogene Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 200, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 200, y = 0.003, label = str_wrap(paste0(sample.times - 200, " Triassic-Jurassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 250, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 250, y = 0.003, label = str_wrap(paste0(sample.times - 250, " Permian-Triassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 210, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 210, y = 0.006, label = str_wrap(paste0(sample.times - 210, " Mammals"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 310, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 310, y = 0.006, label = str_wrap(paste0(sample.times - 310, " Reptiles"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 150, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 150, y = 0.006, label = str_wrap(paste0(sample.times - 150, " Birds"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - bdt$maxSampleTime, linetype = "solid", colour = "black", size = 0.3) + annotate("text", x = sample.times - bdt$maxSampleTime, y = 0.006, label = str_wrap(paste0(sample.times - bdt$maxSampleTime, " Amphibians"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 238, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 238, y = 0.0075, label = str_wrap(paste0(sample.times - 238, " Lepidosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 247, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 247, y = 0.005, label = str_wrap(paste0(sample.times - 247, " Archosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey")
  }
}

# plot the transition rate among the states
ggplot.transition.rate.dependent <- function(optim.rlt, ratio = 0.2, tree, merge.tree.trait, legend.pos = c(1, 1), mapping = F, ylim = 0.05) {
  ode.rlt <- optim.rlt$ode.value

  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime

  ode.rlt[, 1] <- ode.rlt[, 1] - sample.times

  # sample.data <- data.frame(time = sample.times, I1 = sample.I1.I2.I3.I4[1], I2 = sample.I1.I2.I3.I4[2], I3 = sample.I1.I2.I3.I4[3], I4 = sample.I1.I2.I3.I4[4])

  cols <- c("qi1" = "red", "qi2" = "green", "qi3" = "blue", "qi4" = "orange")

  v1 <- as.data.frame(cbind(ode.rlt[, 1], exp(optim.rlt$parms[1]) * optim.rlt$ode.value[, 2]*(1- optim.rlt$ode.value[, 2])))
  names(v1) <- c("time", "I")
  v2 <- as.data.frame(cbind(ode.rlt[, 1], exp(optim.rlt$parms[2]) * optim.rlt$ode.value[, 3]*(1- optim.rlt$ode.value[, 3])))
  names(v2) <- c("time", "I")
  v3 <- as.data.frame(cbind(ode.rlt[, 1], exp(optim.rlt$parms[3]) * optim.rlt$ode.value[, 4]*(1- optim.rlt$ode.value[, 4])))
  names(v3) <- c("time", "I")
  v4 <- as.data.frame(cbind(ode.rlt[, 1], exp(optim.rlt$parms[4]) * optim.rlt$ode.value[, 5]*(1- optim.rlt$ode.value[, 5])))
  names(v4) <- c("time", "I")


  sample.times <- 0
  pf <- ggplot(as.data.frame(ode.rlt), aes(x = time, y = I)) +
    geom_vline(xintercept = sample.times, linetype = "solid", colour = "black", size = 0.3) +
    geom_line(data = v1, size = 1.5, aes(colour = "qi1")) +
    geom_line(data = v2, size = 1.5, aes(colour = "qi2")) +
    geom_line(data = v3, size = 1.5, aes(colour = "qi3")) +
    geom_line(data = v4, size = 1.5, aes(colour = "qi4")) +
    xlab("Million years") +
    ylab("Transition rate") +
    labs(title = "Transition rate dynamics") +
    theme_set(theme_bw()) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      legend.position = legend.pos,
      legend.justification = legend.pos,
      legend.title = element_text(size = 20, face = "bold"),
      legend.text = element_text(size = 20, face = "bold"),
      plot.margin = unit(rep(4, 4), "line"),
    ) +
    coord_fixed(ratio = ratio) +
    scale_colour_manual(name = str_wrap("qij", width = 7), values = cols) +
    scale_x_continuous(limits = c(-351, 149), breaks = seq(-350, 145, 50)) +
    ylim(0, ylim)
  if (mapping == F) {
    pf + geom_vline(xintercept = ode.rlt[1, 1], linetype = "solid", colour = "black", size = 0.3)
  } else {
    pf +
      geom_vline(xintercept = sample.times - 65, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 65, y = 0.04, label = str_wrap(paste0(sample.times - 65, " Cretaceous-Paleogene Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 200, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 200, y = 0.05, label = str_wrap(paste0(sample.times - 200, " Triassic-Jurassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 250, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 250, y = 0.03, label = str_wrap(paste0(sample.times - 250, " Permian-Triassic Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink") +
      geom_vline(xintercept = sample.times - 210, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 210, y = 0.04, label = str_wrap(paste0(sample.times - 210, " Mammals"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 310, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 310, y = 0.04, label = str_wrap(paste0(sample.times - 310, " Reptiles"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 150, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 150, y = 0.04, label = str_wrap(paste0(sample.times - 150, " Birds"), width = 60), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - bdt$maxSampleTime, linetype = "solid", colour = "black", size = 0.3) + annotate("text", x = sample.times - bdt$maxSampleTime, y = 0.04, label = str_wrap(paste0(sample.times - bdt$maxSampleTime, " Amphibians"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 238, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 238, y = 0.06, label = str_wrap(paste0(sample.times - 238, " Lepidosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey") +
      geom_vline(xintercept = sample.times - 247, linetype = "dashed", colour = "grey", size = 1) + annotate("text", x = sample.times - 247, y = 0.05, label = str_wrap(paste0(sample.times - 247, " Archosaurs"), width = 10), size = 5, fontface = "bold", colour = "grey")
  }
}

plt.ribbon <- function(rlt.list, tree, ratio = 300, nstate = 3, low.quantile = 0.25, high.quantile = 0.75) {
  dynamic.sim.list <- lapply(rlt.list, function(i) {
    i[[2]]$ode.value
  })
  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime

  time <- dynamic.sim.list[[1]][, 1] - sample.times

  mean.dynamic.sim <- do.call("cbind", lapply(2:(ncol(dynamic.sim.list[[1]])), function(i) {
    I.sim.dat <- as.data.frame(do.call("cbind", lapply(dynamic.sim.list, function(j) {
      j[, i]
    })))
    median.dynamic.sim <- sapply(1:nrow(I.sim.dat), function(k) {
      as.numeric(median(as.numeric(I.sim.dat[k, ])))
    })
    return(median.dynamic.sim)
  }))

  lower.max.dynamic.sim <- lapply(2:(ncol(mean.dynamic.sim) + 1), function(i) {
    I.sim.dat <- as.data.frame(do.call("cbind", lapply(dynamic.sim.list, function(j) {
      j[, i]
    })))
    min.max.dynamic.sim <- do.call("rbind", lapply(1:nrow(I.sim.dat), function(k) {
      Q1 <- as.numeric(quantile(as.numeric(I.sim.dat[k, ]), low.quantile))
      Q2 <- as.numeric(quantile(as.numeric(I.sim.dat[k, ]), high.quantile))
      return(c(Q1, Q2))
    }))

    return((min.max.dynamic.sim))
  })

  mean.time.dynamic.sim <- as.data.frame(cbind(time, mean.dynamic.sim))
  names(mean.time.dynamic.sim) <- c("Time", paste0(rep("I", ncol(mean.dynamic.sim)), 1:ncol(mean.dynamic.sim)))
  full.ribbon.dynamics <- cbind(mean.time.dynamic.sim, do.call("cbind", lower.max.dynamic.sim))
  names(full.ribbon.dynamics) <- c(
    names(mean.time.dynamic.sim),
    do.call("c", lapply(1:ncol(mean.dynamic.sim), function(i) {
      paste0(c("min", "max"), rep(i, 2))
    }))
  )
  sample.times <- 0
  if (nstate == 4) {
    cols <- c("I1" = "red", "I2" = "green", "I3" = "blue", "I4" = "orange")
    f <- ggplot(full.ribbon.dynamics, aes(x = Time)) +
      geom_vline(xintercept = sample.times, linetype = "solid", colour = "black", size = 0.3) +
      geom_ribbon(aes(ymin = min1, ymax = max1), alpha = 0.1, fill = cols[1]) +
      geom_line(aes(y = I1), color = cols[1], size = 1.5) +
      geom_ribbon(aes(ymin = min2, ymax = max2), alpha = 0.1, fill = cols[2]) +
      geom_line(aes(y = I2), color = cols[2], size = 1.5) +
      geom_ribbon(aes(ymin = min3, ymax = max3), alpha = 0.1, fill = cols[3]) +
      geom_line(aes(y = I3), color = cols[3], size = 1.5) +
      geom_ribbon(aes(ymin = min4, ymax = max4), alpha = 0.1, fill = cols[4]) +
      geom_line(aes(y = I4), color = cols[4], size = 1.5) +
      xlab("Million years") +
      ylab("State frequency") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 22
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 22
        ),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 20, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      coord_fixed(ratio = ratio)
  }
  if (nstate == 3) {
    cols <- c("I1" = "red", "I2" = "blue", "I3" = "orange")
    f <- ggplot(full.ribbon.dynamics, aes(x = Time)) +
      geom_vline(xintercept = sample.times, linetype = "solid", colour = "black", size = 0.3) +
      geom_ribbon(aes(ymin = min1, ymax = max1), alpha = 0.1, fill = cols[1]) +
      geom_line(aes(y = I1), color = cols[1], size = 1.5) +
      geom_ribbon(aes(ymin = min2, ymax = max2), alpha = 0.1, fill = cols[2]) +
      geom_line(aes(y = I2), color = cols[2], size = 1.5) +
      geom_ribbon(aes(ymin = min3, ymax = max3), alpha = 0.1, fill = cols[3]) +
      geom_line(aes(y = I3), color = cols[3], size = 1.5) +
      xlab("Million years") +
      ylab("State frequency") +
      labs(title = "Coevoluationary dynamics") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 22
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 22
        ),
        legend.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 20, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      coord_fixed(ratio = ratio)
  }
  print(f)
}


library(ggpubr)

ggplt.fitness.boxplot <- function(rlt.list, ylim = c(0, 1), tip.length = 0.01, p.pose, n.state = 3) {
  n.state <- ncol(rlt.list[[1]][[2]]$ode.value) - 1

  r.dat <- as.data.frame(do.call("rbind", lapply(rlt.list, function(i) {
    v <- tryCatch(
      {
        exp(i[[2]]$parms)[1:n.state]
      },
      error = function(j) NULL
    )
    return(v)
  })))

  names(r.dat) <- paste0(rep("State", n.state), 1:n.state)

  boxplot.dat <- data.frame(
    value = do.call("c", r.dat),
    name = do.call("c", lapply(colnames(r.dat), function(i) {
      rep(i, nrow(r.dat))
    }))
  )

  boxplot.dat$name <- as.factor(boxplot.dat$name)

  combin.n <- as.data.frame(combn(colnames(r.dat), 2))

  mycomparison <- lapply(combin.n, function(i) i)
  if (n.state == 4) {
    f <- ggplot(boxplot.dat, aes(x = name, y = value, fill = name)) +
      geom_boxplot(outlier.colour = NA) +
      xlab(NULL) +
      ylab("Evolutionary fitness") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 20, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 20, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 18
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 18
        ),
        legend.justification = c(1, 1),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      scale_fill_manual(values = c(State1 = "red", State2 = "green", State3 = "blue", State4 = "orange")) +
      stat_compare_means(
        comparisons = mycomparison, method = "wilcox.test", label.y = p.pose,
        tip.length = tip.length, paired = T, label = "p.signif"
      ) +
      stat_boxplot(geom = "errorbar", width = 0.15) +
      coord_cartesian(ylim = ylim)
  }
  if (n.state == 3) {
    f <- ggplot(boxplot.dat, aes(x = name, y = value, fill = name)) +
      geom_boxplot(outlier.colour = NA) +
      xlab(NULL) +
      ylab("Evolutionary fitness") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 20, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 20, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 18
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 18
        ),
        legend.justification = c(1, 1),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      scale_fill_manual(values = c(State1 = "red", State2 = "blue", State3 = "orange")) +
      stat_compare_means(
        comparisons = mycomparison, method = "wilcox.test", label.y = p.pose,
        tip.length = tip.length, paired = T, label = "p.signif"
      ) +
      stat_boxplot(geom = "errorbar", width = 0.15) +
      coord_cartesian(ylim = ylim)
  }
  print(f)
}


ggplot.parm.dependent.bar <- function(pre.list, low.quantile = 0.025, high.quantile = 0.975) {
  CI.dat <- do.call("rbind", lapply(as.data.frame(pre.list$parm.list), function(i) {
    Q1 <- as.numeric(quantile(as.numeric(i), low.quantile))
    Q2 <- as.numeric(quantile(as.numeric(i), high.quantile))
    v <- c(Q1, Q2)
    names(v) <- c("lower", "upper")
    return(v)
  }))
  rownames(CI.dat) <- colnames(pre.list$parm.list)
  full.bar.dat <- data.frame(mean = c(exp(optim.rlt$parms), optim.rlt$init.value), CI.dat)
  rownames(full.bar.dat) <- rownames(CI.dat)
  print(full.bar.dat)
  ancestral <- data.frame(Ancestral.state.frequency = rep(
    full.bar.dat$mean[(nrow(full.bar.dat) - 3):nrow(full.bar.dat)],
    1
  ), state = rep(c("0|0", "1|0", "0|1", "1|1"), 1), full.bar.dat[(nrow(full.bar.dat) - 3):nrow(full.bar.dat), 2:3])
  f1 <- ggplot(ancestral, aes(x = state, y = Ancestral.state.frequency)) +
    geom_bar(stat = "identity", fill = "red", colour = "black") +
    geom_errorbar(aes(ymin = lower, ymax = upper),
      width = .5, size = .5, # Width of the error bars
      position = position_dodge(.9)
    ) +
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      panel.background = element_blank(), axis.line = element_line(colour = "black")
    ) +
    coord_flip() +
    scale_y_reverse()
  fitness <- data.frame(
    evolutionary.fitness = rep(full.bar.dat$mean[-c((nrow(full.bar.dat) - 3):nrow(full.bar.dat))], 1),
    state = rep(c("0|0", "1|0", "0|1", "1|1"), 1), full.bar.dat[-c((nrow(full.bar.dat) - 3):nrow(full.bar.dat)), 2:3]
  )
  f2 <- ggplot(fitness, aes(x = state, y = evolutionary.fitness)) +
    geom_bar(stat = "identity", fill = "blue", colour = "black") +
    geom_errorbar(aes(ymin = lower, ymax = upper),
      width = .5, size = .5, # Width of the error bars
      position = position_dodge(.9)
    ) +
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      panel.background = element_blank(), axis.line = element_line(colour = "black")
    ) +
    coord_flip()
  print(f1)
  print(f2)
}


ggplt.ancestral.boxplot <- function(rlt.list, ylim = c(0, 1), tip.length = 0.01, p.pose, n.state = 3, simulation = T) {
  if (simulation == T) {
    r.dat <- as.data.frame(do.call("rbind", lapply(rlt.list, function(i) {
      i[[2]]$ode.value[1, -1]
    })))
  } else {
    r.dat <- as.data.frame(do.call("rbind", lapply(rlt.list[[1]], function(i) {
      i[1, -1]
    })))
  }


  names(r.dat) <- paste0(rep("State", n.state), 1:n.state)

  boxplot.dat <- data.frame(
    value = do.call("c", r.dat),
    name = do.call("c", lapply(colnames(r.dat), function(i) {
      rep(i, nrow(r.dat))
    }))
  )

  boxplot.dat$name <- as.factor(boxplot.dat$name)

  combin.n <- as.data.frame(combn(colnames(r.dat), 2))

  mycomparison <- lapply(combin.n, function(i) i)
  if (n.state == 4) {
    f <- ggplot(boxplot.dat, aes(x = name, y = value, fill = name)) +
      geom_boxplot(outlier.colour = NA) +
      xlab(NULL) +
      ylab("Ancestral state frequency") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 20, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 20, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 18
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 18
        ),
        legend.justification = c(1, 1),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      scale_fill_manual(values = c(State1 = "red", State2 = "green", State3 = "blue", State4 = "orange")) +
      stat_compare_means(
        comparisons = mycomparison, method = "wilcox.test", label.y = p.pose,
        tip.length = tip.length, paired = T, label = "p.signif"
      ) +
      stat_boxplot(geom = "errorbar", width = 0.15) +
      coord_cartesian(ylim = ylim)
  }
  if (n.state == 3) {
    f <- ggplot(boxplot.dat, aes(x = name, y = value, fill = name)) +
      geom_boxplot(outlier.colour = NA) +
      xlab(NULL) +
      ylab("Ancestral state frequency") +
      theme_set(theme_bw()) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 20, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 20, face = "bold", vjust = 3),
        axis.text.x = element_text(
          face = "bold",
          size = 18
        ),
        axis.text.y = element_text(
          face = "bold",
          size = 18
        ),
        legend.justification = c(1, 1),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 18, face = "bold"),
        plot.margin = unit(rep(4, 4), "line"),
      ) +
      scale_fill_manual(values = c(State1 = "red", State2 = "blue", State3 = "orange")) +
      stat_compare_means(
        comparisons = mycomparison, method = "wilcox.test", label.y = p.pose,
        tip.length = tip.length, paired = T, label = "p.signif"
      ) +
      stat_boxplot(geom = "errorbar", width = 0.15) +
      coord_cartesian(ylim = ylim)
  }
  print(f)
}


extract.CI.func <- function(rlt, optim.rlt, merge.tree.trait, max.times = 500, mod.type = "AS") {
  dist.parm <- as.data.frame(optim.rlt$dist.parm)
  dist.parm$I1 <- nrow(merge.tree.trait) - rowSums(dist.parm[, ((ncol(dist.parm) - 3):ncol(dist.parm))])
  dist.parm <- dist.parm[, c(1:(ncol(dist.parm) - 4), ncol(dist.parm), c((ncol(dist.parm) - 3):(ncol(dist.parm) - 1)))]
  dist.parm[, c((ncol(dist.parm) - 3):(ncol(dist.parm)))] <- dist.parm[, c((ncol(dist.parm) - 3):(ncol(dist.parm)))] / nrow(merge.tree.trait)
  comb.rlt <- list()
  ode.list <- lapply(1:nrow(dist.parm), function(i) {
    if (i %% 10 == 0) {
      print(i)
    }
    comb.rlt$init_state <- c(as.numeric(rlt[[1]][[2]][1, 1]), as.numeric(dist.parm[i, (ncol(dist.parm) - 3):(ncol(dist.parm))]))
    comb.rlt$fitted.parm <- as.numeric(unname(dist.parm[i, -c((ncol(dist.parm) - 3):(ncol(dist.parm)))]))
    ode.rlt <- pre.comb.ode.dependent(comb.rlt, merge.tree.trait, max.times = max.times, mod.type = mod.type)
  })

  new.anc <- do.call("rbind", lapply(ode.list, function(i) i[1, -1]))
  dist.parm[, (ncol(dist.parm) - 3):ncol(dist.parm)] <- new.anc
  return(list(ode.list = ode.list, parm.list = dist.parm))
}

ggplot.phylodynamics.dependent.ribbon <- function(pre.list, tree, merge.tree.trait, optim.rlt, ratio = 300, legend.pos = c(1, 0.6), text.pos = c(80, 0.4), low.quantile = 0.025, high.quantile = 0.975) {
  bdt <- conver.bdt.func(tree)
  sample.times <- bdt$maxSampleTime
  time <- optim.rlt$ode.value[, 1] - sample.times
  sample.I1.I2.I3.I4 <- sample.I1.I2.I3.I4.func.dependent(merge.tree.trait) / nrow(merge.tree.trait)
  data.point <- data.frame(Time = rep(0, length(sample.I1.I2.I3.I4)), freq = rep(-Inf, length(sample.I1.I2.I3.I4)), index = names(sample.I1.I2.I3.I4))
  inflection.time <- sapply(pre.list[[1]], function(i) {
    time[which.max(i[, 5])]
  })
  inflect.lower <- round(as.numeric(quantile(as.numeric(inflection.time), low.quantile)))
  inflect.higher <- round(as.numeric(quantile(as.numeric(inflection.time), high.quantile)))
  d <- ggdensity(inflection.time, fill = "orange", alpha = 0.1, col = "orange") +
    # geom_vline(xintercept = -65, linetype="dashed", colour = 'pink', size = 1) + annotate('text', x = -65, y = 0.1, label = str_wrap(paste0( -65, ' Cretaceous-Paleogene Extinction'), width = 10), size = 5, fontface = 'bold', colour = 'pink') +
    geom_vline(xintercept = inflect.lower, linetype = "dashed", colour = "black", size = 1) +
    geom_vline(xintercept = inflect.higher, linetype = "dashed", colour = "black", size = 1) +
    geom_vline(xintercept = mean(inflection.time), linetype = "dashed", colour = "black", size = 1)
  print(d)
  print(c(inflect.lower, inflect.higher))
  lower.max.dynamic.sim <- lapply(2:ncol(pre.list[[1]][[1]]), function(i) {
    I.sim.dat <- as.data.frame(do.call("cbind", lapply(pre.list[[1]], function(j) {
      j[, i]
    })))
    min.max.dynamic.sim <- do.call("rbind", lapply(1:nrow(I.sim.dat), function(k) {
      Q1 <- as.numeric(quantile(as.numeric(I.sim.dat[k, ]), low.quantile))
      Q2 <- as.numeric(quantile(as.numeric(I.sim.dat[k, ]), high.quantile))
      return(c(Q1, Q2))
    }))
    return((min.max.dynamic.sim))
  })
  mean.dynamic.sim <- as.data.frame(optim.rlt$ode.value[, -1])
  mean.time.dynamic.sim <- as.data.frame(cbind(time, mean.dynamic.sim))
  names(mean.time.dynamic.sim) <- c("Time", paste0(rep("I", ncol(mean.dynamic.sim)), 1:ncol(mean.dynamic.sim)))
  full.ribbon.dynamics <- cbind(mean.time.dynamic.sim, do.call("cbind", lower.max.dynamic.sim))
  names(full.ribbon.dynamics) <- c(
    names(mean.time.dynamic.sim),
    do.call("c", lapply(1:ncol(mean.dynamic.sim), function(i) {
      paste0(c("min", "max"), rep(i, 2))
    }))
  )
  print(full.ribbon.dynamics)
  sample.times <- 0
  cols <- c("I1" = "red", "I2" = "green", "I3" = "blue", "I4" = "orange")
  f <- ggplot(full.ribbon.dynamics, aes(x = Time)) +
    geom_rect(aes(xmin = inflect.lower, xmax = inflect.higher, ymin = -Inf, ymax = Inf), fill = "grey", alpha = 0.01) +
    geom_vline(xintercept = c(min(time), sample.times), linetype = "solid", colour = "black", size = 0.3) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[1], colour = "red", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[2], colour = "green", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[3], colour = "blue", size = 5, shape = 17) +
    geom_point(x = sample.times, y = sample.I1.I2.I3.I4[4], colour = "orange", size = 5, shape = 17) +
    geom_ribbon(aes(ymin = min1, ymax = max1), alpha = 0.1, fill = cols[1]) +
    geom_line(aes(y = I1), color = cols[1], size = 1.5) +
    geom_ribbon(aes(ymin = min2, ymax = max2), alpha = 0.1, fill = cols[2]) +
    geom_line(aes(y = I2), color = cols[2], size = 1.5) +
    geom_ribbon(aes(ymin = min3, ymax = max3), alpha = 0.1, fill = cols[3]) +
    geom_line(aes(y = I3), color = cols[3], size = 1.5) +
    geom_ribbon(aes(ymin = min4, ymax = max4), alpha = 0.1, fill = cols[4]) +
    geom_line(aes(y = I4), color = cols[4], size = 1.5) +
    xlab("Million years") +
    ylab("State frequency") +
    labs(title = "Coevoluationary dynamics") +
    theme_set(theme_bw()) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 30, face = "bold", vjust = 4), axis.title.x = element_text(size = 26, face = "bold", vjust = -1.5), axis.title.y = element_text(size = 26, face = "bold", vjust = 3),
      axis.text.x = element_text(
        face = "bold",
        size = 22
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 22
      ),
      legend.position = legend.pos,
      legend.justification = legend.pos,
      legend.title = element_text(size = 20, face = "bold"),
      legend.text = element_text(size = 20, face = "bold"),
      plot.margin = unit(rep(4, 4), "line"),
    ) +
    annotate("text", x = text.pos[1], y = text.pos[2], label = paste0("Loglik: ", round(as.numeric(optim.rlt$loglik))), size = 6, fontface = "bold") +
    annotate("text", x = text.pos[1], y = text.pos[2] - 0.1, label = paste0("BIC: ", round(as.numeric(optim.rlt$BIC))), size = 6, fontface = "bold") +
    coord_fixed(ratio = ratio)
  f + geom_point(data = data.point, aes(x = Time, y = freq, col = index), size = 5, shape = 17) + scale_colour_manual(name = str_wrap("State: Aco|Noc", width = 7), values = cols, labels = c("0|0", "1|0", "0|1", "1|1")) + scale_x_continuous(limits = c(-351, 149), breaks = seq(-350, 145, 50)) +
    geom_vline(xintercept = sample.times - 65, linetype = "dashed", colour = "pink", size = 1) + annotate("text", x = sample.times - 65, y = 0.5, label = str_wrap(paste0(sample.times - 65, " Cretaceous-Paleogene Extinction"), width = 10), size = 5, fontface = "bold", colour = "pink")
}
