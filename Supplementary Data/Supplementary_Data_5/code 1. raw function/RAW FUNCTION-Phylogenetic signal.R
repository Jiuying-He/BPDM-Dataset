library(caper)
D.stat.func <- function(merge.tree.trait, tree, co.trait.unique){
  co.trait <- merge.tree.trait$co.trait
  co.trait.list.binary <- lapply(co.trait.unique, function(i){
    m <- co.trait
    m[which(co.trait %in% i)] <- 1
    m[which(!(co.trait %in% i))] <- 0
    m <- as.data.frame(cbind(merge.tree.trait$Species, m))
    names(m) <- c('Species', 'state')
    return(m)
  })
  
  D.list <- lapply(co.trait.list.binary, function(i){
    comparative.data.co.trait <- comparative.data(tree, i, Species)
    redPhyloD <- phylo.d(comparative.data.co.trait, binvar=state)
    print(redPhyloD)
    plot(redPhyloD)
    return(redPhyloD)
  })
  
  p.list <- sapply(D.list, function(i){
    i$Pval1
  })
  
  return(list(D.list, p.list))
  
}