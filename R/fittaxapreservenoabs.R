fittaxapreservenoabs <- function(dftofit, includetaxa = T, includesubj = T){
  if (includetaxa == T && includesubj == T){
    quantmodel.wtaxa.noabs.mod <- lmer(quantchange ~ outcome.cat + as.factor(quintile) + (1 | subjID) + (1 | taxon),
                                  data = dftofit)
  } else if (includetaxa == F && includesubj == T) {
    quantmodel.wtaxa.noabs.mod <- lmer(quantchange ~ outcome.cat + as.factor(quintile) + (1 | subjID),
                                  data = dftofit)
  } else if (includetaxa == T && includesubj == F) {
    quantmodel.wtaxa.noabs.mod <- lmer(quantchange ~ outcome.cat + as.factor(quintile) + (1 | taxon),
                                  data = dftofit)
  } else {
    quantmodel.wtaxa.noabs.mod <- lmer(quantchange ~ outcome.cat + as.factor(quintile),
                                  data = dftofit)
  }

  return(quantmodel.wtaxa.noabs.mod)
}
