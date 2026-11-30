fithurdlegamma <- function(dftofit, includetaxa = T, includesubj = T){
  if (includetaxa == T && includesubj == T){
    zero.inflated.hurdle.gamma.mod <- glmmTMB(
      formula = quantchange ~ outcome.cat + as.factor(quintile) + (1 | subjID) + (1 | taxon),
      ziformula = ~ outcome.cat + as.factor(quintile),
      family = ziGamma(link = "log"),
      data = dftofit)
  } else if (includetaxa == F && includesubj == T) {
    zero.inflated.hurdle.gamma.mod <- glmmTMB(
      formula = quantchange ~ outcome.cat + as.factor(quintile) + (1 | subjID),
      ziformula = ~ outcome.cat + as.factor(quintile),
      family = ziGamma(link = "log"),
      data = dftofit)
  } else if (includetaxa == T && includesubj == F) {
    zero.inflated.hurdle.gamma.mod <- glmmTMB( #remember to rename this!
      formula = quantchange ~ outcome.cat + as.factor(quintile) + (1 | taxon),
      ziformula = ~ outcome.cat + as.factor(quintile),
      family = ziGamma(link = "log"),
      data = dftofit)
  } else {
    zero.inflated.hurdle.gamma.mod <- glmmTMB( #remember to rename this!
      formula = quantchange ~ outcome.cat + as.factor(quintile),
      ziformula = ~ outcome.cat + as.factor(quintile),
      family = ziGamma(link = "log"),
      data = dftofit)
  }

  return(zero.inflated.hurdle.gamma.mod)
}
