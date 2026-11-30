fitqualmodel <- function(dftofit, includetaxa = F, includesubj = T){
  if (includetaxa == T && includesubj == T){
    qualmod <- glmer(qualchange ~ outcome.cat + as.factor(quintile) + (1 | subjID) + (1 | taxon),
                                     data = dftofit,
                                     family = binomial(link = "logit"), control = glmerControl(optimizer = "bobyqa"))
  } else if (includetaxa == F && includesubj == T) {
    qualmod <- glmer(qualchange ~ outcome.cat + as.factor(quintile) + (1 | subjID),
                                     data = dftofit,
                                     family = binomial(link = "logit"),
                                     control = glmerControl(optimizer = "bobyqa"))
  } else if (includetaxa == T && includesubj == F) {
    qualmod <- glmer(qualchange ~ outcome.cat + as.factor(quintile) + (1 | taxon),
                                     data = dftofit,
                                     family = binomial(link = "logit"),
                                     control = glmerControl(optimizer = "bobyqa"))
  } else {
    qualmod <- glmer(qualchange ~ outcome.cat + as.factor(quintile),
                                     data = dftofit,
                                     family = binomial(link = "logit"),
                                     control = glmerControl(optimizer = "bobyqa"))
  }

  return(qualmod)
}
