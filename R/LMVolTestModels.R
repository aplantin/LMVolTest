rm(list = ls())
ls()

#' This function fits
#' Note that subject identifiers in all dataframes need to be "subjID" and outcome identifier in metadata needs to be "outcome"

#note that filtering of otus (by abundance, taxon, etc.) must be done BEFORE running the function

lmvoltest <- function(otus, metadata, changemeta, allchangetypes, modeltype, includetaxa = F, includesubj = T, absence = T){

  if (modeltype == "qual"){
    #extract presence/absence changes from allchangetypes
    qualchangesbinary <- as.data.frame(allchangetypes[["QualChangeMat"]])

    #Sum difference in indicator for each set of time change points, divide by n-1 samples, and remove rowcount column
    qualchanges <- qualchangesbinary %>%
      abs() %>%
      mutate(subjID = sub("_.*", "", rownames(qualchangesbinary))) %>%
      group_by(subjID) %>%
      summarise(rowcount = n(), across(where(is.numeric), sum) / (rowcount)) %>%
      select(-rowcount)

    #pivot qualitative change matrix to long format
    qualchange_long <- qualchanges %>%
      pivot_longer(
        cols = -subjID,
        names_to = "taxon",
        values_to = "qualchange"
      )
  }

  if (modeltype == "quant_taxacompression" || modeltype == "quant_timecompression"){
    #extract multiplicative changes from allchangetypes
    quantchanges <- as.data.frame(allchangetypes[["MultChangeMat"]])

    if (modeltype == "quant_timecompression"){
      #also extract binary presence/absence changes
      qualchangesbinary <- as.data.frame(allchangetypes[["QualChangeMat"]])
    }

    quantchangeswithvim <- quantchanges %>%
      mutate(vim = rowMeans(log(quantchanges)^2, na.rm = TRUE))

    #quantvimonly has quantitative change summaries that are TAXA-COMPRESSED
    quantvimonly <- quantchangeswithvim[, ncol(quantchangeswithvim), drop = FALSE]

    #add column for subject ID, then add column for diagnosis outcome based on the metadata
    #quantvimfull goes into the taxa compression quantitative model
    quantvimfull <- quantvimonly %>%
      dplyr::mutate(subjID = sub("_.*", "", rownames(quantvimonly))) %>%
      dplyr::left_join(
        metadata %>%
          dplyr::select(subjID, outcome) %>%
          unique(),
        by = "subjID"
      ) %>%
      dplyr::mutate(outcome.cat = factor(outcome, levels = levels(as.factor(metadata$outcome)))) %>%
      dplyr::select(-outcome)
  }

  #use helper function makequintiles() to obtain df with taxon and relative abundance quintile
  quintilelist <- makequintiles(otus, metadata)
  vertical_quintile <- quintilelist[[1]]

  if (modeltype == "qual"){
    qualchange_long.woutcome <- qualchange_long %>%
      dplyr::left_join(
        metadata %>%
          dplyr::select(subjID, outcome),
        by = "subjID"
      ) %>%
      dplyr::mutate(outcome.cat = factor(outcome, levels = levels(as.factor(metadata$outcome)))) %>%
      dplyr::select(-outcome) %>%
      left_join(vertical_quintile, by = "taxon") %>%
      unique()

    #fit qualitative model
    mod <- fitqualmodel(qualchange_long.woutcome, includetaxa, includesubj)
  }

  #fit taxa-compression quantitative model
  #note that this does not allow for taxon as a random effect OR quintile as a covariate
  if (modeltype == "quant_taxacompression"){
    if (includesubj == T){
      mod <- lmer(vim ~ outcome.cat + (1 | subjID), data = quantvimfull)
    } else {
      mod <- lmer(vim ~ outcome.cat, data = quantvimfull)
    }
  }

  if (modeltype == "quant_timecompression"){
    if (absence == "F"){
      #find arithmetic mean of squared log fold changes
      quantchanges.wtaxa <- quantchanges %>%
        mutate(across(everything(), ~ log(.x)^2)) %>% #find squared log fold changes
        mutate(subjID = sub("_.*", "", rownames(quantchanges))) %>%
        group_by(subjID) %>% #group squared log fold changes by subject
        summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE) / sum(!is.na(.x))))

      #pivot quant changes to long format
      quantchanges.wtaxa.long <- quantchanges.wtaxa %>%
        pivot_longer(
          cols = -subjID,
          names_to = "taxon",
          values_to = "quantchange"
        )

      #add in information about outcome and taxon relative abundance quintile
      quantchanges.wtaxa.long.withcovars <- quantchanges.wtaxa.long %>%
        dplyr::left_join(
          metadata %>%
            dplyr::select(subjID, outcome),
          by = "subjID"
        ) %>%
        dplyr::mutate(outcome.cat = factor(outcome, levels = levels(as.factor(metadata$outcome)))) %>%
        dplyr::select(-outcome) %>%
        dplyr::left_join(vertical_quintile, by = "taxon") %>%
        unique()

      #fit taxa-preserving model WITHOUT accounting for presence/absence changes
      mod <- fittaxapreservenoabs(quantchanges.wtaxa.long.withcovars_filt, includetaxa = T, includesubj = T)

    } else {
      #ACCOUNT FOR PRESENCE/ABSENCE
      #replace an entry in the matrix quantchanges with the value 1 if there is a 0 in the original qualchange matrix AND a NA value in the quantchanges matrix
      quantchanges.wabsence <- quantchanges %>%
        mutate(across(everything(), ~ ifelse(
          qualchangesbinary[, cur_column()] == 0 & is.na(.x), 1, .x)))

      #find mean of squared log fold changes
      quantchanges.wabsence.avg <- quantchanges.wabsence %>%
        mutate(across(everything(), ~ log(.x)^2)) %>%
        mutate(subjID = sub("_.*", "", rownames(quantchanges.wabsence))) %>%
        group_by(subjID) %>% #group squared log fold changes by subject
        summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE) / sum(!is.na(.x))))

      #pivot quant changes to long format
      quantchanges.wabsence.avg.long <- quantchanges.wabsence.avg %>%
        pivot_longer(
          cols = -subjID,
          names_to = "taxon",
          values_to = "quantchange"
        )

      #add in information about subject diagnosis and taxon relative abundance quintile
      quantchanges.wabsence.avg.long.withcovars <- quantchanges.wabsence.avg.long %>%
        dplyr::left_join(
          metadata %>%
            dplyr::select(subjID, outcome),
          by = "subjID"
        ) %>%
        dplyr::mutate(outcome.cat = factor(outcome, levels = levels(as.factor(metadata$outcome)))) %>%
        dplyr::select(-outcome) %>%
        dplyr::left_join(vertical_quintile, by = "taxon") %>%
        unique()

      #fit taxa-preserving model WITH accounting for presence/absence changes
      mod <- fithurdlegamma(quantchanges.wabsence.avg.long.withcovars, includetaxa = T, includesubj = T)
    }

  }

  return(mod)
}
