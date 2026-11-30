makequintiles <- function(otus, metadata){
  #convert all counts to relative abundances
  relative_abundance <- sweep(otus, 1, rowSums(otus), "/")

  #avg rel abundances across samples to get vector of all avg rel abundance for each taxon
  avg_rel_abundances <- colMeans(relative_abundance)

  #break up taxa into quintiles by avg rel abundance
  abundance_quintiles <- cut(
    avg_rel_abundances,
    breaks = quantile(avg_rel_abundances, probs = seq(0, 1, by = 0.20)),
    include.lowest = TRUE,
    labels = c("Q1", "Q2", "Q3", "Q4", "Q5")
  )


  #make dataframe with taxon and abundance quintile
  otu_withquintiles <- rbind(otus, abundance_quintiles) #append abundance quintile to each taxon column
  quintiledf <- otu_withquintiles %>%
    slice_tail(n = 1) #keep only abundance quintile

  vertical_quintile <- data.frame(taxon = names(quintiledf),
                                  quintile = as.numeric(quintiledf[1, ])) #df with only taxon and quintile

  outcome_levels <- levels(metadata$outcome)

  #table for proportion of taxa in each quintile/outcome level
  diagnoses = metadata %>%
    dplyr::select(sampID, outcome)

  firsttaxon = colnames(otus)[1]
  lasttaxon = colnames(otus)[ncol(otus)]

  quintile_counts = otus %>%
    rownames_to_column("sampID") %>%
    pivot_longer(firsttaxon:lasttaxon, names_to="OTU", values_to="Count") %>%
    filter(Count > 0) %>%
    merge(., diagnoses, by = "sampID") %>%
    filter(outcome %in% outcome_levels) %>%
    merge(., vertical_quintile, by.x="OTU", by.y="taxon") %>%
    group_by(outcome, quintile) %>%
    summarise(n=n()) %>%
    pivot_wider(names_from=quintile, values_from=n)

  quintile_count_mat = quintile_counts %>%
    column_to_rownames("outcome") %>%
    as.matrix()

  quintile.table <- prop.table(quintile_count_mat, 1)

  return(list(vertical_quintile, quintile.table))
}
