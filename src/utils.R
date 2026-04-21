save_neighborhoods <- function(neighborhoods, outputpath) {
  library(data.table)
    neighborhood_dict <- setNames(
        lapply(neighborhoods$neighborhood, unname),  # each value = vector of cell IDs
        neighborhoods$name                           # each key   = gene name
    )
    neighborhood_df <- tibble(
        gene = rep(names(neighborhood_dict), lengths(neighborhood_dict)),
        cell = unlist(neighborhood_dict, use.names = FALSE)
    )
    fwrite(neighborhood_df, outputpath)
}
