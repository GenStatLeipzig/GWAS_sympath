# perform coloc givent two data.tables
# specify the desired colnames as a vector
# when se instead of varbeta is available set calculate_varbeta to TRUE and add the SE column instead of varbeta
# for SNP-wise changing case numbers the most freqent case number is used
# if a column is not available (e.g. only p-values without beta and se), create a dummy column of NAs in the input data. These NA columns will be filtered out

perform_coloc <- function(
  d1,
  d2,
  col_names = c(
    pvalues = "pFEM",
    N = "totalN",
    MAF = "nWeightedMAF",
    beta = "betaFEM",
    varbeta = "seFEM",
    snp = "markerID",
    position = "pos"
  ),
  type1 = c("cc", "quant"),
  type2 = c("cc", "quant"),
  calculate_varbeta = TRUE
) {
  if (!type1 %in% c("cc", "quant")) {
    stop("Please select either 'cc' or 'quant'")
  }
  if (!type2 %in% c("cc", "quant")) {
    stop("Please select either 'cc' or 'quant'")
  }

  if (!all(col_names %in% names(d1)) | !all(col_names %in% names(d2))) {
    stop("Specified col_names do not match with provided data.")
  }

  if (
    is.unsorted(d1[[col_names["position"]]]) |
      is.unsorted(d2[[col_names["position"]]])
  ) {
    stop("Please order SNPs according to their position.")
  }

  # select same snps
  snp_col <- col_names["snp"]
  common_snps <- intersect(d1[[snp_col]], d2[[snp_col]])

  keep_cols <- which(d1[[snp_col]] %in% common_snps)
  d1 <- d1[keep_cols]
  keep_cols <- which(d2[[snp_col]] %in% common_snps)
  d2 <- d2[keep_cols]
  stopifnot(all.equal(d1[[snp_col]], d2[[snp_col]]))

  # create input for coloc
  # case numbers change from snp to snp, so take the most abundant number (should be
  # the max. case number), as coloc only alows for the input of the case number as
  # a scalar

  input1 <- list(
    pvalues = d1[[col_names["pvalues"]]],
    N = Mode(d1[[col_names["N"]]]),
    MAF = d1[[col_names["MAF"]]],
    beta = d1[[col_names["beta"]]],
    varbeta = if (calculate_varbeta) {
      d1[[col_names["varbeta"]]]^2
    } else {
      d1[[col_names["varbeta"]]]
    },
    snp = d1[[col_names["snp"]]],
    type = type1
  )
  input2 <- list(
    pvalues = d2[[col_names["pvalues"]]],
    N = Mode(d2[[col_names["N"]]]),
    MAF = d2[[col_names["MAF"]]],
    beta = d2[[col_names["beta"]]],
    varbeta = if (calculate_varbeta) {
      d2[[col_names["varbeta"]]]^2
    } else {
      d2[[col_names["varbeta"]]]
    },
    snp = d2[[col_names["snp"]]],
    type = type2
  )

  # remove dummy entries in list (like missing betas) where the whole column is set ot NA
  input1 <- input1[map(input1, ~ !all(is.na(.x))) %>% unlist()]
  input2 <- input2[map(input2, ~ !all(is.na(.x))) %>% unlist()]

  check_dataset(input1)
  check_dataset(input2)

  result <- coloc.abf(input1, input2)
  result <- result$summary
  result <- setDT(as.list(result))

  return(result)
}

# helper function to get the most frequent value
Mode <- function(x, na.rm = FALSE) {
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  ux <- unique(x)
  return(ux[which.max(tabulate(match(x, ux)))])
}
