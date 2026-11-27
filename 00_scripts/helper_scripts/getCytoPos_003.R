getCytoPoshg19 <- function(
  chr_hg19,
  pos_hg19,
  silent = F,
  R_onserver = as.character(Sys.info()['sysname']) == "Linux"
) {
  if (silent == F) {
    message('Using function getCytoPoshg19()...')
  }
  ## debug
  # chr_hg19 = c(4, "X", 23);pos_hg19=  c(10237024, 1,1);R_onserver =as.character(Sys.info()['sysname']) =="Linux"
  # chr_hg19 = c(9, 23);pos_hg19=  c(4600000, 100009510);
  # 23 100009510
  # changelog
  # getCytoPos_001
  ## cloned from getOnlineSNPhg19pos_005.R
  stopifnot(length(chr_hg19) == length(pos_hg19))
  # stopifnot(chr_hg19 %in% 1:23)
  stopifnot(all(chr_hg19 %in% c("x", 'X', 'y', 'Y', 1:23))) # fix 23.7.18

  library(data.table)

  if (R_onserver) {
    cyto <- fread("PATH/ideogram_9606_GCF_000001305.13_850_V1_hg19_ucsc_v2")
  }
  # fix 7.5.20 unterschiedliche positionen, sonst doppelte zuordnung
  # cyto[, V6 := V6+1]
  # cyto[V6==2, V6:=1]

  if (R_onserver == F) {
    cyto <- suppressWarnings(fread(
      "PATH/data/ideogram_9606_GCF_000001305.13_850_V1_hg19_ucsc_v2"
    ))
  }
  setnames(
    cyto,
    names(cyto)[1:8],
    c(
      "chr",
      "pq",
      "bandpos",
      "regionstart",
      "regionstop",
      "bp_start",
      "bp_stop",
      "gimsa"
    )
  )
  cyto[, .N, chr]

  ## new vs. 002 23.7.18: add support different names for X as 23 and Y as 24 and x as X and y as Y
  cyto[, orichr := chr]
  toadd1 <- cyto[chr %in% c("X", "Y"), ]
  toadd1[chr == "X", chr := '23']
  toadd1[chr == "Y", chr := '24']

  toadd2 <- cyto[chr %in% c("X", "Y"), ]
  toadd2[chr == "X", chr := 'x']
  toadd2[chr == "Y", chr := 'y']

  cyto <- rbind(cyto, toadd1, toadd2)

  cyto[, cyto850 := paste0(orichr, pq, bandpos)]

  setkey(cyto, chr, bp_start, bp_stop)

  res <- data.table(chr_hg19, pos_hg19)
  res[, zeilenr := 1:.N]
  res[, pos_hg19stop := pos_hg19]
  res[, chr_hg19 := as.character(chr_hg19)]
  setkey(res, chr_hg19, pos_hg19, pos_hg19stop)

  resori <- copy(res)
  res <- res[is.na(chr_hg19) == F & is.na(pos_hg19) == F]

  intersecti <- foverlaps(
    res,
    cyto,
    by.x = c("chr_hg19", "pos_hg19", "pos_hg19stop"),
    type = "any",
    which = TRUE
  )
  intersecti

  cyto$yid <- 1:nrow(cyto)
  res$xid <- 1:nrow(res)

  setkey(res, xid)
  setkey(intersecti, xid)

  res <- intersecti[res]

  cyto2 <- cyto[, .(cyto850, yid)]
  setkey(cyto2, yid)
  setkey(res, yid)

  res <- cyto2[res]
  res[, yid := NULL]
  res[, xid := NULL]
  resori[, cyto850 := NA]
  res <- rbind(res, resori[is.na(chr_hg19) | is.na(chr_hg19)])

  setorder(res, zeilenr)
  res
  res$cyto850
}
