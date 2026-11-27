### changelog
{
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_1.R
  #   todo r2_objekt aus 1kg imputieren, in beispiel wurden die r2 werte und demit r2_objekt  gegeben
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_2.R
  #   RegAssocPlot_hg19_EnsemblGenes_noBROAD_2.R
  # r2 berechnung eingebaut
  # auf Plink 1.9 umgestellt
  # kleine robustermachgeschichten
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_3.R
  #  Rprofile auf Rprofile_hk_150122hk.R umgestellt plink aktualisiert auf vs150115stable
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_4.R
  #  LD calculation auf 1000genomes references 1 v3 von
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_5.R
  #  Nach update von data.table  bei fread separator angegeben
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_6.R
  #  resultdir auto verwendet als heimatverzeichniss der files fuer den plot den pathwd, sonst als heimatverzeichnis das angegebene verzeichnis
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_7.R
  #
  #   statt
  #   directoryname = paste0("/", resultdir, "/", directoryname)
  #   nun
  #   directoryname = resultdir
  #
  #   5.10. reduced input to relevant cols to avoid error if non-used cols have NA by row   snpsubdata = snpsubdata[ ,c("snp", "chr", "position", "pvalue")]
  #------------------------  RegAssocPlot_hg19_EnsemblGenes_noBROAD_8.R
  #
  #  15.2.16 changed merging of genes for several gene variants only if parts of genes are on same strand and overlapping
  # 15.2.16  genes larger than start stop of regplot should be now included
  # 15.2.16 legend will plotted first before points
  # 9.3.16-----------RegAssocPlot_hg19_EnsemblGenes_noBROAD_9
  # arrows printed before genenames
  #   if(center <  lBorder)  center  = geneStop
  #   if(center >  rBorder)  center = geneStart
  # textverschieb_standard = 5.5 als parameter. groessere werte lassen den gennamen nach oben rutschen
  # 26.5.16
  ## RegAssocPlot_hg19_EnsemblGenes_noBROAD_9.1.R
  ## reference auf reference inkl. chr x geaendert
  ## gene statt X 23 genannt
  # 31.5.16
  ## path LD analyse als variable gestaltet, um HapMap zu ermoeglichen
  ## 8.12.16 RegAssocPlot_hg19_EnsemblGenes_noBROAD_9.4_force_leadsnp_into_center_1kgp3compatibel.R
  # 1kgp3 kompatibel ok
  # plinkversion als parameter
  # message, wenn kein snp in ld
  ## 27.2.17  RegAssocPlot_hg19_EnsemblGenes_noBROAD_9.5_force_leadsnp_into_center_1kgp3compatibel_parLDcol 27.2.16
  # parameter fuer colcategs and plot rec rate on top, hard_xlim (can be 2 numeric vector or FALSE), col_recombirate, ... as legend options
  ## 7.6..17  RegAssocPlot_hg19_EnsemblGenes_noBROAD_9.6_force_leadsnp_into_center_1kgp3compatibel_parLDcol
  # accecible for legascreen bent
}

createInputfilesRegAssocPlot1kg19Ensembl <- function(
  snpsubdata,
  r_on_server = T,
  doplink = T,
  leadsnp = "min_pval",
  resultdir = "auto",
  margin = 500000,
  gene_validation_level = c("NOVEL", "KNOWN", "PUTATIVE"),
  r2_objekt = "auto",
  path_ldreference = paste0(
    basicpath,
    "/01_daten/1310_1000genomes_phase1_releaseV3/plinkformat/results/s04_1_379EUR_maf0_5_1kg_phase1v3_from_imputeRef_autoANDchrXnonPAR"
  ),
  path_ldreference_snps = paste0(
    basicpath,
    "/01_daten/1310_1000genomes_phase1_releaseV3/plinkformat/results/s04_1_379EUR_maf0_5_1kg_phase1v3_from_imputeRef_autoANDchrXnonPAR._snps.txt"
  ),
  plinkversion = "auto",
  path_rprofile = paste0(
    path_regplot,
    "/../RProfile_hk/Rprofile_hk_150122hk.R"
  ),
  customSuffixTempRAfiles = ""
) {
  ##### minidocumentation

  ## resultdir =  'auto' creates  a folder and subfolder named using the leadsnp inthe current working director to store created files required for the plot
  ## leadsnp = 'auto' usese the min p value snps of the file, otherwise specify a snp
  ## margin for some reason, BROAD imported in the gene file and the rrecombination file a range + - 500 000 bp . So did I
  ## doplink calculate LD by plink, when the same data is analysed a sceond time FALSE helps to save time
  ## gene_validation_level is according to UCSC Table hg18 refSeqStatus, see below

  ## genes were downloaded from ensembl_genes_GRCh37.p10 on 4.4.2013

  ## Recombination rates are from here http://hapmap.ncbi.nlm.nih.gov/downloads/recombination/latest/rates/

  ## debug
  #  r_on_server =T; doplink = T; leadsnp = "min_pval"; resultdir = "auto";  margin = 500000; gene_validation_level = c("NOVEL" ,   "KNOWN"  ,  "PUTATIVE"); r2_objekt = "auto"; path_ldreference = "/net/ifs1/san_projekte/projekte/genstat/01_daten/1310_1000genomes_phase1_releaseV3/plinkformat/results/s04_1_379EUR_maf0_5_1kg_phase1v3_from_imputeRef_autoANDchrXnonPAR"; path_ldreference_snps = "/net/ifs1/san_projekte/projekte/genstat//01_daten/1310_1000genomes_phase1_releaseV3/plinkformat/results/s04_1_379EUR_maf0_5_1kg_phase1v3_from_imputeRef_autoANDchrXnonPAR._snps.txt"; plinkversion = path_plink
  # snpsubdata= snpdata; doplink=T; leadsnp = snpdata$topmarkername[1] ;r_on_server = T;gene_validation_level = step65_gene_validation_level; resultdir = "auto"; path_ldreference = mypath_ldreference; path_ldreference_snps = mypath_ldreference_snps

  #   ############################################
  ### Initialisieren Startwerten

  ### sicherstellen,dass snpsubdata ein data.frame ist und kein data.table
  snpsubdata <- data.frame(snpsubdata)

  #### auslesen input file

  stopifnot(all(c("snp", "position", "pvalue", "chr") %in% names(snpsubdata)))
  snpsubdata <- snpsubdata[, c("snp", "chr", "position", "pvalue")]

  if (any(grepl("X", snpsubdata$chr, ignore.case = T))) {
    stop("do not use chr X as code for sex chr but chr 23")
  }

  start <- min(snpsubdata$position)
  stopifnot(is.numeric(start) & length(start) == 1)
  ende <- max(snpsubdata$position)
  stopifnot(is.numeric(ende) & length(ende) == 1)
  chr <- unique(as.numeric(snpsubdata$chr))
  stopifnot(is.numeric(chr) & length(chr) == 1 & (is.na(chr) == F))
  checke_NAs <- sum(sapply(snpsubdata, is.na))
  if (checke_NAs != 0) {
    stop("currently no NAs allowed in data.frame")
  }

  ## Leadsnp

  if (leadsnp == "min_pval") {
    leadsnp <- snpsubdata[order(snpsubdata$pvalue), "snp"][1]
  }
  stopifnot(leadsnp %in% snpsubdata$snp)

  ## directories pfade
  if (r_on_server == T) {
    basicpath <- "PATH"
  } else {
    basicpath <- "PATH"
  }

  path_regplot <- paste0(
    basicpath,
    "07_programme/rtools/1404_regional_assoc_plot_WO_broad"
  )
  message("\n--------------------------\n")
  message("loading RProfile...\n")

  suppressPackageStartupMessages(source(path_rprofile))

  directoryname <- paste0(
    "_files4RegionAssocPlot",
    customSuffixTempRAfiles,
    "/_files4RegionAssocPlot_",
    leadsnp
  )
  directoryname <- str_replace_all(directoryname, ":|-|>|<|\\.", "_")
  pos_leadsnp <- snpsubdata[snpsubdata$snp == leadsnp, "position"]

  if (identical(r2_objekt, "auto")) {
    path1kg <- path_ldreference

    path1kgsnps <- path_ldreference_snps

    #     if(r_on_server ==T) {
    #       callPlink <-  paste0(basicpath, "07_programme/plink/unix/plink" )
    #     } else callPlink <-  paste0(basicpath, "07_programme/plink/win/plink-1.07-dos/plinkwin.exe" )
    #     callPlink

    #     if(r_on_server ==T) {
    #       callPlink <-  paste0(basicpath, "07_programme/plink1.9/vs141109stable_beta2n/unix64/plink" )
    #     } else callPlink <-  paste0(basicpath, "07_programme/plink1.9/vs141109stable_beta2n//win64//plink.exe" )
    #

    if (plinkversion == "auto") {
      if (r_on_server == T) {
        callPlink <- paste0(
          basicpath,
          "07_programme/plink1.9/vs150115stable/unix64/plink"
        )
      } else {
        callPlink <- paste0(
          basicpath,
          "07_programme/plink1.9/vs150115stable/win64/plink.exe"
        )
      }
    } else {
      callPlink <- plinkversion
    }
    message(
      "using for function 'createInputfilesRegAssocPlot1kg19Ensembl()' plink version ",
      callPlink
    )

    # system(callPlink)

    if (resultdir == "auto") {
      dir.create(paste0(getwd(), "/", directoryname), recursive = T)
    } else {
      # directoryname = paste0("/", resultdir, "/", directoryname)
      directoryname <- resultdir
      dir.create(directoryname, recursive = T)
    }

    message("\n--------------------------\n")
    message("Writing Data for plot in folder:\n ", directoryname, "\n")

    ##################################################
    ## LD berechnen
    ### plink command bauen
    message("\n--------------------------\n")
    message("\nCalculating LD...\n")

    outfile_1 <- paste0(directoryname, "/hapmap_ld")
    outfile_1
    snps_to_analyse <- unique(snpsubdata$snp)
    snps_to_analyse_fn <- paste0(directoryname, "/snps_LD_calculation.txt")
    snps_to_analyse_fn
    write.delim(snps_to_analyse, snps_to_analyse_fn, writeColnames = F)

    ### checke ob leadsnp in 1kg ist
    ## snp annotaion hapmap
    require(data.table)
    cleverFread(name = "snpshapmap", path = path1kgsnps, header = F, sep = "\n")
    checkin <- snpshapmap[, leadsnp %in% V1]
    message(" lead snp in Reference:", checkin, "\n")

    if (checkin) {
      ### LD berechnen mit plink
      mycall_1 <- paste0(
        callPlink,
        " --bfile ",
        path1kg,
        " --noweb --extract ",
        snps_to_analyse_fn,
        " --r2   --ld-snp '",
        leadsnp,
        "' --ld-window-kb 5000 --ld-window 999999  --ld-window-r2 0 --out ",
        outfile_1
      )

      message("Starting Plink with call\n", mycall_1)
      #       message("Status doplink:",doplink)
      if (doplink) {
        system(mycall_1)
      }

      ## LD einlesen
      ld <- read.table(
        paste0(outfile_1, ".ld"),
        sep = "",
        strip.white = T,
        header = T
      )
      ht(ld)

      ## file bauen
      # setwd(pathwd)
      # vgl_data = read.delim("../1309_regional_assoc_plot/plotdata/data.tmp")
      # ht(vgl_data,2)
      #
      # leadsnp %in% vgl_data$SNP
      # vgl_data[ vgl_data$SNP == leadsnp,]
      # table(snpsubdata$snp %in% vgl_data$SNP)
      # leadsnp %in% vgl_data$SNP
      leadsnp %in% ld$SNP_B

      ## positionscheck
      qlist1 <- with(
        ld[ld$SNP_B %in% snpsubdata$snp, ],
        venn2(
          paste(snpsubdata$snp, snpsubdata$position),
          paste(SNP_B, BP_B),
          plotte = F
        )
      )
      str(qlist1)

      if (length(qlist1$q3) != 0) {
        warning(
          paste0(
            "Provided snp position do not match reference position for these SNPs\n",
            qlist1$q3
          ),
          call. = T,
          immediate. = T
        )
      }

      ### file fertig machen
      data_tmp <- data.frame(
        NAME = snpsubdata$snp,
        CHR = chr,
        PVAL = snpsubdata$pvalue,
        POS = snpsubdata$position
      )

      data_tmp <- merge(
        data_tmp,
        ld[, c('SNP_B', 'R2', "BP_B")],
        by.x = "NAME",
        by.y = "SNP_B",
        all.x = T,
        sort = F
      )

      data_tmp$Distance <- abs(data_tmp$POS - pos_leadsnp)

      ht(data_tmp, 1)

      #data_tmp = rename(data_tmp, c(R2 = "RSQR"))
      names(data_tmp)[which(colnames(data_tmp) == "R2")] <- "RSQR"
    } else {
      message(
        "As ID of lead SNP is not in Reference, no LD could be calculated..."
      )
      data_tmp <- data.frame(
        NAME = snpsubdata$snp,
        CHR = chr,
        PVAL = snpsubdata$pvalue,
        POS = snpsubdata$position,
        RSQR = NA
      )
    }
  } else {
    data_tmp <- r2_objekt
  }
  ## speichern
  data_tmp_fn <- paste0(directoryname, "/data_tmp")
  write.delim(data_tmp, data_tmp_fn)
  message("saved LD File  here:\n", data_tmp_fn, "\n")

  #########################################################
  ##  Recombination rate holen
  # rateTmp<-read.table("../1309_regional_assoc_plot/example/plotdata/snap5584630314845394568.rate.tmp",sep="",header=T)
  # ht(rateTmp)
  # qlist3 = venn2(rateTmp$POSITION, vgl_data$Coordinate_HG18)
  # range(rateTmp$POSITION)[1] -range(rateTmp$POSITION)[2]
  message("\n--------------------------\n")
  message("\nImporting Recombination Rates ...\n")

  #   setwd(path_regplot)
  recomb_fn <- paste0(
    path_regplot,
    "/kg_recombination_hg19/genetic_map_chr",
    chr,
    "_combined_b37.txt"
  )
  recomb_fn

  recomb <- fread(recomb_fn)

  setnames(recomb, names(recomb), c("position", "comb_rate_cMPerMb", "map_cM"))

  # plot(recomb$comb_rate_cMPerMb)
  # plot(recomb$map_cM)
  rate <- data.frame(recomb[
    position < ende + margin & position > start - margin,
    c("position", "comb_rate_cMPerMb"),
    with = F
  ])
  ht(rate, 2)
  # plot(rate$comb_rate_cMPerMb)
  #rate = rename(rate, c(position = "POS", comb_rate_cMPerMb= "THETA"))
  names(rate)[which(colnames(rate) == "position")] <- "POS"
  names(rate)[which(colnames(rate) == "comb_rate_cMPerMb")] <- "THETA"
  rate$DIST <- abs(rate$POS - pos_leadsnp)
  ## speichern
  rate_fn <- paste0(directoryname, "/rate_tmp")
  write.delim(rate, rate_fn)
  message("saved Recombination File  here:\n", rate_fn, "\n")

  ht(rate)

  #############################################################
  ##  Gene file
  message("\n--------------------------\n")
  message("\nImporting Genes...\n")

  # geneTmp<-read.table("..//1309_regional_assoc_plot//plotdata//gene.tmp",header=T)
  # ht(geneTmp,1)

  require(biomaRt)

  # get biomart annotation
  #   genes = fread(paste0(path_regplot, "/genes_hg18_ucsc/genes_ucsc_hg18(1)"))
  # genes[1,]
  # genes2 = genes[,c("hg18.kgXref.geneSymbol", "hg18.knownGene.chrom", "hg18.knownGene.strand", "hg18.knownGene.txStart", "hg18.knownGene.txEnd",  "hg18.refSeqStatus.status"), with = F]
  #   setnames(genes2, c("hg18.kgXref.geneSymbol" ,  "hg18.knownGene.chrom"  ,   "hg18.knownGene.strand"  ,  "hg18.knownGene.txStart"  , "hg18.knownGene.txEnd"  ,   "hg18.refSeqStatus.status"), c("GENE", "CHROMOSOME", "STRAND", "START", "STOP", "VALIDATION"))

  loaded33 <- load(paste0(
    path_regplot,
    "/genes_hg19_ensembl/ensembl_genes_GRCh37.p10_130404hk.RData"
  ))
  loaded33
  require(data.table)
  genes2 <- data.table(
    GENE = genes$associated_gene_name,
    CHROMOSOME = genes$chromosome_name,
    STRAND = genes$strand,
    START = genes$gene_start_bp,
    STOP = genes$gene_end_bp,
    VALIDATION = genes$status_gene,
    biotype = genes$gene_biotype
  )

  unique(genes$status_gene)
  genes2[, sort(unique(CHROMOSOME))]

  genes2[CHROMOSOME == "X", CHROMOSOME := "23"]
  # unique(data.frame(genes2))
  genes2 <- genes2[VALIDATION %in% gene_validation_level]

  genes3 <- genes2[
    CHROMOSOME == chr &
      ((START > start - margin & START < ende + margin) |
        (STOP > start - margin & STOP < ende + margin) |
        (START <= start - margin & STOP >= ende + margin))
  ]

  # genes3[,GENE := sapply(str_split(GENE, "-"), "[", 1)]
  setorder(genes3, STRAND, GENE, START, STOP)
  genes3[, start_nachhergen := c(START[-1], NA), by = GENE]
  genes3[, next_is_same_gene := ifelse(start_nachhergen <= STOP, T, F)]
  genes3[, end_vorhergen := c(NA, STOP[-length(STOP)]), by = GENE]
  genes3[, previous_is_same_gene := ifelse(end_vorhergen >= START, T, F)]

  genes3[, same_gene := next_is_same_gene | previous_is_same_gene]
  genes3[, rownum := 1:nrow(genes3)]
  # genes3[same_gene ==F, same_gene :=T]
  genes3[, pseudo_id := ifelse(same_gene == F | is.na(same_gene), rownum, GENE)]
  genes3 <- genes3[, .(
    GENE,
    CHROMOSOME,
    STRAND,
    START,
    STOP,
    VALIDATION,
    biotype,
    pseudo_id
  )]
  setDF(genes3)
  ## vereinigen
  genes4 <- ddply(
    genes3,
    .variables = c("pseudo_id", 'STRAND'),
    .fun = function(df) {
      #   df = genes3[ genes3$GENE == genes3$GENE[11],]

      df$START <- min(df$START)
      df$STOP <- max(df$STOP)
      df$VALIDATION <- paste(unique(sort(df$VALIDATION)), collapse = ", ")
      unique(df)
    }
  )

  if (any(genes4$STRAND) %nin% c(1, -1)) {
    warning(paste0(
      "found genes strand not only 1 and -1 as expected in ensembl..:",
      paste(unique(genes4$STRAND), collapse = " ")
    ))
  }
  genes4$STRAND <- ifelse(genes4$STRAND == 1, "+", "-")

  ## speichern
  gene_fn <- paste0(directoryname, "/genes_tmp")
  write.delim(genes4, gene_fn)
  genes4
  message("saved gene tmp file here:\n", gene_fn, "\n")
  message(
    "\n----------------------\nDONE....looking forward to see the plot.....\n"
  )

  input <- c()
  input$outputfilenames <- data.frame(
    dataTmp = data_tmp_fn,
    rateTmp = rate_fn,
    geneTmp = gene_fn
  )
  input$myLocus <- data_tmp[, c("CHR", "POS", "NAME", "PVAL", "RSQR")]
  input$myMap <- rate
  input$myGenes <- genes4
  input$leadsnp <- leadsnp
  input
}


customASplot_woBROAD <- function(
  locus,
  map,
  genes,
  lead_snp = "auto",
  shownregion_kb = 500,
  flanking = 1000,
  best.pval = NULL,
  sf = c(4, 5),
  logpmax = "auto",
  pch = 21,
  subtitle = "",
  maintitle = "Regional Association Plot",
  gene_lines = "auto",
  dolegend = T,
  title_size = 1.1,
  subtitle_size = 0.8,
  print_lead_snp_name = F,
  print_lead_snp_pval = T,
  legendpos = "topleft",
  yticks = "auto",
  ylabel = "auto",
  lead_snp_name = "auto",
  textverschieb_standard = 5.5,
  center_lead_snp = T,
  strongR2 = 0.8,
  moderateR2 = 0.5,
  weakR2 = 0.2,
  plot_recrate_ontop = F,
  hard_xlim = F,
  col_recombirate = "lightblue",
  prefix_pWert = "P=",
  usePVALcolumn_withoutlog10 = F,
  cex_genname = 0.7,
  ...
) {
  # minidocus

  ## changelog

  # vs 3 shownregion_kb neu, der bereich, den man sieht x achse

  # vs 4 plotting in reverse order starting with unknown - smalles R2 with leadsnp

  # vs 7 neuer parameter prefix_pWert ="P="

  #   locus, map, genes:  REcommended is to create them with createInputfilesRegAssocPlotHapmapHg18()

  #   lead_snp = "auto" ID of lead snp, otherwise snp with  best p value is used
  #   flanking = 1000 Distance to left and right border of x achses on top of the provided range of the genomic region

  #   best.pval = NULL  pvalue to be printed in the plot, if NULL p value of lead_snp is used

  #   sf = c(4, 5), scaling factor. The larger the first number, the smaller the region used for gene names. if second number is first number + 1, than the 0 of the recombination Y axis is at the same point as the 0 of the p value Y axis, otherwise an offset is created

  #  logpmax = 10, max p value, limit of the y axis
  #  pch = 21 pointsize
  # subtitle="",
  # maintitle = "Regional Association Plot",
  #  gene_lines = "auto", number of lines in which gene names can are printed.
  #  dolegend = T print legend or R2 colors
  #  title_size = 1.1, relative size of title
  #  subtitle_size = 0.8, relative size of subtitle
  #  print_lead_snp_name = F
  #  ## legendpos see help legend

  # weitere ERgaenzungen
  # hard_xlim kann F sein, dann wird es ignoriert, wenn ein Vektor aus 2 integern (in bp) dann wird exakt der angegebene Bereich dargestellt

  #####################
  ##debug

  #   flanking = 1000; best.pval = NULL;  pch = 21; gene_lines = "auto"; title_size = 1.1; subtitle_size = 0.8; print_lead_snp_name = F; legendpos = "topleft"

  # locus = input$myLocus;lead_snp = input$leadsnp; map = input$myMap;genes = input$myGenes;logpmax=max(-log10(input$myLocus$PVAL));subtitle = "Yippieh";sf=c(4,5); maintitle = input$leadsnp; dolegend = F; flanking = 25000; yticks = 10;ylabel = "R2"; print_lead_snp_pval = F; dolegend = F;lead_snp_name = "CEL-HYB";print_lead_snp_name = T

  # detach(plotliste[[x]]$input_acp)
  # locus =   myLocus;lead_snp = lead_snp_name; map = myMap;genes = myGenes[ myGenes$biotype %in% c('protein_coding' ),];logpmax=max(-log10(myLocus$PVAL));subtitle = "ACP vs. allcon",sf=c(3,4); maintitle = input$leadsnp, yticks = 10,print_lead_snp_pval =T,dolegend = F))

  # Jannes Debug, 05.08.2016
  # locus = input$myLocus
  # lead_snp = input$leadsnp
  # map = input$myMap
  # genes = input$myGenes
  # logpmax=max(-log10(input$myLocus$PVAL))
  # subtitle = "trait: Plaque Score 4  / maf: 0.443"
  # sf=c(3,4)
  # maintitle = input$leadsnp
  # yticks = 10
  # print_lead_snp_pval =F
  # dolegend = T
  # flanking = 1000
  # best.pval = NULL
  # pch = 21
  # gene_lines = "auto"
  # title_size = 1.1
  # subtitle_size = 0.8
  # print_lead_snp_name = F
  # legendpos = "topleft"
  # center_lead_snp = T
  # shownregion_kb = round(ra_plot_dist_neighbouring_SNPs_Mb*500)
  # ylabel = "auto"
  # lead_snp_name = "auto"
  # textverschieb_standard = step65_textverschieb_standard

  #   This function is a customized version of asplot() in package "gap".

  #1. check if dataobjects are as expected. REcommended is to create them with createInputfilesRegAssocPlotHapmapHg18()
  ## locus object for association results needs to have
  ##  5 columns: "CHR", "POS", "NAME", "PVAL", "RSQR"
  ## map object needs to have 3 columns: "POS","THETA","DIST"
  ## genes object needs to have 4 columns: ("START","STOP","STRAND","GENE", "VALIDATION", "CHROMOSOME"
  ##
  ##
  # lead_snp = "auto";shownregion_kb = 500;flanking = 1000; best.pval = NULL; sf = c(4, 5); logpmax = 10; pch = 21; subtitle=""; maintitle = "Regional Association Plot"; gene_lines = "auto";dolegend = T; title_size = 1.1; subtitle_size = 0.8; print_lead_snp_name = F;print_lead_snp_pval =T; legendpos = "topleft"; yticks = "auto"; ylabel = "auto"; lead_snp_name = "auto"; textverschieb_standard = 5.5; center_lead_snp = T;  strongR2 = 0.8; moderateR2=0.5; weakR2 = 0.2 ; plot_recrate_ontop =F; hard_xlim = F; col_recombirate = "lightblue"; prefix_pWert ="P="
  #
  #  locus = input1$myLocus;
  #  lead_snp = input1$leadsnp;
  #  map = input1$myMap;
  #  genes = input1$myGenes;
  #  logpmax=0.0004;
  #  subtitle = paste0(pheno," - in men");
  #  sf=c(4,5);
  #  maintitle = input1$leadsnp;
  #  yticks= "auto"; CC
  #  print_lead_snp_pval =T;
  #  dolegend = T
  # usePVALcolumn_withoutlog10 = T

  if (dim(locus)[2] != 5 || is.null(dim(locus))) {
    stop("Error: locus object has wrong dimension.")
  }
  if (dim(map)[2] != 3 || is.null(dim(map))) {
    stop("Error: map object has wrong dimension.")
  }

  #1a. check column names
  if (sum(c("CHR", "POS", "NAME", "PVAL", "RSQR") %in% colnames(locus)) != 5) {
    stop("Error: wrong column name in locus object.")
  }
  if (sum(c("POS", "THETA", "DIST") %in% colnames(map)) != 3) {
    stop("Error: wrong column name in map object.")
  }
  if (
    sum(
      c("START", "STOP", "STRAND", "GENE", "VALIDATION", "CHROMOSOME") %in%
        colnames(genes)
    ) !=
      6
  ) {
    stop("Error: wrong column name in genes object.")
  }

  # transform data if asked for ----
  if (usePVALcolumn_withoutlog10 == F) {
    locus$PVAL_transformed <- -log10(locus$PVAL)
  } else {
    locus$PVAL_transformed <- locus$PVAL
  }
  if (identical(logpmax, "auto") == T) {
    logpmax <- max(locus$PVAL_transformed)
  }

  #1b. check if given logpmax is suitable for given data----
  if (logpmax < max(locus$PVAL_transformed)) {
    warning(
      "logpmax = ",
      logpmax,
      ": largest value used for y axis  ",
      max(locus$PVAL_transformed)
    )
  }

  #2. define some needed variables
  ## identify best SNP and given chromosome
  if (lead_snp == "auto") {
    bestSnp <- locus$NAME[locus$PVAL_transformed == max(locus$PVAL_transformed)]
  } else {
    bestSnp <- lead_snp
  }
  bestSnpDetails <- locus[locus$NAME == bestSnp, ]

  ### einschraenken auf gewollt gesehenen bereich
  bestSnppos <- bestSnpDetails$POS
  locus <- locus[
    (locus$POS < bestSnppos + shownregion_kb * 1000) &
      (locus$POS > bestSnppos - shownregion_kb * 1000),
  ]
  ###

  actChr <- locus$CHR[1]
  ## identify best p-value if not given as parameter
  if (is.null(best.pval)) {
    best.pval <- bestSnpDetails$PVAL_transformed
  }

  ## calculate plot range x axis
  # center_lead_snp = T: lead SNP is in the center, even if one side is then almost empty
  # center_lead_snp = F: first and last SNP in locus are used to set borders, lead SNP not necessarily in the center
  if (center_lead_snp == T) {
    center <- bestSnppos
    lBorder <- center - shownregion_kb * 1000 - flanking
    rBorder <- center + shownregion_kb * 1000 + flanking
    xLength <- rBorder - lBorder
  }
  if (center_lead_snp == F) {
    lBorder <- min(locus$POS) - flanking
    rBorder <- max(locus$POS) + flanking
    xLength <- rBorder - lBorder
    center <- lBorder + xLength / 2
  }

  ## calculate plot range y axis
  # offset: space for gene names at bottom of plot
  offset <- logpmax / sf[1]
  ylimPValue <- logpmax + offset
  # /4 is scaling the y axis of Recombination rate
  ylimRecomb <- ylimPValue / 2

  #yadj is scaling difference between the two y axes
  #yadj == 0 if sf[1] = sf[2]-1
  #yadj == 0 both y axes have 0 line at same position in plot
  yadj <- -offset + ylimPValue / sf[2]

  #3. shrink given data sets to plot boundaries
  keepMap <- subset(map, POS > lBorder & POS < rBorder)
  genes <- subset(
    genes,
    (START > lBorder & START < rBorder) |
      (STOP > lBorder & STOP < rBorder) |
      (START <= lBorder & STOP >= rBorder)
  )

  #4. start plotting the image
  ## set margins of plot
  par(mar = c(4, 6, 3, 4)) # TODO param 5
  ## calculate points for recombination rates and plot it as light blue line
  ## x coordinates as given in map object
  ## y coordinates have to be adjusted
  summary(keepMap$THETA / ylimRecomb)
  maxTheta <- max(keepMap$THETA)

  xy <- xy.coords(keepMap$POS, yadj + keepMap$THETA / (maxTheta / ylimRecomb))
  if (length(as.numeric(hard_xlim)) == 2) {
    plot(
      xy$x,
      xy$y,
      type = "l",
      col = col_recombirate,
      lwd = 1,
      ylim = c(-offset, logpmax),
      xlab = "",
      ylab = "",
      axes = F,
      xlim = hard_xlim
    )
  } else {
    plot(
      xy$x,
      xy$y,
      type = "l",
      col = col_recombirate,
      lwd = 1,
      ylim = c(-offset, logpmax),
      xlab = "",
      ylab = "",
      axes = F
    )
  }

  ## simple box around plot
  box()
  ## labels for x axis (I want to use min/max of given region, without flanking)
  p1 <- if (length(as.numeric(hard_xlim)) == 2) {
    hard_xlim[1]
  } else {
    lBorder + flanking
  }
  p5 <- if (length(as.numeric(hard_xlim)) == 2) {
    hard_xlim[2]
  } else {
    rBorder - flanking
  }
  p3 <- (p1 + p5) / 2
  p2 <- (p1 + p3) / 2
  p4 <- (p3 + p5) / 2
  posXLabels <- c(p1, p2, p3, p4, p5)
  ## plot all three axes
  ## x axis
  axis(
    1,
    at = posXLabels,
    labels = format(round(posXLabels), big.mark = ",", scientific = F),
    las = 1
  )
  mtext(paste("Chromosome", actChr, "(bp)", sep = " "), side = 1, line = 2.5)
  ## y axis left observed p
  ticks <- if (identical(yticks, "auto")) {
    signif(logpmax / 5, 2)
  } else {
    if (yticks > logpmax) {
      warning(
        "yticks is ",
        yticks,
        " that is larger as largest value in PVAL column (after transformation):",
        logpmax,
        " , consider lower values for yticks (i.e. the distance between labels on the y axis)"
      )
    }
    yticks
  }
  axis(2, at = seq(0, logpmax, ticks), labels = seq(0, logpmax, ticks), las = 1)

  ylabel <- if (identical(ylabel, "auto")) "-log10(Observed p)" else ylabel

  breiteBeschriftungszahlen_yaxe <- stringr::str_length(ticks)
  breiteZahlen_da <- breiteBeschriftungszahlen_yaxe > 2
  if (breiteZahlen_da == T) {
    mtext(
      ylabel,
      side = 2,
      at = logpmax / 2,
      line = breiteBeschriftungszahlen_yaxe - 0.5
    )
  } else {
    mtext(ylabel, side = 2, at = logpmax / 2, line = 2.5)
  }
  ## y axis right recombination rate
  ticks_recomb <- ceiling(max(keepMap$THETA) / 5)

  axis(
    4,
    at = yadj +
      seq(from = 0, to = 100, by = ticks_recomb) / (maxTheta / ylimRecomb),
    labels = seq(from = 0, to = 100, by = ticks_recomb),
    las = 1,
    col.axis = "blue"
  )
  mtext("Recombination rate (cM/Mb)", side = 4, line = 2, col = "blue")

  ## mark 0 of left y axis as dotted line
  lines(c(lBorder, rBorder), c(0, 0), lty = "dotted", lwd = 1, col = "black")

  ## Attention: best snp is plotted at position logpmax, if range of y axis is not large enough
  if (best.pval > logpmax) {
    posBestSnp <- logpmax
  } else {
    posBestSnp <- best.pval
  }
  points(bestSnpDetails$POS, posBestSnp, pch = pch, cex = 2.5, bg = "blue")

  if (identical(lead_snp_name, "auto")) {
    mylead_snp_name <- bestSnpDetails$NAME
  } else {
    mylead_snp_name <- lead_snp_name
  }
  if (print_lead_snp_name) {
    text(
      bestSnpDetails$POS,
      posBestSnp,
      labels = mylead_snp_name,
      pos = 4,
      offset = 1
    )
  }
  if (print_lead_snp_pval) {
    text(
      bestSnpDetails$POS,
      posBestSnp,
      labels = c(paste(prefix_pWert, signif(bestSnpDetails$PVAL, 3), sep = "")),
      pos = 4,
      offset = 1
    )
  }

  ## divide locus object in different subsets depending on r^2
  strong.ld <- subset(locus, locus$NAME != bestSnp & locus$RSQR >= strongR2)
  moderate.ld <- subset(
    locus,
    locus$NAME != bestSnp & locus$RSQR >= moderateR2 & locus$RSQR < strongR2
  )
  weak.ld <- subset(
    locus,
    locus$NAME != bestSnp & locus$RSQR >= weakR2 & locus$RSQR < moderateR2
  )
  not.in.ld <- subset(locus, locus$NAME != bestSnp & locus$RSQR < weakR2)
  na.ld <- subset(locus, locus$NAME != bestSnp & is.na(locus$RSQR))

  ## define colors and plot r^2 values
  colors <- c("red", "orange", "yellow", "grey", "white")

  ## plot legend of r^2
  ltext <- rbind(
    paste0("[", strongR2, "-1.0]"),
    paste0("[", moderateR2, "-", strongR2, ")"),
    paste0("[", weakR2, "-", moderateR2, ")"),
    paste0("[0.0-", weakR2, ")"),
    "NA"
  )

  if (dolegend) {
    legend(
      legendpos,
      legend = ltext,
      title = expression(r^2),
      fill = colors,
      ...
    )
  }
  points(na.ld$POS, na.ld$PVAL_transformed, pch = pch, cex = 1, bg = colors[5])
  points(
    not.in.ld$POS,
    not.in.ld$PVAL_transformed,
    pch = pch,
    cex = 1,
    bg = colors[4]
  )

  points(
    weak.ld$POS,
    weak.ld$PVAL_transformed,
    pch = pch,
    cex = 1.25,
    bg = colors[3]
  )

  points(
    moderate.ld$POS,
    moderate.ld$PVAL_transformed,
    pch = pch,
    cex = 1.25,
    bg = colors[2]
  )

  points(
    strong.ld$POS,
    strong.ld$PVAL_transformed,
    pch = pch,
    cex = 1.25,
    bg = colors[1]
  )

  # ## Attention: best snp is plotted at position logpmax, if range of y axis is not large enough
  # if (abs(log10(best.pval)) > logpmax) posBestSnp <- logpmax  else posBestSnp <- abs(log10(best.pval))
  # points(bestSnpDetails$POS, posBestSnp, pch=pch, cex=2.5, bg="blue")
  #
  # if(identical(lead_snp_name, "auto")) mylead_snp_name = bestSnpDetails$NAME else mylead_snp_name = lead_snp_name
  # if(print_lead_snp_name) text(bestSnpDetails$POS, posBestSnp, labels = mylead_snp_name, pos=4, offset=1)
  # if(print_lead_snp_pval) text(bestSnpDetails$POS, posBestSnp, labels = c(paste("P=",signif(best.pval,3), sep="")), pos=4, offset=1)  # unklar warum doppelt. Testweise auskommentiert

  ## plot of genes with name and strand orientation within the study region
  ## how much space is there for writing gene names?
  geneLines <- if (gene_lines == "auto") {
    ceiling(offset / (ticks / 2))
  } else {
    gene_lines
  }
  message(geneLines, fill = T)
  ## if there are more genes than gene lines in the plot, order genes ascending by start position of gene
  ## not perfect, but works quite good to avoid into each other plotted genes/gene names
  if (nrow(genes) > geneLines) {
    genes <- genes[order(genes$START), ]
  }
  if (dim(genes)[1] > 0) {
    for (i in 1:nrow(genes)) {
      actGene <- genes[i, ]
      geneName <- as.character(actGene$GENE)
      #message("-",geneName,fill=T)
      geneStart <- actGene$START
      geneStop <- actGene$STOP
      center <- (geneStart + geneStop) / 2
      if (center < lBorder) {
        center <- geneStop
      }
      if (center > rBorder) {
        center <- geneStart
      }

      adj <- -offset + (ticks / 2) * (i %% geneLines) - ticks / 4.5

      ## print arrow for gene, depending on strand information
      strandInfo <- actGene$STRAND
      if (strandInfo == "+") {
        arrows(
          geneStart,
          adj,
          geneStop,
          adj,
          length = 0.05,
          lwd = 2,
          code = 2,
          lty = "solid",
          col = "darkgreen"
        )
      } else {
        arrows(
          geneStart,
          adj,
          geneStop,
          adj,
          length = 0.05,
          lwd = 2,
          code = 1,
          lty = "solid",
          col = "darkgreen"
        )
      }

      ## print gene names
      textverschieb <- ticks / textverschieb_standard
      if (!is.na(geneName)) {
        text(center, adj + textverschieb, labels = geneName, cex = cex_genname)
      }
    }
  }
  ## plot title and subtitle
  title(main = maintitle, cex.main = title_size)
  mtext(subtitle, cex = subtitle_size)
  if (plot_recrate_ontop == T) {
    points(
      xy$x,
      xy$y,
      type = "l",
      col = col_recombirate,
      lwd = 1,
      ylim = c(-offset, logpmax),
      xlab = "",
      ylab = "",
      axes = F
    )
  }
}
