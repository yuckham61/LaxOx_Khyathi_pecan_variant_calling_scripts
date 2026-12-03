################################################################################
# Lakota x Oaxaca (GBS) - synteny map -> calls -> genetic maps
# Following John Lovell's Lakota x Oaxaca pipeline
################################################################################
# 0. Parameters / dependencies
# -- install packages if missing (only runs the first time)
userLib <- Sys.getenv("R_LIBS_USER")
dir.create(userLib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(userLib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE))     install.packages("remotes")
options(repos = BiocManager::repositories())
if (!requireNamespace("Rsamtools", quietly = TRUE))  BiocManager::install("Rsamtools", ask = FALSE, update = FALSE)
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
if (!requireNamespace("R.utils", quietly = TRUE))    install.packages("R.utils")
if (!requireNamespace("ggplot2", quietly = TRUE))    install.packages("ggplot2")
if (!requireNamespace("DEEPSPACE", quietly = TRUE))  remotes::install_github("jtlovell/DEEPSPACE", upgrade = "never")

library(DEEPSPACE)
library(data.table)
library(ggplot2)
options(bitmapType = "cairo")

wd <- "/scratch/ad16566/Khyathi_data"
wdAssemblies <- file.path(wd, "reference_genome")
wdSynteny <- file.path(wd, "results/deepspace_synteny")
wdCompmap <- file.path(wd, "minimap2_results/paf")
wdCalls <- file.path(wd, "results/calls")
syntenyBuffer <- 20e3

################################################################################
# 1. Build synteny map against Lakota_Mahan   (DONE - commented out)
# # -- paths to the four genome assemblies, named by haplotype
# fafi <- c(
#   Lakota_Mahan = file.path(wdAssemblies, "Carya_illinoinensis_var_Lakota_Mahan.mainGenome.fasta"),
#   Lakota_Major = file.path(wdAssemblies, "Carya_illinoinensis_var_Lakota_Major.mainGenome.fasta"),
#   Oaxaca_Hap1  = file.path(wdAssemblies, "Carya_illinoinensis_var_87MX3.HAP1.mainGenome.fasta"),
#   Oaxaca_Hap2  = file.path(wdAssemblies, "Carya_illinoinensis_var_87MX3.HAP2.mainGenome.fasta"))
#
# # -- run deepspace
# ds <- DEEPSPACE::clean_windows(
#   faFiles = fafi,
#   refGenome = "Lakota_Mahan",
#   preset = "close fast",
#   wd = wdSynteny,
#   sameChrOnly = FALSE,
#   maxDistBtwHitsInBlk = 100e3,
#   minChrLen = 2e6,
#   nCores = 16,
#   MCScanX_hCall = "/apps/eb/MCScanX/1.0.0-GCC-12.3.0/MCScanX_h")
#
# # -- pull "syntenic hits" files with Lakota_Mahan as the reference
# synFiles <- data.table(
#   path = list.files(
#     path = wdSynteny,
#     full.names = TRUE,
#     pattern = "vs__Lakota_Mahan.syn.paf.gz"))
# synFiles[,c("query", "target") := tstrsplit(gsub(
#   "_windows|.syn.paf.gz", "", basename(path)), "__vs__")]
#
# # -- read in and parse files in a single data.frame indexed on the query
# synWinds <- rbindlist(lapply(1:nrow(synFiles), function(i){
#   x <- synFiles[i,]
#   d <- subset(fread_paf(x$path), qname == tname)
#   d[,qname := sprintf("%s_%s", x$query, qname)]
#   o <- with(d, data.table(
#     genome = x$query,
#     chr = qname,
#     start = qstart - syntenyBuffer,
#     end = qend + syntenyBuffer,
#     hap1Pos = (tstart + tend)/2))
#   o <- subset(o, !duplicated(paste(chr, round(hap1Pos, -4))))
#   return(o)
# }))
#
# # -- get all the good hits with Lakota_Mahan
# hap1Winds <- rbindlist(lapply(1:nrow(synFiles), function(i){
#   x <- synFiles[i,]
#   d <- subset(fread_paf(x$path), qname == tname)
#   d[,tname := sprintf("%s_%s", x$target, tname)]
#   o <- with(d, data.table(
#     genome = x$target,
#     chr = tname,
#     start = tstart - syntenyBuffer,
#     end = tend + syntenyBuffer,
#     hap1Pos = (tstart + tend)/2))
#   o <- subset(o, !duplicated(paste(chr, round(hap1Pos, -4))))
#   return(o)
# }))
# synWinds <- rbind(synWinds, hap1Winds)
# synWinds <- subset(synWinds, !duplicated(paste(chr, round(hap1Pos, -4))))
# synWinds[start < 1, start := 1]
# setkey(synWinds, genome, chr, start, end)
# synWinds[,windIndex := sprintf("index%s",1:.N)]
#
# # -- save marker windows for the next step (calls)
# fwrite(synWinds, file.path(wdSynteny, "synteny_marker_windows.csv.gz"))
# print(synWinds[, .N, by = genome])

################################################################################
# 2. Convert competitive alignments into synteny positions against Lakota_Mahan   (DONE - commented out)
# dir.create(wdCalls, recursive = TRUE, showWarnings = FALSE)
# 
# # -- marker windows from section 1
# synWinds <- fread(file.path(wdSynteny, "synteny_marker_windows.csv.gz"))
# synWinds[, `:=`(start = as.numeric(start), end = as.numeric(end))]
# setkey(synWinds, genome, chr, start, end)
# 
# # -- pull paf metadata from file names
# compmapFiles <- data.table(
#   path = list.files(
#     path = wdCompmap,
#     full.names = TRUE,
#     pattern = "_PstI_Comb_seqs.filtered.paf$"))
# compmapFiles[,lib := gsub("_PstI_Comb_seqs.filtered.paf", "", basename(path))]
# cat(sprintf("%d libraries\n\n", nrow(compmapFiles)))
# 
# # -- parse each paf, intersecting with syntenic map
# libSummary <- list()
# calls <- rbindlist(lapply(1:nrow(compmapFiles), function(i){
#   x <- compmapFiles[i,]
#   cat(sprintf("%s: ",x$lib))
#   d <- fread_paf(x$path)
#   d[,c("genotype", "hap", "chr") := tstrsplit(tname, "_")]
#   d[,genome := sprintf("%s_%s", genotype, hap)]
#   d <- subset(d, !duplicated(qname))
#   o <- d[,list(nHits = .N), by = c("genome", "tname", "tstart", "tend")]
#   setnames(o, c("genome", "chr", "start", "end", "nHits"))
#   o[, `:=`(start = as.numeric(start), end = as.numeric(end))]
#   setkeyv(o, key(synWinds))
#   f <- foverlaps(synWinds, o)
#   f <- subset(f, complete.cases(f))
#   out <- with(f, data.table(
#     alignedTo = genome, chr = tstrsplit(chr, "_")[[3]],
#     start = i.start, end = i.end, hap1Pos = hap1Pos, n = nHits,
#     markerID = windIndex,
#     lib = x$lib))
#   out <- out[,list(nHits = sum(n), nSites = .N),
#              by = c("lib", "alignedTo", "chr", "start", "end", "hap1Pos", "markerID")]
#   tab <- table(out$alignedTo)
#   tab <- round(tab/1e3)
#   cat(sprintf("called %s markers (%s, %s, %s, %s)k (Mah, Maj, H1, H2)\n",
#               nrow(out), tab["Lakota_Mahan"], tab["Lakota_Major"],
#               tab["Oaxaca_Hap1"], tab["Oaxaca_Hap2"]))
#   libSummary[[x$lib]] <<- data.table(
#     lib = x$lib, reads = uniqueN(d$qname), markersCalled = nrow(out),
#     markers_Mahan = sum(out$alignedTo == "Lakota_Mahan"),
#     markers_Major = sum(out$alignedTo == "Lakota_Major"),
#     markers_Hap1  = sum(out$alignedTo == "Oaxaca_Hap1"),
#     markers_Hap2  = sum(out$alignedTo == "Oaxaca_Hap2"))
#   return(out)
# }))
# 
# # -- write raw counts to file
# calls[,cross := tstrsplit(alignedTo, "_")[[1]]]
# fwrite(calls, file = file.path(wdCalls, "rawhitCounts_LakotaMahanCoords.csv.gz"))
# fwrite(rbindlist(libSummary), file = file.path(wdCalls, "library_summary.csv"))
# 
# # -- do some pruning based on allele frequencies (John: called in > 5% of libraries)
# libs <- compmapFiles$lib
# mdCalls <- calls[,list(pCalled = .N / length(libs)), by = c("alignedTo", "markerID")]
# mdCalls[,keep := pCalled > .05]
# mars2keep <- mdCalls$markerID[mdCalls$keep]
# fwrite(mdCalls, file = file.path(wdCalls, "marker_callrate.csv.gz"))
# 
# cat("\nMarkers kept (called in > 5% of libraries):\n")
# print(mdCalls[, list(total = .N, kept = sum(keep)), by = "alignedTo"])
# 
# # -- raw call map, one PNG per chromosome (1149 libraries are too many for one PDF)
# wdPlots <- file.path(wdCalls, "rawCallMap")
# dir.create(wdPlots, showWarnings = FALSE)
# for (ch in sort(unique(calls$chr))) {
#   p <- ggplot(subset(calls, markerID %in% mars2keep & chr == ch),
#               aes(x = hap1Pos/1e6, y = lib, col = alignedTo)) +
#     geom_jitter(pch = ".", width = 0, height = 0.3) +
#     facet_grid(cross ~ ., scales = "free", space = "free") +
#     scale_color_manual(values = c(Lakota_Mahan = "pink", Lakota_Major = "red",
#                                   Oaxaca_Hap1 = "lightblue", Oaxaca_Hap2 = "dodgerblue3")) +
#     guides(col = guide_legend(override.aes = list(pch = 15, size = 5))) +
#     theme(panel.background = element_rect(fill = "black"),
#           panel.grid = element_blank(),
#           axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
#     scale_x_continuous(expand = c(0, 0), name = "Lakota_Mahan physical position (Mb)") +
#     ggtitle(ch)
#   ggsave(file.path(wdPlots, sprintf("rawCallMap_%s.png", ch)), p,
#          width = 16, height = 40, dpi = 150, limitsize = FALSE)
# }
# cat("\nSECTION 2 DONE\n")
################################################################################
# 3. Build maps (John's section 3 + 4) with John's run-length cleaning added
# -- extra packages for this section (only installs the first time)
if (!requireNamespace("qtl", quietly = TRUE))       install.packages("qtl")
if (!requireNamespace("qtlTools", quietly = TRUE))  remotes::install_github("jtlovell/qtlTools", upgrade = "never")
if (!requireNamespace("GENESPACE", quietly = TRUE)) remotes::install_github("jtlovell/GENESPACE", upgrade = "never")
library(qtl)
library(qtlTools)

wdMaps <- file.path(wd, "results/maps")
dir.create(wdMaps, recursive = TRUE, showWarnings = FALSE)

# -- read section 2 outputs (section 2 is commented out above)
calls   <- fread(file.path(wdCalls, "rawhitCounts_LakotaMahanCoords.csv.gz"))
mdCalls <- fread(file.path(wdCalls, "marker_callrate.csv.gz"))
mars2keep <- mdCalls$markerID[mdCalls$keep]

# -- NEW: John's run-length cleaning (10 rounds), run on each parent's calls separately
callsKeep <- subset(calls, markerID %in% mars2keep)
call2 <- rbindlist(lapply(c("Lakota", "Oaxaca"), function(cr){
  call2 <- data.table(subset(callsKeep, cross == cr))
  setkey(call2, lib, chr, start, end)
  for(i in 1:10){
    print(nrow(call2))
    call2[,rlen := GENESPACE::add_rle(alignedTo), by = c("lib", "chr")]
    call2 <- subset(call2, rlen > i)
  }
  print(nrow(call2))
  return(call2)
}))

call2[,rlenid := GENESPACE::add_rle(alignedTo, which = "id"), by = c("lib", "cross", "chr")]
libNxo <- call2[,list(n = uniqueN(rlenid)), by = "lib"]
setkey(libNxo, n)
call2[,libByXo := factor(lib, levels = libNxo$lib)]
fwrite(libNxo, file.path(wdMaps, "lib_nRuns.csv"))

################################################################################
# 3a. Build lakota map  (John's code; uses the cleaned calls)
# -- format to a matrix and write for R/qtl
call2[,markerName := sprintf("%s_%s", chr, round((start + end)/2)/1e6)]

tmp <- dcast(
  subset(call2, cross == "Lakota"),
  lib ~ markerName, value.var = "alignedTo")
matLakota <- as.matrix(tmp[,-1, with = F])
rownames(matLakota) <- tmp$lib
matLakota[matLakota == "Lakota_Mahan"] <- "1"
matLakota[matLakota == "Lakota_Major"] <- "2"

rawCrossFile <- file.path(wdMaps, "rawCrossLakota.csv")
geno2cross(genomat = matLakota, crossfile = rawCrossFile)
alleles <- c("Mahan", "Major")

# read in the cross using raw calls
lakRaw <-read.cross(
  "csv",
  file = rawCrossFile,
  crosstype = "dh",
  na.strings = "NA",
  genotypes = c(1, 2),
  alleles = alleles)

# build argmax (viterbi) decoded genotype calls
amCrossFile <- file.path(wdMaps, "argmaxCrossLakota.csv")
am <- argmax.geno(lakRaw, error.prob = .1, map.function = "kosambi")
geno2cross(genomat = pull.argmaxgeno(am), crossfile = amCrossFile)

# read in hard called matrix
lakAM <- read.cross(
  "csv",
  file = amCrossFile,
  crosstype = "dh",
  na.strings = "NA",
  genotypes = c(1, 2),
  alleles = alleles)

# downsample markers by recombination fraction
lakAM <- qtlTools::dropSimilarMarkers(cross = lakAM, runFullMatrix = F)

# -- re-estimate map and downsample by genetic distance
mp <- est.map(lakAM, error.prob = .01, map.function = "kosambi")
lakAM <- replace.map(lakAM, mp)

for(i in c(0.1, .5, 1, 1, 1, 1)){
  lakAM <- repPickMarkerSubset(cross = lakAM, min.distance = i)
  mp <- est.map(lakAM, error.prob = .01, map.function = "kosambi")
  lakAM <- replace.map(lakAM, mp)
}
d1 <- droponemarker(cross = lakAM, error.prob = .01, map.function = "kosambi", maxit = 20)
lakFinal <- dropByDropone(lakAM, droponeRes = d1)
mp <- est.map(lakFinal, error.prob = .01, map.function = "kosambi")
lakFinal <- replace.map(lakFinal, mp)

################################################################################
# 3b. Oaxaca  (John's code; uses the cleaned calls)
tmp <- dcast(
  subset(call2, cross == "Oaxaca"),
  lib ~ markerName, value.var = "alignedTo")
matOaxaca <- as.matrix(tmp[,-1, with = F])
rownames(matOaxaca) <- tmp$lib
matOaxaca[matOaxaca == "Oaxaca_Hap1"] <- "1"
matOaxaca[matOaxaca == "Oaxaca_Hap2"] <- "2"

rawCrossFile <- file.path(wdMaps, "rawCrossOaxaca.csv")
geno2cross(genomat = matOaxaca, crossfile = rawCrossFile)
alleles <- c("HAP1", "HAP2")

# read in the cross using raw calls
oaxRaw <-read.cross(
  "csv",
  file = rawCrossFile,
  crosstype = "dh",
  na.strings = "NA",
  genotypes = c(1, 2),
  alleles = alleles)

# build argmax (viterbi) decoded genotype calls
amCrossFile <- file.path(wdMaps, "argmaxCrossOaxaca.csv")
am <- argmax.geno(oaxRaw, error.prob = .1, map.function = "kosambi")
geno2cross(genomat = pull.argmaxgeno(am), crossfile = amCrossFile)

# read in hard called matrix
oaxAM <- read.cross(
  "csv",
  file = amCrossFile,
  crosstype = "dh",
  na.strings = "NA",
  genotypes = c(1, 2),
  alleles = alleles)

# downsample markers by recombination fraction
oaxAM <- qtlTools::dropSimilarMarkers(cross = oaxAM, runFullMatrix = F)

# -- re-estimate map and downsample by genetic distance
mp <- est.map(oaxAM, error.prob = .01, map.function = "kosambi")
oaxAM <- replace.map(oaxAM, mp)

for(i in c(0.1, .5, 1, 1, 1, 1)){
  oaxAM <- repPickMarkerSubset(cross = oaxAM, min.distance = i)
  mp <- est.map(oaxAM, error.prob = .01, map.function = "kosambi")
  oaxAM <- replace.map(oaxAM, mp)
}
d1 <- droponemarker(cross = oaxAM, error.prob = .01, map.function = "kosambi", maxit = 20)
oaxFinal <- dropByDropone(oaxAM, droponeRes = d1)
mp <- est.map(oaxFinal, error.prob = .01, map.function = "kosambi")
oaxFinal <- replace.map(oaxFinal, mp)

pdf(file.path(wdMaps, "argMaxGenoImage.pdf"), height = 8, width = 8)
geno.image(lakFinal, main = "Lakota cross genotype calls (Argmax)")
geno.image(oaxFinal, main = "Oaxaca cross genotype calls (Argmax)")
dev.off()

pdf(file.path(wdMaps, "rfplots.pdf"), height = 8, width = 8)
plotRF(lakFinal, main = "Lakota RFs")
plotRF(oaxFinal, main = "Oaxaca RFs")
dev.off()

save(oaxFinal, lakFinal, file = file.path(wdMaps, "LxO_finalMaps.RData"))
summary.map(lakFinal)
summary.map(oaxFinal)
cat("\nSECTION 3 DONE\n")