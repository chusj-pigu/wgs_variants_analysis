#!/usr/bin/env Rscript
# Re-draw ichorCNA's final genome-wide plot (<id>_genomeWide) as a PNG for the HTML report.
#
# The ICHORCNA module (wf-modules) writes its plots as PDF, which a browser cannot show inline,
# and none of the pipeline containers can rasterise a PDF. Instead, this script reloads the
# R image saved by runIchorCNA.R (<id>.RData), picks the selected solution exactly like
# runIchorCNA.R does, and calls ichorCNA's own plotGWSolution() with plotFileType = "png".
#
# Usage: ichorcna_genomewide_png.R <id>.RData <out_prefix>
#   -> <out_prefix>_genomeWide.png

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
    stop("Usage: ichorcna_genomewide_png.R <id>.RData <out_prefix>")
}
rdata      <- args[1]
out_prefix <- args[2]

suppressPackageStartupMessages({
    library(HMMcopy)
    library(GenomicRanges)
    library(GenomeInfoDb)
    library(ichorCNA)
})

# Workspace of runIchorCNA.R (results, loglik, seqinfo, coverage, plotYLim, estimateScPrevalence,
# maxFracCNASubclone, maxFracGenomeSubclone, ...), saved right before the solution selection.
load(rdata)

### SELECT SOLUTION WITH LARGEST LIKELIHOOD (copied from runIchorCNA.R) ###
loglik <- loglik[!is.na(loglik$init), ]
if (estimateScPrevalence) { ## sort but excluding solutions with too large % subclonal
    fracInd <- which(loglik[, "Frac_CNA_subclonal"] <= maxFracCNASubclone &
                     loglik[, "Frac_genome_subclonal"] <= maxFracGenomeSubclone)
    if (length(fracInd) > 0) { ## if there is a solution satisfying % subclonal
        ind <- fracInd[order(loglik[fracInd, "loglik"], decreasing = TRUE)]
    } else { # otherwise just take largest likelihood
        ind <- order(as.numeric(loglik[, "loglik"]), decreasing = TRUE)
    }
} else { # sort by likelihood only
    ind <- order(as.numeric(loglik[, "loglik"]), decreasing = TRUE)
}
hmmResults.cor <- results[[ind[1]]]

### PLOT (same call as plotSolutions() for the final <id>_genomeWide plot) ###
id <- names(hmmResults.cor$cna)[1]
plotGWSolution(hmmResults.cor, s = 1, outPlotFile = paste0(out_prefix, "_genomeWide"),
               plotFileType = "png", seqinfo = seqinfo,
               logR.column = "logR", call.column = "Corrected_Call",
               plotYLim = plotYLim, plotSegs = TRUE,
               estimateScPrevalence = estimateScPrevalence, main = id)
