# install packages if necessary
#install.packages("ape")
#install.packages("devtools")
# for this script, you must download BITE for TreeMix from https://github.com/marcomilanesi/BITE/tree/master, and unzip, then move the scripts to your working directory

# =============================================================================
# TreeMix figures
#   1. Choose the number of migration edges (m) with OptM (Evanno method)
#   2. Plot the final m = 1 tree with bootstrap support, a broken x axis
#      (so the long MAC outgroup branch fits) and colour-coded populations
#
# Run from the folder that holds the TreeMix output, e.g.
#   Rscript treemix_figures.R
#
# Required files in the working directory:
#   runs/                    TreeMix runs for each m (.llik, .cov.gz, .modelcov.gz)
#   final_m1.*               final TreeMix run with m = 1
#   consensus.tre            bootstrap consensus tree (Newick)
#   plotting_funcs.R         from TreeMix (Pickrell & Pritchard 2012)
#   treemix_boostrap.R       treemix.bootstrap() from the BITE R package
#                            (Milanesi et al. 2017); file name as distributed
#
# Dependencies: OptM, ape
# =============================================================================

library(OptM)
library(ape)
setwd("...")   # your TreeMix working folder

# ---------------------------- settings ---------------------------------------
runs_dir     <- "runs"            # TreeMix runs for OptM
tree_prefix  <- "final_m1"        # final TreeMix output prefix
consensus    <- "consensus.tre"   # bootstrap consensus tree
n_boot       <- 100               # number of bootstrap replicates
outgroup     <- "MAC"
out_dir      <- "figures"

# Broken x axis if needed, if not you can comment it out
axis_break_from <- 0.06           # last axis value shown before the break
axis_break_to   <- 0.19           # first axis value shown after the break
axis_gap        <- 0.008          # drawn width of the gap

dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# Final tree with bootstrap support
# =============================================================================
source("plotting_funcs.R")

# ---- 2a. Colour-blind-safe bootstrap colours --------------------------------
# Patch the BITE plotting function in memory (the original file is untouched).
src <- readLines("treemix_boostrap.R")
replacements <- c(
  'adjustcolor("green4", 0.97)'  = '"#08306B"',   # 90-100%
  'adjustcolor("green2", 1)'     = '"#2171B5"',   # 75-90%
  'adjustcolor("olivedrab2", 1)' = '"#6BAED6"',   # 50-75%
  'adjustcolor("honeydew2", 1)'  = '"#7F7F7F"',   # below 50%
  '"]50%"'                       = '"[0-50[%"',
  'legend(boot.legend.location,' =
    'legend(boot.legend.location[1], boot.legend.location[2],'
)
for (old in names(replacements)) {
  src <- gsub(old, replacements[[old]], src, fixed = TRUE)
}
stopifnot(!any(grepl("green|olivedrab|honeydew", src)))
patched <- tempfile(fileext = ".R")
writeLines(src, patched)
source(patched)

# ---- 2b. Newick parser ------------------------------------------------------
# Replaces BITE's newick.split(): returns the bootstrap value of every
# internal node and the sorted tip labels below it. Must be defined after
# the BITE file is sourced so this version is the one used.
newick.split <- function(file) {
  txt <- paste(readLines(file, warn = FALSE), collapse = "")
  txt <- gsub("\\s+", "", txt)
  txt <- gsub(":[^(),;]+", "", txt)   # drop branch lengths
  txt <- sub(";.*$", "", txt)         # keep the first tree only

  chars <- strsplit(txt, "")[[1]]
  n <- length(chars)
  res_val <- c()
  res_pop <- c()
  stops <- c(",", ")", ";", "(")

  read_label <- function(idx) {
    start <- idx
    while (idx <= n && !(chars[idx] %in% stops)) idx <- idx + 1L
    list(label = paste(chars[seq_len(idx - start) + start - 1L], collapse = ""),
         next_idx = idx)
  }

  parse_node <- function(idx) {
    if (chars[idx] != "(") {                       # tip
      lab <- read_label(idx)
      return(list(tips = lab$label, next_idx = lab$next_idx))
    }
    idx <- idx + 1L                                # internal node
    tips <- c()
    while (idx <= n && chars[idx] != ")") {
      child <- parse_node(idx)
      tips <- c(tips, child$tips)
      idx <- child$next_idx
      if (idx <= n && chars[idx] == ",") idx <- idx + 1L
    }
    if (idx <= n && chars[idx] == ")") idx <- idx + 1L

    lab <- read_label(idx)
    val <- suppressWarnings(as.numeric(lab$label))
    tips_sorted <- sort(unique(tips))
    if (!is.na(val) && length(tips_sorted) > 1L) {
      res_val <<- c(res_val, val)
      res_pop <<- c(res_pop, paste(tips_sorted, collapse = " "))
    }
    list(tips = tips, next_idx = lab$next_idx)
  }

  parse_node(1L)
  data.frame(VALUE = as.numeric(res_val), POP = as.character(res_pop),
             stringsAsFactors = FALSE)
}

# ---- 2c. Population colours -------------------------------------------------
invasive <- c(Djibouti = "#00441B", Yemen = "#1B6B2F", Somalia = "#238B45",
              Ethiopia = "#3FA34D", Kenya = "#5FB760", Sudan = "#7DC47A")
native   <- c(India = "#7F2704", Pakistan = "#A63603", Afghanistan = "#D94801",
              Iran = "#E8741A", SaudiArabia = "#F08F3C")
pop_cols <- c(invasive, native, setNames("black", outgroup))

pop_color_file <- "pop_colors.txt"
write.table(data.frame(pop = names(pop_cols), col = pop_cols), pop_color_file,
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# ---- 2d. Shorten the outgroup branch to make room for the axis break -------
delta    <- (axis_break_to - axis_break_from) - axis_gap   # axis length removed
cut_pref <- paste0(tree_prefix, "_cut")

for (f in list.files(pattern = paste0("^", tree_prefix, "\\."))) {
  file.copy(f, sub(paste0("^", tree_prefix), cut_pref, f), overwrite = TRUE)
}
vertices <- read.table(gzfile(paste0(tree_prefix, ".vertices.gz")),
                       as.is = TRUE, comment.char = "", quote = "")
edges    <- read.table(gzfile(paste0(tree_prefix, ".edges.gz")),
                       as.is = TRUE, comment.char = "", quote = "")

og_id   <- vertices$V1[vertices$V2 %in% outgroup]
og_edge <- which(edges$V2 == og_id & edges$V5 == "NOT_MIG")
og_len  <- edges$V3[og_edge]
message("True ", outgroup, " branch length: ", og_len)   # report in the legend
stopifnot(og_len > delta + 0.01)

edges$V3[og_edge] <- og_len - delta
con <- gzfile(paste0(cut_pref, ".edges.gz"), "w")
write.table(edges, con, quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)

# ---- 2e. Layout of the shortened tree (no plotting) ------------------------
pdf(NULL)
invisible(capture.output(layout <- plot_tree(cut_pref)))
invisible(dev.off())

d      <- layout$d
og     <- d[d$V2 %in% outgroup, ]
parent <- d[d$V1 == og$V6, ]
branch_y_at <- function(x) {        # height of the outgroup branch at x
  parent$y + (og$y - parent$y) * (x - parent$x) / (og$x - parent$x)
}
if (max(d$x[!(d$V2 %in% outgroup)], na.rm = TRUE) >= axis_break_from) {
  warning("Ingroup tips extend past the axis break; increase axis_break_from")
}

# ---- 2f. Draw the figure ----------------------------------------------------
pdf(file.path(out_dir, paste0(tree_prefix, "_bootstrap.pdf")),
    width = 14, height = 9)
par(cex.lab = 1.4, mar = c(7, 2, 2, 3))

# Suppress the built-in x axis; a broken axis is drawn below instead
axis <- function(side, ...) if (side != 1) graphics::axis(side, ...)
treemix.bootstrap(
  in.file = cut_pref, out.file = paste0(cut_pref, "_boot"),
  phylip.file = consensus, pop.color.file = pop_color_file,
  nboot = n_boot, cex = 1.25, boot.cex = 1.4, disp = 0.002, plus = 0.035,
  arrow = 0.06, lwd = 1.5, mbar = FALSE, scale = FALSE,
  boot.legend.cex = 1.15,
  plotmig = TRUE, plotnames = TRUE, plotboot = TRUE
)
rm(axis)

usr  <- par("usr")
y0   <- usr[3]
dy   <- 0.012                       # half-height of the break marks
tick <- 0.0015                      # half-width of the break marks
par(xpd = NA)

break_mark <- function(x, y) segments(x - tick, y - dy, x + tick, y + dy)

# Broken x axis, labelled with true values on both sides
left_ticks  <- seq(0, axis_break_from, by = 0.02)
right_ticks <- seq(axis_break_to, 0.22, by = 0.01)
right_ticks <- right_ticks[right_ticks - delta <= usr[2] - 0.005]
graphics::axis(1, at = left_ticks, labels = format(left_ticks, nsmall = 2),
               cex.axis = 1.25)
graphics::axis(1, at = right_ticks - delta,
               labels = format(right_ticks, nsmall = 2), cex.axis = 1.25)
break_mark(axis_break_from, y0)
break_mark(axis_break_from + axis_gap, y0)

# Break in the outgroup branch: erase the gap and mark both ends
x1 <- axis_break_from
x2 <- axis_break_from + axis_gap
y1 <- branch_y_at(x1)
y2 <- branch_y_at(x2)
rect(x1, min(y1, y2) - 0.005, x2, max(y1, y2) + 0.005,
     col = "white", border = NA)
break_mark(x1, y1)
break_mark(x2, y2)

# Key for population label colours (below the bootstrap legend)
legend(max(d$x) * 0.95, max(d$y) * 0.72,
       legend = c("Native range", "Invasive range"),
       pch = 15, col = c(native[["Afghanistan"]], invasive[["Somalia"]]),
       pt.cex = 2.2, cex = 1.2, title = "Population origin", bty = "n")

dev.off()


dev.off()
