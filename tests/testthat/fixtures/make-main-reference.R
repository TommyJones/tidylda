# make-main-reference.R --- regenerate main-bdf8f70.rds
#
# Run against an INSTALLED build of main at bdf8f70 (before Minka estimation
# was added), never against the working tree:
#
#   Rscript tests/testthat/fixtures/make-main-reference.R <lib> <out.rds>
#
# The fixture pins what the defaults estimate_alpha = 0, estimate_eta = 0 must
# reproduce bit for bit. Regenerating it from a later commit defeats its purpose.
args <- commandArgs(trailingOnly = TRUE)
library(tidylda, lib.loc = args[1])
source(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(), value = TRUE))), "reference-cases.R"))
saveRDS(run_reference_cases(), args[2], version = 2, compress = "xz")
