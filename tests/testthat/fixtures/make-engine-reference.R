# make-engine-reference.R --- regenerate engine-d26.rds
#
# Run against an INSTALLED build, never against the working tree:
#
#   Rscript tests/testthat/fixtures/make-engine-reference.R <lib> <out.rds>
#
# The fixture pins what the defaults estimate_alpha = 0, estimate_eta = 0 must
# reproduce: turning estimation off must leave the sampler exactly as it is.
# The test compares the counts exactly and the doubles computed from them to a
# relative 1e-10, since R, BLAS and libm versions can move their last bits.
#
# HISTORY. It first pinned main at bdf8f70, before Minka estimation was added,
# which proved that adding estimation changed nothing by default. D26 (issue
# #85) then changed the sampler ON PURPOSE -- self-excluded acceptance ratios
# and Polya-urn proposals -- so no build can match bdf8f70 any more, and the
# fixture was regenerated from the D26 engine (branch issue-85).
#
# Regenerate it only alongside a decision-log entry that deliberately changes
# the sampler's output, and say so in that entry. Regenerating it to make a
# failing test pass defeats its purpose.
args <- commandArgs(trailingOnly = TRUE)
library(tidylda, lib.loc = args[1])
source(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(), value = TRUE))), "reference-cases.R"))
saveRDS(run_reference_cases(), args[2], version = 2, compress = "xz")
