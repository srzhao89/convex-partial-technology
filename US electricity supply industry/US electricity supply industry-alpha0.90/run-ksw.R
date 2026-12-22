#########################################################################
## Further Improvements of CLTs for Aggregate MPI In the Finite Sample
## Mainly Follow PSZ(2023, Operations Research)
## Author: Shirong Zhao
## Email: shironz@dufe.edu.cn
#########################################################################
rm(list=ls())
#require(rDEA)
require(FEAR)
library(fdrtool)
#source("./Functions/data.crs.R")
#source("./Functions/coverage.crs.R")
#### Set Seed ####
if (exists(".Random.seed")) {
  save.seed=.Random.seed
  flag.seed=TRUE
} else {
  flag.seed=FALSE
}
set.seed(88888888)
#########################################
source("test-convexity-1986-ksw.R")
source("test-convexity-1987-ksw.R")
source("test-convexity-1988-ksw.R")
source("test-convexity-1989-ksw.R")
source("test-convexity-1990-ksw.R")
source("test-convexity-1991-ksw.R")
source("test-convexity-1992-ksw.R")
source("test-convexity-1993-ksw.R")
source("test-convexity-1994-ksw.R")
source("test-convexity-1995-ksw.R")
source("test-convexity-1996-ksw.R")
source("test-convexity-1997-ksw.R")
source("test-convexity-1998-ksw.R")


