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
###### Order Alpha
f1 = read.delim("./Output/test-convexity-alpha-1986.tex", header = FALSE)[1,]
f2 = read.delim("./Output/test-convexity-alpha-1987.tex", header = FALSE)[2,]
f3 = read.delim("./Output/test-convexity-alpha-1988.tex", header = FALSE)[3,]
f4 = read.delim("./Output/test-convexity-alpha-1989.tex", header = FALSE)[4,]
f5 = read.delim("./Output/test-convexity-alpha-1990.tex", header = FALSE)[5,]
f6 = read.delim("./Output/test-convexity-alpha-1991.tex", header = FALSE)[6,]
f7 = read.delim("./Output/test-convexity-alpha-1992.tex", header = FALSE)[7,]
f8 = read.delim("./Output/test-convexity-alpha-1993.tex", header = FALSE)[8,]
f9 = read.delim("./Output/test-convexity-alpha-1994.tex", header = FALSE)[9,]
f10 = read.delim("./Output/test-convexity-alpha-1995.tex", header = FALSE)[10,]
f11 = read.delim("./Output/test-convexity-alpha-1996.tex", header = FALSE)[11,]
f12 = read.delim("./Output/test-convexity-alpha-1997.tex", header = FALSE)[12,]
f13 = read.delim("./Output/test-convexity-alpha-1998.tex", header = FALSE)[13,]


tex=rbind(f1, f2, f3, f4,  f5,  f6, f7,  f8, f9,  f10,  f11,  f12, f13)

tex=unlist(tex)
print(tex)

outfile="./Output/test-convexity-alpha-all.tex"
write(tex,file=outfile)


###### Order M
f1 = read.delim("./Output/test-convexity-M-1986.tex", header = FALSE)[1,]
f2 = read.delim("./Output/test-convexity-M-1987.tex", header = FALSE)[2,]
f3 = read.delim("./Output/test-convexity-M-1988.tex", header = FALSE)[3,]
f4 = read.delim("./Output/test-convexity-M-1989.tex", header = FALSE)[4,]
f5 = read.delim("./Output/test-convexity-M-1990.tex", header = FALSE)[5,]
f6 = read.delim("./Output/test-convexity-M-1991.tex", header = FALSE)[6,]
f7 = read.delim("./Output/test-convexity-M-1992.tex", header = FALSE)[7,]
f8 = read.delim("./Output/test-convexity-M-1993.tex", header = FALSE)[8,]
f9 = read.delim("./Output/test-convexity-M-1994.tex", header = FALSE)[9,]
f10 = read.delim("./Output/test-convexity-M-1995.tex", header = FALSE)[10,]
f11 = read.delim("./Output/test-convexity-M-1996.tex", header = FALSE)[11,]
f12 = read.delim("./Output/test-convexity-M-1997.tex", header = FALSE)[12,]
f13 = read.delim("./Output/test-convexity-M-1998.tex", header = FALSE)[13,]


tex=rbind(f1, f2, f3, f4,  f5,  f6, f7,  f8, f9,  f10,  f11,  f12, f13)

tex=unlist(tex)
print(tex)

outfile="./Output/test-convexity-M-all.tex"
write(tex,file=outfile)


###### full
f1 = read.delim("./Output/test-convexity-full-1986.tex", header = FALSE)[1,]
f2 = read.delim("./Output/test-convexity-full-1987.tex", header = FALSE)[2,]
f3 = read.delim("./Output/test-convexity-full-1988.tex", header = FALSE)[3,]
f4 = read.delim("./Output/test-convexity-full-1989.tex", header = FALSE)[4,]
f5 = read.delim("./Output/test-convexity-full-1990.tex", header = FALSE)[5,]
f6 = read.delim("./Output/test-convexity-full-1991.tex", header = FALSE)[6,]
f7 = read.delim("./Output/test-convexity-full-1992.tex", header = FALSE)[7,]
f8 = read.delim("./Output/test-convexity-full-1993.tex", header = FALSE)[8,]
f9 = read.delim("./Output/test-convexity-full-1994.tex", header = FALSE)[9,]
f10 = read.delim("./Output/test-convexity-full-1995.tex", header = FALSE)[10,]
f11 = read.delim("./Output/test-convexity-full-1996.tex", header = FALSE)[11,]
f12 = read.delim("./Output/test-convexity-full-1997.tex", header = FALSE)[12,]
f13 = read.delim("./Output/test-convexity-full-1998.tex", header = FALSE)[13,]


tex=rbind(f1, f2, f3, f4,  f5,  f6, f7,  f8, f9,  f10,  f11,  f12, f13)

tex=unlist(tex)
print(tex)

outfile="./Output/test-convexity-full-all.tex"
write(tex,file=outfile)