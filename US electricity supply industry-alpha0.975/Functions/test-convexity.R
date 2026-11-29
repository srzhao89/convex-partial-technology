#
# Test convexity of the production set versus non-convexity using DEA
# and FDH estimators. Theoretical details are given in:
#   Kneip, A., L. Simar, and P. W. Wilson (2016), Testing Hypotheses
#        in Nonparametric Models of Production, Journal of Business and
#        Economic Statistics 34, 435--456.
# Anyone using this code should cite the above article.  The test
# implemented here uses the randomization algorithm proposed in
#   Daraio, C., L. Simar, and P. W. Wilson (2016), Nonparametric
#        Estimation of Efficiency in the Presence of Environmental
#        Variables, unpublished working paper, Department of Economics,
#        Clemson University, Clemson, South Carolina, USA
# which should also be cited.
#
# Arguments:
#      XOBS   --- np by n matrix of input vectors
#      YOBS   --- nq by n matrix of output vectors
#      ORIENTATION --- equals 1 for input orientation, 2 for output
#                      orientation, or 3 for hyperbolic orientation
#      ISPLIT --- equals "yes" for an uneven split of the sample so that
#                 VRS-DEA and FDH estimates have same order of
#                 estimation error, or "no" for an even split.
# Kneip et al. (2016) used uneven sample splits in their simulations,
# but some care should be taken.  In particular, if the dimensionality
# is too large for a given sample size, uneven splitting may give
# too-few observations to the sub-sample on which VRS-DEA is used to
# yield meaningful estimates.  Daraio et al. (2016) use even splits in
# their separability test to avoid such problems.  The default value 
# is "no".
#
# NB: If the test statistic "that" is returned as NA, this could be
#     because all of the FDH estimates in sub-sample 2 are equal to 1.
#     This is an indication of too many dimensions for the amount of 
#     data, i.e., the number of observations.  In such cases, one should
#     explore dimension-reduction possibilities.
#
#     Paul W. Wilson    16 Aug2016      UQ Brisbane
#
#########################################################################
#
test.convexity.wilson <- function(x,y,ORIENTATION=iorien,ISPLIT="no") {
  #
  # dea.fdh.split <- function(n, np, nq){
  #  n1_hat = uniroot(f=function(n1){
  #    n-n1-n1^{2*(np+nq)/(np+nq+1)}},
  #    lower=1, upper=floor(n/2))$root
  #  n1<-floor(n1_hat)
  #  n2<-n-n1
  #  res<-list(n1=n1,n2=n2)
  #  return(res)
  #   }
  #
  # if (exists(".Random.seed")) {
  #    save.seed=.Random.seed
  #    flag.seed=TRUE
  #    } else {
  #    flag.seed=FALSE
  #    }
  # set.seed(900001)
   np=nrow(x)
   nq=nrow(y)
   kappa=1/(np+nq)
   bc.fac1=1/(2**(2/(np+nq+1)) - 1)
   bc.fac2=1/(2**kappa - 1)
   icase=ifelse(np+nq<=3,1,2)
   n=ncol(x)
   if (ISPLIT=="yes") {
      foo=dea.fdh.split(n,np,nq)
      n1=foo$n1
      n2=foo$n2
      } else {
      n1=floor(n/2)
      n2=n-n1
      }
   n1a=floor(n1/2)
   n1b=n1-n1a
   n2a=floor(n2/2)
   n2b=n2-n2a
   xy=t(rbind(x,y))
   rxy=randomize(xy)
   x1=t(rxy[1:n1,1:np])
   y1=t(rxy[1:n1,(np+1):(np+nq)])
   x2=t(rxy[(n1+1):n,1:np])
   y2=t(rxy[(n1+1):n,(np+1):(np+nq)])
   if (np==1) {
      x1=matrix(x1,nrow=1)
      x2=matrix(x2,nrow=1)
      }
   if (nq==1) {
      y1=matrix(y1,nrow=1)
      y2=matrix(y2,nrow=1)
      }
   #
   # compute efficiency estimates:
   d1=1/dea(x1,y1,RTS=1,ORIENTATION=ORIENTATION)
   d2=1/fdh(x2,y2,ORIENTATION=ORIENTATION)
   # compute means, variances:
   tm1=mean(d1)
   tm2=mean(d2)
   sig1.2=var(d1)
   sig2.2=var(d2)
   #
   # compute bias corrections via generalized jackknife:
   tbar1=rep(0,n1)
   tbar2=rep(0,n2)
   for (j in 1:100) {
      if (j==1) {
         ind1=c(1:n1)
	 ind2=c(1:n2)
	 } else {
	 ind1=sample(ind1,size=n1)
	 ind2=sample(ind2,size=n2)
	 x1[,1:n1]=x1[,ind1]
	 y1[,1:n1]=y1[,ind1]
	 x2[,1:n2]=x2[,ind2]
	 y2[,1:n2]=y2[,ind2]
	 }
      d1a=1/dea(matrix(x1[,1:n1a],nrow=np),
              matrix(y1[,1:n1a],nrow=nq),
	      RTS=1,ORIENTATION=ORIENTATION)
      d1b=1/dea(matrix(x1[,(n1a+1):n1],nrow=np),
              matrix(y1[,(n1a+1):n1],nrow=nq),
	      RTS=1,ORIENTATION=ORIENTATION)
      d2a=1/fdh(matrix(x2[,1:n2a],nrow=np),
                  matrix(y2[,1:n2a],nrow=nq),
	          ORIENTATION=ORIENTATION)
      d2b=1/fdh(matrix(x2[,(n2a+1):n2],nrow=np),
                  matrix(y2[,(n2a+1):n2],nrow=nq),
	          ORIENTATION=ORIENTATION)
      tbar1[ind1[1:n1a]]=tbar1[ind1[1:n1a]] +
                         d1a - d1[ind1[1:n1a]]
      tbar1[ind1[(n1a+1):n1]]=tbar1[ind1[(n1a+1):n1]] +
                         d1b - d1[ind1[(n1a+1):n1]]
      tbar2[ind2[1:n2a]]=tbar2[ind2[1:n2a]] +
                         d2a - d2[ind2[1:n2a]]
      tbar2[ind2[(n2a+1):n2]]=tbar2[ind2[(n2a+1):n2]] +
                         d2b - d2[ind2[(n2a+1):n2]]
   }
   tbar1=0.01*bc.fac1*tbar1
   tbar2=0.01*bc.fac2*tbar2
   bc1=mean(tbar1)
   bc2=mean(tbar2)
   #
   # compute test statistic:
   if (icase==1) {
      t1=sig1.2/n1
      t2=sig2.2/n2
      t3=t1+t2
      t4=t3**(-0.5)
      if (ORIENTATION==1 | ORIENTATION==3) {
         t5=tm2-tm1-(bc2-bc1)
	 } else {
	 t5=tm1-tm2-(bc1-bc2)
         }
      that=t5*t4
      } else {
      n1k=floor(n1**(2*kappa))
      n2k=floor(n2**(2*kappa))
      tmk1=mean(d1[1:n1k])
      tmk2=mean(d2[1:n2k])
      t1=sig1.2/n1k
      t2=sig2.2/n2k
      t3=t1+t2
      t4=t3**(-0.5)
      if (ORIENTATION==1 | ORIENTATION==3) {
         t5=tmk2-tmk1-(bc2-bc1)
	 } else {
	 t5=tmk1-tmk2-(bc1-bc2)
         }
      that=t5*t4
      }
   #
   # use asy. normality to get p-value:
   pval=pnorm(that,lower.tail=FALSE)
   #
   # restore RNG seed:
   #if (flag.seed) {
   #   assign(".Random.seed",save.seed,.GlobalEnv)
   #   } else {
   #   rm(".Random.seed",envir=.GlobalEnv)
   #   }
   #
   # make a list of results to return to calling routine and then quit:
   res=list(that=that,pval=pval,muhat1=tm1,muhat2=tm2,
            bc1=bc1,bc2=bc2,v1=sig1.2,v2=sig2.2)
   return(res)
   }
         




