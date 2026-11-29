fdh.cost.min<-function(XOBS=XOBS,YOBS=YOBS,XPRICE=XPRICE){
  n=ncol(XOBS)
  nq=nrow(YOBS)
  ones=matrix(1,nrow=1,ncol=n)
  eff=vector(length=n)
  for (i in 1:n) {
    cost=matrix(apply(XOBS*(XPRICE[,i]%*%ones),2,sum),nrow=1,ncol=n)
    eff[i]=FEAR::fdh(XOBS=matrix(cost[1,i],nrow=1,ncol=1),
                      YOBS=matrix(YOBS[,i],nrow=nq,ncol=1),
                      XREF=cost,
                      YREF=YOBS,
                      ORIENTATION=1,
                      METRIC=1)
  }
  
  res=list(eff=eff)
  
}