Cost.Efficiency.FDH.CRS.lpsolveapi<-function(XOBS,YOBS,XPRICE) {
  
  n=nrow(XOBS)
  p=ncol(XOBS)
  q=ncol(YOBS)
  
  XOBS=t(XOBS)
  YOBS=t(YOBS)
  XPRICE=t(XPRICE)
  XX=matrix(0,nrow=p*n,ncol=n)
  YY=matrix(0,nrow=q*n,ncol=n)
  for (j in 1:p) {
    for (i in 1:n) {
      XX[(j-1)*n+i,i]=XOBS[j,i]
    }
  }
  for (k in 1:q) {
    for (i in 1:n) {
      YY[(k-1)*n+i,i]=YOBS[k,i]
    }
  }
  YYY=matrix(0,nrow=q*n,ncol=n)
  PP=matrix(0,nrow=1,ncol=p*n)
  res=rep(NA,n)
  for (i in 1:n) {
    
    for (k in 1:q) {
      YYY[((k-1)*n+1):(k*n),1:n]=diag(n)*YOBS[k,i]
    }
    #
    for (j in 1:p) {
      PP[1,((j-1)*n+1):(j*n)]=rep(XPRICE[j,i],n)
    }
    #
    f.obj=c(rep(0,n),rep(0,n),PP)
    #
    f.con.x=cbind(XX,XX,-diag(p*n))
    f.con.y=cbind(YYY-YY,-YY,matrix(0,nrow=q*n,ncol=p*n))
    f.con.fdh=c(rep(1,n),rep(0,n),rep(0,p*n))
    f.con=rbind(f.con.x,f.con.y,f.con.fdh)
    #
    f.rhs=c(rep(0,p*n),rep(0,q*n),1)
    # Set unequality signs
    f.dir=c(rep("<=",p*n),rep("<=",q*n),"=")
    #
    lprec=lpSolveAPI::make.lp(nrow=nrow(f.con), ncol=ncol(f.con))
    lpSolveAPI::lp.control(lprec, sense="min")
    lpSolveAPI::set.objfn(lprec, f.obj)
    for(ii in 1:nrow(f.con) ){
      lpSolveAPI::add.constraint(lprec,f.con[ii,], f.dir[ii], f.rhs[ii])
    }
    LB=c(rep(0, n),rep(-Inf,n),rep(0, p*n))
    UB=c(rep(Inf, n),rep(Inf,n),rep(Inf, p*n))
    lpSolveAPI::set.bounds(lprec, lower=LB, upper=UB)
    solve(lprec)
    res[i]=lpSolveAPI::get.objective(lprec)
    cat(i,"\n")
  }
  tc=apply(t(XOBS)*t(XPRICE),1,sum)
  cost.eff=res/tc
  return(cost.eff)
}

