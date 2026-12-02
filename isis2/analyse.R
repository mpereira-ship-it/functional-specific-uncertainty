#!/usr/bin/env Rscript
# ISIS-2, finite empirical illustration of A1. Base R, no random draws.
# Adapted from the profiled Gaussian x free-density VI and full refit IJ in 47.
options(stringsAsFactors=FALSE, digits=15, warn=1)
arg <- commandArgs(FALSE); script <- sub('^--file=','',grep('^--file=',arg,value=TRUE))
stopifnot(length(script)==1L)
root <- dirname(normalizePath(script)); args <- commandArgs(TRUE)
stopifnot(length(args)==1L, args %in% c('--smoke','--check','--tables'))
mode <- substring(args,3)
fn <- c('RD_std','logRR_std','RD_70plus','RD_70plus_minus_lt60')
methods <- c('reference','free','rvb')
# Fixed before any posterior comparison. Gaussian prior on physical u, uniform b box.
scales <- c(narrow=5,main=10,wide=20); prior_sd <- 2.5
orders <- list(low=c(gl=17,gh_obj=15,gh_vi=7,gh_ref=9),
               high=c(gl=25,gh_obj=23,gh_vi=9,gh_ref=13))
tol <- list(grad=2e-7,hmin=1e-7,fdgrad=3e-6,obj=1e-7,par=2e-4,
            moments=1e-4,ij=2e-3,fd=2e-3,geom=1e-10)
# Load data without reconstructing individuals.
dat <- read.csv(file.path(root,'57_ISIS2_conteos.csv'))
dat <- dat[order(dat$age_index,match(dat$treatment,c('placebo','aspirin'))),]
stopifnot(nrow(dat)==6, identical(as.integer(dat$age_index),rep(1:3,each=2)),
          identical(dat$treatment,rep(c('placebo','aspirin'),3)),
          identical(dat$age_group,rep(c('lt60','60to69','70plus'),each=2)),
          all(dat$assigned==c(3650,3670,3257,3199,1693,1718)),
          all(dat$deaths==c(211,175,428,327,377,302)))
N <- dat$assigned; y <- dat$deaths; n <- sum(N); sn <- sqrt(n)
t <- as.integer(dat$treatment=='aspirin'); j <- dat$age_index
stopifnot(n==17187,sum(N[t==1])==8587,sum(y[t==1])==804,
          sum(N[t==0])==8600,sum(y[t==0])==1016,all(y>0&y<N))
X <- cbind(diag(3)[j,],t); colnames(X)<-c('alpha_lt60','alpha_60to69','alpha_70plus','theta')
H <- rbind(c(1,0),c(0,1),c(-1,-1)); K <- H[j,]*t
wage <- as.vector(rowsum(matrix(N,ncol=1),j))/n; w <- wage[j]; P <- diag(1/prior_sd^2,4)
softplus <- function(x) pmax(x,0)+log1p(exp(-abs(x)))
logsum <- function(x){m<-max(x);m+log(sum(exp(x-m)))}
norm2 <- function(x)sqrt(sum(x*x))
eig <- function(x)eigen((x+t(x))/2,symmetric=TRUE,only.values=TRUE)$values
# Golub-Welsch: normalized weights (standard normal / Uniform[-1,1]).
quad <- function(k,kind){
  a<-if(kind=='gh')sqrt(seq_len(k-1)) else seq_len(k-1)/sqrt(4*seq_len(k-1)^2-1)
  J<-matrix(0,k,k); J[cbind(1:(k-1),2:k)]<-a; J<-J+t(J)
  e<-eigen(J,symmetric=TRUE); ii<-order(e$values)
  q<-list(x=e$values[ii],w=e$vectors[1,ii]^2)
  stopifnot(abs(sum(q$w)-1)<1e-12,abs(sum(q$w*q$x))<1e-12,
    abs(sum(q$w*q$x^2)-(if(kind=='gh')1 else 1/3))<1e-12)
  q
}
grid <- function(q,d){
  g<-as.matrix(expand.grid(rep(list(seq_along(q$x)),d)))
  z<-matrix(q$x[as.vector(g)],nrow=nrow(g)); W<-matrix(q$w[as.vector(g)],nrow=nrow(g))
  list(z=t(z),w=apply(W,1,prod))
}
# No stochastic use of quadrature nodes.
Fval <- function(p){
  r0<-drop(crossprod(w[t==0],p[t==0,,drop=FALSE])); r1<-drop(crossprod(w[t==1],p[t==1,,drop=FALSE]))
  rbind(r1-r0,log(r1)-log(r0),p[6,]-p[5,],p[6,]-p[5,]-p[2,]+p[1,])
}
common <- function(s){
  # Continuous successes permitted for local count differentiation.
  f<-glm.fit(X,cbind(s,N-s),family=binomial(),control=glm.control(epsilon=1e-12,maxit=100))
  stopifnot(f$converged,f$rank==4,all(is.finite(f$coefficients)))
  unname(f$coefficients)
}
# glm emits expected noninteger-success warnings for local perturbations; use direct Newton there.
anchor <- function(s,initial=NULL){
  if(is.null(initial))initial<-c(qlogis(as.vector(rowsum(matrix(s,ncol=1),j))/as.vector(rowsum(matrix(N,ncol=1),j))),0)
  a<-initial
  for(it in 1:40){
    p<-plogis(drop(X%*%a)); g<-drop(crossprod(X,N*p-s)); Q<-crossprod(X,X*(N*p*(1-p)))
    if(norm2(g)<1e-9)return(a)
    a<-a-solve(Q,g)
  };stop('common Newton did not converge')
}
geometry <- function(s,balanced=FALSE){
  base<-anchor(s); e0<-drop(X%*%base); p<-plogis(e0); dp<-p*(1-p)
  frac<-if(balanced)w/2 else N/n
  W<-frac*dp; A<-crossprod(X,X*W); C<-crossprod(X,K*W); D<-solve(A,C); M<-diag(6)-X%*%solve(A,t(X)*rep(W,each=4)); Z<-K-X%*%D
  B<-crossprod(Z,Z*W); L0<-t(chol(solve(A)))
  r0<-sum(w[t==0]*p[t==0]);r1<-sum(w[t==1]*p[t==1]);sg<-2*t-1
  lam<-rbind(w*sg, w*ifelse(t==1,1/r1,-1/r0), (j==3)*sg, ((j==3)-(j==1))*sg)
  a<-lam%*%(X*dp); R<-lam%*%(Z*dp)
  stopifnot(qr(X)$rank==4,qr(cbind(X,K))$rank==6,min(eig(A))>0,min(eig(B))>0,
            max(abs(M%*%K-Z))<tol$geom,max(abs(crossprod(X,Z*W)))<tol$geom,
            max(abs(M%*%M-M))<tol$geom,max(abs(M%*%X))<tol$geom)
  list(base=base,e0=e0,p=p,dp=dp,W=W,A=A,C=C,D=D,M=M,Z=Z,B=B,L0=L0,
       a=a,R=R,lam=lam,F0=drop(Fval(matrix(p,6,1))),active_sd=sqrt(diag(a%*%solve(A,t(a)))))
}
g0 <- geometry(y); gb <- geometry(y,TRUE)
stopifnot(max(abs(gb$R[1:2,]))<tol$geom,max(abs(common(y)-g0$base))<1e-8)
# Derivative of the physical functional along the compensating active shift.
for(i in 1:2){
  e<-diag(2)[,i]; eps<-1e-4
  pp<-function(h)drop(Fval(matrix(plogis(g0$e0+drop(g0$Z%*%e)*h/sn),6,1)))
  stopifnot(max(abs(sn*(pp(eps)-pp(-eps))/(2*eps)-g0$R[,i]))<1e-7)
}
# Cholesky in whitened active coordinates; all 10 free lower triangular entries.
idx <- which(lower.tri(matrix(0,4,4),diag=TRUE),arr.ind=TRUE)
isdiag <- idx[,1]==idx[,2]
pack <- function(m,C){v<-C[idx];v[isdiag]<-log(v[isdiag]);c(m,v)}
unpack <- function(par){C<-matrix(0,4,4);v<-par[-(1:4)];v[isdiag]<-exp(v[isdiag]);C[idx]<-v;list(m=par[1:4],C=C)}
start0 <- pack(rep(0,4),diag(4))
# Optimize the exact finite-n binomial objective integrated by scalar GH.
# q(b) is profiled by Gibbs relative to uniform prior, not a Gaussian or fixed grid mass model.
fit_vi <- function(s,g,bg,gh,kind,start=start0,multistart=FALSE){
  D<-if(kind=='rvb')g$D else matrix(0,4,2); shift<-D%*%bg$z
  V<-K%*%bg$z-X%*%shift; nb<-ncol(bg$z); X0<-X%*%g$L0
  uoff<- -shift/sn; off<-V/sn
  baseval<-sum(N*softplus(g$e0)-s*g$e0)+sum(g$base*(P%*%g$base))/2
  ev<-function(par){
    z<-unpack(par); C<-z$C; L<-g$L0%*%C; XL<-X0%*%C; sd<-sqrt(rowSums(XL^2));
    mu<-sweep(uoff,1,g$base+drop(g$L0%*%z$m)/sn,'+')
    eta<-sweep(off,1,g$e0+drop(X0%*%z$m)/sn,'+')
    el<-ep<-ez<-matrix(0,6,nb)
    for(k in seq_along(gh$x)){
      ee<-sweep(eta,1,sd*gh$x[k]/sn,'+'); pp<-plogis(ee); ww<-gh$w[k]
      el<-el+ww*softplus(ee);ep<-ep+ww*pp;ez<-ez+ww*gh$x[k]*pp
    }
    E<-colSums(N*el-s*eta)+colSums(mu*(P%*%mu))/2+sum(L*(P%*%L))/(2*n)-baseval
    raw<-log(bg$w)-E; lz<-logsum(raw); Q<-exp(raw-lz)
    gm<-(crossprod(X0,N*ep-s)+crossprod(g$L0,P%*%mu))/sn
    G<-drop(gm%*%Q); epz<-drop(ez%*%Q)*N/(sn*sd)
    GC<-crossprod(X0,XL*epz)+crossprod(g$L0,P%*%L)/n
    d<-GC[idx];d[isdiag]<-d[isdiag]*diag(C)-1
    list(value=-lz-sum(log(diag(C))),grad=c(G,d),Q=Q,mu=mu,L=L,C=C)
  }
  one<-function(st){
    op<-optim(st,function(p)ev(p)$value,function(p)ev(p)$grad,method='BFGS',control=list(maxit=500,reltol=1e-13))
    pa<-op$par; f<-ev(pa)
    for(i in 1:8){
      if(norm2(f$grad)<1e-9)break
      HH<-optimHess(pa,function(p)ev(p)$value,function(p)ev(p)$grad)
      if(min(eig(HH))<=tol$hmin)break
      step<-solve(HH,f$grad); ok<-FALSE
      for(k in 0:12){p1<-pa-step*2^-k;f1<-ev(p1)
        if(is.finite(f1$value)&&f1$value<=f$value+1e-9&&norm2(f1$grad)<norm2(f$grad)){pa<-p1;f<-f1;ok<-TRUE;break}}
      if(!ok)break
    }
    HH<-optimHess(pa,function(p)ev(p)$value,function(p)ev(p)$grad)
    fd<-vapply(seq_along(pa),function(i){h<-pa*0;h[i]<-1e-4;(ev(pa+h)$value-ev(pa-h)$value)/2e-4},0.)
    gn<-norm2(f$grad); hm<-min(eig(HH)); fe<-max(abs(fd-f$grad))
    c(f,list(par=pa,gradnorm=gn,hmin=hm,fdgrad=fe,optcode=op$convergence,
             pass=is.finite(f$value)&&gn<tol$grad&&hm>tol$hmin&&fe<tol$fdgrad))
  }
  starts<-list(start)
  if(multistart)starts<-c(starts,list(pack(c(1,-1,1,-1),diag(4)*.7),pack(c(-1,1,-1,1),diag(4)*1.4),pack(rep(0,4),diag(4))))
  fits<-lapply(starts,function(st)tryCatch(one(st),error=function(e)list(value=Inf,pass=FALSE,error=conditionMessage(e))))
  vals<-vapply(fits,function(f)f$value,0.); good<-vapply(fits,function(f)isTRUE(f$pass),FALSE)
  if(!any(good))stop('VI: no valid stationary solution: ',kind)
  best<-fits[[which.min(ifelse(good,vals,Inf))]]
  spread<-max(vals[good])-min(vals[good]); pd<-max(vapply(fits[good],function(f)max(abs(f$par-best$par)),0.))
  if(!all(good)||spread>tol$obj||pd>tol$par)stop('VI multistart/stationarity check failed: ',kind)
  best$diag<-data.frame(start=seq_along(fits),value=vals,pass=good,
     gradnorm=vapply(fits,function(f)if(is.null(f$gradnorm))NA_real_ else f$gradnorm,0.),
     hmin=vapply(fits,function(f)if(is.null(f$hmin))NA_real_ else f$hmin,0.),
     fdgrad=vapply(fits,function(f)if(is.null(f$fdgrad))NA_real_ else f$fdgrad,0.),
     optcode=vapply(fits,function(f)if(is.null(f$optcode))NA_integer_ else as.integer(f$optcode),0L),
     par_distance=vapply(fits,function(f)if(is.null(f$par))NA_real_ else max(abs(f$par-best$par)),0.))
  best
}
# Integration of local F, F^2, b and covariance(F, eta). The reference does not use VI.
# GH importance integration around common-fit Gaussian, shifted by D b. All prior terms retained.
# Alternative orders check smooth moments, not a certificate of continuous law accuracy.
posterior <- function(s,g,bg,ng,fit=NULL,mean_only=FALSE,check_tilt=FALSE){
  nb<-ncol(bg$z); nr<-length(ng$w); logz<-numeric(nb)
  mf<-sf<-matrix(0,4,nb); me<-matrix(0,6,nb); cross<-array(0,c(4,6,nb))
  ref<-is.null(fit)
  tilt_dir<-c(1,-1,1,-1,1,-1); tilt_h<-.5
  if(check_tilt){stopifnot(ref,!mean_only); tilt_logz<-matrix(0,2,nb); tilt_m<-array(0,c(4,2,nb))}
  mu<-if(ref)sweep(-g$D%*%bg$z/sn,1,g$base,'+') else fit$mu
  L<-if(ref)g$L0 else fit$L
  dU<-L%*%ng$z/sn; dEta<-X%*%dU; loggh<-log(ng$w)
  baseval<-sum(N*softplus(g$e0)-s*g$e0)+sum(g$base*(P%*%g$base))/2
  for(k in seq_len(nb)){
    U<-sweep(dU,1,mu[,k],'+'); eta<-sweep(dEta,1,drop(X%*%mu[,k]+K%*%bg$z[,k]/sn),'+')
    FF<-sn*sweep(Fval(plogis(eta)),1,g$F0,'-')
    if(ref){
      loss<-colSums(N*softplus(eta)-s*eta)+colSums(U*(P%*%U))/2-baseval
      lw<-loggh+colSums(ng$z^2)/2-loss; lz<-logsum(lw); ww<-exp(lw-lz);logz[k]<-log(bg$w[k])+lz
    }else{ww<-ng$w;logz[k]<-log(fit$Q[k])}
    mf[,k]<-drop(FF%*%ww)
    if(!mean_only){
      sf[,k]<-drop((FF^2)%*%ww)
      e<-sweep(eta,1,g$e0,'-'); me[,k]<-drop(e%*%ww)
      cross[,,k]<-(FF*rep(ww,each=4))%*%t(e)
      if(check_tilt){
        direction<-drop(crossprod(tilt_dir,e))
        for(ii in 1:2){lt<-lw+(2*ii-3)*tilt_h*direction; zz<-logsum(lt)
          tilt_logz[ii,k]<-log(bg$w[k])+zz;tilt_m[,ii,k]<-drop(FF%*%exp(lt-zz))}
      }
    }
  }
  Q<-exp(logz-logsum(logz)); m<-drop(mf%*%Q); mean<-g$F0+m/sn
  if(mean_only)return(mean)
  sd<-sqrt(pmax(0,drop(sf%*%Q)-m^2))/sn
  bm<-drop(bg$z%*%Q); bc<-sweep(bg$z,1,bm,'-'); bv<-(bc*rep(Q,each=2))%*%t(bc)
  G<-matrix(drop(matrix(cross,24,nb)%*%Q),4,6)-tcrossprod(m,drop(me%*%Q)); G<-G/sn
  ans<-list(mean=mean,sd=sd,G_cov=G,Q=Q,bmean=bm,bcov=bv,logZ=logsum(logz))
  if(check_tilt){
    mm<-vapply(1:2,function(ii)drop(matrix(tilt_m[,ii,],4,nb)%*%exp(tilt_logz[ii,]-logsum(tilt_logz[ii,]))),numeric(4))
    ans$tilt_error<-abs((mm[,2]-mm[,1])/(2*tilt_h*sn)-drop(G%*%tilt_dir))/sd*sqrt(n)
  };ans
}
ij_sd <- function(G,s=y)sqrt(drop((G^2)%*%(s*(1-s/N))))
# Fully refit the target, Gaussian shape, weak factor and (for RVB) estimated shift.
# Smooth count perturbations transfer a success to a failure, N and age weights fixed.
fd_counts <- function(s,g,bg,gh,ng,kind,fit,h,pr,lev){
  vapply(seq_len(6),function(k){
    ds<-numeric(6);ds[k]<-h
    calc<-function(ss,sign){gg<-geometry(ss);ff<-fit_vi(ss,gg,bg,gh,kind,start=fit$par)
      dist<-max(abs(ff$par-fit$par));wr(cbind(prior=pr,order=lev,method=kind,cell=k,step=h,sign=sign,anchor_par_distance=dist,ff$diag),'perturbed_optimization.csv')
      if(dist>.1)stop('Perturbation left the checked neighborhood: ',kind)
      posterior(ss,gg,bg,ng,ff,mean_only=TRUE)}
    (calc(s+ds,1)-calc(s-ds,-1))/(2*h)
  },numeric(4))
}
# Tables and figure are independent of expensive fitting. Only verified outputs may be plotted.
make_tables <- function(out){
  p<-read.csv(file.path(out,'posterior.csv')); p<-p[p$order=='high',]
  keep<-c('prior','method','functional','mean','sd_post','sd_IJ','mean_error_in_ref_sd','sd_ratio','ij_ratio')
  write.csv(p[,keep],file.path(out,'table_all_priors.csv'),row.names=FALSE)
  m<-p[p$prior=='main',keep];write.csv(m,file.path(out,'table_main.csv'),row.names=FALSE)
  sensitivity<-do.call(rbind,lapply(c('narrow','wide'),function(pr){
    z<-merge(p[p$prior==pr,],p[p$prior=='main',],by=c('method','functional'),suffixes=c('_alt','_main'))
    r<-m[m$method=='reference',];den<-r$sd_post[match(z$functional,r$functional)]
    data.frame(prior=pr,method=z$method,functional=z$functional,mean_change_in_main_ref_sd=(z$mean_alt-z$mean_main)/den,
      sd_ratio_to_same_method_main=z$sd_post_alt/z$sd_post_main,ij_ratio_to_same_method_main=z$sd_IJ_alt/z$sd_IJ_main)
  }))
  write.csv(sensitivity,file.path(out,'prior_sensitivity.csv'),row.names=FALSE)
  # One figure: separate posterior SD from IJ SD. No confidence or credible intervals implied.
  pdf(file.path(out,'figure_uncertainty_ratios.pdf'),width=9,height=6)
  old<-par(mfrow=c(2,2),mar=c(4,4,3,1));on.exit({par(old);dev.off()})
  cols<-c('black','#0072B2','#D55E00'); sym<-c(16,17,15)
  for(f in fn){
    z<-p[p$functional==f,]; yy<-c(z$sd_ratio,z$ij_ratio);yr<-range(c(1,yy),finite=TRUE);yr<-yr+c(-1,1)*max(.02,diff(yr)*.1)
    plot(NA,xlim=c(.65,3.35),ylim=yr,xaxt='n',xlab='Weak prior half-width (b)',ylab='Ratio to reference',main=f)
    axis(1,1:3,scales);abline(h=1,lty=3,col='grey50')
    for(i in seq_along(methods)){ zz<-z[z$method==methods[i],];zz<-zz[match(names(scales),zz$prior),]; xx<-(1:3)+(i-2)*.09
      points(xx,zz$sd_ratio,pch=sym[i],col=cols[i]);points(xx,zz$ij_ratio,pch=sym[i],col=cols[i],cex=.8,bg='white');segments(xx-.025,zz$ij_ratio,xx+.025,zz$ij_ratio,col=cols[i]) }
    if(f==fn[1])legend('topright',legend=c(methods,'dot: posterior SD','dot + bar: IJ SD'),col=c(cols,'grey30','grey30'),pch=c(sym,16,NA),lty=c(NA,NA,NA,NA,1),bty='n',cex=.7)
  }
}
if(mode=='tables'){
  dirs<-list.dirs(file.path(root,'resultados'),recursive=FALSE,full.names=TRUE)
  dirs<-dirs[grepl('^check_',basename(dirs)) & file.exists(file.path(dirs,'PASS'))]
  if(length(dirs)!=1)stop('Use exactly one successful check directory (archive others outside resultados).')
  make_tables(dirs[1]);quit(save='no')
}
out<-file.path(root,'resultados',paste0(mode,'_',format(Sys.time(),'%Y%m%d_%H%M%S'),'_',Sys.getpid()))
dir.create(out,recursive=TRUE);cat('Output:',out,'\n');options(error=function(){writeLines('FAIL or interrupted: inspect terminal log and partial diagnostics; not publication results.',file.path(out,'FAIL'));traceback(2);quit(save='no',status=1,runLast=FALSE)});writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
wr<-function(d,name){f<-file.path(out,name);write.table(d,f,sep=',',row.names=FALSE,col.names=!file.exists(f),append=file.exists(f),quote=TRUE,na='NA')}
writeLines(c('ISIS-2 finite illustration; no simulation','N fixed; all perturbations deterministic','physical u ~ N(0,2.5^2 I); b uniform box; same target all methods','Primary prior half-width 10; sensitivity 5,20','No coverage, sampling bias, true sampling variance or theorem 6 claim',capture.output(dput(orders)),capture.output(dput(tol))),file.path(out,'config.txt'))
# Data/GLM controls.
ps<-y/N; logOR<-qlogis(ps[t==1])-qlogis(ps[t==0]); lr<-2*sum(dbinom(y,N,ps,log=TRUE)-dbinom(y,N,g0$p,log=TRUE))
stopifnot(abs(lr-.52103)<1e-5,max(abs(logOR-c(-.203225,-.284248,-.295057)))<1e-6)
wr(transform(dat,p_observed=ps,p_common=g0$p,age_weight=w),'data_checked.csv')
wr(data.frame(age=c('lt60','60to69','70plus'),logOR=logOR,OR=exp(logOR),SE_logOR=sqrt(1/y[t==0]+1/(N-y)[t==0]+1/y[t==1]+1/(N-y)[t==1]),RD=ps[t==1]-ps[t==0]),'saturated.csv')
wr(data.frame(parameter=colnames(X),estimate=g0$base,SE=sqrt(diag(solve(g0$A))/n)),'glm_common.csv')
wr(data.frame(LR=lr,df=2,p=pchisq(lr,2,lower.tail=FALSE),rank_X=qr(X)$rank,rank_XK=qr(cbind(X,K))$rank),'glm_test.csv')
for(case in c('observed','balanced')){
  g<-if(case=='observed')g0 else gb
  for(nm in c('X','K','A','C','D','M','Z','B','lam','R','a')){
    obj<-if(nm=='X')X else if(nm=='K')K else g[[nm]]
    write.csv(obj,file.path(out,paste0(case,'_',nm,'.csv')),row.names=FALSE)
  }
  evA<-eig(g$A);evB<-eig(g$B)
  Ckk<-crossprod(K,K*g$W); U<-chol(g$A); V<-chol(Ckk)
  can<-svd(solve(t(U),g$C)%*%solve(V),nu=0,nv=0)$d
  wr(data.frame(design=case,canonical_correlation=can),'coupling.csv')
  wr(data.frame(design=case,cell=1:6,weight=g$W,probability=g$p,projected_active_score=drop(X%*%solve(g$A,crossprod(X,y-N*g$p)/n))),'geometry_cells.csv')
  wr(data.frame(design=case,block=c(rep('A',4),rep('B',2)),eigenvalue=c(evA,evB)),'information.csv')
  bhat<-sn*(logOR-mean(logOR))[1:2]
  for(pr in names(scales)){
    h<-scales[pr]; corners<-as.matrix(expand.grid(c(-h,h),c(-h,h)))
    rho<-max(sqrt(rowSums((corners%*%t(g$D)%*%t(chol(g$A)))^2)))
    # Cholesky A=U'U; row vector d times U' gives ||U d||.
    wr(data.frame(design=case,prior=pr,halfwidth=h,rho=rho,rho_lt_one=rho<1,
      prior_sd_b=h/sqrt(3),likelihood_sd_b1=sqrt(solve(g$B)[1,1]),likelihood_sd_b2=sqrt(solve(g$B)[2,2]),
      b_mle1=bhat[1],b_mle2=bhat[2],max_abs_delta_12=h/sn,max_abs_delta_3=2*h/sn,max_pairwise_logOR_diff=3*h/sn, prior_sd_delta_12=h/(sqrt(3)*sn),prior_sd_delta_3=h*sqrt(2/3)/sn), 'geometry_prior.csv')
    wr(data.frame(design=case,prior=pr,functional=fn,R1=g$R[,1],R2=g$R[,2],osc_local=2*h*rowSums(abs(g$R)),active_sd_local=g$active_sd,osc_over_active_sd=2*h*rowSums(abs(g$R))/g$active_sd),'directional.csv')
  }
}
# For check, all three priors and both frozen levels, plus two IJ steps at high order.
# Smoke runs main/low with all methods but is not eligible for publication.
priors<-if(mode=='smoke')'main' else names(scales)
levs<-if(mode=='smoke')'low' else names(orders)
results<-list(); diag_rows<-list()
for(pr in priors)for(lev in levs){
  clock<-proc.time()[3]; h<-scales[pr]; o<-orders[[lev]];cat(pr,lev,'reference\n')
  bg<-grid(quad(o['gl'],'gl'),2);bg$z<-bg$z*h
  gh<-quad(o['gh_obj'],'gh');ng<-grid(quad(o['gh_vi'],'gh'),4);nr<-grid(quad(o['gh_ref'],'gh'),4)
  ref<-posterior(y,g0,bg,nr,check_tilt=(lev=='high')); ref$G<-ref$G_cov; ref$ij<-ij_sd(ref$G)
  if(lev=='high')wr(data.frame(prior=pr,order=lev,method='reference',functional=fn,metric='covariance_tilt',error=ref$tilt_error,tolerance=tol$fd,pass=ref$tilt_error<tol$fd),'validation.csv')
  Rset<-list(reference=ref)
  for(kind in c('free','rvb')){
    cat(pr,lev,kind,'multistart and IJ\n'); f<-fit_vi(y,g0,bg,gh,kind,multistart=TRUE)
    wr(cbind(prior=pr,order=lev,method=kind,f$diag),'optimization.csv')
    z<-posterior(y,g0,bg,ng,f); z$G<-fd_counts(y,g0,bg,gh,ng,kind,f,.5,pr,lev);z$ij<-ij_sd(z$G)
    if(lev=='high'){
      G2<-fd_counts(y,g0,bg,gh,ng,kind,f,.25,pr,lev)
      err<-ij_sd(G2-z$G)/ref$sd
      wr(data.frame(prior=pr,order=lev,method=kind,functional=fn,metric='FD_step',error=err,tolerance=tol$fd,pass=err<tol$fd),'validation.csv')
      z$G<-G2;z$ij<-ij_sd(G2)
    }
    Rset[[kind]]<-z
  }
  for(kind in methods){
    z<-Rset[[kind]];stopifnot(all(is.finite(c(z$mean,z$sd,z$ij,z$G))),all(z$sd>0),all(ref$ij>0))
    wr(data.frame(prior=pr,order=lev,method=kind,functional=fn,mean=z$mean,sd_post=z$sd,sd_IJ=z$ij,
      mean_error_in_ref_sd=(z$mean-ref$mean)/ref$sd,mean_error_local=sn*(z$mean-ref$mean),sd_ratio=z$sd/ref$sd,ij_ratio=z$ij/ref$ij), 'posterior.csv')
    wr(data.frame(prior=pr,order=lev,method=kind,b1_mean=z$bmean[1],b2_mean=z$bmean[2],b1_sd=sqrt(z$bcov[1,1]),b2_sd=sqrt(z$bcov[2,2]),b_cor=cov2cor(z$bcov)[1,2],delta1_mean=z$bmean[1]/sn,delta2_mean=z$bmean[2]/sn,delta3_mean=-sum(z$bmean)/sn,delta3_sd=sqrt(sum(z$bcov))/sn),'weak_posterior.csv')
    wr(data.frame(prior=pr,order=lev,method=kind,functional=rep(fn,6),cell=rep(1:6,each=4),dmean_dsuccess_fixedN=as.vector(z$G)),'derivatives.csv')
    # Bivariate weak marginal evaluated as masses for quadrature diagnostics only.
    wr(data.frame(prior=pr,order=lev,method=kind,b1=bg$z[1,],b2=bg$z[2,],mass=z$Q),'weak_grid.csv')
  }
  results[[paste(pr,lev,sep='_')]]<-Rset
  wr(data.frame(prior=pr,order=lev,seconds=proc.time()[3]-clock),'timing.csv')
}
if(mode=='check'){
  for(pr in priors){
    lo<-results[[paste0(pr,'_low')]];hi<-results[[paste0(pr,'_high')]]; denom<-hi$reference$sd
    for(kind in methods){
      l<-lo[[kind]];z<-hi[[kind]]
      E<-rbind(mean=abs(z$mean-l$mean)/denom,sd=abs(z$sd-l$sd)/denom,ij=ij_sd(z$G-l$G)/denom)
      T<-c(tol$moments,tol$moments,tol$ij)
      wr(data.frame(prior=pr,order='low_high',method=kind,functional=rep(fn,each=3),metric=rep(rownames(E),4),error=as.vector(E),tolerance=rep(T,4),pass=as.vector(E<T)),'validation.csv')
      # Also require weak first and second moments stable relative to prior scale.
      ew<-max(abs(c(z$bmean-l$bmean,sqrt(diag(z$bcov))-sqrt(diag(l$bcov)))))/scales[pr]
      wr(data.frame(prior=pr,order='low_high',method=kind,functional='weak_block',metric='weak_moments',error=ew,tolerance=tol$moments,pass=ew<tol$moments),'validation.csv')
    }
  }
  val<-read.csv(file.path(out,'validation.csv'));stopifnot(all(val$pass))
  saveRDS(results,file.path(out,'results.rds'));make_tables(out)
  writeLines('PASS: finite numerical checks passed; not a theorem or clinical recommendation.',file.path(out,'PASS'))
}else writeLines('SMOKE ONLY; not publication results.',file.path(out,'SMOKE_ONLY'))
cat('Completed:',out,'\n')
