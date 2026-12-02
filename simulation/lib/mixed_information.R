P<-diag(.5,2); NAMES<-FUNCTIONALS
Hfun<-function(b) rbind(b,b^2,sin(b))
kmat<-function(b) Hfun(b)[cell$j,,drop=FALSE]*cell$offset
normalise<-function(logw){ m<-max(logw);w<-exp(logw-m);w/sum(w) }
logsum<-function(x){m<-max(x);m+log(sum(exp(x-m)))}
# Counts fixed by these binomial quantiles, independent of diagnostic outputs.
quant<-c(.25,.75,.4,.6,.3,.7)
case_data<-function(n,d){
  u0<-c(.25,-.5);b0<-.45
  p<-plogis(drop(Xc%*%u0)+drop(kmat(b0))/sqrt(n))+c(d,-2*d,d)[cell$j]*(1-ccouple[cell$j]*cell$z)
  stopifnot(all(p>0&p<1));s<-qbinom(quant,n/6,p)
  dat<-do.call(rbind,lapply(1:6,function(r)data.frame(cid=r,j=cell$j[r],z=cell$z[r],x2=cell$x2[r],y=c(rep(1,s[r]),rep(0,n/6-s[r])))))
  list(dat=dat,s=s,p=p,n=n)
}
# Ridge anchor used for ALL algorithms; prior is unchanged by RVB.
basal<-function(n,s){
  m<-c(0,0)
  for(i in 1:40){p<-plogis(drop(Xc%*%m));g<-drop(crossprod(Xc,n/6*p-s)+P%*%m); H<-crossprod(Xc,Xc*(n/6*p*(1-p)))+P
    if(norm2(g)<1e-10)return(m)
    m<-m-solve(H,g)
  };stop('basal no convergente')
}
geometry<-function(n,s,b){
  base<-basal(n,s);p<-plogis(drop(Xc%*%base)); W<-p*(1-p)/6
  A<-crossprod(Xc,Xc*W);k<-kmat(b);D<-solve(A,crossprod(Xc,k*W))
  list(base=base,A=A,d=D,k=k)
}
# v=sqrt(n)*(u-base), w=v+d(b) for RVB. Gaussian q on w, Q free on b.
# Full covariance L L'; derivatives of the actual GH rule, including shape.
fit_product<-function(n,s,gh,gl,kind,start=NULL){
  b<-gl$nodes; gg<-geometry(n,s,b); nb<-length(b); free<-kind!='fixed';rvb<-kind=='rvb'
  d<-if(rvb)gg$d else matrix(0,2,nb)
  baseval<-sum(n/6*softplus(drop(Xc%*%gg$base))-s*drop(Xc%*%gg$base))+.5*sum(gg$base*(P%*%gg$base))
  unpack<-function(par){ L<-if(free)rbind(c(exp(par[3]),0),c(par[4],exp(par[5]))) else diag(sqrt(3),2);list(m=par[1:2],L=L) }
  ev<-function(par){
    a<-unpack(par);L<-a$L;S<-tcrossprod(L);XL<-Xc%*%L;sd<-sqrt(rowSums(XL^2));
    um<-sweep(matrix(a$m,2,nb)-d,1,sqrt(n)*gg$base,'+')/sqrt(n)
    eta<-Xc%*%um+gg$k/sqrt(n)
    el<-ep<-ez<-matrix(0,6,nb)
    for(i in seq_along(gh$nodes)){
      x<-sweep(eta,1,sd*gh$nodes[i]/sqrt(n),'+');p<-plogis(x);ww<-gh$weights[i]
      el<-el+ww*softplus(x);ep<-ep+ww*p;ez<-ez+ww*gh$nodes[i]*p
    }
    E<-colSums(n/6*el-s*eta)+.5*colSums(um*(P%*%um))+.5*sum(P*S)/n-baseval
    lograw<-log(gl$weights)-E;Q<-normalise(lograw)
    gm<-(crossprod(Xc,n/6*ep-s)+P%*%um)/sqrt(n)
    grad<-drop(gm%*%Q)
    if(free){
      # derivative w.r.t. L11 log, L21, L22 log; q entropy included
      ds<-cbind(XL[,1]*Xc[,1]*L[1,1],XL[,1]*Xc[,2],XL[,2]*Xc[,2]*L[2,2])/sd
      gL<-drop(crossprod(ds,drop(ez%*%Q)))*(n/6)/sqrt(n)
      PL<-P%*%L
      grad<-c(grad,gL+c(PL[1,1]*L[1,1],PL[2,1],PL[2,2]*L[2,2])/n-c(1,0,1))
    }
    list(value=-logsum(lograw)-sum(log(diag(L))),grad=grad,Q=Q,um=um,L=L,S=S)
  }
  if(is.null(start)){ L0<-t(chol(solve(gg$A)));start<-if(free)c(0,0,log(L0[1,1]),L0[2,1],log(L0[2,2])) else c(0,0) }
  op<-optim(start,function(x)ev(x)$value,function(x)ev(x)$grad,method='BFGS',control=list(maxit=300,reltol=1e-12))
  par<-op$par; f<-ev(par);it<-0L
  for(i in 1:8){
    if(norm2(f$grad)<1e-8)break
    H<-optimHess(par,function(x)ev(x)$value,function(x)ev(x)$grad)
    if(min_eig(H)<=1e-8)break
    st<-solve(H,f$grad);ok<-FALSE
    for(k in 0:12){ pp<-par-st*2^-k;ff<-ev(pp);if(norm2(ff$grad)<norm2(f$grad)&&ff$value<=f$value+1e-10){par<-pp;f<-ff;ok<-TRUE;it<-it+1L;break} };if(!ok)break
  }
  H<-optimHess(par,function(x)ev(x)$value,function(x)ev(x)$grad)
  # Derivative of the full profiled objective checked independently.
  eps<-1e-5; fd<-vapply(seq_along(par),function(i){dx<-par*0;dx[i]<-eps;(ev(par+dx)$value-ev(par-dx)$value)/(2*eps)},0.)
  stopifnot(all(is.finite(f$grad)),norm2(f$grad)<2e-6,min_eig(H)>1e-7,max(abs(fd-f$grad))<2e-6)
  c(f,list(par=par,base=gg$base,kind=kind,gradnorm=norm2(f$grad),hmin=min_eig(H),fdgrad=max(abs(fd-f$grad)),optcode=op$convergence,newton=it))
}
# Tensor normal quadrature for nonlinear functionals; columns are quadrature points.
normal_grid<-function(gh){ g<-expand.grid(i=seq_along(gh$nodes),j=seq_along(gh$nodes));list(z=rbind(gh$nodes[g$i],gh$nodes[g$j]),w=gh$weights[g$i]*gh$weights[g$j]) }
values<-function(u,b,n){
  eta<-Xc%*%u+kmat(b)/sqrt(n);p<-plogis(eta)
  F<-rbind(plus=(p[5,]+p[6,]-p[1,]-p[2,])/2,minus=p[2,],logRR=log(drop(crossprod(wplus,p)))-log(drop(crossprod(wminus,p))),curv=drop(crossprod(c(.25,.25,-.5,-.5,.25,.25),p)))
  list(F=F,eta=eta)
}
# Posterior integral reference: common, fixed active proposal at basal ridge;
# independent of VI and of conditional Newton modes.
reference<-function(n,s,gh,gl){
  gg<-geometry(n,s,gl$nodes);L<-t(chol(solve(gg$A)));ng<-normal_grid(gh);K<-length(ng$w); nb<-length(gl$nodes)
  u<-sweep(L%*%ng$z/sqrt(n),1,gg$base,'+'); U<-u[,rep(seq_len(K),nb),drop=FALSE]; b<-rep(gl$nodes,each=K)
  v<-values(U,b,n);loss<-colSums(n/6*softplus(v$eta)-s*v$eta)+.5*colSums(U*(P%*%U))
  logw<-rep(log(ng$w)+colSums(ng$z^2)/2,nb)+rep(log(gl$weights),each=K)-loss
  # constant Jacobian cancels; active prior normalization common.
  w<-normalise(logw);list(F=v$F,w=w,b=b,eta=v$eta)
}
mixture<-function(n,gh,gl,um,Ls,Q){
  ng<-normal_grid(gh);K<-length(ng$w);nb<-length(Q)
  U<-do.call(cbind,lapply(seq_len(nb),function(j)sweep(Ls[[j]]%*%ng$z/sqrt(n),1,um[,j],'+')))
  b<-rep(gl$nodes,each=K); v<-values(U,b,n);list(F=v$F,w=rep(Q,each=K)*rep(ng$w,nb),b=b)
}
from_fit<-function(n,gh,gl,f)mixture(n,gh,gl,f$um,rep(list(f$L),length(f$Q)),f$Q)
# Conditional Newton from VI mean (two steps) vs direct full mode from basal.
conditional<-function(ctx,f,anchor,gl,direct=FALSE){
  n<-ctx$n; nb<-length(gl$nodes);um<-matrix(NA_real_,2,nb);Ls<-vector('list',nb);lp<-res<-numeric(nb)
  for(j in seq_len(nb)){
    b<-gl$nodes[j];u<-anchor
    if(direct)u<-solve_root(f,b,u)$u else for(i in 1:2){e<-f$ev(u,b);u<-u-lin_solve(e$H,e$g)}
    e<-f$ev(u,b);um[,j]<-u;Ls[[j]]<-t(chol(solve(e$H)));lp[j]<- -n*e$val-.5*as.numeric(determinant(e$H,logarithm=TRUE)$modulus);res[j]<-norm2(e$g)
  }; list(um=um,Ls=Ls,P=normalise(log(gl$weights)+lp),maxres=max(res))
}
means<-function(x)drop(x$F%*%x$w)
# R's precedence: use explicit variance multiplication below, not ^2%*%.
sds<-function(x){m<-means(x);sqrt(pmax(0,drop(((x$F-m)^2)%*%x$w)))}
quantile_w<-function(x,w,p){i<-order(x);x[i][which(cumsum(w[i])>=p)[1]]}
summary_dist<-function(x,ref,n,method,case,order){
  m<-means(x);mr<-means(ref);sd<-sds(x);sr<-sds(ref)
  do.call(rbind,lapply(seq_along(NAMES),function(j){
    grid<-mr[j]+seq(-3,3,length.out=61)*sr[j]; cdf<-function(a) vapply(grid,function(g)sum(a$w[a$F[j,]<=g]),0.)
    data.frame(case=case,method=method,order=order,funcional=NAMES[j],mean=m[j],sd=sd[j],mean_error_local=sqrt(n)*(m[j]-mr[j]),sd_error_local=sqrt(n)*(sd[j]-sr[j]),cdf_grid_diff=max(abs(cdf(x)-cdf(ref))),q025=quantile_w(x$F[j,],x$w,.025),q975=quantile_w(x$F[j,],x$w,.975),mean_b=sum(x$w*x$b),sd_b=sqrt(sum(x$w*(x$b-sum(x$w*x$b))^2)))
  }))
}
# Exact posterior IJ identity for count perturbations; discrete integral approximation.
ref_deriv<-function(r){(r$F-means(r))%*%t((r$eta-drop(r$eta%*%r$w))*rep(r$w,each=6))}
# Centered weight derivative from full count refit, with shape and RVB anchor re-estimated.
fd_counts<-function(n,s,gh,gl,kind,fit,eps){
  vapply(1:6,function(j){ds<-rep(0,6);ds[j]<-eps
    f1<-fit_product(n,s+ds,gh,gl,kind,fit$par);f2<-fit_product(n,s-ds,gh,gl,kind,fit$par)
    (means(from_fit(n,gh,gl,f1))-means(from_fit(n,gh,gl,f2)))/(2*eps)
  },numeric(4))
}
ij_sd<-function(G,n,s){sqrt(drop((G^2)%*%(s*(1-s/(n/6)))))}
# curv: dual-weighted residual after second Newton. Original continuous margin
# from v0.4 retained, grid doubled at most 4 times; no local Lipschitz claim.
curv_bound<-function(f,m,grid){
  ub<-uniform_ball(f,m,grid);kap<-ub$kap;n<-f$ctx$n;lam<-c(.25,.25,-.5,-.5,.25,.25);cs<-func_const(f,'curv',ub)
  rows<-lapply(grid,function(b){
    e<-f$ev(m,b);x<-m-lin_solve(e$H,e$g)
    if(norm2(x-m)>ub$rad)x<-m
    e<-f$ev(x,b);r<-min(norm2(e$g)/kap,2*ub$rad)
    # residual radius valid because both x and exact root are in the common ball
    ff<-func_grid(x,f$ctx,'curv',FALSE,b); a<-drop(ff$df); y<-lin_solve(e$H,a);q<-lam-drop(Xc%*%y)/6
    t<-as.numeric(ff$f-crossprod(y,e$g));s<-norm2(f$W%*%y)/n
    et<-sum(abs(q)*M2*(f$nx*r)^2/2)
    es<-f$Wnorm/n/kap*sum(f$nx*abs(q)*M2*f$nx*r)
    c(t=t,s=s,et=et,es=es)
  });v<-do.call(rbind,rows);margin<-(cs$Lt+zcrit*cs$Ld)*max(diff(grid))/2
  er<-v[,'et']+zcrit*v[,'es'];lo<-v[,'t']-zcrit*v[,'s'];hi<-v[,'t']+zcrit*v[,'s']
  c(lower=min(lo-er)-margin,upper=max(hi+er)+margin,inner_lower=min(lo+er),inner_upper=max(hi-er),margin=margin,max_et=max(v[,'et']),max_es=max(v[,'es']),nodes=length(grid))
}
posterior_bound<-function(f,m,grid){
  ub<-uniform_ball(f,m,grid);n<-f$ctx$n
  # Uniform ||step1||<=rmax, ||step2||<=e1 since step1 stays in the common ball.
  e1<-f$LH*ub$rmax^2/(2*ub$kap);dx<-ub$rmax+e1
  delta<-sqrt(n)*f$LH*e1^2/2
  Hmax<-(crossprod(Xc,Xc*(f$cc$cnt/4))+f$ctx$P)/n
  detmax<-sqrt(det(Hmax));all<-lapply(seq(1,12,by=.25),function(t){
    pmin<-plogis(-abs(drop(Xc%*%m))-abs(cell$offset)/sqrt(n)-(dx+t/sqrt(n))*f$nx)
    kap<-min_eig((crossprod(Xc,Xc*(f$cc$cnt*pmin*(1-pmin)))+f$ctx$P)/n)
    slope<-kap*t-delta;eta<-delta*t+f$LH*t^3/(6*sqrt(n))
    q<-pchisq(kap*t^2,2,lower.tail=FALSE)
    if(slope<=0||!is.finite(eta)||eta>700||q>=1)return(NULL)
    tail<-detmax*exp(-kap*t^2/2+delta*t)*(t/slope+1/slope^2)
    lo<-exp(-eta)*(1-q);hi<-exp(eta)+tail
    cnd<-min(1,expm1(eta)+q+tail);marg<-tanh((log(hi)-log(lo))/4)
    data.frame(t=t,eta=eta,tail=tail,gaussian_tail=q,TV_cond=cnd,TV_marg=marg,TV_joint=min(1,cnd+marg),status='real_arithmetic_bound')
  });a<-do.call(rbind,all)
  if(is.null(a)||!nrow(a))return(data.frame(t=NA,eta=NA,tail=NA,gaussian_tail=NA,TV_cond=1,TV_marg=1,TV_joint=1,status='vacuous'))
  a[which.min(a$TV_joint),,drop=FALSE]
}
