softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
norm2 <- function(x) sqrt(sum(x*x))
min_eig <- function(x) min(eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values)
lin_solve <- function(A, v) {
  if (!is.finite(min_eig(A)) || min_eig(A) <= 1e-11) stop("Matriz sin curvatura positiva suficiente")
  as.vector(solve(A, v))
}
center_cell <- function(v, cid) v - ave(v, cid, FUN = mean)
mat_covar_cols <- function(M, ww) {
  m <- as.vector(M %*% ww)
  Mc <- sweep(M, 1, m, "-")
  (Mc * matrix(rep(ww, each = nrow(M)), nrow(M))) %*% t(Mc)
}

# Cuadratura por Golub-Welsch: E[f(N(0,1))] y E[f(U[-1,1])].
quadrature_normal <- function(k) {
  A <- matrix(0, k, k)
  for (j in seq_len(k - 1L)) A[j, j+1L] <- A[j+1L, j] <- sqrt(j)
  E <- eigen(A, symmetric = TRUE)
  o <- order(E$values)
  list(nodes = E$values[o], weights = E$vectors[1L,o]^2)
}
quadrature_uniform <- function(k) {
  A <- matrix(0, k, k)
  for (j in seq_len(k - 1L)) A[j, j+1L] <- A[j+1L, j] <- j / sqrt(4*j*j-1)
  E <- eigen(A, symmetric = TRUE)
  o <- order(E$values)
  list(nodes = E$values[o], weights = E$vectors[1L,o]^2)
}
validate_quadrature <- function(gh, gl) {
  stopifnot(abs(sum(gh$weights)-1)<1e-11,
            abs(sum(gh$weights*gh$nodes^2)-1)<1e-10,
            abs(sum(gl$weights)-1)<1e-11,
            abs(sum(gl$weights*gl$nodes^2)-1/3)<1e-10)
}

cell <- data.frame(j = rep(1:3, each=2L), z = rep(c(-1,1),3L))
cell$x2 <- c(-1,0,1)[cell$j]
Xc <- cbind(1, cell$x2)
Xlevel <- rbind(c(1,-1),c(1,0),c(1,1))
ccouple <- c(.6,-.4,.8)
cell$offset <- ccouple[cell$j]+cell$z
FUNCTIONALS <- c("plus","minus","logRR","curv")
hfun <- function(j, b) {
  if (j == 1) b else if (j == 2) b^2 else sin(b)
}

# Extension de M3: 6 celdas, efecto debil acoplado y desviacion ortogonal.
generate_data <- function(n, delta=0, u0=c(.25,-.5), b0=.45) {
  stopifnot(n %% 6 == 0, length(u0)==2, abs(b0)<1)
  cid <- rep(seq_len(6L), each = n/6L)
  j <- cell$j[cid]
  z <- cell$z[cid]
  x2 <- cell$x2[cid]
  eta0 <- u0[1]+u0[2]*x2 + (ccouple[j]+z)/sqrt(n) * vapply(j, hfun, numeric(1), b=b0)
  dvec <- c(delta,-2*delta,delta)
  pr <- plogis(eta0) + dvec[j]*(1-ccouple[j]*z)
  if (any(pr<=0 | pr>=1)) stop("Probabilidades verdaderas fuera de (0,1)")
  data.frame(cid=cid, j=j, z=z, x2=x2, y=rbinom(n,1,pr), prob_verdad=pr,
             u0_1=u0[1], u0_2=u0[2], b0=b0)
}
counts_from_weights <- function(dat, w=rep(1,nrow(dat))) {
  list(cnt = vapply(1:6, function(k) sum(w[dat$cid==k]), numeric(1)),
       sy = vapply(1:6, function(k) sum(w[dat$cid==k]*dat$y[dat$cid==k]), numeric(1)))
}

make_context <- function(dat, gh, gl, P=diag(c(.5,.5)), mu=c(0,0), S=diag(c(3,3))) {
  n <- nrow(dat)
  hmat <- matrix(0,6,length(gl$nodes))
  for (k in 1:6) hmat[k,] <- hfun(cell$j[k], gl$nodes)
  sdcell <- sqrt(rowSums((Xc %*% S)*Xc)/n)
  list(dat=dat,n=n,gh=gh,gl=gl,P=P,mu=mu,S=S,hmat=hmat,sdcell=sdcell)
}

# Datos de cada b: esperanza de softplus, probabilidad y derivada logistica
# integradas respecto de la normal VI activa N(m,S/n).
cell_expect <- function(m, ctx) {
  nb <- length(ctx$gl$nodes)
  et <- matrix(rep(as.vector(Xc %*% m),nb), nrow=6) +
        ctx$hmat * matrix(rep(cell$offset/sqrt(ctx$n),nb),nrow=6)
  esp <- pp <- dd <- matrix(0,6,nb)
  for (k in seq_along(ctx$gh$nodes)) {
    es <- sweep(et, 1, ctx$sdcell*ctx$gh$nodes[k], "+")
    prob <- plogis(es)
    esp <- esp + ctx$gh$weights[k] * softplus(es)
    pp  <- pp  + ctx$gh$weights[k] * prob
    dd  <- dd  + ctx$gh$weights[k] * prob*(1-prob)
  }
  list(eta=et,esp=esp,pp=pp,dd=dd)
}

# Perfil de ELBO sobre Q: Q_b ~ prior(b) * exp(-E_q_u L_n).
profile_elbo <- function(m, ctx, w=NULL, hessian=FALSE) {
  if (is.null(w)) w <- rep(1,ctx$n)
  ww <- counts_from_weights(ctx$dat,w)
  ce <- cell_expect(m,ctx)
  nb <- length(ctx$gl$nodes)
  lmat <- sweep(ce$esp,1,ww$cnt,"*") - sweep(ce$eta,1,ww$sy,"*")
  lb <- colSums(lmat)
  shift <- min(lb)
  raw <- ctx$gl$weights * exp(-(lb-shift))
  qq <- raw/sum(raw)
  # scores activos por b, incluidos todos los datos (sin prior)
  score_cell <- sweep(ce$pp,1,ww$cnt,"*") - matrix(rep(ww$sy,nb),6,nb)
  G <- t(Xc) %*% score_cell
  Eg <- as.vector(G %*% qq)
  grad <- Eg + as.vector(ctx$P %*% (m-ctx$mu))
  val <- shift-log(sum(raw)) + 0.5*as.numeric(crossprod(m-ctx$mu,ctx$P%*%(m-ctx$mu)))
  result <- list(value=val,grad=grad,Q=qq,G=G,ce=ce,meanG=Eg)
  if (hessian) {
    H <- ctx$P
    for (r in seq_len(6L)) {
      wk <- ww$cnt[r]*sum(qq*ce$dd[r,])
      H <- H + wk * tcrossprod(Xc[r,])
    }
    result$K <- H - mat_covar_cols(G,qq)
  }
  result
}

# Funcionales F+ y F- de M3 §5; gradiente respecto de la media activa.
terms_for <- function(which) {
  if (which=="plus") return(data.frame(j=c(3,3,1,1), z=c(-1,1,-1,1), coeff=c(.5,.5,-.5,-.5)))
  if (which=="minus") return(data.frame(j=1,z=1,coeff=1))
  if (which=="curv") return(data.frame(j=rep(1:3,each=2),z=rep(c(-1,1),3),coeff=c(.25,.25,-.5,-.5,.25,.25)))
  stop("Funcional desconocido")
}
func_grid <- function(m, ctx, which, smooth=TRUE, bvals=ctx$gl$nodes) {
  if(which=="logRR") return(logRR_grid(m,ctx,smooth,bvals))
  tt <- terms_for(which)
  val <- numeric(length(bvals))
  dg <- matrix(0,2,length(bvals))
  for (k in seq_len(nrow(tt))) {
    j <- tt$j[k]; xx <- Xlevel[j,]; shift <- (ccouple[j]+tt$z[k])*hfun(j,bvals)/sqrt(ctx$n)
    vv <- as.numeric(crossprod(xx,m))+shift
    # Q activo N(m,S/n): marginal del predictor es normal
    sdv <- if (smooth) sqrt(as.numeric(crossprod(xx,ctx$S%*%xx))/ctx$n) else 0
    if (smooth) {
      p <- dp <- numeric(length(vv))
      for (r in seq_along(ctx$gh$nodes)) {
        pr <- plogis(vv+sdv*ctx$gh$nodes[r]); wk <- ctx$gh$weights[r]
        p<-p+wk*pr; dp<-dp+wk*pr*(1-pr)
      }
    } else {
      p<-plogis(vv); dp<-p*(1-p)
    }
    val <- val + tt$coeff[k]*p
    dg <- dg + tcrossprod(tt$coeff[k]*xx,dp)
  }
  list(f=val,df=dg)
}

# Influencias completas de M3 eqs (16)-(18) para los dos funcionales.
vi_influences <- function(ctx,fit) {
  dat <- ctx$dat; n<-ctx$n; qq<-fit$Q; G<-fit$G; EG<-fit$meanG
  ce<-fit$ce
  GC<-sweep(G,1,EG,"-")
  Kinv<-solve(fit$K)
  m_deriv<-matrix(NA_real_,n,2)
  f_by_i<-matrix(NA_real_,n,length(qq))
  for (i in seq_len(n)) {
    k<-dat$cid[i]; y<-dat$y[i]
    fi<-ce$esp[k,]-y*ce$eta[k,]
    gi<-matrix(rep(Xc[k,],length(qq)), nrow=2) *
        matrix(rep(ce$pp[k,]-y, each=2),nrow=2)
    Egi<-as.vector(gi%*%qq)
    Ef<-sum(qq*fi)
    covGf<-as.vector(GC%*%(qq*(fi-Ef)))
    m_deriv[i,]<-as.vector(-Kinv%*%(Egi-covGf))
    f_by_i[i,]<-fi
  }
  result<-list(m_deriv=m_deriv)
  for (which in FUNCTIONALS) {
    ff<-func_grid(fit$m,ctx,which,smooth=TRUE)
    meanf<-sum(qq*ff$f)
    gradf<-as.vector(ff$df%*%qq) - as.vector(GC%*%(qq*(ff$f-meanf)))
    Tf<-as.vector(m_deriv%*%gradf)
    # -Cov_Q(F,f_i) para cada observacion
    cf<-ff$f-meanf
    for (i in seq_len(n)) {
      fi<-f_by_i[i,]
      Tf[i]<-Tf[i]-sum(qq*cf*(fi-sum(qq*fi)))
    }
    result[[which]]<-list(t=meanf,T=Tf,sd=sqrt(sum(center_cell(Tf,dat$cid)^2)),Fq=ff$f)
  }
  result
}


# Marginal log risk ratio: two fixed target distributions over six cells.
# l+/-=(1,+/-0.5), weights X l /6. Full expectation under q, tensor GH.
lplus <- c(1,.5); lminus <- c(1,-.5)
wplus <- as.vector(Xc%*%lplus)/6; wminus <- as.vector(Xc%*%lminus)/6
logRR_grid <- function(m,ctx,smooth=TRUE,bvals=ctx$gl$nodes) {
  nb<-length(bvals); shift<-sapply(bvals,function(b)cell$offset*c(b,b^2,sin(b))[cell$j]/sqrt(ctx$n))
  shift<-matrix(shift,6,nb); val<-numeric(nb); dg<-matrix(0,2,nb)
  if(smooth){
    G<-expand.grid(i=seq_along(ctx$gh$nodes),j=seq_along(ctx$gh$nodes))
    Z<-cbind(ctx$gh$nodes[G$i],ctx$gh$nodes[G$j]); wt<-ctx$gh$weights[G$i]*ctx$gh$weights[G$j]
    U<-sweep(Z%*%chol(ctx$S/ctx$n),2,m,'+')
  } else { U<-matrix(m,1,2); wt<-1 }
  for(k in seq_len(nrow(U))) {
    pr<-plogis(sweep(shift,1,as.vector(Xc%*%U[k,]),'+')); dp<-pr*(1-pr)
    rp<-as.vector(crossprod(wplus,pr)); rm<-as.vector(crossprod(wminus,pr))
    if(any(rp<=0|rm<=0))stop('Riesgo marginal no positivo')
    ap<-t(Xc)%*%(dp*wplus); am<-t(Xc)%*%(dp*wminus)
    val<-val+wt[k]*(log(rp)-log(rm))
    dg<-dg+wt[k]*(sweep(ap,2,rp,'/')-sweep(am,2,rm,'/'))
  }
  list(f=val,df=dg)
}

fit_vi <- function(ctx,w=NULL,init=NULL,maxit=300L) {
  if(is.null(w)) w <- rep(1,ctx$n)
  if(is.null(init)) {
    b <- tryCatch(glm.fit(x=cbind(1,ctx$dat$x2),y=ctx$dat$y,
                         weights=w,family=binomial())$coefficients,error=function(e)c(0,0))
    init <- if(all(is.finite(b))) as.vector(b) else c(0,0)
  }
  # El mismo BFGS de v0.3, seguido de refinamiento residual.
  opt <- optim(init,fn=function(m) profile_elbo(m,ctx,w)$value,
               gr=function(m) profile_elbo(m,ctx,w)$grad,
               method='BFGS',control=list(maxit=maxit,reltol=1e-11))
  m <- opt$par; full <- profile_elbo(m,ctx,w,hessian=TRUE)
  before <- norm2(full$grad); k <- 0L
  target <- 1e-7
  while(norm2(full$grad)>target && k<12L) {
    if(!all(is.finite(full$K)) || min_eig(full$K)<=1e-7) break
    step <- lin_solve(full$K,full$grad)
    oldnorm <- norm2(full$grad); accepted <- FALSE
    for(j in 0:16) {
      a <- 2^(-j); trial <- m-a*step
      ft <- profile_elbo(trial,ctx,w,hessian=TRUE)
      # Cerca del optimo el descenso de ELBO puede estar por debajo del
      # redondeo. Exigir reduccion de residuo y no aumento material de ELBO.
      roundoff <- 64*.Machine$double.eps*max(1,abs(full$value))
      if(is.finite(ft$value) && all(is.finite(ft$grad)) &&
         ft$value<=full$value+roundoff && norm2(ft$grad)<oldnorm &&
         all(is.finite(ft$K)) && min_eig(ft$K)>1e-7) {
        m <- trial;full <- ft;accepted <- TRUE;k <- k+1L;break
      }
    }
    if(!accepted) break
  }
  after <- norm2(full$grad); lam <- min_eig(full$K)
  ok <- is.finite(after)&&after<2e-5&&is.finite(lam)&&lam>1e-7
  row <- data.frame(n=current_case$n,delta=current_case$delta,rep=current_case$rep,
       GH=length(ctx$gh$nodes),GL=length(ctx$gl$nodes),bfgs_code=opt$convergence,
       grad_before=before,grad_after=after,lambda_min=lam,newton_steps=k,ok=ok)
  ff <- file.path(out,'34_refinamiento.csv')
  write.table(row,ff,sep=',',row.names=FALSE,col.names=!file.exists(ff),append=file.exists(ff))
  if(!ok) stop('Refinamiento VI no satisface criterio original: grad=',after,' lambda=',lam)
  # convergence=0 significa que se satisface el control final de estacionariedad
  # y curvatura. Codigo original BFGS se preserva en registro independiente.
  c(list(m=m,convergence=0L,iterations=opt$counts[1]+k,gradnorm=after),full)
}


# En R_b, Hessiana y score estan en escala promedio, penalizacion activa P/n.
# Cotas globales de las derivadas de la logistica: |p'|<=1/4,
# |p''|<=1/(6 sqrt(3)), |p'''|<=1/8.
M1 <- .25; M2 <- 1/(6*sqrt(3)); M3 <- .125
zcrit <- qnorm(.975)
cn <- function(ctx) counts_from_weights(ctx$dat)
make_fast <- function(ctx) {
  cc <- cn(ctx); n <- ctx$n; X <- Xc; nx <- sqrt(rowSums(X^2)); nj <- sqrt(rowSums(Xlevel^2))
  stopifnot(all(cc$cnt==n/6),all(cc$cnt>0))
  hb <- function(b) c(b,b^2,sin(b))[cell$j]
  ev <- function(u,b) {
    eta <- as.vector(X%*%u)+cell$offset*hb(b)/sqrt(n); p <- plogis(eta)
    e <- u-ctx$mu
    list(g=as.vector(crossprod(X,cc$cnt*p-cc$sy)+ctx$P%*%e)/n,
         H=(crossprod(X,X*(cc$cnt*p*(1-p)))+ctx$P)/n,
         val=(sum(cc$cnt*softplus(eta)-cc$sy*eta)+.5*as.numeric(crossprod(e,ctx$P%*%e)))/n)
  }
  # Remainder for centered influences: C d = W H^{-1} a/n.
  # W_i = x_j (y_i - average(y | cell)); exact for fixed cells.
  W <- X[ctx$dat$cid,,drop=FALSE]*(ctx$dat$y-(cc$sy/cc$cnt)[ctx$dat$cid])
  Wnorm <- sqrt(max(eigen(crossprod(W),symmetric=TRUE,only.values=TRUE)$values))
  # No balanced cancellation assumed: direct uniform partial derivative bounds.
  qprime <- abs(cell$offset)*c(1,2,1)[cell$j]/sqrt(n)
  Lg <- M1*sum(cc$cnt*nx*qprime)/n
  LHb <- M2*sum(cc$cnt*nx^2*qprime)/n
  LH <- M2*sum(cc$cnt*nx^3)/n
  list(ev=ev,W=W,Wnorm=Wnorm,Lg=Lg,LHb=LHb,LH=LH,nx=nx,nj=nj,cc=cc,ctx=ctx,qprime=qprime)
}
# Uniform ball (not just grid points). For |b|<=1, |h_j(b)|<=1.
# Sup ||g(m,b)|| <= max_grid ||g(m,b)|| + Lg*mesh. If rmax<Rball, strong convexity
# puts EVERY conditional root inside the same ball.
uniform_ball <- function(f,m,bgrid) {
  ctx<-f$ctx; n<-ctx$n; g0<-max(vapply(bgrid,function(b)norm2(f$ev(m,b)$g),numeric(1)))+f$Lg*max(diff(bgrid))/2
  for (rad in c(.01,.02,.04,.08,.16,.32,.64,1.28,2.56)) {
    pmin <- plogis(-abs(as.vector(Xc%*%m))-abs(cell$offset)/sqrt(n)-rad*f$nx)
    Hlow <- (crossprod(Xc,Xc*(f$cc$cnt*pmin*(1-pmin)))+ctx$P)/n
    kap <- min_eig(Hlow); rmax <- g0/kap
    if(is.finite(rmax)&&kap>0&&rmax<rad) return(list(kap=kap,rmax=rmax,rad=rad,pmin=min(pmin)))
  }
  stop('No se pudo establecer bola uniforme: no certificado')
}
func_const <- function(f,which,ub) {
  ctx<-f$ctx;n<-ctx$n;kap<-ub$kap;Lu<-f$Lg/kap
  if(which=='logRR') {
    # |d log mixture p| <= max |d eta|; |p''|<=p.
    # Hessian log mixture <= 2*max ||x||^2, cross derivative similarly.
    Xmax<-max(f$nx); qmax<-max(f$qprime)
    MF<-2*Xmax;LF<-4*Xmax^2;LFb<-2*qmax;Lab<-4*Xmax*qmax
    # Tighter Lipschitz of EXACT profile: r_l=l' (X' y-P(u_b-mu))/n.
    # H^{-1} grad F=(I-H^{-1}P/n)(l+/r+ - l-/r-).
    pn<-max(eigen(ctx$P,symmetric=TRUE,only.values=TRUE)$values)/n
    lsum<-norm2(lplus)+norm2(lminus); l2<-norm2(lplus)^2+norm2(lminus)^2
    Lt<-pn*Lu*lsum/ub$pmin
    Lv<-pn*Lu*l2/ub$pmin^2
    LHi<-(f$LH*Lu+f$LHb)/kap^2
    Ld<-f$Wnorm/n*((1+pn/kap)*Lv+pn*LHi*lsum/ub$pmin)
  } else {
    tt<-terms_for(which); nx<-f$nj[tt$j]
    qq<-abs(ccouple[tt$j]+tt$z)*c(1,2,1)[tt$j]/sqrt(n)
    MF<-M1*sum(abs(tt$coeff)*nx); LF<-M2*sum(abs(tt$coeff)*nx^2)
    LFb<-M1*sum(abs(tt$coeff)*qq); Lab<-M2*sum(abs(tt$coeff)*nx*qq)
    Lt<-MF*Lu+LFb
    Ld<-f$Wnorm/n*((LF*Lu+Lab)/kap+MF*(f$LH*Lu+f$LHb)/kap^2)
    if(which=='plus') {
      # Fplus = (0,3)' X'p/n. Exact score cancellation also with coupling.
      pn<-max(eigen(ctx$P,symmetric=TRUE,only.values=TRUE)$values)/n
      Lt<-3*pn*Lu; Ld<-3*f$Wnorm/n*pn*(f$LH*Lu+f$LHb)/kap^2
    }
  }
  list(MF=MF,LF=LF,Lt=Lt,Ld=Ld)
}
# Real-arithmetic bounds for the continuous profile envelope. B,D use the
# supplied numerical VI t and T, not a certified exact variational optimum.
calc_bound <- function(f,m,bgrid,inf=NULL) {
  ctx<-f$ctx;n<-ctx$n; ub<-uniform_ball(f,m,bgrid);kap<-ub$kap
  mesh<-max(diff(bgrid))/2; stopifnot(min(bgrid)==-1,max(bgrid)==1)
  cc<-lapply(FUNCTIONALS,function(w)func_const(f,w,ub)); names(cc)<-FUNCTIONALS
  ct<-if(is.null(inf)) NULL else lapply(FUNCTIONALS,function(w)center_cell(inf[[w]]$T,ctx$dat$cid))
  if(!is.null(ct)) names(ct)<-FUNCTIONALS
  res<-vector('list',length(FUNCTIONALS)*length(bgrid)); k<-0L
  for(b in bgrid) {
    ev<-f$ev(m,b); r<-norm2(ev$g)/kap; step<-lin_solve(ev$H,ev$g)
    for(w in FUNCTIONALS) {
      c0<-cc[[w]]; ff<-func_grid(m,ctx,w,FALSE,b); a<-as.vector(ff$df)
      v<-lin_solve(ev$H,a); td<-as.vector(f$W%*%v)/n
      ttil<-as.numeric(ff$f-crossprod(a,step)); st<-norm2(td)
      et<-(norm2(a)*f$LH/(2*kap)+c0$LF/2)*r^2
      # Centered influence difference, with score variation canceled exactly.
      es<-f$Wnorm/n*(c0$LF/kap+norm2(a)*f$LH/kap^2)*r
      if(w=='plus') {
        uN<-m-step;eu<-f$LH*r^2/(2*kap);ll<-c(0,3)
        pn<-max(eigen(ctx$P,symmetric=TRUE,only.values=TRUE)$values)/n
        ttil<-sum(ll*as.vector(crossprod(Xc,f$cc$sy)-ctx$P%*%(uN-ctx$mu)))/n
        et<-3*pn*eu
        td<-as.vector(f$W%*%(ll-lin_solve(ev$H,ctx$P%*%ll/n)))/n;st<-norm2(td)
        es<-3*f$Wnorm/n*pn*f$LH*r/kap^2
      }
      if(w=='logRR') {
        # Exact score identity for conditional roots; sharper approximation.
        # uN=m-step, error <= LH*r^2/(2*kap).  r_l=l' [X'y-P(u_b-mu)]/n.
        uN<-m-step; eu<-f$LH*r^2/(2*kap)
        M<-as.vector(crossprod(Xc,f$cc$sy)-ctx$P%*%(uN-ctx$mu))/n
        rp<-sum(lplus*M);rm<-sum(lminus*M);pden<-min(ub$pmin,rp,rm)
        if(pden>0){
          pn<-max(eigen(ctx$P,symmetric=TRUE,only.values=TRUE)$values)/n
          vv<-lplus/rp-lminus/rm
          evv<-pn*eu*(norm2(lplus)^2+norm2(lminus)^2)/pden^2
          ttil<-log(rp)-log(rm)
          et<-pn*eu*(norm2(lplus)+norm2(lminus))/pden
          td<-as.vector(f$W%*%(vv-lin_solve(ev$H,ctx$P%*%vv/n)))/n
          st<-norm2(td)
          es<-f$Wnorm/n*((1+pn/kap)*evv+pn*f$LH*r*norm2(vv)/kap^2)
        }
      }
      B<-if(is.null(inf)) NA_real_ else abs(inf[[w]]$t-ttil)+et
      D<-if(is.null(inf)) NA_real_ else norm2(ct[[w]]-td)+es
      k<-k+1L;res[[k]]<-data.frame(b=b,funcional=w,t=ttil,s=st,et=et,es=es,B=B,D=D,r=r)
    }
  }
  detail<-do.call(rbind,res)
  summary<-do.call(rbind,lapply(FUNCTIONALS,function(w){
    a<-detail[detail$funcional==w,]; c0<-cc[[w]]
    margin<-(c0$Lt+zcrit*c0$Ld)*mesh
    lo0<-min(a$t-zcrit*a$s-a$et-zcrit*a$es);hi0<-max(a$t+zcrit*a$s+a$et+zcrit*a$es)
    data.frame(funcional=w,lower=lo0-margin,upper=hi0+margin,margin=margin,
      B=if(is.null(inf))NA_real_ else max(a$B)+c0$Lt*mesh,
      D=if(is.null(inf))NA_real_ else max(a$D)+c0$Ld*mesh,
      Lt=c0$Lt,Ld=c0$Ld,kappa=kap,rmax=ub$rmax,radio=ub$rad,
      max_et=max(a$et),max_es=max(a$es),grid=length(bgrid))
  }))
  list(detail=detail,summary=summary)
}
# Independently optimize each penalized profile with analytic Newton,
# using same estimand/penalty as VI-based profile (not an unpenalized MLE).
solve_root <- function(f,b,m) {
  u<-m
  for(k in seq_len(60L)) {
    e<-f$ev(u,b)
    if(norm2(e$g)<1e-12)return(list(u=u,ev=e,iter=k-1L))
    step<-lin_solve(e$H,e$g); aa<-1
    repeat {
      v<-u-aa*step; en<-f$ev(v,b)
      if(en$val<=e$val+1e-14||aa<1e-6)break
      aa<-aa/2
    }
    u<-v
  }
  stop('Raiz de referencia no convergente')
}
ref_profiles <- function(f,m,grid) {
  rows<-vector('list',length(FUNCTIONALS)*length(grid));k<-0L
  for(b in grid) {
    rr<-solve_root(f,b,m)
    for(w in FUNCTIONALS) {
      ff<-func_grid(rr$u,f$ctx,w,FALSE,b)
      v<-lin_solve(rr$ev$H,as.vector(ff$df));s<-norm2(f$W%*%v)/f$ctx$n
      k<-k+1L;rows[[k]]<-data.frame(b=b,funcional=w,t=as.numeric(ff$f),s=s,v1=v[1],v2=v[2],iter=rr$iter,grad=norm2(rr$ev$g))
    }
  }
  do.call(rbind,rows)
}
