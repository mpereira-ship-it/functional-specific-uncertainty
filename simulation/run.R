#!/usr/bin/env Rscript
# A1, design 54. Base R, Linux. Original source definitions only.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',BLIS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
options(stringsAsFactors=FALSE,digits=17)
root<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE))))
args<-commandArgs(TRUE)
if(length(args)!=1L || !args %in% c('--smoke','--benchmark','--final')) stop('Use --smoke, --benchmark or --final')
mode<-substring(args,3); if(mode=='final' && Sys.getenv('RUN_FINAL')!='YES') stop('Set RUN_FINAL=YES to confirm a full run')
workers<-as.integer(Sys.getenv('EXA_WORKERS','4')); stopifnot(length(workers)==1L,is.finite(workers),workers>=1L)
orig<-file.path(root,'fixtures')
source(file.path(root,'lib','core.R'), local=.GlobalEnv)
source(file.path(root,'lib','mixed_information.R'), local=.GlobalEnv)
clock<-function()proc.time()[[3]]
NAMES<-FUNCTIONALS; kinds<-c('reference','fixed','free','rvb')
orders<-list(low=c(15L,81L,31L),high=c(23L,161L,45L),extra=c(31L,241L,61L),ultra=c(39L,321L,75L))
# Compute quadrature once before fork. The largest reference is memory-intensive;
# it is only used as a numerical fallback. Zero GH weights are harmless.
quad<-lapply(orders,function(o){a<-quadrature_normal(o[1]);b<-quadrature_uniform(o[2]);r<-quadrature_normal(o[3]);validate_quadrature(a,b);validate_quadrature(r,b);list(gh=a,gl=b,ref=r)})
sc<-do.call(rbind,lapply(c(120L,300L,1200L),function(n)data.frame(n=n,b0=c(-.75,.45,.75,.45),delta=c(0,0,0,.035))))
sc$scenario<-sprintf('S%02d',seq_len(nrow(sc)))
R<-switch(mode,smoke=1L,benchmark=10L,final=1000L)
# Independent streams: reserve 12000 per mode even when fewer are used.
RNGkind('L\'Ecuyer-CMRG');set.seed(2026112954L);stream<-.Random.seed
for(i in seq_len(match(mode,c('smoke','benchmark','final'))-1L)) for(j in seq_len(12000L)) stream<-parallel::nextRNGStream(stream)
jobs<-expand.grid(rep=seq_len(R),scenario=sc$scenario); jobs<-merge(jobs,sc,by='scenario',sort=FALSE);jobs<-jobs[order(match(jobs$scenario,sc$scenario),jobs$rep),];rownames(jobs)<-NULL
seeds<-vector('list',nrow(jobs)); for(i in seq_len(nrow(jobs))){seeds[[i]]<-stream;stream<-parallel::nextRNGStream(stream)}
jobs$id<-sprintf('%s_R%04d',jobs$scenario,jobs$rep)
# A unique, fixed folder per mode. Atomic immutable RDS per replicate.
outbase<-Sys.getenv('EXA_OUT',file.path(root,'resultados'));dir.create(outbase,recursive=TRUE,showWarnings=FALSE)
out<-file.path(normalizePath(outbase),mode);dir.create(out,showWarnings=FALSE)
lock<-file.path(out,'.lock');if(!dir.create(lock,showWarnings=FALSE))stop('Locked: check no process is alive before removing .lock')
main<-function(){
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(as.character(Sys.getpid()),file.path(lock,'pid'))
  files<-c('run.R','summarise.R','DESIGN.md','lib/core.R','lib/mixed_information.R','fixtures/counts.csv','fixtures/posterior.csv','fixtures/derivatives.csv')
  hashes<-unname(tools::md5sum(file.path(root,files)));stopifnot(!anyNA(hashes))
  config<-list(version='54.1',mode=mode,jobs=jobs,seeds=seeds,orders=orders,hashes=setNames(hashes,files),Rversion=R.version.string,platform=R.version$platform,BLAS=extSoftVersion()['BLAS'])
  atomic<-function(x,p){tmp<-paste0(p,'.tmp.',Sys.getpid());saveRDS(x,tmp);if(!file.rename(tmp,p))stop('Atomic rename failed: ',p)}
  cp<-file.path(out,'config.rds');if(file.exists(cp)){if(!identical(readRDS(cp),config))stop('Configuration changed: use new EXA_OUT and preserve old results')}else atomic(config,cp)
  write.csv(sc,file.path(out,'scenarios.csv'),row.names=FALSE)
  write.csv(cbind(jobs,as.data.frame(do.call(rbind,seeds))),file.path(out,'seeds.csv'),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out,paste0('session_',Sys.getpid(),'.txt')))
  dir.create(file.path(out,'replicas'),showWarnings=FALSE);dir.create(file.path(out,'controls'),showWarnings=FALSE)
  # Deterministic v0.5 controls run once in smoke only, not counted as MC.
  if(mode=='smoke'){
    old<-read.csv(file.path(orig,'counts.csv')); op<-read.csv(file.path(orig,'posterior.csv')); od<-read.csv(file.path(orig,'derivatives.csv'))
    for(id in unique(old$case)){
      p<-file.path(out,'controls',paste0(id,'.rds')); if(file.exists(p))next
      a<-old[old$case==id,];a<-a[order(a$cell),];z<-run_dataset(a$n[1],.45,a$delta[1],a$success,TRUE,FALSE)
      checks<-do.call(rbind,lapply(kinds,function(k){
        x<-z$rows[z$rows$method==k,]; y<-op[op$case==id & op$method==k & op$order=='high',];y<-y[match(NAMES,y$funcional),]
        d<-od[od$case==id & od$method==k,]; d<-matrix(d$derivative[order(d$cell,match(d$funcional,NAMES))],4,6)
        data.frame(method=k,mean_diff=sqrt(a$n[1])*max(abs(x$center-y$mean)),sd_diff=sqrt(a$n[1])*max(abs(x$post_sd-y$sd)),derivative_diff=a$n[1]*max(abs(z$derivatives[[k]]-d)),pass=all(x$center_ok & x$ij_ok))
      }))
      checks$pass<-with(checks,pass & is.finite(mean_diff) & is.finite(sd_diff) & is.finite(derivative_diff) & mean_diff<1e-4 & sd_diff<1e-4 & derivative_diff<.005)
      atomic(list(result=z,checks=checks),p)
    }
    ctrl<-lapply(list.files(file.path(out,'controls'),pattern='\\.rds$',full.names=TRUE),readRDS)
    if(length(ctrl)!=6L || !all(vapply(ctrl,function(x)all(x$checks$pass),TRUE)))stop('Fixed control failure: inspect controls; do not launch final')
  }
  # Workers never append to a common file. No reseeding by mclapply.
  task<-function(i){
    j<-jobs[i,]; p<-file.path(out,'replicas',paste0(j$id,'.rds'))
    if(file.exists(p))return('existing')
    assign('.Random.seed',seeds[[i]],envir=.GlobalEnv)
    s<-rbinom(6,j$n/6,probabilities(j$n,j$b0,j$delta))
    t0<-clock(); z<-run_dataset(j$n,j$b0,j$delta,s,j$rep<=10L,j$rep<=50L)
    z$job<-j;z$seed<-seeds[[i]];z$elapsed<-clock()-t0
    atomic(z,p);'written'
  }
  todo<-which(!file.exists(file.path(out,'replicas',paste0(jobs$id,'.rds'))))
  # Batches limit scheduling overhead, each completed job is committed immediately.
  if(length(todo))for(start in seq(1L,length(todo),by=max(1L,workers*2L))){
    ix<-todo[start:min(length(todo),start+workers*2L-1L)]
    r<-parallel::mclapply(ix,task,mc.cores=min(workers,length(ix)),mc.preschedule=FALSE,mc.set.seed=FALSE)
    if(!all(vapply(r,function(x)is.character(x)&&length(x)==1L&&x %in% c('written','existing'),TRUE)))stop('Unexpected worker failure; completed files retained; resume after inspection')
    cat('Completed',sum(file.exists(file.path(out,'replicas',paste0(jobs$id,'.rds')))),'/',nrow(jobs),'\n');flush.console()
  }
  cat('Completed mode:',out,'\n')
}
probabilities<-function(n,b0,delta){
  d<-c(delta,-2*delta,delta)[cell$j]*(1-ccouple[cell$j]*cell$z)
  K<-diag(3)[cell$j,,drop=FALSE]*cell$offset
  stopifnot(max(abs(crossprod(cbind(Xc,K),d)))<1e-12)
  p<-plogis(drop(Xc%*%c(.25,-.5))+drop(kmat(b0))/sqrt(n))+d
  stopifnot(all(p>0 & p<1));p
}
# Separate the status of moments and sensitivities. A failed IJ must not erase a valid mean.
catch<-function(expr)tryCatch(expr,error=function(e)structure(list(message=conditionMessage(e)),class='exa_error'))
failed<-function(x)inherits(x,'exa_error')
why<-function(x)if(failed(x))x$message else ''
row_template<-function(k,truth){data.frame(method=k,funcional=NAMES,truth=truth,center=NA_real_,post_sd=NA_real_,ij_sd=NA_real_,lower=NA_real_,upper=NA_real_,center_ok=FALSE,ij_ok=FALSE,interval_ok=FALSE,status='not_computed',order=NA_character_,moment_seconds=NA_real_,ij_seconds=NA_real_,gradient=NA_real_,hessian_min=NA_real_,optim_code=NA_integer_,mean_check=NA_real_,sd_check=NA_real_,deriv_check=NA_real_,step_check=NA_real_,margin=NA_real_,kappa=NA_real_)}
# Full refit FD for VI, including basal, W, d and Gaussian shape for RVB.
# Reference derivative is covariance; finite-difference check on audit data.
compute_mom<-function(n,s,k,ord,audit){
  q<-quad[[ord]];t0<-clock(); fit<-NULL
  if(k=='reference')d<-reference(n,s,q$ref,q$gl) else {
    fit<-fit_product(n,s,q$gh,q$gl,k)
    if(audit){pp<-fit$par;pp[1:2]<-pp[1:2]+c(.8,-.8);alt<-fit_product(n,s,q$gh,q$gl,k,pp)
      stopifnot(abs(alt$value-fit$value)<1e-7,norm2(alt$par-fit$par)<1e-4)}
    d<-from_fit(n,q$gh,q$gl,fit)
  }
  m<-means(d);sd<-sds(d);stopifnot(all(is.finite(c(m,sd))),all(sd>=0),abs(sum(d$w)-1)<1e-10)
  G<-if(k=='reference')ref_deriv(d) else NULL
  list(m=m,sd=sd,fit=fit,G=G,seconds=clock()-t0)
}
compute_ij<-function(n,s,k,ord,mom,audit){
  q<-quad[[ord]];t0<-clock();step<-NA_real_
  if(k=='reference'){
    G<-mom$G
    if(audit){fd<-vapply(1:6,function(j){ds<-rep(0,6);ds[j]<-.01;(means(reference(n,s+ds,q$ref,q$gl))-means(reference(n,s-ds,q$ref,q$gl)))/.02},numeric(4));step<-max(abs(n*(G-fd)))}
  } else {
    G<-fd_counts(n,s,q$gh,q$gl,k,mom$fit,.01)
    if(audit){G2<-fd_counts(n,s,q$gh,q$gl,k,mom$fit,.02);step<-max(abs(n*(G-G2)))}
  }
  stopifnot(all(is.finite(G)));list(G=G,step=step,seconds=clock()-t0)
}
run_dataset<-function(n,b0,delta,s,audit,reconstruct){
  truth<-drop(values(matrix(c(.25,-.5),2,1),b0,n)$F); rows<-list();derivatives<-setNames(vector('list',length(kinds)),kinds); attempts<-list();fits<-list()
  record<-function(k,ord,stage,ok,seconds,message='',mean_check=NA_real_,sd_check=NA_real_,deriv_check=NA_real_,step_check=NA_real_){attempts[[length(attempts)+1L]]<<-data.frame(method=k,order=ord,stage=stage,ok=ok,seconds=seconds,message=message,mean_check=mean_check,sd_check=sd_check,deriv_check=deriv_check,step_check=step_check)}
  for(k in kinds){
    r<-row_template(k,truth); cache<-list();tm<-ti<-0
    evalord<-function(o){
      t<-clock();m<-catch(compute_mom(n,s,k,o,audit));dt<-clock()-t;tm<<-tm+dt;record(k,o,'moments',!failed(m),dt,why(m))
      j<-structure(list(message='moments failed'),class='exa_error')
      if(!failed(m)){t<-clock();j<-catch(compute_ij(n,s,k,o,m,audit));dt<-clock()-t;ti<<-ti+dt;record(k,o,'IJ',!failed(j),dt,why(j),step_check=if(failed(j))NA_real_ else j$step)}
      list(m=m,j=j)
    }
    getord<-function(o){if(is.null(cache[[o]]))cache[[o]]<<-evalord(o);cache[[o]]}
    # Ordinary: high, extra, ultra only if needed. Audited: two adjacent orders.
    pairs<-if(audit)list(c('low','high'),c('high','extra'),c('extra','ultra'))else lapply(c('high','extra','ultra'),function(x)c(x,x))
    bestm<-bestj<-NULL;mo<-jo<-NA_character_;mc<-sdcheck<-dc<-step<-NA_real_
    for(pair in pairs){a<-getord(pair[1]);b<-getord(pair[2]);m_ok<-!failed(a$m)&&!failed(b$m);j_ok<-m_ok&&!failed(a$j)&&!failed(b$j)
      dm<-ds<-dg<-st<-NA_real_
      if(m_ok&&audit){dm<-sqrt(n)*max(abs(a$m$m-b$m$m));ds<-sqrt(n)*max(abs(a$m$sd-b$m$sd));m_ok<-dm<1e-4&&ds<1e-4}
      if(j_ok&&audit){dg<-n*max(abs(a$j$G-b$j$G));st<-max(a$j$step,b$j$step);j_ok<-is.finite(dg)&&is.finite(st)&&dg<.005&&st<.005}
      j_ok<-j_ok&&m_ok
      record(k,paste(pair,collapse='/'),'acceptance',m_ok&&j_ok,0,if(m_ok&&j_ok)'' else 'moment or IJ check failed',dm,ds,dg,st)
      if(m_ok){bestm<-b$m;mo<-pair[2];mc<-dm;sdcheck<-ds;bestj<-NULL;jo<-NA_character_;dc<-step<-NA_real_}
      if(j_ok){bestj<-b$j;jo<-pair[2];dc<-dg;step<-st;break}
    }
    r$moment_seconds<-tm;r$ij_seconds<-ti
    if(!is.null(bestm)){
      r$center<-bestm$m;r$post_sd<-bestm$sd;r$center_ok<-TRUE;r$order<-mo;r$mean_check<-mc;r$sd_check<-sdcheck
      f<-bestm$fit;fits[[k]]<-list(fit=f,order=mo)
      if(!is.null(f)){r$gradient<-f$gradnorm;r$hessian_min<-f$hmin;r$optim_code<-f$optcode}
    }
    if(!is.null(bestj)&&identical(mo,jo)){
      G<-bestj$G;derivatives[[k]]<-G;r$ij_sd<-ij_sd(G,n,s);r$ij_ok<-is.finite(r$ij_sd);r$lower<-r$center-zcrit*r$ij_sd;r$upper<-r$center+zcrit*r$ij_sd;r$interval_ok<-r$ij_ok;r$deriv_check<-dc;r$step_check<-step
    }else derivatives[k]<-list(matrix(NA_real_,4,6))
    r$status<-if(!all(r$center_ok))'moment_failure' else if(!all(r$ij_ok))'ij_failure' else 'ok';rows[[k]]<-r
  }
  # Profiles use the original ridge penalty; not an unpenalized MLE.
  dat<-do.call(rbind,lapply(1:6,function(j)data.frame(cid=j,j=cell$j[j],z=cell$z[j],x2=cell$x2[j],y=c(rep(1,s[j]),rep(0,n/6-s[j])))))
  t<-clock();ctx<-make_context(dat,quad$high$gh,quad$high$gl);f<-make_fast(ctx);base<-catch(basal(n,s));base_time<-clock()-t
  record('profile_shared','high','anchor',!failed(base),base_time,why(base))
  grid<-seq(-1,1,length.out=max(41L,2L*ceiling(sqrt(n))+1L));fine<-seq(-1,1,length.out=2L*length(grid)-1L)
  # All three profiles evaluated independently, even if M3 fails.
  for(k in c('oracle','profile_grid','M3_basal')){
    r<-row_template(k,truth);t<-clock()
    ans<-if(failed(base))base else catch(switch(k,oracle=ref_profiles(f,base,b0),profile_grid=ref_profiles(f,base,fine),M3_basal=calc_bound(f,base,grid)))
    dt<-clock()-t;r$moment_seconds<-dt
    if(!failed(ans)){
      if(k=='oracle'){a<-ans[match(NAMES,ans$funcional),];r$center<-a$t;r$ij_sd<-a$s;r$center_ok<-TRUE;r$ij_ok<-TRUE;r$lower<-a$t-zcrit*a$s;r$upper<-a$t+zcrit*a$s}
      if(k=='profile_grid'){r$lower<-vapply(NAMES,function(w)min(ans$t[ans$funcional==w]-zcrit*ans$s[ans$funcional==w]),0.);r$upper<-vapply(NAMES,function(w)max(ans$t[ans$funcional==w]+zcrit*ans$s[ans$funcional==w]),0.)}
      if(k=='M3_basal'){a<-ans$summary[match(NAMES,ans$summary$funcional),];r$lower<-a$lower;r$upper<-a$upper;r$margin<-a$margin;r$kappa<-a$kappa}
      r$interval_ok<-is.finite(r$lower)&is.finite(r$upper)&r$lower<=r$upper;r$status<-ifelse(r$interval_ok,'ok','invalid_interval')
    }else r$status<-paste0('failure: ',why(ans))
    if(k=='M3_basal'){
      g<-rows$profile_grid;v<-r$interval_ok & g$interval_ok
      bad<-!r$interval_ok | (v & (r$lower>g$lower+1e-9 | r$upper<g$upper-1e-9))
      r$status[bad]<-paste0('fallback_entire_real_line: ',r$status[bad],'; check bound/grid');r$lower[bad]<--Inf;r$upper[bad]<-Inf;r$interval_ok[bad]<-FALSE
    }
    record(k,'high','profile',all(r$interval_ok),dt,if(all(r$interval_ok))'' else paste(unique(r$status),collapse='; '));rows[[k]]<-r
  }
  # Secondary moment-only sub-study; first 50 by design. No new TV/CDF calculations.
  if(reconstruct){
    for(k in c('conditional_Q','conditional_P','laplace_basal')){
      r<-row_template(k,truth);t<-clock();ans<-catch({
        if(k=='laplace_basal'){stopifnot(!failed(base));o<-'high';q<-quad[[o]];c0<-conditional(ctx,f,base,q$gl,TRUE);ww<-c0$P} else {
          ff<-fits$fixed;stopifnot(!is.null(ff));o<-ff$order;q<-quad[[o]];anchor<-ff$fit$base+ff$fit$par[1:2]/sqrt(n);c0<-conditional(ctx,f,anchor,q$gl);ww<-if(k=='conditional_Q')ff$fit$Q else c0$P
        };d<-mixture(n,q$gh,q$gl,c0$um,c0$Ls,ww);list(m=means(d),sd=sds(d),o=o,res=c0$maxres)
      });r$moment_seconds<-clock()-t
      if(!failed(ans)&&all(is.finite(c(ans$m,ans$sd)))){r$center<-ans$m;r$post_sd<-ans$sd;r$center_ok<-TRUE;r$status<-'moment_only';r$order<-ans$o;r$gradient<-ans$res}else r$status<-paste0('failure: ',why(ans))
      record(k,'secondary','moments',all(r$center_ok),r$moment_seconds,why(ans));rows[[k]]<-r
    }
  }
  list(rows=do.call(rbind,rows),derivatives=derivatives,attempts=do.call(rbind,attempts),counts=s,prob=probabilities(n,b0,delta),truth=truth,audit=audit,profile_shared_seconds=base_time)
}
main()
