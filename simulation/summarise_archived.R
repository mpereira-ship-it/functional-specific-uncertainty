#!/usr/bin/env Rscript
# Recompute the published summary statistics from archived CSVs; no model fitting.
options(stringsAsFactors=FALSE,digits=17)
root<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE))))
args<-commandArgs(TRUE); if(length(args)!=1L) stop('Supply a new output directory')
report<-args[1]; if(dir.exists(report)) stop('Choose a new output directory'); stopifnot(dir.create(report,recursive=TRUE))
mode<-'final'; cfg<-readRDS(file.path(root,'archived','metadata','config.rds'))
D<-read.csv(gzfile(file.path(root,'archived','replicates','individual.csv.gz')))
C<-read.csv(gzfile(file.path(root,'archived','replicates','datasets.csv.gz')))
stopifnot(nrow(C)==12000L,length(unique(C$id))==12000L)
writeout<-function(x,nm)write.csv(x,file.path(report,paste0(nm,'.csv')),row.names=FALSE,na='NA')
# Finite complete-case descriptive statistics and MCSEs, no RNG required.
fin<-function(x)x[is.finite(x)]
avg<-function(x){x<-fin(x);if(length(x))mean(x)else NA_real_}
std<-function(x){x<-fin(x);if(length(x)>1)sd(x)else NA_real_}
mc<-function(x){x<-fin(x);if(length(x)>1)sd(x)/sqrt(length(x))else NA_real_}
qtl<-function(x,p){x<-fin(x);if(length(x))unname(quantile(x,p,type=7))else NA_real_}
# delete-one jackknife MCSE, including covariance of paired numerator/denominator.
varstats<-function(x,y=NULL){
  if(is.null(y)){x<-fin(x);y<-rep(NA_real_,length(x));ratio<-FALSE}else{ok<-is.finite(x)&is.finite(y);x<-x[ok];y<-y[ok];ratio<-TRUE}
  m<-length(x);v<-if(m>1)var(x)else NA_real_;a<-if(ratio)avg(y)else NA_real_
  r<-if(is.finite(v)&&v>0&&ratio)a/v else NA_real_;se<-sse<-rse<-NA_real_
  if(m>=3){S<-sum(x);Q<-sum((x-mean(x))^2);vl<-(Q-m/(m-1)*(x-mean(x))^2)/(m-2);vl<-pmax(0,vl)
    jse<-function(z)if(all(is.finite(z)))sqrt((m-1)/m*sum((z-mean(z))^2))else NA_real_
    se<-jse(vl);sse<-jse(sqrt(vl));if(ratio&&all(vl>0))rse<-jse(((sum(y)-y)/(m-1))/vl)
  };c(N=m,var=v,var_mcse=se,sd=sqrt(v),sd_mcse=sse,mean_ij=a,ratio=r,ratio_mcse=rse)
}
# MCSE of coverage, including empirical paired differences. Degenerate rates have MCSE=0,
# not proof of perfect coverage (report counts and failure bounds).
keys<-c('scenario','n','b0','delta','method','funcional')
group<-function(x,keys,fn){if(!nrow(x))return(data.frame());g<-do.call(interaction,c(unname(x[keys]),list(drop=TRUE,lex.order=TRUE)));do.call(rbind,lapply(split(x,g),function(z)cbind(z[1,keys,drop=FALSE],fn(z),row.names=NULL)))}
S<-group(D,keys,function(z){
  m<-z$center_ok & is.finite(z$error);i<-m&z$ij_ok&is.finite(z$ijvar);w<-z$interval_ok & !is.na(z$covered);used<-w|z$fallback;v<-varstats(z$error[m]);p<-varstats(z$error[i],z$ijvar[i]);N<-nrow(z);den<-sum(used);hit<-sum(z$covered[used],na.rm=TRUE);cv<-as.numeric(z$covered[used]);ordinary<-as.numeric(z$covered[w]);width<-z$width[w]
  # Partial run: report planned denominator separately; failure bounds conditional on completed data.
  expected<-if(z$method[1] %in% c('conditional_Q','conditional_P','laplace_basal'))min(50L,max(cfg$jobs$rep))else max(cfg$jobs$rep)
  hasinterval<-!z$method[1] %in% c('conditional_Q','conditional_P','laplace_basal')
  data.frame(N_planned=expected,N_completed=N,N_center=sum(m),N_IJ=sum(i),N_interval=sum(w),N_fallback=sum(z$fallback),N_coverage=den,
    bias=avg(z$error[m]),bias_mcse=mc(z$error[m]),sampling_sd=v['sd'],sampling_sd_mcse=v['sd_mcse'],sampling_var=v['var'],sampling_var_mcse=v['var_mcse'],
    mse=avg(z$error[m]^2),mse_mcse=mc(z$error[m]^2),mean_IJ=avg(z$ijvar[i]),mean_IJ_mcse=mc(z$ijvar[i]),median_IJ=qtl(z$ijvar[i],.5),sd_IJ=std(z$ijvar[i]),q25_IJ=qtl(z$ijvar[i],.25),q75_IJ=qtl(z$ijvar[i],.75),paired_sampling_var=p['var'],ratio_IJ=p['ratio'],ratio_mcse=p['ratio_mcse'],
    coverage=avg(cv),coverage_mcse=mc(cv),coverage_ordinary=avg(ordinary),coverage_ordinary_mcse=mc(ordinary),hits=hit,
    coverage_failure_lower=if(hasinterval)hit/N else NA_real_,coverage_failure_upper=if(hasinterval)(hit+N-den)/N else NA_real_,
    coverage_planned_lower=if(hasinterval)hit/expected else NA_real_,coverage_planned_upper=if(hasinterval)(hit+expected-den)/expected else NA_real_,
    finite_width_mean=avg(width),finite_width_mcse=mc(width),finite_width_median=qtl(width,.5),operational_width_mean=if(any(z$fallback))Inf else avg(width),
    moment_seconds=avg(z$moment_seconds),ij_seconds=avg(z$ij_seconds),refined=sum(z$order %in% c('extra','ultra')),stringsAsFactors=FALSE)
})
writeout(S,'metrics')
ref<-D[D$method=='reference',c('id','funcional','center','post_sd','center_ok')];names(ref)[3:5]<-c('ref_mean','ref_sd','ref_ok')
P<-merge(D[D$method %in% c('fixed','free','rvb','conditional_Q','conditional_P','laplace_basal'),],ref,by=c('id','funcional'),all.x=TRUE,sort=FALSE)
P$mean_error<-sqrt(P$n)*(P$center-P$ref_mean);P$sd_error<-sqrt(P$n)*(P$post_sd-P$ref_sd)
PS<-group(P,keys,function(z){ok<-z$center_ok & z$ref_ok & is.finite(z$mean_error)&is.finite(z$sd_error);ok[is.na(ok)]<-FALSE;a<-z$mean_error[ok];b<-z$sd_error[ok];data.frame(N_completed=nrow(z),N_paired=sum(ok),mean_error=avg(a),mean_error_mcse=mc(a),mean_abs_error=avg(abs(a)),mean_abs_error_mcse=mc(abs(a)),mean_sq_error=avg(a^2),sd_error=avg(b),sd_error_mcse=mc(b),sd_abs_error=avg(abs(b)),sd_abs_error_mcse=mc(abs(b)),sd_sq_error=avg(b^2),sd_ratio=avg(z$post_sd[ok]/z$ref_sd[ok]))})
writeout(PS,'posterior_errors');writeout(P,'posterior_individual')
# Pair all primary and profile procedures by dataset, within scenario/function.
# Fallback coverage is a real operational result; width differences with infinity excluded explicitly.
methods<-c('reference','fixed','free','rvb','oracle','profile_grid','M3_basal')
PK<-c('scenario','n','b0','delta','funcional','method_a','method_b')
PD<-do.call(rbind,lapply(combn(methods,2,simplify=FALSE),function(k){
 cols<-c('scenario','n','b0','delta','id','funcional','interval_ok','fallback','covered','error','width')
 a<-D[D$method==k[1],cols];b<-D[D$method==k[2],cols];z<-merge(a,b,by=c('scenario','n','b0','delta','id','funcional'),suffixes=c('_a','_b'));z$method_a<-k[1];z$method_b<-k[2]
 group(z,PK,function(z){
  paired_cov<- (z$interval_ok_a|z$fallback_a)&(z$interval_ok_b|z$fallback_b)&!is.na(z$covered_a)&!is.na(z$covered_b)
  dc<-as.numeric(z$covered_a[paired_cov])-as.numeric(z$covered_b[paired_cov]);de<-z$error_a-z$error_b;dm<-z$error_a^2-z$error_b^2;dw<-z$width_a-z$width_b;dw[!(z$interval_ok_a & z$interval_ok_b)]<-NA_real_
  data.frame(N_completed=nrow(z),N_cov=sum(paired_cov),coverage_diff=avg(dc),coverage_diff_mcse=mc(dc),N_centers=sum(is.finite(de)),bias_diff=avg(de),bias_diff_mcse=mc(de),mse_diff=avg(dm),mse_diff_mcse=mc(dm),N_width=sum(is.finite(dw)),width_diff=avg(dw),width_diff_mcse=mc(dw))
 })
}));writeout(PD,'paired_differences')
# Actual observed wall elapsed per dataset, includes all requested analyses/retries.
T<-group(C,c('scenario','n','b0','delta'),function(z)data.frame(N=nrow(z),mean_seconds=avg(z$elapsed),sd_seconds=std(z$elapsed),median_seconds=qtl(z$elapsed,.5),max_seconds=max(z$elapsed),total_worker_seconds=sum(z$elapsed),estimated_1000_worker_hours=if(mode=='benchmark')1000*avg(z$elapsed)/3600 else NA_real_))
writeout(T,'timing')
