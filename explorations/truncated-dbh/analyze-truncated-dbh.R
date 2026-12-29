# STOAT: Recovering forest diameters below an inventory threshold.
# Run in this directory: Rscript analyze-truncated-dbh.R [population1.csv population2.csv]
# Base R only. The existing two finite samples are used first; the repeated
# experiment generates independent new samples from their known mechanisms.
args <- commandArgs(trailingOnly=TRUE)
input1 <- if(length(args)>=1) args[1] else if(file.exists('dbh-tree-data.csv')) 'dbh-tree-data.csv' else '../normal-dbh/dbh-tree-data.csv'
input2 <- if(length(args)>=2) args[2] else if(file.exists('dbh-tree-data-2.csv')) 'dbh-tree-data-2.csv' else '../normal-dbh/population-2/dbh-tree-data-2.csv'
L <- 9.1; U <- 80 # Fixed illustrative scaled-beta upper bound, not biological truth.
models <- c('Positive normal','Weibull','Gamma','Lognormal','Scaled beta')
qmd <- function(x) sqrt(mean(x^2))
# Natural parameterization via log-transformed positive scale/shape.
model_terms <- function(model,t,x) {
  a <- t[1]; b <- exp(t[2])
  if(model=='Positive normal') {
    logdens <- dnorm(x,a,b,log=TRUE); logsf <- pnorm(L,a,b,lower.tail=FALSE,log.p=TRUE)
    logsf0 <- pnorm(0,a,b,lower.tail=FALSE,log.p=TRUE)
    z <- -a/b; r <- exp(dnorm(z,log=TRUE)-pnorm(z,lower.tail=FALSE,log.p=TRUE))
    m <- a+b*r; v <- b^2*(1+z*r-r^2); missing <- -expm1(logsf-logsf0)
    name1 <- 'latent mean'; name2 <- 'latent SD'; p1 <- a; p2 <- b
  } else if(model=='Weibull') {
    a <- exp(a); logdens <- dweibull(x,a,b,log=TRUE); logsf <- pweibull(L,a,b,lower.tail=FALSE,log.p=TRUE)
    m <- b*gamma(1+1/a); v <- b^2*(gamma(1+2/a)-gamma(1+1/a)^2); missing <- -expm1(logsf)
    name1 <- 'shape'; name2 <- 'scale'; p1 <- a; p2 <- b
  } else if(model=='Gamma') {
    a <- exp(a); logdens <- dgamma(x,a,scale=b,log=TRUE); logsf <- pgamma(L,a,scale=b,lower.tail=FALSE,log.p=TRUE)
    m <- a*b; v <- a*b^2; missing <- -expm1(logsf)
    name1 <- 'shape'; name2 <- 'scale'; p1 <- a; p2 <- b
  } else if(model=='Lognormal') {
    logdens <- dlnorm(x,a,b,log=TRUE); logsf <- plnorm(L,a,b,lower.tail=FALSE,log.p=TRUE)
    m <- exp(a+b^2/2); v <- exp(2*a+b^2)*expm1(b^2); missing <- -expm1(logsf)
    name1 <- 'meanlog'; name2 <- 'sdlog'; p1 <- a; p2 <- b
  } else {
    a <- exp(a); logdens <- dbeta(x/U,a,b,log=TRUE)-log(U); logsf <- pbeta(L/U,a,b,lower.tail=FALSE,log.p=TRUE)
    m <- U*a/(a+b); v <- U^2*a*b/((a+b)^2*(a+b+1)); missing <- -expm1(logsf)
    name1 <- 'alpha'; name2 <- 'beta'; p1 <- a; p2 <- b
  }
  list(ll=sum(logdens-logsf),m=m,v=v,missing=missing,name1=name1,name2=name2,p1=p1,p2=p2)
}
fit_one <- function(model,x) {
  if(length(x)<3 || (model=='Scaled beta' && any(x>=U))) return(NULL)
  m <- mean(x); s <- sd(x)
  start <- switch(model,'Positive normal'=c(m,log(s)), 'Weibull'=log(c(4,m/gamma(1.25))),
                  'Gamma'=log(c((m/s)^2,s^2/m)), 'Lognormal'=c(mean(log(x)),log(sd(log(x)))), 'Scaled beta'={
                     a <- mean(x/U); k <- a*(1-a)/var(x/U)-1; log(pmax(.1,c(a*k,(1-a)*k)))})
  objective <- function(t) {
    if(any(!is.finite(t)) || abs(t[2])>20 || (model %in% c('Weibull','Gamma','Scaled beta') && abs(t[1])>20)) return(1e100)
    z <- suppressWarnings(model_terms(model,t,x)$ll)
    if(!is.finite(z)) 1e100 else -z
  }
  fit <- tryCatch(optim(start,objective,method='BFGS',control=list(maxit=600,reltol=1e-10)),error=function(e) NULL)
  if(is.null(fit)||fit$convergence!=0||!is.finite(fit$value)||fit$value>=1e90) return(NULL)
  r <- suppressWarnings(model_terms(model,fit$par,x))
  if(!is.finite(r$m)||!is.finite(r$v)||r$v<0||!is.finite(r$missing)||r$missing<0||r$missing>=1) return(NULL)
  data.frame(model=model,parameter1=r$name1,estimate1=r$p1,parameter2=r$name2,estimate2=r$p2,
             upper_bound_cm=if(model=='Scaled beta') U else NA_real_,log_likelihood=r$ll,AIC=4-2*r$ll,
             recovered_mean_cm=r$m,recovered_sd_cm=sqrt(r$v),recovered_qmd_cm=sqrt(r$m^2+r$v),
             estimated_fraction_below_threshold=r$missing)
}
# Models are fitted to measured observations only; the full sample is used
# solely to evaluate recovery, never as input to likelihood estimation.
all <- list(read.csv(input1),read.csv(input2)); fits <- list(); summaries <- list(); plots <- list(); observed <- list()
for(g in 1:2) {
  d <- all[[g]]; stopifnot(all(d$dbh_cm>=0),length(unique(d$plot_id))==50L)
  x <- d$dbh_cm; keep <- x>=L; y <- x[keep]
  observed[[g]] <- data.frame(population=g,d[keep,])
  byplot <- split(d$dbh_cm,d$plot_id)
  plots[[g]] <- do.call(rbind,lapply(names(byplot),function(id){v<-byplot[[id]];w<-v[v>=L];data.frame(population=g,plot_id=id,true_trees=length(v),measured_trees=length(w),full_qmd_cm=qmd(v),measured_qmd_cm=if(length(w))qmd(w) else NA_real_)}))
  summaries[[g]] <- data.frame(population=g,full_trees=length(x),measured_trees=length(y),unmeasured_trees=sum(!keep),fraction_unmeasured=mean(!keep),
                              full_mean_cm=mean(x),measured_mean_cm=mean(y),full_sd_cm=sd(x),measured_sd_cm=sd(y),
                              full_pooled_qmd_cm=qmd(x),measured_pooled_qmd_cm=qmd(y),
                              mean_full_plot_qmd_cm=mean(plots[[g]]$full_qmd_cm),mean_measured_plot_qmd_cm=mean(plots[[g]]$measured_qmd_cm,na.rm=TRUE),
                              plots_with_measured_trees=sum(is.finite(plots[[g]]$measured_qmd_cm)))
  a <- lapply(models,fit_one,x=y); stopifnot(all(vapply(a,function(z)!is.null(z),logical(1))))
  r <- do.call(rbind,a); r$population <- g; r$delta_AIC <- r$AIC-min(r$AIC); r$true_full_qmd_cm <- qmd(x);r$qmd_error_cm <- r$recovered_qmd_cm-qmd(x);r$true_fraction_unmeasured <- mean(!keep)
  fits[[g]] <- r
}
sumdf <- do.call(rbind,summaries); fitdf <- do.call(rbind,fits); plotdf <- do.call(rbind,plots)
write.csv(do.call(rbind,observed),'dbh-measured-9.1cm.csv',row.names=FALSE);write.csv(sumdf,'threshold-summary.csv',row.names=FALSE);write.csv(fitdf,'truncated-model-fits.csv',row.names=FALSE,na='');write.csv(plotdf,'threshold-plot-qmd.csv',row.names=FALSE,na='')
# Compare measured-plot QMD as a separate estimand.
qq1 <- plotdf$measured_qmd_cm[plotdf$population==1];qq2 <- plotdf$measured_qmd_cm[plotdf$population==2]; t <- t.test(qq1,qq2)
write.csv(data.frame(difference_cm=unname(diff(rev(t$estimate))),t_statistic=unname(t$statistic),df=unname(t$parameter),p_value=t$p.value,ci_lower_cm=t$conf.int[1],ci_upper_cm=t$conf.int[2]),'measured-qmd-welch.csv',row.names=FALSE)
cat('THRESHOLD SUMMARY\n'); print(sumdf);cat('MODEL FITS\n');print(fitdf[,c('population','model','AIC','recovered_mean_cm','recovered_sd_cm','recovered_qmd_cm','estimated_fraction_below_threshold','qmd_error_cm')],row.names=FALSE,digits=5);print(t)

# Repeated finite artificial populations: repeat the original data-generating
# mechanism. Each replicate contains 50 fresh Poisson(20) plots per population.
# Negative candidates are removed before census truth; threshold is then applied.
# Every method (including naive measured QMD) is scored against that replicate's
# complete positive-tree population, not against observations used in fitting.
set.seed(20261231)
B <- 200L
out <- vector('list',B*2L*(length(models)+1L)); k <- 0L
for(rep in seq_len(B)) for(g in 1:2) {
  counts <- rpois(50,20); x <- rnorm(sum(counts),c(30,25)[g],c(10,8)[g]); x <- x[x>=0]; y <- x[x>=L]
  truth <- qmd(x); frac <- mean(x<L)
  for(model in c('Naive measured', models)) {
    r <- if(model=='Naive measured') data.frame(recovered_qmd_cm=qmd(y),estimated_fraction_below_threshold=0) else fit_one(model,y)
    k <- k+1L; out[[k]] <- data.frame(replicate=rep,population=g,model=model,converged=!is.null(r),full_trees=length(x),measured_trees=length(y),true_qmd_cm=truth,true_fraction_unmeasured=frac,
      estimated_qmd_cm=if(is.null(r))NA_real_ else r$recovered_qmd_cm,estimated_fraction_unmeasured=if(is.null(r))NA_real_ else r$estimated_fraction_below_threshold)
  }
}
mc <- do.call(rbind,out); mc$qmd_error_cm <- mc$estimated_qmd_cm-mc$true_qmd_cm; mc$missing_fraction_error <- mc$estimated_fraction_unmeasured-mc$true_fraction_unmeasured
write.csv(mc,'simulation-replicates.csv',row.names=FALSE,na='')
mc_summary <- do.call(rbind,lapply(split(mc,interaction(mc$population,mc$model,drop=TRUE)),function(d){v<-d$qmd_error_cm;w<-d$missing_fraction_error;data.frame(population=d$population[1],model=d$model[1],replicates=nrow(d),successful_fits=sum(d$converged),qmd_bias_cm=mean(v,na.rm=TRUE),qmd_RMSE_cm=sqrt(mean(v^2,na.rm=TRUE)),missing_fraction_bias=mean(w,na.rm=TRUE),missing_fraction_RMSE=sqrt(mean(w^2,na.rm=TRUE)))}))
mc_summary <- mc_summary[order(mc_summary$population,match(mc_summary$model,c('Naive measured',models))),];write.csv(mc_summary,'simulation-summary.csv',row.names=FALSE);cat('MONTE CARLO SUMMARY\n');print(mc_summary,row.names=FALSE,digits=5)

# Graphics: true hidden and measured data, positive-normal recovered density,
# and repeated recovery errors. The fitted density is for all positive trees.
dir.create('figures',showWarnings=FALSE)
start <- function(name,w=1500,h=900){png(file.path('figures',name),width=w,height=h,res=160,type=if(Sys.info()[['sysname']]=='Darwin')'quartz' else 'cairo');par(mar=c(4.5,4.7,1.2,1),mgp=c(2.7,.8,0),las=1,col.axis='#333333',col.lab='#222222',family='sans')}
start('threshold-recovery.png',1500,1050);par(mfrow=c(2,1),mar=c(4.1,4.7,2.2,1))
for(g in 1:2){x<-all[[g]]$dbh_cm; y<-x[x>=L];r<-fits[[g]][fits[[g]]$model=='Positive normal',];breaks<-sort(unique(c(seq(0,70,5),L)));h<-hist(x,breaks=breaks,plot=FALSE);m<-hist(y,breaks=breaks,plot=FALSE);plot(h,freq=FALSE,col='#d1d1d1',border='white',main=paste('Population',g),xlab='Diameter at breast height (cm)',ylab='Density',xlim=c(0,70),ylim=c(0,.065),cex.main=.93,font.main=1)
  # Plot measured contributions using the true full count as denominator for evaluation only.
  rect(m$breaks[-length(m$breaks)],0,m$breaks[-1],m$counts/(length(x)*diff(m$breaks)),col='#777777',border='white')
  curve(dnorm(x,r$estimate1,r$estimate2)/pnorm(0,r$estimate1,r$estimate2,lower.tail=FALSE),0,70,add=TRUE,lwd=2,col='#222222');abline(v=L,lty=2,col='#444444',lwd=1.2)
  legend('topright',c('Full sample (validation truth)','Measured contribution','Recovered density','9.1 cm threshold'),fill=c('#d1d1d1','#777777',NA,NA),border=NA,lty=c(NA,NA,1,2),lwd=c(NA,NA,2,1.2),col=c('#d1d1d1','#777777','#222222','#444444'),bty='n',cex=.78)
};dev.off()
start('simulation-qmd-error.png',1500,1100);par(mfrow=c(2,1),mar=c(4.8,4.7,2.2,1)); levels<-c('Naive measured',models);labels<-c('Naive','Positive normal','Weibull','Gamma','Lognormal','Beta (80 cm)');yr<-range(mc$qmd_error_cm,na.rm=TRUE);yr<-range(yr,0)
for(g in 1:2){d<-mc[mc$population==g,]; d$model<-factor(d$model,levels=levels);boxplot(qmd_error_cm~model,data=d,names=labels,ylim=yr,main=paste('Population',g),ylab='Estimated − true QMD (cm)',xlab='',col='#dddddd',border='#333333',cex.axis=.82,cex.main=.93,font.main=1);abline(h=0,lty=2,col='#333333',lwd=1.3)};dev.off()
