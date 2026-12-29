# STOAT: fitting scaled beta distributions to simulated forest tree DBH.
# Run from this directory: Rscript fit-beta.R [path/to/dbh-tree-data.csv]
# The original data are reused, not simulated again. Base R only.
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else if (file.exists("dbh-tree-data.csv")) "dbh-tree-data.csv" else "../normal-dbh/dbh-tree-data.csv"
dat <- read.csv(input)
x <- dat$dbh_cm
stopifnot(length(x) > 1, all(is.finite(x)), all(x > 0))
n <- length(x)
z <- sort(x)
p <- ppoints(n)

# AIC compares densities on the original centimetre scale.
# Scaling the beta density requires division by U (the Jacobian).
ks_distance <- function(F) max(seq_len(n)/n - F, F - (seq_len(n)-1)/n)
fit_beta <- function(U) {
  stopifnot(U > max(x))
  y <- x / U
  m <- mean(y)
  v <- mean((y-m)^2)
  k <- m*(1-m)/v - 1
  start <- c(m*k, (1-m)*k)
  fit <- optim(log(start), function(t) {
    -sum(dbeta(y, exp(t[1]), exp(t[2]), log=TRUE) - log(U))
  }, method="BFGS", control=list(reltol=1e-13, maxit=1000))
  stopifnot(fit$convergence == 0)
  a <- exp(fit$par[1]); b <- exp(fit$par[2]); ll <- -fit$value
  data.frame(model="Scaled beta", upper_cm=U, alpha_mom=start[1], beta_mom=start[2],
             alpha=a, beta=b, normal_location=NA_real_, normal_scale=NA_real_,
             fitted_mean_cm=U*a/(a+b), fitted_sd_cm=U*sqrt(a*b/((a+b)^2*(a+b+1))),
             log_likelihood=ll, parameters=2L, AIC=4-2*ll,
             KS_distance=ks_distance(pbeta(z/U,a,b)))
}

# Ordinary normal, fit by maximum likelihood (divide variance by n).
mu <- mean(x); sig <- sqrt(mean((x-mu)^2)); ll <- sum(dnorm(x,mu,sig,log=TRUE))
normal <- data.frame(model="Normal", upper_cm=NA_real_, alpha_mom=NA_real_, beta_mom=NA_real_,
                     alpha=NA_real_, beta=NA_real_, normal_location=mu, normal_scale=sig,
                     fitted_mean_cm=mu, fitted_sd_cm=sig, log_likelihood=ll, parameters=2L,
                     AIC=4-2*ll, KS_distance=ks_distance(pnorm(z,mu,sig)))
# Normal conditional on D >= 0; jointly estimate the latent normal parameters.
tr <- optim(c(mu,log(sig)), function(t) {
  -sum(dnorm(x,t[1],exp(t[2]),log=TRUE)-pnorm(0,t[1],exp(t[2]),lower.tail=FALSE,log.p=TRUE))
}, method="BFGS", control=list(reltol=1e-13,maxit=1000))
stopifnot(tr$convergence==0)
mt <- tr$par[1]; st <- exp(tr$par[2]); a0 <- -mt/st; ratio <- dnorm(a0)/pnorm(a0,lower.tail=FALSE)
ct <- pnorm(0,mt,st)
truncated <- data.frame(model="Left-truncated normal", upper_cm=NA_real_, alpha_mom=NA_real_, beta_mom=NA_real_,
                        alpha=NA_real_, beta=NA_real_, normal_location=mt, normal_scale=st,
                        fitted_mean_cm=mt+st*ratio, fitted_sd_cm=st*sqrt(1+a0*ratio-ratio^2),
                        log_likelihood=-tr$value, parameters=2L, AIC=4+2*tr$value,
                        KS_distance=ks_distance((pnorm(z,mt,st)-ct)/(1-ct)))

bounds <- c(65,70,80,100,150)
betas <- do.call(rbind,lapply(bounds,fit_beta))
results <- rbind(normal,truncated,betas)
results$delta_AIC <- results$AIC-min(results$AIC)
betas$delta_AIC <- betas$AIC-min(results$AIC)
write.csv(results,"beta-model-fits.csv",row.names=FALSE,na="")
print(results[,c("model","upper_cm","alpha","beta","fitted_mean_cm","fitted_sd_cm","AIC","delta_AIC","KS_distance")],row.names=FALSE,digits=6)

# Graphics. Use an explicit graphics device on macOS and Linux/Windows.
dir.create("figures",showWarnings=FALSE)
start <- function(name,w=1500,h=900) {
  png(file.path("figures",name),width=w,height=h,res=160,type=if(Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo")
  par(mar=c(4.5,4.7,1.2,1),mgp=c(2.7,.8,0),las=1,col.axis="#333333",col.lab="#222222",family="sans")
}
# Best illustrative beta by likelihood and fitted truncated-normal baseline.
best <- betas[which.min(betas$AIC),]
U <- best$upper_cm
beta_density <- function(v,r) ifelse(v>=0 & v<=r$upper_cm,dbeta(v/r$upper_cm,r$alpha,r$beta)/r$upper_cm,0)
tn_density <- function(v) ifelse(v>=0,dnorm(v,mt,st)/(1-ct),0)
start("beta-density.png")
hist(x,breaks=seq(0,65,5),probability=TRUE,col="#dedede",border="white",main="",xlab="Diameter at breast height (cm)",ylab="Probability density",xlim=c(0,75),ylim=c(0,.047))
grid <- seq(0,75,length.out=1000)
lines(grid,beta_density(grid,best),col="#222222",lwd=2.4)
lines(grid,tn_density(grid),col="#555555",lwd=2.4,lty=2)
abline(v=U,lty=3,lwd=1.3,col="#555555")
legend("topright",c(sprintf("Scaled beta (U = %g cm)",U),"Left-truncated normal","Beta upper bound"),col=c("#222222","#555555","#555555"),lty=c(1,2,3),lwd=c(2.4,2.4,1.3),bty="o",box.lty=0,bg="white",cex=.8)
dev.off()

start("beta-qq.png",w=1500,h=1000)
par(mfrow=c(1,2),mar=c(4.5,4.5,2.5,.7),mgp=c(2.7,.8,0))
for (j in 1:2) {
  q <- if (j==1) U*qbeta(p,best$alpha,best$beta) else qnorm(ct+p*(1-ct),mt,st)
  plot(q,z,pch=16,cex=.46,col=adjustcolor("#333333",alpha.f=.6),xlim=c(0,70),ylim=c(0,70),xlab="Fitted quantiles (cm)",ylab="Observed quantiles (cm)",main=if(j==1) paste0("Scaled beta (U = ",U," cm)") else "Left-truncated normal",cex.main=.9,font.main=1)
  abline(0,1,col="#555555",lty=2,lwd=1.5)
}
dev.off()

start("beta-bound-sensitivity.png")
plot(betas$upper_cm,betas$delta_AIC,type="b",pch=19,lwd=2,col="#333333",xlab="Assumed upper DBH bound U (cm)",ylab="AIC difference from best model",ylim=c(0,max(betas$delta_AIC)*1.1),main="",xaxt="n")
axis(1,at=bounds)
abline(h=0,lty=2,col="#777777")
text(betas$upper_cm,betas$delta_AIC,labels=sprintf("%.1f",betas$delta_AIC),pos=3,cex=.8)
dev.off()
