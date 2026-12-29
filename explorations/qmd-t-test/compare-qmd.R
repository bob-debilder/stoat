# STOAT: compare quadratic mean diameter (QMD) at the plot level.
# Run from this directory: Rscript compare-qmd.R [population1.csv population2.csv]
# Base R only. The original observations are reused without resampling.
args <- commandArgs(trailingOnly=TRUE)
input1 <- if(length(args)>=1) args[1] else if(file.exists('dbh-tree-data.csv')) 'dbh-tree-data.csv' else '../normal-dbh/dbh-tree-data.csv'
input2 <- if(length(args)>=2) args[2] else if(file.exists('dbh-tree-data-2.csv')) 'dbh-tree-data-2.csv' else '../normal-dbh/population-2/dbh-tree-data-2.csv'
plot_qmd <- function(file,population) {
  d <- read.csv(file)
  stopifnot(all(is.finite(d$dbh_cm)),all(d$dbh_cm>=0),!anyDuplicated(d[c('plot_id','tree_id')]))
  plots <- split(d$dbh_cm,d$plot_id)
  stopifnot(length(plots)==50L)
  data.frame(population=population,plot_id=names(plots),retained_trees=lengths(plots),
             qmd_cm=vapply(plots,function(x)sqrt(mean(x^2)),numeric(1)),row.names=NULL)
}
a <- plot_qmd(input1,1L); b <- plot_qmd(input2,2L)
q1 <- a$qmd_cm; q2 <- b$qmd_cm
write.csv(rbind(a,b),'plot-qmd.csv',row.names=FALSE)
summarize <- function(q,population) {
  s <- sd(q); n <- length(q); se <- s/sqrt(n); ci <- mean(q)+c(-1,1)*qt(.975,n-1)*se
  data.frame(population=population,plots=n,mean_qmd_cm=mean(q),sd_qmd_cm=s,mean_se_cm=se,mean_ci_lower_cm=ci[1],mean_ci_upper_cm=ci[2],minimum_cm=min(q),maximum_cm=max(q))
}
summaries <- rbind(summarize(q1,1L),summarize(q2,2L))
write.csv(summaries,'qmd-population-summary.csv',row.names=FALSE)
test <- t.test(q1,q2,alternative='two.sided',var.equal=FALSE,conf.level=.95)
result <- data.frame(test='Welch two-sample t-test',comparison='Population 1 - Population 2',mean_difference_cm=mean(q1)-mean(q2),standard_error_cm=unname(test$stderr),t_statistic=unname(test$statistic),degrees_of_freedom=unname(test$parameter),p_value=test$p.value,confidence_level=.95,ci_lower_cm=test$conf.int[1],ci_upper_cm=test$conf.int[2])
write.csv(result,'qmd-t-test.csv',row.names=FALSE)
print(summaries);print(test);cat(sprintf('Exact computed p-value: %.8g\n',test$p.value))

# Scatter/box display: each circle is one plot; diamonds and bars are the
# estimated group means and separate pointwise 95% t confidence intervals.
dir.create('figures',showWarnings=FALSE)
png('figures/plot-qmd-comparison.png',width=1500,height=900,res=160,type=if(Sys.info()[['sysname']]=='Darwin') 'quartz' else 'cairo')
par(mar=c(5.2,4.7,1.2,1),mgp=c(2.7,.8,0),las=1,col.axis='#333333',col.lab='#222222',family='sans')
boxplot(q1,q2,names=c('Population 1','Population 2'),xlim=c(.45,2.85),ylim=c(19,39),outline=FALSE,boxwex=.27,col='#e5e5e5',border='#555555',ylab='Quadratic mean diameter (cm)',xlab='',main='')
# Reproducible jitter used only for visualization; it does not alter QMD.
set.seed(20261229)
for(i in 1:2) {
  q <- if(i==1) q1 else q2
  points(i+runif(length(q),-.12,.12),q,pch=16,cex=.68,col=adjustcolor('#333333',alpha.f=.52))
  r <- summaries[i,]; pos <- i+.25
  arrows(pos,r$mean_ci_lower_cm,pos,r$mean_ci_upper_cm,angle=90,code=3,length=.07,lwd=2,col='#222222')
  points(pos,r$mean_qmd_cm,pch=23,bg='white',col='#222222',cex=1.25,lwd=1.7)
  text(pos+.09,r$mean_qmd_cm,sprintf('%.2f',r$mean_qmd_cm),pos=4,cex=.85)
}
legend('topright',c('Individual plots','Group mean and 95% CI'),pch=c(16,23),pt.bg=c(NA,'white'),col='#333333',bty='n',cex=.85)
dev.off()

# Illustrative beta regression on PLOT QMD, not on individual tree diameter.
# A common fixed scale U is required. Group-specific precision is free in
# both models; only equality of the means is tested (one restriction).
qmd <- rbind(a,b); x <- qmd$qmd_cm; g <- qmd$population
fit_beta_lrt <- function(U) {
  stopifnot(all(x>0),max(x)<U)
  y <- x/U; m <- tapply(y,g,mean); v <- tapply(y,g,var)
  phi <- m*(1-m)/v-1
  stopifnot(all(phi>0))
  alternative <- optim(c(qlogis(m),log(phi)),function(t) {
    mu <- plogis(t[1:2])[g]; ph <- exp(t[3:4])[g]
    -sum(dbeta(y,mu*ph,(1-mu)*ph,log=TRUE)-log(U))
  },method='BFGS',control=list(reltol=1e-12,maxit=1000))
  null <- optim(c(qlogis(mean(y)),log(phi)),function(t) {
    mu <- plogis(t[1]); ph <- exp(t[2:3])[g]
    -sum(dbeta(y,mu*ph,(1-mu)*ph,log=TRUE)-log(U))
  },method='BFGS',control=list(reltol=1e-12,maxit=1000))
  stopifnot(null$convergence==0,alternative$convergence==0)
  lr <- 2*(null$value-alternative$value)
  data.frame(upper_cm=U,mean1_cm=U*plogis(alternative$par[1]),mean2_cm=U*plogis(alternative$par[2]),
             precision1=exp(alternative$par[3]),precision2=exp(alternative$par[4]),
             null_log_likelihood=-null$value,alternative_log_likelihood=-alternative$value,
             LR=lr,df=1L,p_value=pchisq(lr,1,lower.tail=FALSE))
}
beta_results <- do.call(rbind,lapply(c(45,65,100),fit_beta_lrt))
write.csv(beta_results,'qmd-beta-likelihood-ratio.csv',row.names=FALSE)
print(beta_results)
