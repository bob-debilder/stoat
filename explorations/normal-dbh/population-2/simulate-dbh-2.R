# STOAT: independent second forest DBH sample.
# Run in this directory: Rscript simulate-dbh-2.R
# Base R only. Population parameters: mean 25 cm, SD 8 cm.
set.seed(20261230)
plots <- sprintf("P%02d", seq_len(50))
n <- rpois(50, lambda=20)
raw <- data.frame(plot_id=rep(plots,n), tree_id=sequence(n),
                  dbh_cm=rnorm(sum(n),mean=25,sd=8))
negative <- raw$dbh_cm < 0
removed <- tabulate(match(raw$plot_id[negative],plots),nbins=50)
retained <- raw[!negative,,drop=FALSE]
rm(raw,negative)
plot_summary <- do.call(rbind,lapply(seq_along(plots),function(i) {
  x <- retained$dbh_cm[retained$plot_id==plots[i]]
  data.frame(plot_id=plots[i],candidate_trees=n[i],deleted_negative=removed[i],
             retained_trees=length(x),mean_dbh_cm=if(length(x)) mean(x) else NA_real_,
             sd_dbh_cm=if(length(x)>1) sd(x) else NA_real_)
}))
stopifnot(nrow(plot_summary)==50,all(retained$dbh_cm>=0),nrow(retained)==sum(n)-sum(removed))
write.csv(retained,'dbh-tree-data-2.csv',row.names=FALSE)
write.csv(plot_summary,'dbh-plot-summary-2.csv',row.names=FALSE,na='')
x <- retained$dbh_cm
cat(sprintf('Candidate trees: %d; deleted: %d; retained: %d\n',sum(n),sum(removed),length(x)))
cat(sprintf('Sample mean: %.4f cm; sample SD: %.4f cm; range: %.4f–%.4f cm\n',mean(x),sd(x),min(x),max(x)))
cat(sprintf('Retained trees per plot: %.2f (range %d–%d)\n',mean(plot_summary$retained_trees),min(plot_summary$retained_trees),max(plot_summary$retained_trees)))
cat('Plots with deletions:',paste(plots[removed>0],collapse=', '),'\n')
png('dbh-histogram-2.png',width=1500,height=900,res=160,type=if(Sys.info()[['sysname']]=='Darwin') 'quartz' else 'cairo')
par(mar=c(4.5,4.7,1.2,1),mgp=c(2.7,.8,0),las=1,col.axis='#333333',col.lab='#222222',family='sans')
hist(x,breaks=seq(0,65,5),probability=TRUE,col='#dadada',border='white',main='',xlab='Diameter at breast height (cm)',ylab='Probability density',xlim=c(-10,70),ylim=c(0,.06))
curve(dnorm(x,25,8),from=-10,to=70,add=TRUE,col='#222222',lwd=2.6)
abline(v=0,lty=3,col='#666666',lwd=1.2)
abline(v=mean(x),lty=2,lwd=1.6,col='#555555')
legend('topright',legend=c('Retained DBH','Generating normal','Sample mean'),fill=c('#dadada',NA,NA),border=c(NA,NA,NA),lty=c(NA,1,2),lwd=c(NA,2.6,1.6),col=c('#dadada','#222222','#555555'),bty='n',cex=.8)
dev.off()
