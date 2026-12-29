# STOAT: generate a complete artificial forest before sampling it.
# Base R. Source this file to use the functions without writing files;
# run Rscript generate-artificial-population.R to reproduce the demonstration.

make_forest <- function(n_plots=500L, mean_dbh=30, sd_dbh=10, trees_per_plot=20,
                        distribution=c('gamma','weibull','lognormal','positive_normal','beta','mixture'),
                        plot_cv=0, upper_bound=NULL, seed=20261229L) {
  distribution <- match.arg(distribution)
  stopifnot(n_plots>0,mean_dbh>0,sd_dbh>0,trees_per_plot>0,plot_cv>=0)
  if(distribution=='beta' && plot_cv>0) stop('Multiplicative plot effects would violate the fixed beta bound.')
  set.seed(seed)
  # The complete plot frame is generated even if a plot contains zero trees.
  frame <- data.frame(plot_id=sprintf('P%04d',seq_len(n_plots)),true_tree_count=rpois(n_plots,trees_per_plot))
  N <- sum(frame$true_tree_count)
  # Positive independent tree-level generators: mean and SD are the targets
  # before any plot multiplier, except positive_normal (latent normal inputs)
  # and mixture (illustrative component centres and spreads).
  x <- switch(distribution,
    gamma=rgamma(N,shape=(mean_dbh/sd_dbh)^2,scale=sd_dbh^2/mean_dbh),
    lognormal={v<-log1p((sd_dbh/mean_dbh)^2); rlnorm(N,log(mean_dbh)-v/2,sqrt(v))},
    weibull={cv2<-(sd_dbh/mean_dbh)^2; root<-uniroot(function(k) exp(lgamma(1+2/k)-2*lgamma(1+1/k))-1-cv2,c(.15,100));k<-root$root;rweibull(N,k,mean_dbh/gamma(1+1/k))},
    positive_normal={p0<-pnorm(0,mean_dbh,sd_dbh);qnorm(runif(N,p0,1),mean_dbh,sd_dbh)},
    beta={if(is.null(upper_bound)||upper_bound<=mean_dbh)stop('Supply an upper bound exceeding the mean.')
      m<-mean_dbh/upper_bound;v<-(sd_dbh/upper_bound)^2;k<-m*(1-m)/v-1;if(k<=0)stop('Mean and variance incompatible with this beta support.');upper_bound*rbeta(N,m*k,(1-m)*k)},
    mixture={# Two gamma cohorts, deliberately not forced to the input marginal moments.
      small<-rbinom(N,1,.4)==1;v<-numeric(N);v[small]<-rgamma(sum(small),shape=9,scale=mean_dbh*.5/9);v[!small]<-rgamma(sum(!small),shape=16,scale=mean_dbh*1.3/16);v})
  # Lognormal multiplicative plot effect has E[multiplier]=1 and SD=plot_cv.
  # It induces within-plot correlation and increases marginal DBH variance.
  vplot <- log1p(plot_cv^2)
  frame$plot_multiplier <- if(plot_cv==0) rep(1,n_plots) else rlnorm(n_plots,-vplot/2,sqrt(vplot))
  trees <- data.frame(plot_id=rep(frame$plot_id,frame$true_tree_count), tree_id=sequence(frame$true_tree_count),
                      dbh_cm=x*rep(frame$plot_multiplier,frame$true_tree_count))
  stopifnot(all(trees$dbh_cm>0))
  list(frame=frame,trees=trees,design=list(distribution=distribution,mean_dbh=mean_dbh,sd_dbh=sd_dbh,plot_cv=plot_cv,trees_per_plot=trees_per_plot,upper_bound=upper_bound,seed=seed))
}

sample_inventory <- function(forest,n_plots=50L,threshold=9.1,seed=20261230L) {
  stopifnot(n_plots>0,n_plots<=nrow(forest$frame),threshold>=0)
  set.seed(seed)
  ids <- sample(forest$frame$plot_id,n_plots,replace=FALSE)
  census_selected <- forest$trees[forest$trees$plot_id %in% ids,,drop=FALSE]
  measured <- census_selected[census_selected$dbh_cm>=threshold,,drop=FALSE]
  # Retain selected plot IDs even if a plot has no eligible trees.
  nmeas <- tabulate(match(measured$plot_id,ids),nbins=length(ids))
  sample_frame <- data.frame(plot_id=ids,measured_tree_count=nmeas,inclusion_probability=n_plots/nrow(forest$frame))
  list(sample_frame=sample_frame,measured_trees=measured,selected_census_validation=census_selected)
}

if(sys.nframe()==0L) {
  # Demonstration: 500 fixed artificial plots, correlated gamma diameters,
  # simple random sample of 50 distinct plots, measured at >=9.1 cm.
  forest <- make_forest(n_plots=500,distribution='gamma',plot_cv=.15,seed=20261229)
  inventory <- sample_inventory(forest,n_plots=50,threshold=9.1,seed=20261230)
  write.csv(forest$frame,'demo-artificial-plot-frame.csv',row.names=FALSE)
  write.csv(forest$trees,'demo-artificial-census.csv',row.names=FALSE)
  write.csv(inventory$sample_frame,'demo-inventory-plot-frame.csv',row.names=FALSE)
  write.csv(inventory$measured_trees,'demo-inventory-measurements.csv',row.names=FALSE)
  cat(sprintf('Full forest: %d plots, %d trees; sample: %d plots, %d measured trees, %d hidden trees in selected plots.\n',nrow(forest$frame),nrow(forest$trees),nrow(inventory$sample_frame),nrow(inventory$measured_trees),nrow(inventory$selected_census_validation)-nrow(inventory$measured_trees)))
  cat(sprintf('Full forest empirical mean DBH %.3f cm and SD %.3f cm.\n',mean(forest$trees$dbh_cm),sd(forest$trees$dbh_cm)))
}
