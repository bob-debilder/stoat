// Reproducible, dependency-free simulation and Welch inference for STOAT.
export const defaults = Object.freeze({mean1:30,sd1:10,mean2:29,sd2:8,plots:50,trees:20,threshold:9.1,seed:20261229});
function mix(seed, group, plot, stream) {
  let a=(seed ^ Math.imul(group,0x9e3779b9) ^ Math.imul(plot,0x85ebca6b) ^ Math.imul(stream,0xc2b2ae35))>>>0;
  a=Math.imul(a^(a>>>16),0x7feb352d);a=Math.imul(a^(a>>>15),0x846ca68b);return (a^(a>>>16))>>>0;
}
function rng(seed) {
  let s=seed>>>0;
  return () => {s=(s+0x6d2b79f5)>>>0;let t=s;t=Math.imul(t^(t>>>15),t|1); t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296;};
}
function poisson(lambda,random){let k=0,p=1,limit=Math.exp(-lambda);do{k++;p*=random();}while(p>limit);return k-1;}
function standardNormal(random){return Math.sqrt(-2*Math.log(Math.max(Number.MIN_VALUE,random())))*Math.cos(2*Math.PI*random());}
export function summarize(values){const n=values.length;if(!n)return {n:0,mean:null,sd:null,min:null,max:null};let sum=0,min=Infinity,max=-Infinity;for(const v of values){sum+=v;min=Math.min(min,v);max=Math.max(max,v);}const mean=sum/n;let ss=0;for(const v of values)ss+=(v-mean)**2;return {n,mean,sd:n>1?Math.sqrt(ss/(n-1)):null,min,max};}
export function simulatePopulation(settings,group){
  const mean=settings['mean'+group],sd=settings['sd'+group],plots=[],observed=[];
  let candidates=0,negative=0,hidden=0,fullCount=0;
  for(let i=1;i<=settings.plots;i++){
    const count=poisson(settings.trees,rng(mix(settings.seed,group,i,1)));
    const draw=rng(mix(settings.seed,group,i,2));let sq=0,measured=0,positive=0,below=0,neg=0;
    candidates+=count;
    for(let j=1;j<=count;j++){
      const dbh=mean+sd*standardNormal(draw);
      if(dbh<0){negative++;neg++;continue;}
      fullCount++;positive++;
      if(dbh<settings.threshold){hidden++;below++;continue;}
      observed.push({population:group,plot:i,tree:j,dbh});sq+=dbh*dbh;measured++;
    }
    plots.push({population:group,plot:i,candidates:count,negative:neg,positive,hidden:below,measured,qmd:measured?Math.sqrt(sq/measured):null});
  }
  const measured=observed.map(r=>r.dbh), qmds=plots.filter(p=>p.qmd!==null).map(p=>p.qmd);
  return {group,candidates,negative,hidden,fullCount,observed,plots,measured,qmds,dbhStats:summarize(measured),qmdStats:summarize(qmds)};
}
// Lanczos log-gamma and continued fraction for regularized incomplete beta.
// Used for exact Student-t tail probabilities under the Welch--Satterthwaite approximation.
function logGamma(z){const c=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);z--;let x=.9999999999998099;for(let i=0;i<c.length;i++)x+=c[i]/(z+i+1);const t=z+c.length-.5;return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(x);}
function betaCF(a,b,x){const tiny=1e-300;let qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;if(Math.abs(d)<tiny)d=tiny;d=1/d;let h=d;
  for(let m=1;m<=400;m++){let m2=2*m,aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(Math.abs(d)<tiny)d=tiny;c=1+aa/c;if(Math.abs(c)<tiny)c=tiny;d=1/d;h*=d*c;aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(Math.abs(d)<tiny)d=tiny;c=1+aa/c;if(Math.abs(c)<tiny)c=tiny;d=1/d;const delta=d*c;h*=delta;if(Math.abs(delta-1)<3e-14)break;}return h;}
function incompleteBeta(x,a,b){if(x<=0)return 0;if(x>=1)return 1;const k=Math.exp(logGamma(a+b)-logGamma(a)-logGamma(b)+a*Math.log(x)+b*Math.log1p(-x));const v=x<(a+1)/(a+b+2)?k*betaCF(a,b,x)/a:1-k*betaCF(b,a,1-x)/b;return Math.min(1,Math.max(0,v));}
export function twoSidedT(t,df){if(!Number.isFinite(df)||df<=0)return null;if(!Number.isFinite(t))return 0;return incompleteBeta(df/(df+t*t),df/2,.5);}
function tCritical(df){let lo=0,hi=2;while(twoSidedT(hi,df)>.05&&hi<1e5)hi*=2;for(let i=0;i<60;i++){let m=(lo+hi)/2;if(twoSidedT(m,df)>.05)lo=m;else hi=m;}return (lo+hi)/2;}
export function welch(a,b){const A=summarize(a),B=summarize(b);if(A.n<2||B.n<2)return null;const v1=A.sd**2/A.n,v2=B.sd**2/B.n,variance=v1+v2;if(!(variance>0))return null;const df=variance**2/(v1*v1/(A.n-1)+v2*v2/(B.n-1));const se=Math.sqrt(variance),diff=A.mean-B.mean,t=diff/se,p=twoSidedT(t,df),margin=tCritical(df)*se;return {diff,t,df,p,se,lower:diff-margin,upper:diff+margin};}
export function runSimulation(settings){const a=simulatePopulation(settings,1),b=simulatePopulation(settings,2);return {a,b,test:welch(a.qmds,b.qmds)};}
