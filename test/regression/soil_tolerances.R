#!/usr/bin/env Rscript
# Rscript test/regression/soil_tolerances.R OUTPUT --exe bin/tests/soil_precision [--quick]
args <- commandArgs(TRUE)
quick <- length(args)==4
stopifnot(length(args) %in% 3:4,args[2]=="--exe",!quick || args[4]=="--quick")
exe <- normalizePath(args[3],mustWork=TRUE)
out <- if(quick) tempfile("tolerances-",tmpdir=dirname(args[1])) else args[1]
if(!dir.create(out,recursive=TRUE))stop("Choose a new output directory")
setwd(out)
cat("Results in",getwd(),"\n")
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1")
options(digits=17)
saveTable <- function(x,name)write.csv(x,paste0(name,".csv"),row.names=FALSE)
writeLines(c(exe,tools::md5sum(exe),capture.output(sessionInfo())),"environment.txt")

# Same forcing, parameters and Jacobian choices as the original storm experiments.
# Replay starts at the end of day 13 of fractional_VIC, CV-A at rtol 1e-4.
storm <- rep(c(0,20,100,500,200,rep(0,5)),3)
u <- 1/sqrt(pi)
M <- exp(1.5)*(1+2*sqrt(pi)*u*exp(u*u)*pnorm(sqrt(2)*u))
cases <- data.frame(case=c("replay","fractional_VIC","low_VIC","VIC","PRMS","TOPMODEL"),
  surface=c(1,1,1,1,2,3),start=c(13,rep(0,5)),days=c(1,rep(30,5)),
  s1=c(185.03170768690765,rep(180,5)),s2=c(298.04538271864760,rep(200,5)),
  b=c(.25,.25,.001,1,1,1),lambda=c(5,5,7,5,5,5),c12=c(1.5,1.5,1,1.5,1.5,1.5),
  q0=c(.5,.5,.5,rep(100/M^2,3)),n=c(2,2,1.1,2,2,2))
# Same interval, with the day-13 endpoint from the macOS arm64 run.
cases <- rbind(cases,transform(cases[1,],case="replay_mac",s1=185.03159638883034,s2=298.04505324986951))
all_cases <- cases
coef <- if(quick)c(.1,1e-5) else 10^-(1:6)
rel <- if(quick)c(1e-4,1e-8) else 10^-c(4,6,8)
grid <- expand.grid(nonlinCoef=coef,rtol=rel,qrtol=rel)
# Repeat with fixed absolute scales, then isolate each absolute tolerance at 1e-4.
fixed <- transform(grid,atol=1e-10,qatol=1e-10)
loose <- .01*1e-4
cross <- expand.grid(nonlinCoef=coef,rtol=1e-4,qrtol=1e-4,atol=c(loose,1e-10),qatol=c(loose,1e-10))
grid <- unique(rbind(transform(grid,atol=.01*rtol,qatol=.01*qrtol),fixed,cross))
grid$reference <- FALSE
refs <- data.frame(nonlinCoef=.1,rtol=c(1e-11,1e-12),qrtol=c(1e-11,1e-12),
                   atol=c(1e-13,1e-14),qatol=c(1e-13,1e-14),reference=TRUE)
if(quick) {
  cases <- subset(cases,case %in% c("replay","replay_mac","PRMS","TOPMODEL"))
  grid <- subset(grid,rtol==1e-8 & qrtol==1e-8 | rtol!=qrtol | (atol==loose & qatol==loose))
}
plan <- merge(merge(cases,rbind(grid,refs),by=NULL),data.frame(method=c("CV-N","CV-A")),by=NULL)
# Exercise the production settings on all seven cases even in the quick test.
# Keep deliberately coarse stress configurations out of the extra quick cases.
if(quick) {
  production <- expand.grid(nonlinCoef=1e-6,rtol=1e-6,qrtol=1e-6,atol=1e-8,qatol=1e-8,
                            reference=FALSE,method=c("CV-N","CV-A"))
  missing <- subset(all_cases,!case %in% cases$case)
  plan <- rbind(plan,merge(all_cases,production,by=NULL),
                merge(missing,merge(refs,data.frame(method=c("CV-N","CV-A")),by=NULL),by=NULL))
  cases <- all_cases
}
set.seed(314)
plan <- plan[sample(nrow(plan)),]
plan$id <- seq_len(nrow(plan))
saveTable(plan,"experiments")
input <- file("plan.txt","w")
for(i in plan$id) {
  h <- plan[i,]
  cat(i,h$days,h$surface,h$method,if(quick)1 else 5,1,1e-12,h$rtol,h$atol,
      h$s1,h$s2,h$b,if(h$case=="low_VIC").1 else .4,h$lambda,10,h$c12,h$q0,h$n,"\n",file=input)
  cat(h$qrtol,h$qatol,h$nonlinCoef,h$start,"\n",file=input)
  writeLines(paste(storm[h$start+seq_len(h$days)],5),input)
}
close(input)
cat(nrow(plan),"CVODES configurations\n")
status <- system2(exe,"--tolerances",stdin="plan.txt",stdout="benchmark.log",stderr="benchmark.err")
if(status!=0)stop("Benchmark failed. Inspect benchmark.err")

daily <- read.csv("daily.csv")
fail <- read.csv("solver_failures.csv")
clock <- read.csv("timing.csv")
stopifnot(all(is.finite(as.matrix(daily))),!any(fail$id %in% daily$id),
          setequal(plan$id,c(fail$id,daily$id)),!any(plan$reference[fail$id]))
runs <- split(daily,daily$id)
times <- split(clock$seconds,clock$id)
getRun <- function(id)runs[[as.character(id)]]
vars <- c("s1","s2","qs","of","perc","evap","base","runoff")
work <- c("steps","physics","newton","errors","quad_errors","nonlinear_failures","retry")
metrics <- list()
for(key in cases$case) {
  h <- subset(plan,case==key)
  ref <- getRun(h$id[h$reference & h$method=="CV-A" & h$rtol==1e-12])
  movement <- max(sapply(h$id[h$reference],function(id)
    max(abs(as.matrix(getRun(id)[vars])-as.matrix(ref[vars])))))
  if(movement>1e-5)stop("Unresolved reference for ",key)
  for(i in setdiff(h$id,fail$id)) {
    z <- plan[i,]
    d <- getRun(i)
    t <- times[[as.character(i)]]
    stopifnot(identical(d$day,seq_len(z$days)),length(t)==if(quick)1 else 5,
              all(d$steps>0),all(d$s1>=0 & d$s1<=200 & d$s2>=0),
              all(d$analytic==if(z$method=="CV-A")d$jac else 0))
    p <- storm[z$start+d$day]
    upper <- diff(c(z$s1,d$s1))-p+d$qs+d$of+d$perc+d$evap
    lower <- diff(c(z$s2,d$s2))-d$perc+d$base
    peak <- max(abs(upper),abs(lower),abs(upper+lower))
    delta <- as.matrix(d[vars])-as.matrix(ref[vars])
    metrics[[as.character(i)]] <- data.frame(id=i,peak,upper=sum(upper),lower=sum(lower),
      combined=sum(upper+lower),max_cumulative=max(abs(cumsum(upper)),abs(cumsum(lower)),abs(cumsum(upper+lower))),
      runoff_rmse=sqrt(mean(delta[,"runoff"]^2)),state_max=max(abs(delta[,1:2])),
      qs=sum(d$qs),qs_error=sum(delta[,"qs"]),reference_shift=movement,
      as.list(colSums(d[work])),max_steps=max(d$steps),median_s=median(t),iqr_s=IQR(t))
  }
}
results <- merge(merge(plan,do.call(rbind,metrics),all.x=TRUE),fail,by="id",all.x=TRUE)
results$status <- with(results,ifelse(!is.na(message),"solver failure",
                       ifelse(peak>1e-3,"balance warning","completed")))
saveTable(results,"summary")
print(table(results$case,results$status))
# Matched absolute scales follow the original experiment. Report separate sweeps
# holding both absolute tolerances fixed and varying just the absolute scales.
scaled <- subset(results,!reference & atol==.01*rtol & qatol==.01*qrtol)
saveTable(subset(results,startsWith(case,"replay")),"replay")
saveTable(subset(scaled,rtol==qrtol),"nonlinear")
saveTable(subset(results,!reference & atol==1e-10 & qatol==1e-10),"relative")
saveTable(subset(results,!reference & rtol==1e-4 & qrtol==1e-4),"absolute")
example <- subset(scaled,startsWith(case,"replay") & method=="CV-A" & rtol==1e-4 & qrtol==1e-4)
print(example[order(example$case,-example$nonlinCoef),c("case","nonlinCoef","upper","qs","steps","physics","status")],digits=6)
# Check production tolerances separately from the historical tight baseline.
production_runs <- subset(scaled,nonlinCoef==1e-6 & rtol==1e-6 & qrtol==1e-6)
stopifnot(nrow(production_runs)==14L,all(production_runs$status=="completed"),
          max(production_runs$runoff_rmse)<1e-3)
# The historical baseline excludes the two extreme VIC variants.
baseline <- subset(scaled,nonlinCoef==.1 & rtol==1e-8 & qrtol==1e-8 &
                          case %in% c("replay","replay_mac","VIC","PRMS","TOPMODEL"))
stopifnot(nrow(baseline)==if(quick)8 else 10,all(baseline$status=="completed"),
          max(baseline$runoff_rmse)<.001)
if(quick) {
  # Check that both controls change the integration, without prescribing step counts.
  trial <- subset(results,case=="replay" & method=="CV-A" & rtol==1e-8 & atol==1e-10 & qatol==1e-10)
  stopifnot(!nrow(fail),length(unique(trial$physics[trial$qrtol==1e-8]))>1,
            length(unique(trial$physics[trial$nonlinCoef==.1]))>1)
  cat("soil_tolerances PASS\n")
  quit(status=0)
}

# One page per case and Jacobian. Ratios are only compared within a case.
pdf("nonlinear.pdf",width=10,height=6.5,pointsize=11,useDingbats=FALSE)
ink <- "#16334B"
colors <- c("#BC4B25","#157A70","#3355A1")
par(mfrow=c(2,2),oma=c(1,1,3,1),mar=c(4,5,2,1),mgp=c(2.6,.7,0),las=1,bty="l",
    col.axis=ink,col.lab=ink,col.main=ink)
for(key in cases$case)for(m in c("CV-N","CV-A")) {
  d <- subset(scaled,case==key & method==m & rtol==qrtol)
  for(v in c("peak","runoff_rmse","physics","median_s")) {
    y <- d[[v]]
    lim <- range(c(y[is.finite(y) & y>0],if(v=="peak")1e-3))
    plot(1:6,rep(NA_real_,6),log="y",ylim=lim,xaxt="n",xlab="Nonlinear convergence coefficient",
         ylab=switch(v,peak="Peak balance residual (mm)",runoff_rmse="Runoff RMSE (mm)",
                     physics="Physics evaluations",median_s="Median elapsed time (s)"))
    axis(1,1:6,parse(text=paste0("10^-",1:6)))
    if(v=="peak")abline(h=1e-3,lty=2,col="grey55")
    for(k in seq_along(rel)) {
      a <- d[d$rtol==rel[k],]
      a <- a[order(-a$nonlinCoef),]
      lines(-log10(a$nonlinCoef),a[[v]],type="b",pch=15+k,col=colors[k],lwd=1.5)
    }
  }
  mtext(paste(key,m," |  Matched relative tolerances"),side=3,outer=TRUE,adj=0,line=1,col=ink,font=2)
  for(k in seq_along(rel))mtext(sprintf("%.0e",rel[k]),side=3,outer=TRUE,
                                adj=.65+.15*(k-1),line=1,col=colors[k],font=2)
  mtext("Absolute tolerances equal 0.01 times the relative tolerance in mm. Missing points indicate failures.",
        side=1,outer=TRUE,adj=0,cex=.8)
}
dev.off()

pdf("relative.pdf",width=10,height=7,pointsize=11,useDingbats=FALSE)
par(mfrow=c(2,3),oma=c(3,2,3,1),mar=c(3.6,3.8,2,1),mgp=c(2.4,.6,0),las=1)
for(key in cases$case)for(m in c("CV-N","CV-A")) {
  for(k in coef) {
    d <- subset(results,case==key & method==m & nonlinCoef==k & atol==1e-10 & qatol==1e-10)
    plot(1:3,1:3,xlim=c(.5,3.5),ylim=c(.5,3.5),xaxs="i",yaxs="i",type="n",axes=FALSE,
         main=paste("Coefficient",sprintf("%.0e",k)),xlab="State rtol",ylab="Quadrature rtol")
    axis(1,1:3,labels=sprintf("%.0e",rel),tick=FALSE)
    axis(2,1:3,labels=sprintf("%.0e",rel),tick=FALSE)
    x <- match(d$rtol,rel)
    y <- match(d$qrtol,rel)
    fill <- ifelse(is.na(d$peak),"#D2D5DB",ifelse(d$peak>1e-3,"#F5C8B4","#C4E7DE"))
    rect(x-.5,y-.5,x+.5,y+.5,col=fill,border="white")
    text(x,y,ifelse(is.na(d$peak),"Failed",sprintf("%.1e",d$peak)),col=ink)
  }
  mtext(paste(key,m," |  Peak daily balance residual (mm)"),side=3,outer=TRUE,adj=0,line=1,col=ink,font=2)
  mtext("Both absolute tolerances fixed at 1e-10 mm. Orange cells exceed 0.001 mm.",side=1,outer=TRUE,adj=0)
}
dev.off()
cat("Sweep complete. Review summary.csv and solver_failures.csv.\n")
