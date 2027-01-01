#!/usr/bin/env Rscript
# Rscript test/regression/soil_precision.R OUTPUT --exe bin/tests/soil_precision [--quick]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
data_dir <- path(dirname(dirname(here)),"test",basin,"lumped")
args <- commandArgs(TRUE)
quick <- length(args)==4
stopifnot(length(args) %in% 3:4,args[2]=="--exe",!quick || args[4]=="--quick")
exe <- normalizePath(args[3],mustWork=TRUE)
fuse <- path(dirname(dirname(exe)),"fuse.exe")
out <- if(quick) tempfile("quick-",tmpdir=dirname(args[1])) else args[1]
if(!dir.create(out,recursive=TRUE))stop("Choose a new output directory")
setwd(out)
out <- getwd()
cat("Results in",out,"\n")
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
options(digits=17)
saveTable <- function(x,file) write.csv(x,paste0(file,".csv"),row.names=FALSE)
writeLines(c(exe,tools::md5sum(exe),capture.output(sessionInfo())), "environment.txt")
surfaces <- c("VIC","PRMS","TOPMODEL")
cv <- c("CV-N","CV-A","CV-NR","CV-AR")
methods <- c("IE",cv)

# Measure production defaults separately, including executable startup, snow and I/O.
# Use the same wet 90-day window of snow-adjusted field forcing in all soil runs.
field <- function() {
  on.exit(setwd(out))
  base <- json(path(here,"cases.json"))$field_power
  timings <- list()
  forcing <- NULL
  for(i in 1:3) for(backend in c("implicit_euler","cvodes")) {
    cfg <- base
    cfg$tuple <- sub("arno_x_vic",c("arno_x_vic","prms_varnt","tmdl_param")[i],base$tuple)
    w <- path(out,paste0("field_",i,"_",backend))
    dir.create(w)
    setwd(w)
    prepare(cfg,FALSE)
    ctl <- configure(cfg,FALSE)
    set_physics_mode(ctl,1L)
    writeLines(c(lines(ctl),"","[differentiable_solver]",sprintf('backend = "%s"',backend)),ctl)
    sec <- numeric(6)
    for(k in 1:6) {
      start <- proc.time()[3]
      status <- system2(fuse,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log")
      sec[k] <- proc.time()[3]-start
      log <- lines("log")
      if(status!=0 || !any(trimws(log)=="Done") || any(grepl("conservative fallback",log)))
        stop("Check field run in ",w)
    }
    v <- with_nc(one(w,"runs_def[.]nc$"),function(d)
      data.frame(time=getvar(d,"time"),rain=getvar(d,"eff_ppt"),pet=getvar(d,"pet")))
    if(is.null(forcing)) forcing <- v else stopifnot(identical(forcing,v))
    timings[[length(timings)+1]] <- data.frame(surface=surfaces[i],backend,days=nrow(v),
      median_s=median(sec[-1]),iqr_s=IQR(sec[-1]),rep=1:5,seconds=sec[-1])
  }
  setwd(out)
  saveTable(do.call(rbind,timings),"production_timing")
  ix <- which.max(stats::filter(forcing$rain,rep(1,90),sides=1))
  forcing[(ix-89):ix,]
}

storm <- rep(c(0,20,100,500,200,rep(0,5)),3)
scenarios <- list()
add <- function(label,i,p,e=0,x=c(180,200),b=1,a=.4,lambda=5,k=10,c12=1.5,q0=.5,n=2) {
  key <- paste(label,surfaces[i],sep="_")
  scenarios[[key]] <<- list(label=label,i=i,p=p,e=rep_len(e,length(p)),x=x,
                           par=c(b=b,a=a,lambda=lambda,k=k,c12=c12,q0=q0,n=n))
}
add("linear",1,c(0,5,40,100,10,0,0,80,rep(0,4)),x=c(45,180),c12=1,n=1,q0=4)
if(!quick) {
  observed <- field()
  saveTable(observed,"field_window")
}
for(i in 1:3) {
  # Same shifted Weibull moment as the derived baseflow experiment, n=2.
  u <- 1/sqrt(pi)
  M <- exp(1.5)*(1+2*sqrt(pi)*u*exp(u*u)*pnorm(sqrt(2)*u))
  q0 <- 100/M^2
  q <- .975
  g <- sqrt(q/q0)
  area <- c(q,.8*1.95/(1.95+sqrt(1.000004)+sqrt(.95^2+4e-6)),
            exp(-(max(0,2*log(M/g)-3)*sqrt(pi)/4)^2))[i]
  add("equilibrium",i,rep(q/((1-area)*if(i==1) 1 else .5),if(quick) 3 else 30),
      x=c(195,400*g),k=1,c12=1,q0=q0)
  add("storm",i,storm,5,q0=q0)
  if(!quick) {
    add("moderate",i,rep(5,15),2,x=c(100,200),c12=1)
    add("capacity",i,c(500,500,rep(0,6)),x=c(200,200),n=1.1)
    add("dry",i,c(rep(0,10),20,50,rep(0,8)),4,x=c(0,0),c12=3,n=4)
    add("field",i,observed$rain,observed$pet,x=c(100,200))
    add("low",i,storm,5,b=.001,a=.1,lambda=7,c12=1,n=1.1)
    add("high",i,storm,5,b=3,a=1,lambda=9,c12=3,n=4)
    if(i==1)add("fractional",i,storm,5,b=.25)
  }
}

steps <- if(quick) 2^(0:4) else 2^(0:10)
levels <- if(quick)c(8,11,12) else 4:12
ie <- expand.grid(substeps=steps,merit=c(1e-12,1e-22))
ie$method <- "IE"
ie$rtol <- ie$atol <- 0
bdf <- expand.grid(method=cv,rtol=10^-levels,stringsAsFactors=FALSE)
bdf$atol <- .01*bdf$rtol
bdf$substeps <- 1
bdf$merit <- 1e-12
grid <- rbind(ie,bdf)
plan <- do.call(rbind,lapply(names(scenarios),function(key) {
  z <- scenarios[[key]]
  data.frame(case=key,surface=surfaces[z$i],days=length(z$p),s10=z$x[1],s20=z$x[2],
             as.list(z$par),grid)
}))
# Shuffle in a reproducible order so thermal drift does not track refinement.
set.seed(314)
plan <- plan[sample(nrow(plan)),]
plan$id <- seq_len(nrow(plan))
saveTable(plan,"experiments")
input <- file("plan.txt","w")
for(j in plan$id) {
  h <- plan[j,]
  z <- scenarios[[h$case]]
  cat(j,length(z$p),z$i,h$method,if(quick)1 else 5,h$substeps,h$merit,h$rtol,h$atol,z$x,z$par,
      "\n",file=input)
  writeLines(sprintf("%.17g %.17g",z$p,z$e),input)
}
close(input)
cat(nrow(plan),"soil configurations\n")
status <- system2(exe,stdin="plan.txt",stdout="benchmark.log",stderr="benchmark.err")
if(status!=0)stop("Benchmark failed. Inspect benchmark.err")
daily <- read.csv("daily.csv")
fail <- read.csv("solver_failures.csv")
timing <- read.csv("timing.csv")
stopifnot(all(is.finite(as.matrix(daily))),all(daily$s1>=0 & daily$s1<=200 & daily$s2>=0),
          all(daily$area>=0 & daily$area<=1),all(daily$steps>0),
          setequal(c(unique(daily$id),fail$id),plan$id),!any(fail$id %in% daily$id))
runs <- split(daily,daily$id)
clock <- split(timing$seconds,timing$id)
vars <- words("s1 s2 area qs of perc evap base runoff")
counts <- words("steps rhs quad jac analytic retry newton errors quad_errors nonlinear_failures physics")
# Exact daily endpoints and integrated amounts for piecewise constant precipitation.
exact <- function(z) {
  s <- z$x[1]
  g <- z$x[2]
  k <- z$par[["k"]]/200
  b <- z$par[["q0"]]/400
  out <- matrix(0,length(z$p),length(vars),dimnames=list(NULL,vars))
  for(j in seq_along(z$p)) {
    p <- z$p[j]
    a <- k+p/200
    u <- p/a
    integral <- u+(s-u)*(-expm1(-a))/a
    s1 <- u+(s-u)*exp(-a)
    s2 <- g*exp(-b)+k*u*(-expm1(-b))/b+k*(s-u)*(exp(-a)-exp(-b))/(b-a)
    qs <- p*integral/200
    base <- k*integral+g-s2
    out[j,] <- c(s1,s2,s1/200,qs,0,k*integral,0,base,qs+base)
    s <- s1
    g <- s2
  }
  out
}

work <- balance <- errors <- list()
for(key in names(scenarios)) {
  z <- scenarios[[key]]
  h <- subset(plan,case==key & !id %in% fail$id)
  getRun <- function(id) as.matrix(runs[[as.character(id)]][vars])
  ids <- function(m) h$id[h$method==m & h$rtol==1e-12]
  if(any(lengths(lapply(cv,ids))!=1))stop("Missing tight run for ",key,". Inspect solver_failures.csv")
  ref <- getRun(ids("CV-AR"))
  sourceName <- "CV-AR 1e-12"
  if(z$label=="linear") {
    ref <- exact(z)
    sourceName <- "exact"
  }
  if(z$label=="equilibrium") {
    q <- .975
    of <- if(z$i==1)0 else q
    qs <- z$p[1]-q-of
    ref[,] <- rep(c(z$x,qs/z$p[1],qs,of,q,0,q,z$p[1]),each=nrow(ref))
    sourceName <- "exact"
  }
  rms <- function(x) sqrt(colMeans(x^2))
  shift <- rms(getRun(h$id[h$method=="CV-AR" & h$rtol==1e-11])-ref)
  for(id in h$id) {
    tag <- as.character(id)
    d <- runs[[tag]]
    v <- getRun(id)
    t <- clock[[tag]]
    m <- plan$method[id]
    stopifnot(identical(d$day,seq_along(z$p)),length(t)==if(quick)1 else 5,
      all(d$of>=-1e-8 & d$qs>=-1e-8),all(d$qs+d$of<=z$p+1e-6),
      all(d$physics>0),all(d$analytic==if(m %in% c("CV-N","CV-NR"))0 else d$jac))
    if(z$i==1)stopifnot(all(d$of==0))
    if(z$i!=1 && z$label=="storm")stopifnot(max(d$of)>0)
    if(m=="IE")stopifnot(all(d$steps==plan$substeps[id]))
    if(m %in% c("CV-A","CV-AR"))stopifnot(sum(d$analytic)>0)
    if(sourceName=="exact" && plan$rtol[id]==1e-12)stopifnot(max(abs(v-ref))<1e-7)
    if(z$label=="equilibrium")stopifnot(max(abs(v-ref))<1e-7)
    if(m %in% cv && plan$rtol[id]==1e-12)
      stopifnot(max(abs(v-getRun(ids("CV-AR"))))<1e-6)
    work[[tag]] <- data.frame(id,median_s=median(t),iqr_s=IQR(t),max_steps=max(d$steps),
                              as.list(colSums(d[counts])))
    upper <- diff(c(z$x[1],d$s1))-z$p+d$qs+d$of+d$perc+d$evap
    lower <- diff(c(z$x[2],d$s2))-d$perc+d$base
    balance[[tag]] <- data.frame(id,upper=max(abs(upper)),lower=max(abs(lower)),
      combined=max(abs(upper+lower)),sum_upper=sum(upper),sum_lower=sum(lower),
      max_cumulative=max(abs(cumsum(upper)),abs(cumsum(lower)),abs(cumsum(upper+lower))))
    delta <- v-ref
    err <- rms(delta)
    p <- self <- extrap <- rep(NA_real_,length(vars))
    if(m=="IE") {
      prev <- function(f) h$id[h$method=="IE" & h$merit==plan$merit[id] & h$substeps==plan$substeps[id]/f]
      if(length(prev(2))) {
        coarse <- getRun(prev(2))
        p <- log2(rms(coarse-ref)/err)
        extrap <- rms(2*v-coarse-ref)
        if(length(prev(4)))self <- log2(rms(getRun(prev(4))-coarse)/rms(coarse-v))
      }
    }
    p[!is.finite(p) | err<1e-12] <- NA
    self[!is.finite(self)] <- NA
    errors[[tag]] <- data.frame(id,variable=vars,reference=sourceName,reference_shift=shift,
      rmse=err,max_abs=apply(abs(delta),2,max),bias=colMeans(delta),
      volume_error=ifelse(vars %in% vars[4:9],colSums(delta),NA),order=p,self_order=self,
      richardson_rmse=extrap,row.names=NULL)
  }
}
join <- function(rows) merge(plan,do.call(rbind,rows),by="id")
work <- join(work)
balance <- join(balance)
errors <- join(errors)
saveTable(work,"computational_work")
saveTable(balance,"water_balance")
saveTable(errors,"convergence")
cat("Completed",nrow(work),"Failed",nrow(fail),"Max daily balance residual (mm)",max(balance$combined),"\n")
orderTest <- subset(errors,case=="linear_VIC" & method=="IE" & merit==1e-22 &
                     substeps==max(steps) & variable %in% c("s1","s2","runoff"))
print(orderTest[c("variable","rmse","order","self_order")],digits=5)
stopifnot(nrow(orderTest)==3,all(abs(orderTest$order-1)<.1),all(abs(orderTest$self_order-1)<.15),
          all(balance$combined[balance$rtol==1e-12]<1e-6))

# Keep unsuccessful solves and large balance errors visible in the sweep.
# 0.001 mm is the daily reporting threshold used by soil_convergence.R.
balance$peak <- with(balance,pmax(upper,lower,combined))
summaryTable <- merge(plan,fail,by="id",all.x=TRUE)
summaryTable <- merge(summaryTable,balance[c("id","peak","max_cumulative")],by="id",all.x=TRUE)
summaryTable$status <- with(summaryTable,ifelse(!is.na(message),"solver failure",
                                   ifelse(peak>1e-3,"balance warning","completed")))
saveTable(summaryTable,"run_status")
print(table(summaryTable$status))
# Compare reference movement and solver cost at a common runoff accuracy.
# Do not use the reference itself or errors below its observed resolution.
cost <- merge(subset(errors,variable=="runoff"),work[c("id","median_s","physics")],by="id")
cost$peak <- balance$peak[match(cost$id,balance$id)]
target <- subset(cost,peak<=1e-3 & rmse<=.01 & reference_shift<.001 &
                 (reference=="exact" | rtol!=1e-12))
target <- target[order(target$median_s),]
saveTable(target[!duplicated(target[c("case","method")]),],"fastest_at_0.01mm")
if(quick) {
  stopifnot(!nrow(fail),max(balance$peak)<1e-3)
  cat("soil_precision PASS\n")
  quit(status=0)
}

# Compare like-for-like solver settings. Exclude failed pairs and flag both sides
# when a daily balance residual exceeds the reporting threshold.
compare <- function(first,second) {
  subsetWork <- function(m) {
    w <- work[work$method==m,c("case","surface","rtol","id","median_s","physics")]
    w$peak <- balance$peak[match(w$id,balance$id)]
    w
  }
  pairs <- merge(subsetWork(first),subsetWork(second),by=c("case","surface","rtol"))
  transform(pairs,baseline=first,alternative=second,speedup=median_s.x/median_s.y,
            physics_ratio=physics.x/physics.y,balanced=pmax(peak.x,peak.y)<=1e-3)
}
paired <- rbind(compare("CV-N","CV-A"),compare("CV-NR","CV-AR"),
                compare("CV-N","CV-NR"),compare("CV-A","CV-AR"))
saveTable(paired,"paired_cost")
saveTable(aggregate(cbind(speedup,physics_ratio)~baseline+alternative,subset(paired,balanced),median),
          "median_ratios")

# Figures use common daily boundaries. Omit the numerical reference's zero self-error.
cols <- c("#164F78","#B14E20","#008477","#824594","#AD7512")
ink <- "#20384B"
figure <- function(name,rows,columns,title,note) {
  pdf(paste0(name,".pdf"),width=11,height=2.65*rows+1.45,pointsize=10,useDingbats=FALSE)
  par(mfrow=c(rows,columns),oma=c(2,1,3,1),mar=c(3.6,4.6,2,1),mgp=c(2.7,.75,0),
      col.axis=ink,col.lab=ink,col.main=ink,cex=1,bty="l",las=1)
  plot.new()
  mtext(title,outer=TRUE,side=3,line=1,adj=0,font=2,cex=1.3,col=ink)
  mtext(note,outer=TRUE,side=1,line=.5,adj=0,cex=.85,col=ink)
  par(mfg=c(1,1))
}
stormCase <- paste0("storm_",surfaces)
acc <- merge(subset(errors,case %in% stormCase),work[c("id","median_s","physics")],by="id")
acc <- subset(acc,method!="IE" | merit==1e-22)
figure("convergence",3,3,"Implicit Euler convergence during repeated storms",
       "Daily forcing. Dashed lines show first-order scaling. Error is measured against CV-AR at relative tolerance 1e-12.")
for(v in c("s1","s2","runoff"))for(s in surfaces) {
  d <- subset(acc,surface==s & method=="IE" & variable==v)
  d <- d[order(d$substeps),]
  y <- switch(v,s1="Upper storage",s2="Groundwater",runoff="Runoff")
  plot(d$substeps,d$rmse,log="xy",type="b",pch=16,col=cols[1],main=paste(s,y),
       xlab="Steps per day",ylab="RMSE (mm)",cex.axis=.8)
  graphics::lines(d$substeps,tail(d$rmse*d$substeps,1)/d$substeps,lty=2,col=cols[2],lwd=1.5)
}
dev.off()
figure("work_precision",2,3,"Computational cost and daily runoff error",
       "Repeated storms. Tight Newton solves for IE. R denotes reuse. Errors below the observed reference shift are omitted.")
for(metric in c("physics","median_s"))for(s in surfaces) {
  d <- subset(acc,surface==s & variable=="runoff" & rmse>reference_shift & rtol!=1e-12)
  plot(d[[metric]],d$rmse,type="n",log="xy",main=s,ylab="Runoff RMSE (mm)",
       xlab=if(metric=="physics")"Physics evaluations" else "Median time (s)",cex.axis=.8)
  for(j in seq_along(methods)) {
    z <- d[d$method==methods[j],]
    z <- z[order(z$substeps,-z$rtol),]
    graphics::lines(z[[metric]],z$rmse,type="b",pch=j,col=cols[j],lty=j,cex=.8)
  }
  legend("bottomleft",methods,col=cols,lty=1:5,pch=1:5,bty="n",cex=.7)
}
dev.off()
figure("storm_diagnostics",5,3,"How CVODES adapts during repeated storms",
       "CV-N at relative tolerance 1e-11. The horizontal dashed line marks the former 500-step limit.")
for(v in c("rain","s1","qs","steps","physics"))for(s in surfaces) {
  d <- runs[[as.character(work$id[work$case==paste0("storm_",s) & work$method=="CV-N" & work$rtol==1e-11])]]
  d$rain <- storm
  label <- switch(v,rain="Input (mm/day)",s1="Storage (mm)",qs="Export (mm/day)",steps="Accepted steps",physics="Physics calls")
  hi <- max(d[[v]],if(v=="qs")d$of else if(v=="steps")500 else 0)
  plot(d$day,d[[v]],type="l",ylim=c(0,hi*1.05),lwd=1.6,col=cols[1],xlab="Day",ylab=label,main=s)
  if(v=="qs") {
    graphics::lines(d$day,d$of,lwd=1.6,col=cols[2])
    legend("topright",c("Surface","Overflow"),lty=1,col=cols[1:2],bty="n",cex=.7)
  }
  if(v=="steps")abline(h=500,lty=2,col=cols[2])
}
dev.off()
for(j in 1:2) {
  figure(c("jacobian_comparison","resource_reuse")[j],2,3,
         c("Analytical Jacobian speedup","Resource reuse speedup")[j],
         "Median elapsed time ratio across balanced cases. Values above one favor the alternative. Shading shows the interquartile range.")
  for(k in (2*j-1):(2*j))for(s in surfaces) {
    d <- subset(paired,surface==s & alternative==c("CV-A","CV-AR","CV-NR","CV-AR")[k] &
                baseline==c("CV-N","CV-NR","CV-N","CV-A")[k] & balanced)
    q <- sapply(levels,function(l)quantile(d$speedup[round(-log10(d$rtol))==l],c(.25,.5,.75)))
    plot(levels,q[2,],type="n",ylim=range(1,q),xlab="Relative tolerance exponent",ylab="Speedup",
         main=paste(s,d$baseline[1],"/",d$alternative[1]))
    polygon(c(levels,rev(levels)),c(q[1,],rev(q[3,])),col="#D1E9E6",border=NA)
    abline(h=1,lty=2,col=cols[2])
    graphics::lines(levels,q[2,],type="b",pch=16,col=cols[3],lwd=1.6)
  }
  dev.off()
}
figure("balance_accuracy",1,3,"Water balance and daily runoff accuracy",
       "Repeated storms. Points represent individual solver settings. The dashed line marks the 0.001 mm daily balance warning.")
for(s in surfaces) {
  d <- subset(cost,case==paste0("storm_",s) & rmse>reference_shift & peak>0 & rtol!=1e-12)
  plot(d$peak,d$rmse,log="xy",xlab="Peak daily residual (mm)",ylab="Runoff RMSE (mm)",main=s,
       col=cols[match(d$method,methods)],pch=match(d$method,methods),cex.axis=.8)
  abline(v=1e-3,lty=2,col=ink)
  legend("bottomleft",methods,col=cols,pch=1:5,bty="n",cex=.7)
}
dev.off()
cat("Experiment sweep complete. Inspect run_status.csv before interpreting cost or accuracy.\n")
