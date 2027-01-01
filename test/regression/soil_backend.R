# Exercise the public TOML interface and both NetCDF outputs with the actual executable.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==4L,args[2]=="--exe",args[4] %in% c("ON","OFF"))
exe <- normalizePath(args[3],mustWork=TRUE)
stopifnot(dir.create(args[1],recursive=TRUE))
out <- normalizePath(args[1])
cases <- json(path(here,"cases.json"))
cfg <- cases$power
cfg$tuple <- sub("no_routing","rout_gamma",cfg$tuple,fixed=TRUE)
cv <- 'backend = "cvodes"'
run <- function(id,settings=character(),expected=NULL,mode=1L,model=cfg,solve_failure=FALSE) {
  cat("Testing",id,"\n")
  w <- path(out,id)
  dir.create(w)
  prev <- setwd(w)
  on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(model,FALSE)
  ctl <- configure(model,FALSE)
  if(!is.null(model$qbsat)) {
    f <- one(w,"Decisions")
    writeLines(sub("^topmodel_q QBSAT",paste(model$qbsat,"QBSAT"),lines(f)),f)
  }
  set_physics_mode(ctl,mode)
  if(length(settings)) writeLines(c(lines(ctl),"","[differentiable_solver]",settings),ctl)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if(solve_failure) {
    stopifnot(status!=0,any(grepl("CVODES: FCVode returned",log,fixed=TRUE)),
              any(grepl("forcing index",log,fixed=TRUE)),!any(trimws(log)=="Done"),
              !any(grepl("conservative fallback",log,fixed=TRUE)))
    return(invisible(NULL))
  }
  if(!is.null(expected)) {
    stopifnot(status!=0,any(grepl(expected,log,fixed=TRUE)),!length(list.files(w,"_(runs|para)_.*[.]nc$")))
    return(invisible(NULL))
  }
  if(status!=0 || !any(trimws(log)=="Done")) stop(paste(tail(log,20),collapse="\n"))
  para <- one(w,"para_def[.]nc$")
  runs <- one(w,"runs_def[.]nc$")
  adaptive <- cv %in% settings
  for(f in c(para,runs)) with_nc(f,function(d) {
    att <- function(k) ncatt_get(d,0,k)$value
    stopifnot(att("soil_solver")==if(adaptive) "cvodes" else "implicit_euler")
    if(adaptive) {
      vals <- c(cvodes_rtol=1e-6,cvodes_atol=1e-8,cvodes_qatol=1e-8,cvodes_nonlin_coef=1e-6)
      for(k in names(vals)) {
        key <- grep(paste0("^",k," = "),settings,value=TRUE)
        if(length(key)) vals[k] <- as.numeric(sub(".*= ","",key))
      }
      qkey <- grep("^cvodes_qrtol = ",settings,value=TRUE)
      qrtol <- if(length(qkey)) as.numeric(sub(".*= ","",qkey)) else vals[["cvodes_rtol"]]
      stopifnot(att("cvodes_qrtol")==qrtol,grepl("BDF",att("cvodes_method")),att("cvodes_rtol")==vals[1],
                att("cvodes_atol_mm")==vals[2],att("cvodes_qatol_mm")==vals[3],
                att("cvodes_nonlin_coef")==vals[4])
    }
  })
  if(adaptive) with_nc(para,function(d) {
    stopifnot(getvar(d,"SOLUTION")==5,getvar(d,"TIMSTEP_TYP")==1)
    for(k in c("ERRITERFUNC","ERR_ITER_DX","NITER_TOTAL")) stopifnot(all(getvar(d,k)==-9999))
  })
  v <- with_nc(runs,function(d) {
    keys <- intersect(c(fields,"swe_z"),names(d$var))
    setNames(lapply(keys,function(k) getvar(d,k)),keys)
  })
  if(adaptive) {
    with_nc(para,function(d) {
      stopifnot(getvar(d,"maxnum_iter")== -1)
      mapping <- c(mean_accept="sub_accept",mean_reject="sub_reject",mean_noconv="sub_noconv",
                   mean_nfuncs="num_funcs",mean_njacob="numjacobian")
      for(k in names(mapping))
        stopifnot(isTRUE(all.equal(getvar(d,k),mean(v[[mapping[[k]]]]),tolerance=1e-6)))
    })
    stopifnot(all(v$sub_accept>0),length(unique(v$sub_accept))>1,all(v$num_funcs>=v$sub_accept),
              all(v$numjacobian>=0),all(v$max_iterns== -1),all(v$sub_reject>=0),all(v$sub_noconv>=0))
    # Daily Float32 outputs store endpoints. Omit the unknown initial state.
    upper <- with(v,eff_ppt-qsurf-evap_1-qperc_12-qintf_1-oflow_1)
    lower <- with(v,qperc_12-evap_2-qbase_2-oflow_2)
    stopifnot(max(abs(diff(v$watr_1)-upper[-1]))<2e-4,max(abs(diff(v$watr_2)-lower[-1]))<2e-4,
              all(is.finite(v$q_routed)),all(v$watr_1>=0),all(v$watr_2>=0))
  }
  v
}
run("unknown",'backend = "other"',"invalid differentiable_solver.backend")
run("original",cv,"cvodes requires model.physics_mode",0L)
run("unused","cvodes_atol = 1.0e-10","cvodes tolerances require")
run("invalid_steps","euler_substeps = 0","euler_substeps must be positive")
run("original_steps","euler_substeps = 2","euler_substeps requires",0L)
run("mixed_steps",c(cv,"euler_substeps = 2"),"euler_substeps requires")
native <- run("default")
stopifnot(identical(native,run("one","euler_substeps = 1")))
two <- run("two","euler_substeps = 2")
stopifnot(all(two$sub_accept==2),all(two$sub_noconv==0),!identical(two$watr_1,native$watr_1),
          identical(two$swe_z,native$swe_z))
stopifnot(identical(native,run("explicit",'backend = "implicit_euler"')))
if(args[4]=="OFF") {
  run("unavailable",cv,"FUSE_SUNDIALS=ON")
} else {
  run("mixed",c(cv,"err_iter_dx = 1.0e-8"),"remove Euler iteration controls")
  for(k in c("cvodes_rtol","cvodes_atol","cvodes_qrtol","cvodes_qatol","cvodes_nonlin_coef"))
    run(k,c(cv,paste(k,"= 0.0")),"cvodes tolerances must be finite and positive")
  # Below machine precision. A failed BDF step must end the run.
  run("impossible",c(cv,"cvodes_rtol = 1.0e-30","cvodes_atol = 1.0e-30","cvodes_qatol = 1.0e-30"),
      solve_failure=TRUE)
  x <- run("adaptive",cv)
  explicit <- run("explicit_cvodes",c(cv,"cvodes_rtol = 1.0e-6","cvodes_atol = 1.0e-8","cvodes_qrtol = 1.0e-6",
                                      "cvodes_qatol = 1.0e-8","cvodes_nonlin_coef = 1.0e-6"))
  stopifnot(identical(x,explicit))
  relaxed <- run("relaxed_newton",c(cv,"cvodes_nonlin_coef = 1.0e-2"))
  stopifnot(any(x$num_funcs != relaxed$num_funcs))
  # The quadrature override precedes the state key to test order independence.
  split_tol <- run("split_tol",c(cv,"cvodes_qrtol = 1.0e-9","cvodes_rtol = 1.0e-6"))
  stopifnot(any(x$num_funcs != split_tol$num_funcs))
  chunk <- cfg
  chunk$chunk <- 17L
  stopifnot(identical(x,run("chunks",cv,model=chunk)),!identical(x$watr_1,native$watr_1),
            identical(x$swe_z,native$swe_z),!identical(x$q_instnt,x$q_routed))
  y <- run("tight",c(cv,"cvodes_rtol = 1.0e-10","cvodes_atol = 2.0e-12","cvodes_qatol = 3.0e-12"))
  stopifnot(max(abs(x$q_routed-y$q_routed))<1e-3,sum(y$num_funcs)>sum(x$num_funcs))
  z <- run("no_snow",cv,model=cases$pulse)
  stopifnot(identical(z$q_instnt,z$q_routed))
}
# Only the runoff decision changes in the supported two-store architecture.
unsupported <- cfg
unsupported$tuple <- sub("arno_x_vic perc_w2sat","prms_varnt perc_f2sat",cfg$tuple,fixed=TRUE)
run("unsupported_percolation",expected="requires perc_w2sat",model=unsupported)

# SATAREA is evaluated at the endpoint. QSURF is an interval mean.
checkRunoff <- function(surface,reference,backend) {
  model <- cfg
  model$tuple <- sub("arno_x_vic",surface,cfg$tuple,fixed=TRUE)
  model$qbsat <- reference
  id <- paste(surface,reference,backend,sep="_")
  v <- run(id,sprintf('backend = "%s"',backend),model=model)
  p <- read_params(path(out,id))
  logLines <- trimws(lines(path(out,id,"log")))
  stopifnot(any(grepl(paste0("^QSURF +-> +",surface,"$"),logLines)),
            any(grepl(paste0("^QBSAT +-> +",reference,"$"),logLines)),
            !any(grepl("conservative fallback",logLines,fixed=TRUE)))
  direct <- reference=="direct_qbs"
  if(!direct || surface=="tmdl_param") {
    stopifnot(p$TISHAPE==2,p$LOGLAMB>3,p$POWLAMB>0)
  } else stopifnot(p$POWLAMB==0)
  q0 <- if(direct) p$BASERTE else p$BASERTE*p$MAXWATR_2/(1000*p$QB_POWR*p$POWLAMB^p$QB_POWR)
  stopifnot(abs(p$QBSAT/q0-1)<2e-6)

  area <- switch(surface,
    arno_x_vic={
      u <- pmax(0,1-v$watr_1/p$MAXWATR_1)
      tau <- 1e-6/log(2)
      1-u*(u+tau*log1p(exp(-u/tau)))^(p$AXV_BEXP-1)
    },
    prms_varnt={
      z <- v$watr_1/p$MAXTENS_1
      p$SAREAMAX*2*z/(z+sqrt(1+4e-6)+sqrt((1-z)^2+4e-6))
    },
    tmdl_param={
      sigma <- 2*(p$LOGLAMB-3)/sqrt(pi)
      crit <- p$QB_POWR*(log(p$POWLAMB)-log(v$watr_2/p$MAXWATR_2))
      exp(-(pmax(0,crit-3)/sigma)^2)
    })
  keys <- words("satarea watr_1 watr_2 qsurf qbase_2 q_instnt q_routed sub_accept")
  stopifnot(all(lengths(v[keys])==length(times(model))),all(is.finite(unlist(v[keys]))),
            max(abs(v$satarea-area))<2e-6,
            all(v$satarea>=0 & v$satarea<=1),all(v$watr_1>=0),all(v$watr_2>=0),
            all(v$qsurf>=0),any(v$qsurf>0),all(v$sub_accept>0))
  cat("PASS:",surface,reference,backend,"\n")
}
backends <- if(args[4]=="ON") c("implicit_euler","cvodes") else "implicit_euler"
for(surface in c("arno_x_vic","prms_varnt","tmdl_param"))
  for(reference in c("direct_qbs","topmodel_q"))
    for(backend in backends) checkRunoff(surface,reference,backend)
cat("PASS:",6L*length(backends),"surface runoff combinations\n")
cat("PASS: soil backend selection\n")
