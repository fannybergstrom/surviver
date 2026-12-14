# Run after preparation: Rscript <this file> <bundle>
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
bundle<-normalizePath(args[1],mustWork=TRUE)
Sys.setenv(MF45_FUNCTIONS_ONLY="1");source(file.path(bundle,"run.R"))
m45_require(c("posterior","jsonlite"));invisible(m45_verify(bundle,all=TRUE))
jobs<-read.csv(file.path(bundle,"design.csv"));a<-read.csv(file.path(bundle,"input-audit.csv"))
stopifnot(nrow(jobs)==240L,length(unique(jobs$dataset))==40L,nrow(a)==120L,
 all(a$same_data_from_day15),length(unique(jobs$fit_seed))==240L)
for(id in unique(jobs$dataset)) {
  z<-a[a$dataset==id,];z<-z[order(z$censor),]
  stopifnot(all(diff(z$cases)<=0),all(diff(z$censored_people)>=0),
    all(z$cases[1]-z$cases==z$censored_people),
    length(unique(z$common_support_person_days))==1L,length(unique(z$common_support_cases))==1L)
}
cat("PASS 240 unique jobs, 40 original simulations and all 120 censoring/common-support audits\n")
ref_file<-file.path(bundle,"reference-c7-audit.csv")
if(file.exists(ref_file)) {
  ref<-read.csv(ref_file);z<-merge(a[a$censor==7,],ref,by="dataset",suffixes=c("","_reference"))
  stopifnot(nrow(z)==40L)
  for(nm in c("person_days","cases","vaccinated_cases","late_cases"))
    stopifnot(all(z[[nm]]==z[[paste0(nm,"_reference")]]))
  cat("PASS seven-day inputs match all 40 saved MF-06 random-simulation reference audits\n")
}

pop<-data.frame(ind_id=c("a","b","c","d"),time_of_vaccination=c(170,170,170,160),
 time_of_reporting=c(176,183,170,174),vaccinated=TRUE,infected=TRUE)
attr(pop,"study_end")<-180
stopifnot(identical(m45_censor_ids(pop,0),character()),
 identical(m45_censor_ids(pop,7),"a"),identical(m45_censor_ids(pop,14),c("a","d")))
cat("PASS censoring uses observed reports by study end and excludes same-day vaccination/reports\n")

fixtures<-readRDS(file.path(bundle,"preflight-fixtures.rds"));set.seed(13122026);maxerr<-0
for(p in fixtures)for(model in m45_models)for(i in 1:10) {
  z<-p$cells;d<-p$input$data[[model]]
  stopifnot(is.array(d$Y_calendar),length(d$Y_calendar)==d$C)
  beta<-rnorm(d$C,-3,.25);gamma<-rnorm(d$T_vax,-1,.3);effect<-gamma;effect[1]<-0
  ix<-if(model=="weekly")z$calendar_bin else rep(1,nrow(z))
  eta<-beta[ix]+gamma[z$tvax_bin]*z$vax_status
  full<-sum(z$Y*eta-z$n_persdays*z$Ibar*exp(eta))
  compact<-sum(d$Y_calendar*beta)+sum(d$Y_vax*effect)-sum(exp(beta)*as.numeric(d$exposure %*% exp(effect)))
  err<-abs(full-compact);maxerr<-max(maxerr,err);stopifnot(err<1e-7)
}
cat("PASS compact constant/weekly likelihoods against full cells: 240 checks; max absolute error",maxerr,"\n")

set.seed(1312);it<-250;chains<-4;T<-161
vars<-c("gamma1_raw","sigma_gamma",paste0("gamma_innov_raw[",1:(T-1),"]"),paste0("VE[",1:T,"]"))
d<-array(NA_real_,c(it,chains,length(vars)),dimnames=list(NULL,NULL,vars))
d[,,"gamma1_raw"]<-matrix(rnorm(it*chains),it);d[,,"sigma_gamma"]<-matrix(runif(it*chains,.05,.2),it)
g<--1+d[,,"gamma1_raw"];d[,,"VE[1]"]<-1-exp(g)
for(t in 2:T){nm<-paste0("gamma_innov_raw[",t-1,"]");d[,,nm]<-matrix(rnorm(it*chains),it)
 g<-g+d[,,"sigma_gamma"]*d[,,nm];d[,,paste0("VE[",t,"]")]<-1-exp(g)}
p<-list(weights=seq_len(T),events=rep(1,T),truth=rep(.8,T),censor=14)
s<-m45_summaries(posterior::as_draws_array(d),p)
expected<-apply(d[,,paste0("VE[",16:T,"]"),drop=FALSE],c(1,2),function(x)weighted.mean(x,p$weights[16:T]))
stopifnot(max(abs(s$band_draws[,,"15+"]-expected))<1e-10,
 abs(s$bands$lower[s$bands$band=="15+"]-quantile(expected,.05))<1e-10,
 abs(s$bands$estimate[s$bands$band=="15+"]-median(expected))<1e-10,
 all(!s$bands$supported[s$bands$band %in% c("1-7","8-14")] ),
 all(s$bands$supported[s$bands$common_support]))
cat("PASS posterior draw weighting, intervals and exclusion of unsupported early periods\n")

# Relocation and tampering checks use a disposable copy, never the originals.
m<-readRDS(file.path(bundle,"manifest.rds"));paths<-c("manifest.rds",names(m$hashes))
tmp<-tempfile("mf45-relocated-");dir.create(tmp)
for(f in paths){dest<-file.path(tmp,f);dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
 stopifnot(file.copy(file.path(bundle,f),dest))}
invisible(m45_verify(tmp,all=TRUE))
j<-jobs[1,,drop=FALSE];cat("corrupt",file=file.path(tmp,j$json),append=TRUE)
stopifnot(inherits(try(m45_verify(tmp,j),silent=TRUE),"try-error"))
unlink(tmp,recursive=TRUE)
cat("PASS bundle relocation and altered-input rejection\n")

# Once all fits are reported, check scientific denominators and targets.
report_manifest<-file.path(bundle,"report","report-manifest.json")
if(file.exists(report_manifest) && isTRUE(jsonlite::fromJSON(report_manifest)$complete)) {
  read_report<-function(name)read.csv(file.path(bundle,"report",paste0(name,".csv")))
  e<-read_report("estimates");s<-read_report("summary");d<-read_report("diagnostics")
  mc<-read_report("model_contrasts");cc<-read_report("censor_contrasts")
  stopifnot(nrow(e)==2400L,nrow(s)==120L,nrow(d)==240L,all(d$reliable),
    nrow(mc)==48L,nrow(cc)==64L,all(mc$n_paired==20L),all(cc$n_paired==20L),
    all(s$n_completed==20L),all(s$n_valid %in% c(0L,20L)),
    all(is.na(e$error[!e$supported])),all(is.na(e$covered[!e$supported])),
    all(e$lower<=e$estimate),all(e$estimate<=e$upper),all(e$upper<=1),
    all(s$coverage_lower[s$n_valid>0]<=s$coverage90[s$n_valid>0]),
    all(s$coverage_upper[s$n_valid>0]>=s$coverage90[s$n_valid>0]))
  common<-e[e$common_support,]
  for(z in split(common,interaction(common$dataset,common$band,drop=TRUE)))
    stopifnot(nrow(z)==6L,length(unique(z$truth))==1L,
      length(unique(z$person_days))==1L,length(unique(z$events))==1L)
  cat("PASS full report: 240 fits, 20 seeds per comparison, unsupported periods excluded, identical common-support targets\n")
}
