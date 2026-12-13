# Peer revision of the full-cohort analysis. Run with FAERS_STUDY_ROOT set.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(Sys.getenv("FAERS_STUDY_ROOT"),winslash="/",mustWork=TRUE)
run <- file.path(root,"follow_up","expanded_maternal_infant")
out <- file.path(run,"peer_review_results")
dir.create(out,showWarnings=FALSE)
write <- function(name,x) fwrite(x,file.path(out,paste0(name,".csv")))
p <- parse(file.path(run,"05_allocate_all_reports.R"),encoding="UTF-8")
expr <- vapply(p,function(x) is.call(x) && identical(x[[1L]],quote(`<-`)) &&
  identical(x[[2L]],quote(model)),FALSE)
stopifnot(sum(expr)==1L)
state <- new.env()
eval(p[seq_len(which(expr)-1L)],state)
x <- state$x
d <- state$d
e <- state$e
rx <- state$rx
groups <- state$groups
key <- state$key
base <- state$base
def <- state$def
def[, signal:=TRUE]
def[outcome_section=="Pregnancy" & domain=="Hemodynamic", outcome_section:="General hemodynamic"]
lookup <- def[,.(pt_key=key(unlist(terms,use.names=FALSE))),by=.(endpoint,outcome_section)]
events <- unique(lookup[rx,on="pt_key",nomatch=0L,.(caseid,endpoint)])
d[, old_age:=!is.na(age_years) & age_years>=45 & key(age_cod)!="DEC"]
d[, original:=caseid %chin% x$report_evidence[original==TRUE,caseid]]
roles <- unique(x$drugs[,.(caseid,role=key(role))])
role_codes <- list(PS=c("PS","PRIMARY SUSPECT"),SS=c("SS","SECONDARY SUSPECT"),
  C=c("C","CONCOMITANT"),I=c("I","INTERACTING"))
for (label in names(role_codes)) {
  ids <- roles[role %chin% role_codes[[label]],caseid]
  set(d,j=paste0("role_",label),value=d$caseid %chin% ids)
}
d[, role_known:=role_PS | role_SS | role_C | role_I]
linked <- state$z$linked
linked[, term:=key(indi_pt)]
d[, any_linked_indication:=caseid %chin% linked$caseid]
d[, informative_indication:=caseid %chin% linked[placeholder==FALSE & exposure_wording==FALSE,caseid]]
d[, linked_missing:=!caseid %chin% linked[placeholder==FALSE,caseid]]
d[, exposure_indication_only:=!linked_missing & !informative_indication]
life_context <- e[evidence %chin% c("exact_reaction","spelling_variant","normalized_exposure_phrase",
  "other_exposure_term","exact_indication_phrase") & (field=="REAC" | same_drug_indication),
  term]
linked_preg_tf <- linked[placeholder==FALSE & grepl(paste0("PREECLAMPSIA|PRE ECLAMPSIA|",
  "ECLAMPSIA|GESTATIONAL HYPERTENSION|HYPERTENSION.*PREGNAN|PREGNAN.*HYPERTENSION|",
  "HELLP|HYPEREMESIS GRAVIDARUM|CHOLestasis OF PREGNANCY"),term,ignore.case=TRUE),caseid]
route_key <- gsub(" ","",key(x$drugs$route),fixed=TRUE)
d[, independent_evidence:=caseid %chin% unique(c(
  e[term %chin% life_context & (field=="REAC" | same_drug_indication),caseid],
  linked_preg_tf,x$drugs$caseid[route_key %chin% c("TRANSPLACENTAL","TRANSMAMMARY")])) |
  infant_age]

cs <- list("Pregnancy"=d[allocated_pregnancy==TRUE],
  "Infant and neonatal"=d[allocated_infant==TRUE],"All retained"=d)
top_ind <- list("Chronic or pre-existing hypertension"="CHRONIC HYPERTENSION|PRE EXISTING HYPERTENSION|PREEXISTING HYPERTENSION|ESSENTIAL HYPERTENSION",
  "Gestational or pregnancy-induced hypertension"="GESTATIONAL HYPERTENSION|PREGNANCY INDUCED HYPERTENSION",
  "Preeclampsia, eclampsia or HELLP"="(^| )(PREECLAMPSIA|PRE ECLAMPSIA|ECLAMPSIA|HELLP)( |$)",
  "Hypertension without qualifier"="^HYPERTENSION$")
for (j in seq_along(top_ind)) {
  ids <- linked[grepl(top_ind[[j]],term),caseid]
  set(d,j=paste0("indi_",j),value=d$caseid %chin% ids)
}
feature_expr <- vapply(p,function(x) is.call(x) && identical(x[[1L]],quote(`<-`)) &&
  identical(x[[2L]],quote(feature_table)),FALSE)
stopifnot(sum(feature_expr)==1L)
eval(p[feature_expr],state)
base_features <- rbindlist(lapply(names(state$cohorts),function(label)
  state$feature_table(state$cohorts[[label]],label)))
stats <- rbindlist(lapply(names(cs),function(label) {
  s <- if (label=="Pregnancy") d[allocated_pregnancy==TRUE] else
    if (label=="Infant and neonatal") d[allocated_infant==TRUE] else d
  masks <- list("Primary suspect (PS)"=s$role_PS,"Secondary suspect (SS)"=s$role_SS,
    "Concomitant (C)"=s$role_C,"Interacting (I)"=s$role_I,
    "No recognized role"=!s$role_known,"Linked indication absent or unknown"=s$linked_missing,
    "Linked exposure wording only"=s$exposure_indication_only,
    "Oral route only"=s$route_group=="Oral documented","IV route only"=s$route_group=="Intravenous documented",
    "Transplacental route"=s$transplacental,"Route missing or unknown"=s$route_group=="Unrecorded or unknown",
    "Health professional reporter"=s$reporter=="Health professional","Consumer reporter"=s$reporter=="Consumer",
    "United States reporter"=s$geography=="United States","Non-US reporter"=s$geography=="Other reported country",
    "Reporting region missing or unknown"=s$geography=="Unrecorded or unknown",
    "Any serious outcome code"=s$serious,"Death code"=s$death,"Hospitalization code"=s$hospitalized,
    "Congenital anomaly code"=s$congenital_flag,"Life-threatening code"=s$life_threatening,
    "Disability code"=s$disability,"Intervention code"=s$intervention,"Other serious code"=s$other_serious)
  for (j in seq_along(top_ind)) masks[[names(top_ind)[j]]] <- s[[paste0("indi_",j)]]
  rbindlist(lapply(names(masks),function(k)
    s[,.(reports=sum(masks[[k]][.I] %in% TRUE),denominator=.N,
      table_population=label,characteristic=k),by=group]))
}))
features <- unique(rbindlist(list(base_features,stats),use.names=TRUE),by=c("table_population","characteristic","group"))
write("Characteristics",features)
top <- unique(linked[placeholder==FALSE,.(caseid,term)])[d[,.(caseid,group)],on="caseid",nomatch=0L]
write("Top_Linked_Indications",top[,.(reports=uniqueN(caseid)),by=.(group,term)][order(group,-reports,term)])
audit_population <- d[,.(reports=.N,original=sum(original),explicit_independent=sum(independent_evidence),
  primary_suspect=sum(role_PS),linked_indication_unknown=sum(linked_missing)),
  by=.(group,older=d$old_age,indeterminate=d$context_unresolved)]
write("Age_Context_Audit",audit_population)
flag_cases <- d[(old_age | context_unresolved),.(caseid,group,older=old_age,
  indeterminate=context_unresolved)]
audit_terms <- unique(e[flag_cases,on="caseid",nomatch=0L],by=c("caseid","field","evidence","term","same_drug_indication"))
write("Age_Context_Entry_Terms",audit_terms[,.(reports=uniqueN(caseid)),by=.(group,older,
  indeterminate,field,evidence,term,same_drug_indication)][order(group,-reports,term)])
write("Age_Context_Entry_Paths",audit_terms[,.(reports=uniqueN(caseid)),by=.(group,older,
  indeterminate,field,evidence)][order(group,-reports)])
write("Allocation",state$allocation)
write("Table_Population_Counts",state$cohort_counts)
write("Extraction_Flow",state$flow)
write("Clinical_Endpoint_Terms",lookup)
write("Full_Cohort_Denominators",state$denominators)
write("Allocation_Outcome_Terms",unique(state$term_rules[pregnancy_outcome | infant_outcome]))
write("Sensitivity_Denominators", d[,.(full=.N,exclude_indeterminate=sum(!context_unresolved),
  exclude_age_45=sum(!old_age),primary_suspect_only=sum(role_PS),independent_entry=sum(independent_evidence),
  pregnancy_table=sum(allocated_pregnancy),infant_table=sum(allocated_infant)),by=group])

rar <- function(cells) {
  if (!all(cells>0L) || max(cells[c(1L,3L)])<3L) return(rep(NA_real_,3))
  log_ror <- log(cells[1L])+log(cells[4L])-log(cells[2L])-log(cells[3L])
  exp(log_ror+c(0,-1,1)*qnorm(.975)*sqrt(sum(1/cells)))
}
calculate <- function(s,definitions,events,label,contrast=groups[1:2]) {
  counts <- s[group %chin% contrast,.(denominator=.N),by=group]
  match_events <- unique(events[s[,.(caseid,group)],on="caseid",nomatch=0L,
    .(caseid,endpoint,group)])
  vals <- counts[match(contrast,group),denominator]
  rbindlist(lapply(seq_len(nrow(definitions)),function(i) {
    ep <- definitions[i,endpoint]
    n <- vapply(contrast,function(g) match_events[endpoint==ep & group==g,.N],1L)
    estimate <- rar(c(n[1L],vals[1L]-n[1L],n[2L],vals[2L]-n[2L]))
    data.table(analysis=label,endpoint=ep,n_first=vals[1L],n_second=vals[2L],
      events_first=n[1L],events_second=n[2L],ror=estimate[1L],lower=estimate[2L],upper=estimate[3L])
  }))
}
sens <- rbindlist(list(
  calculate(d,def,events,"Full cohort"),
  calculate(d[context_unresolved==FALSE],def,events,"Exclude indeterminate context"),
  calculate(d[old_age==FALSE],def,events,"Exclude recorded age 45 or older"),
  calculate(d[role_PS==TRUE],def,events,"Primary suspect only"),
  calculate(d[independent_evidence==TRUE],def,events,"Entry independent of outcomes"),
  calculate(d[allocated_pregnancy==TRUE],def[outcome_section=="Pregnancy"],events,"Pregnancy table denominator"),
  calculate(d[allocated_infant==TRUE],def[outcome_section=="Infant and neonatal"],events,"Infant table denominator")))
write("Sensitivity_Reporting_Odds_Ratios",sens)

pt <- state$rx
neonatal_demographics <- d[state$key(age_grp) %chin% c("N","NEONATE") |
  (!is.na(age_years) & age_years<28/365.25 & state$key(age_cod) %chin% c("DY","WK","HR")),caseid]
composite <- list("Prematurity or threatened preterm labor"=unique(c(
  events[endpoint %chin% c("Premature delivery","Premature baby"),caseid],
  pt[pt_key %chin% c("PREMATURE LABOUR","PRETERM LABOR","PRETERM BIRTH","PREMATURE BIRTH"),caseid])),
  "Fetal death or stillbirth"=events[endpoint %chin% c("Fetal death","Stillbirth"),unique(caseid)],
  "Neonatal hypoglycemia expanded"=unique(c(events[endpoint=="Neonatal hypoglycemia",caseid],
    pt[caseid %chin% neonatal_demographics & pt_key %chin% c("HYPOGLYCAEMIA","HYPOGLYCEMIA"),caseid])),
  "Neonatal bradycardia expanded"=unique(c(events[endpoint=="Neonatal bradycardia",caseid],
    pt[caseid %chin% neonatal_demographics & pt_key=="BRADYCARDIA",caseid])),
  "Neonatal hypotension expanded"=unique(pt[pt_key %chin% c("NEONATAL HYPOTENSION","HYPOTENSION NEONATAL") |
    (pt_key=="HYPOTENSION" & caseid %chin% neonatal_demographics),caseid]))
composite_events <- rbindlist(lapply(names(composite),function(name)
  data.table(endpoint=name,caseid=composite[[name]])))
write("Grouped_Endpoint_Check",calculate(d,data.table(endpoint=names(composite)),composite_events,
  "Full cohort grouped terms"))

counts <- state$denominators
model <- base$compare_reporting(events[d[,.(caseid,group)],on="caseid",nomatch=0L],
  counts,rx[d[,.(caseid,group)],on="caseid",nomatch=0L],unique(life_context),def)
results <- model$estimates
results[def[,.(endpoint,outcome_section)],on="endpoint",outcome_section:=i.outcome_section]
results[, signal_direction:=fcase(!is.na(ror_low) & ror_low>1,numerator,
  !is.na(ror_high) & ror_high<1,comparator,default="")]
results[, eb_direction:=fcase(!is.na(ror) & ror>1 & eb05>1,numerator,
  !is.na(ror) & ror<1 & comparator_eb05>1,comparator,default="")]
results[, criterion:=fcase(is.na(ror),"Sparse",
  nzchar(signal_direction) & signal_direction==eb_direction,"Both",
  nzchar(signal_direction),"ROR only",nzchar(eb_direction),"EB05 only",default="Neither")]
write("Reporting_Odds_Ratios",results)
write("Model_Diagnostics",model$fits)
reported <- copy(state$events)
reported[def[,.(endpoint,outcome_section)],on="endpoint",outcome_section:=i.outcome_section]
write("Reported_Reactions",reported)
print(audit_population)
print(results[contrast=="Labetalol only vs Nifedipine only",
  .(endpoint,ror,ror_low,ror_high,ebgm,eb05,comparator_ebgm,comparator_eb05,criterion)])
