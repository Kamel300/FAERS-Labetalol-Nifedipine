# Allocate every retained report for the two descriptive tables.
# Estimate reaction reporting odds from the full retained cohort.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
root <- normalizePath(Sys.getenv("FAERS_STUDY_ROOT"),winslash="/",mustWork=TRUE)
run <- file.path(root,"follow_up","expanded_maternal_infant")
out <- file.path(run,"allocated_results")
dir.create(out,showWarnings=FALSE)
p <- parse(file.path(root,"02_analysis.R"),encoding="UTF-8")
base <- new.env()
stopifnot(identical(p[[length(p)]],quote(main())))
eval(p[-length(p)],base)
x <- readRDS(file.path(run,"data","processed","Expanded_Maternal_Infant_Records.rds"))
flow <- fread(file.path(run,"results","Expanded_Cohort_Flow.csv"))
groups <- c("Labetalol only","Nifedipine only","Both drugs")
members <- unique(x$case_drug[,.(caseid,drug)])[,
  .(group=if (.N==2L) "Both drugs" else if (drug=="labetalol") groups[1L] else groups[2L]),by=caseid]
z <- base$characterize(x,members)
d <- z$demo
key <- base$term_key
stopifnot(nrow(d)==flow[stage=="Retained expanded cohort",reports],!anyDuplicated(d$caseid))
rx <- unique(x$reactions[,.(caseid,pt_key=key(pt))])[nzchar(pt_key)]
indi <- unique(x$indications[,.(caseid,pt_key=key(indi_pt))])[nzchar(pt_key)]

# Identify outcomes by what was reported, separately from exposure markers.
tok <- function(pattern) paste0("(^| )(",pattern,")( |$)")
infant_flag <- tok("NEONAT(E|ES|AL|ALLY)|INFAN(T|TS|TILE|CY)|NEW ?BORN(S)?|BAB(Y|IES)|PREEMIE(S)?")
fetal_flag <- tok("FET(U(S|SES)|AL)|FOET(U(S|SES)|AL)|INTRA ?UTERINE|IN UTERO|GESTATIONAL AGE")
pregnancy_flag <- tok(paste0("PREGNAN(CY|CIES|T)|GESTATION(AL)?|FET(U(S|SES)|AL)|FOET(U(S|SES)|AL)|",
  "INTRA ?UTERINE|IN UTERO|OBSTETRIC|MATERNAL|PLACENTA(L)?|AMNIOTIC|PERIPARTUM|",
  "ANTE ?PARTUM|POST ?PARTUM|ANTE ?NATAL|PRE ?NATAL|PERI ?NATAL|CHILDBIRTH|PARTURITION"))
exposure_words <- tok(paste0("EXPOSURE|EXPOSED|DRUG USE|MEDICATION USE|",
  "BREAST ?FEEDING|BREAST ?MILK|LACTATION|TRANSMAMMARY|TRANSPLACENTAL|",
  "DRUG ADMINISTRATION|IMMUNI[ZS]ATION|MATERNAL DRUGS AFFECTING"))
non_outcome <- tok(paste0("PATERNAL|FATHER|HISTORY OF|FAMILY HISTORY|NEGATIVE|",
  "PLANNING|PLANNED|REGISTRY|RISK FACTOR|TOCOLYSIS|PROPHYLAXIS|PREVENTION|PRODUCT USE"))
pregnancy_outcome <- tok(paste0("MISCARRIAGE|ABORTION|STILL ?BIRTH|ECTOPIC (GESTATION|PREGNANCY)|",
  "PRE ?ECLAMPSIA|ECLAMPSIA|HELLP|PREMATURE LABOU?R|THREATENED LABOU?R|",
  "PRE ?TERM (LABOU?R|DELIVERY|BIRTH)|PREMATURE (DELIVERY|BIRTH)|",
  "DELIVERY PREMATURE|LIVE BIRTH|CAESAREAN SECTION|CESAREAN SECTION|",
  "OLIGOHYDRAMNIOS|POLYHYDRAMNIOS|CHORIOAMNIONITIS|PLACENTAL ABRUPTION|",
  "RUPTURE OF MEMBRANES|POSTPARTUM HAEMORRHAGE|POSTPARTUM HEMORRHAGE|",
  "HYPEREMESIS GRAVIDARUM|GESTATIONAL DIABETES|DIABETES GESTATIONAL"))
infant_outcome <- tok(paste0("NICU|N I C U|NCIU|NEONATAL INTENSIVE CARE|",
  "LOW BIRTH ?WEIGHT|BIRTH ASPHYXIA|BIRTH TRAUMA|APGAR|",
  "NECROTI[ZS]ING ENTEROCOLITIS|RETINOPATHY OF PREMATURITY|",
  "MECONIUM ASPIRATION|BRONCHOPULMONARY DYSPLASIA|SUDDEN INFANT DEATH"))
generic_label <- "^(PREGNANCY|MATERNAL|FOETAL|FETAL|NEONATAL|INFANT|NEWBORN|BABY|GESTATION|LACTATION)$"
term_rules <- unique(rx[,.(pt_key)])
context_only <- paste0("^(TWIN PREGNANCY|MULTIPLE PREGNANCY|FOETAL MONITORING|FETAL MONITORING|",
  "ULTRASOUND ANTENATAL SCREEN|PREGNANCY TEST.*|FOETAL ULTRASOUND|FETAL ULTRASOUND)$")
term_rules[, clinical:=!grepl(exposure_words,pt_key) & !grepl(non_outcome,pt_key) &
  !grepl(generic_label,pt_key) & !grepl(context_only,pt_key)]
term_rules[, infant_outcome:=clinical & (grepl(infant_outcome,pt_key) |
  grepl(infant_flag,pt_key) | (grepl(tok("PREMATURITY"),pt_key) & !grepl(fetal_flag,pt_key)))]
term_rules[, pregnancy_outcome:=clinical & (grepl(pregnancy_outcome,pt_key) |
  (grepl(pregnancy_flag,pt_key) & (!infant_outcome | grepl(fetal_flag,pt_key))))]
preg_ids <- rx[term_rules[pregnancy_outcome==TRUE,.(pt_key)],on="pt_key",nomatch=0L,unique(caseid)]
inf_ids <- rx[term_rules[infant_outcome==TRUE,.(pt_key)],on="pt_key",nomatch=0L,unique(caseid)]
d[, pregnancy_outcome:=caseid %chin% preg_ids]
d[, infant_outcome:=caseid %chin% inf_ids]

# Resolve cases without a group-specific outcome using reported context.
e <- x$term_evidence[,.(caseid,field,same_drug_indication,evidence,term=key(term))]
context_terms <- unique(rbindlist(list(rx,indi)))
preg_context <- unique(c(context_terms[grepl(pregnancy_flag,pt_key),caseid],
  indi[grepl(pregnancy_outcome,pt_key) | grepl(tok("TOCOLYSIS|LABOU?R INDUCTION|POSTPONEMENT OF PRE ?TERM DELIVERY"),pt_key),caseid],
  e[evidence %chin% c("exact_reaction","spelling_variant","normalized_exposure_phrase",
    "other_exposure_term","exact_indication_phrase"),caseid]))
inf_context <- unique(c(context_terms[grepl(infant_flag,pt_key) |
  grepl(tok("NICU|N I C U|NCIU|SCBU|NEONATAL UNIT|PEDIATRIC NEWBORN"),pt_key),caseid],
  indi[grepl(infant_outcome,pt_key),caseid],
  context_terms[grepl(tok("EXPOSURE VIA BREAST ?MILK|DRUG EXPOSURE VIA BREAST ?MILK"),pt_key),caseid],
  x$drugs[gsub(" ","",key(route),fixed=TRUE)=="TRANSMAMMARY",caseid]))
prenatal_routes <- x$drugs[gsub(" ","",key(route),fixed=TRUE)=="TRANSPLACENTAL",unique(caseid)]
d[, age_group_code:=key(age_grp)]
d[, infant_age:=age_group_code %chin% c("N","I","NEONATE","INFANT") |
  (!is.na(age_years) & age_years<1)]
d[, pregnancy_context:=caseid %chin% preg_context]
d[, infant_context_text:=caseid %chin% inf_context]
d[, transplacental:=caseid %chin% prenatal_routes]
d[, prenatal_context:=pregnancy_context | transplacental]
d[, neonatal_or_infant_context:=infant_age | infant_context_text]
d[, outcome_based:=pregnancy_outcome | infant_outcome]
d[, context_unresolved:=!outcome_based & !prenatal_context & !neonatal_or_infant_context]
d[, allocated_pregnancy:=pregnancy_outcome |
  (!outcome_based & (prenatal_context | context_unresolved))]
d[, allocated_infant:=infant_outcome |
  (!outcome_based & (neonatal_or_infant_context | context_unresolved))]
d[, allocation:=fcase(allocated_pregnancy & allocated_infant,"Both tables",
  allocated_pregnancy,"Pregnancy table only",default="Infant and neonatal table only")]
d[, allocation_basis:=fcase(outcome_based,"Recorded reaction outcome",
  context_unresolved,"Indeterminate context counted in both",default="Reported context without a group-specific outcome")]
stopifnot(all(d$allocated_pregnancy | d$allocated_infant),
  all(d$allocated_pregnancy[d$pregnancy_outcome]),all(d$allocated_infant[d$infant_outcome]))

cohorts <- list("Pregnancy"=d[allocated_pregnancy==TRUE],
  "Infant and neonatal"=d[allocated_infant==TRUE])
cohort_counts <- rbindlist(lapply(names(cohorts),function(label)
  cohorts[[label]][,.(reports=.N,table_population=label),by=group]))
allocation <- d[,.(reports=.N),by=.(allocation,allocation_basis,group)]
denominators <- d[,.(reaction_denominator=.N),by=group]
stopifnot(sum(denominators$reaction_denominator)==6822L,all(d$any_reac))
def <- base$outcome_definitions()
def[endpoint=="Pulmonary oedema",endpoint:="Pulmonary edema"]
def[endpoint=="Neonatal hypoglycaemia",endpoint:="Neonatal hypoglycemia"]
def[, outcome_section:=ifelse(domain=="Neonatal" | endpoint=="Low birth weight baby",
  "Infant and neonatal","Pregnancy")]
lookup <- def[,.(pt_key=key(unlist(terms,use.names=FALSE))),by=.(endpoint,outcome_section)]
event <- unique(lookup[rx,on="pt_key",nomatch=0L,.(caseid,endpoint)])
event <- event[d[,.(caseid,group)],on="caseid",nomatch=0L]
events <- rbindlist(lapply(seq_len(nrow(def)),function(i) {
  name <- def[i,endpoint]
  data.table(endpoint=name,outcome_section=def[i,outcome_section],group=groups,
    reports=vapply(groups,function(g) event[endpoint==name & group==g,.N],1L),
    denominator=denominators[match(groups,group),reaction_denominator])
}))
model <- base$compare_reporting(event,denominators,
  rx[d[,.(caseid,group)],on="caseid",nomatch=0L],
  e[evidence %chin% c("exact_reaction","spelling_variant","normalized_exposure_phrase",
    "other_exposure_term","exact_indication_phrase"),unique(term)],def)
model$estimates[def[,.(endpoint,outcome_section)],on="endpoint",outcome_section:=i.outcome_section]
feature_table <- function(s,label) {
  age <- s$age_years
  unit <- key(s$age_cod)
  precise <- !is.na(age) & unit!="DEC" & !(age==0 & unit %chin% c("YR","MON"))
  flags <- list("Under 28 days recorded"=precise & age<28/365.25,
    "28 days to under 1 year recorded"=precise & age>=28/365.25 & age<1,
    "1–14 years recorded"=precise & age>=1 & age<15,
    "15–44 years recorded"=precise & age>=15 & age<45,
    "45 years or older recorded"=precise & age>=45,
    "Age in decades or recorded as zero years or months"=!is.na(age) & !precise,
    "Numeric age unavailable"=is.na(age),
    "Neonate or infant age-group code"=s$age_group_code %chin% c("N","I","NEONATE","INFANT"),
    "Female"=s$reported_sex=="Female","Male"=s$reported_sex=="Male",
    "Sex unknown"=s$reported_sex=="Unrecorded or unknown",
    "Other sex code"=!s$reported_sex %chin% c("Female","Male","Unrecorded or unknown"),
    "Current table outcome recorded"=if (label=="Pregnancy") s$pregnancy_outcome else s$infant_outcome,
    "Appears in both tables"=s$allocated_pregnancy & s$allocated_infant,
    "Indeterminate context"=s$context_unresolved,
    "Study-drug systemic or obstetric hypertension indication"=
      s$indication_group==base$indication_levels[1L],
    "Study-drug transplacental route"=s$transplacental,
    "Oral route only"=s$route_group=="Oral documented","IV route only"=s$route_group=="Intravenous documented",
    "Route unrecorded or unknown"=s$route_group=="Unrecorded or unknown",
    "Primary or secondary suspect role"=s$suspect,
    "United States reporter"=s$geography=="United States",
    "Health professional reporter"=s$reporter=="Health professional",
    "Any serious outcome code"=s$serious,"Hospitalization code"=s$hospitalized,"Death code"=s$death)
  rbindlist(lapply(names(flags),function(item)
    data.table(table_population=label,characteristic=item,group=groups,
      reports=vapply(groups,function(g) sum(s$group==g & flags[[item]] %in% TRUE),1L),
      denominator=vapply(groups,function(g) sum(s$group==g),1L))))
}
features <- rbindlist(lapply(names(cohorts),function(label) feature_table(cohorts[[label]],label)))
annual <- d[,.(reports=.N),by=.(year,group)]
allocated_annual <- rbindlist(lapply(names(cohorts),function(label)
  cohorts[[label]][,.(reports=.N,table_population=label),by=.(year,group)]))
reviewed_terms <- rx[term_rules[pregnancy_outcome | infant_outcome],on="pt_key",nomatch=0L][
  ,.(reports=uniqueN(caseid)),by=.(pt_key,pregnancy_outcome,infant_outcome)][order(-reports,pt_key)]
tables <- list(Table_Population_Counts=cohort_counts,Allocation=allocation,
  Characteristics=features,Full_Cohort_Denominators=denominators,
  Reported_Reactions=events,Reporting_Odds_Ratios=model$estimates,
  Model_Diagnostics=model$fits,Clinical_Endpoint_Terms=lookup,
  Allocation_Outcome_Terms=reviewed_terms,Annual_Reporting=annual,
  Annual_Characteristics_Context=allocated_annual,Extraction_Flow=flow)
for (name in names(tables)) fwrite(tables[[name]],file.path(out,paste0(name,".csv")))
print(d[,.(reports=.N),by=.(allocation,allocation_basis)])
print(cohort_counts)
print(model$estimates[contrast=="Labetalol only vs Nifedipine only",
  .(endpoint,a,b,c,d,ror,ror_low,ror_high,concordance)])
