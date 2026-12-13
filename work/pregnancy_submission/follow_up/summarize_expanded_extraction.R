# Reconcile the broad raw extraction, apply the study-drug indication exclusion,
# and save a case-level extract and aggregate audit tables.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)

run <- Sys.getenv("FAERS_RUN_DIR")
baseline <- Sys.getenv("FAERS_BASELINE_RECORDS")
rules <- Sys.getenv("FAERS_EXPANDED_RULES")
stopifnot(file.exists(baseline),file.exists(rules))
private <- file.path(run,"data","processed")
results <- file.path(run,"results")
stopifnot(file.exists(file.path(results,"data_validation","LINKAGE_COMPLETE")))
x <- readRDS(file.path(private,"Pregnancy_Analysis_Records.rds"))
b <- readRDS(baseline)
cd <- x$case_drug
stopifnot(!anyDuplicated(x$demo$caseid),!anyDuplicated(cd[,.(caseid,drug)]))

normalize <- function(v) {
  v[is.na(v)] <- ""
  trimws(gsub("[^A-Z0-9]+"," ",chartr("abcdefghijklmnopqrstuvwxyz",
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ",enc2utf8(v)),useBytes=TRUE))
}
source(rules,local=TRUE)
rule <- make_expanded_rules(normalize)
context <- x$term_evidence
is_context <- function(label) label=="pregnancy_context" |
  (startsWith(label,"expanded_") & !startsWith(label,"expanded_exclude_"))
text_keys <- unique(context[field %chin% c("REAC","INDI") & is_context(evidence),
  .(field,key=normalize(term),evidence)])
# Congenita is a Latin diagnostic form, including in aplasia cutis congenita.
text_keys[evidence=="expanded_pregnancy_perinatal_spelling" &
  grepl("(^| )CONGENITA( |$)",key),evidence:="expanded_pregnancy_perinatal"]
# Standalone "ectopic" and some uses of "premature" are not pregnancy evidence.
text_keys[, unrelated:=(grepl("(^| )ECTOPIC( |$)",key) &
  !grepl("(^| )(PREGNANCY|GESTATION|EMBRYO|FOETAL|FETAL|MATERNAL|NEONATAL|INFANT|TUBAL|BLIGHTED OVUM)( |$)",key) &
  evidence %chin% c("expanded_pregnancy_perinatal","expanded_pregnancy_perinatal_spelling")) |
  (grepl("(^| )PREMATURE( |$)",key) &
    grepl("(^| )(VENTRICULAR|SUPRAVENTRICULAR|ATRIAL|JUNCTIONAL|EJACULATION|MENOPAUSE|OVARIAN|EPIPHYS(AL|EAL|ES))( |$)",key) &
    !grepl("(^| )(NEONATAL|INFANT|BABY|NEWBORN|DELIVERY|BIRTH|FOETAL|FETAL)( |$)",key) &
    evidence %chin% c("expanded_neonatal_infant","expanded_neonatal_infant_spelling")) |
  (grepl("(^| )POST ?NASAL( |$)",key) & evidence=="expanded_pregnancy_perinatal_spelling")]
reaction_hits <- unique(x$reactions[,.(caseid,term=pt,key=normalize(pt))])[
  text_keys[field=="REAC"],on="key",nomatch=0L,allow.cartesian=TRUE]
indication_hits <- unique(x$indications[,.(caseid,drug_seq,term=indi_pt,key=normalize(indi_pt))])[
  text_keys[field=="INDI"],on="key",nomatch=0L,allow.cartesian=TRUE]
indication_tags <- rule("INDI",x$indications$indi_pt)
excluded_terms <- indication_tags[startsWith(evidence,"expanded_exclude_")]
ind <- unique(x$indications[excluded_terms,on=.(indi_pt=term),nomatch=0L,allow.cartesian=TRUE,
  .(caseid,drug_seq,term=indi_pt,evidence)])
drug_keys <- unique(x$drugs[!is.na(drug_seq),.(caseid,drug_seq,drug)])
study_keys <- unique(drug_keys[,.(caseid,drug_seq)])
indication_hits[, location:="Indication elsewhere or unlinked"]
indication_hits[study_keys,on=.(caseid,drug_seq),location:="Study-drug indication"]
ind[, location:=fifelse(is.na(drug_seq),"INDI without a drug sequence","INDI elsewhere on the report")]
linked_ind <- ind[drug_keys,on=.(caseid,drug_seq),nomatch=0L,allow.cartesian=TRUE]
ind[unique(linked_ind[,.(caseid,drug_seq)]),on=.(caseid,drug_seq),location:="Study-drug INDI"]

d <- cd[,.(quarter=quarter[1L],
  labetalol=any(drug=="labetalol"),nifedipine=any(drug=="nifedipine"),
  baseline_gate=any(exact_reaction | spelling_variant | other_exposure | linked_indication),
  expanded_context=any(expanded_context), reaction=any(expanded_reaction),
  indication_study_drug=any(expanded_study_indication),
  indication_elsewhere=any(expanded_other_indication),
  route=any(expanded_route), infant_demographics=any(expanded_demographics),
  tocolysis_flag=any(exclude_tocolysis), preterm_flag=any(exclude_preterm)),by=caseid]
stopifnot(setequal(d$caseid,x$demo$caseid),all(d$baseline_gate | d$expanded_context))
d[, original:=caseid %chin% b$demo$caseid]
d[, has_reaction:=caseid %chin% x$reactions$caseid]
d[, exclude_tocolysis:=caseid %chin% ind[location=="Study-drug INDI" &
  startsWith(evidence,"expanded_exclude_tocolysis"),caseid]]
d[, exclude_preterm:=caseid %chin% ind[location=="Study-drug INDI" &
  startsWith(evidence,"expanded_exclude_preterm"),caseid]]
stopifnot(all(d$exclude_tocolysis==d$tocolysis_flag),all(d$exclude_preterm==d$preterm_flag))
d[, reaction:=caseid %chin% reaction_hits[unrelated==FALSE,caseid]]
d[, indication_study_drug:=caseid %chin% indication_hits[unrelated==FALSE &
  location=="Study-drug indication",caseid]]
d[, indication_elsewhere:=caseid %chin% indication_hits[unrelated==FALSE &
  location!="Study-drug indication",caseid]]
d[, expanded_context:=reaction | indication_study_drug | indication_elsewhere | route | infant_demographics]
d[, excluded_unrelated_only:=!(baseline_gate | expanded_context)]
review_only <- d[excluded_unrelated_only==TRUE,.N]
d[, excluded:=exclude_tocolysis | exclude_preterm]
d[, group:=fcase(labetalol & nifedipine,"Both drugs listed",
  labetalol,"Labetalol only",default="Nifedipine only")]
make_row <- function(label, mask) {
  data.table(stage=label,reports=sum(mask),
    nifedipine_only=sum(mask & d$group=="Nifedipine only"),
    labetalol_only=sum(mask & d$group=="Labetalol only"),
    both_drugs=sum(mask & d$group=="Both drugs listed"))
}
raw_screen <- make_row("Reports screened before term review",rep(TRUE,nrow(d)))
false_screen <- make_row("Removed after unrelated-term review",d$excluded_unrelated_only)
d <- d[excluded_unrelated_only==FALSE]
flow <- rbindlist(list(
  make_row("Original cohort found in new scan",d$original),
  raw_screen,false_screen,
  make_row("Expanded candidates before indication exclusions",rep(TRUE,nrow(d))),
  make_row("Candidates outside the original cohort",!d$original),
  make_row("Excluded by study-drug tocolysis indication only",d$exclude_tocolysis & !d$exclude_preterm),
  make_row("Excluded by study-drug preterm indication only",d$exclude_preterm & !d$exclude_tocolysis),
  make_row("Excluded by both types of study-drug indications",d$exclude_tocolysis & d$exclude_preterm),
  make_row("Total excluded by study-drug indications",d$excluded),
  make_row("Original-cohort reports excluded",d$original & d$excluded),
  make_row("Newly retrieved reports excluded",!d$original & d$excluded),
  make_row("Retained expanded cohort",!d$excluded),
  make_row("Retained from original cohort",d$original & !d$excluded),
  make_row("Retained outside original cohort",!d$original & !d$excluded),
  make_row("Retained with no nonblank reaction",!d$excluded & !d$has_reaction)))
stopifnot(flow[stage=="Expanded candidates before indication exclusions",reports] ==
  flow[stage=="Total excluded by study-drug indications",reports]+
  flow[stage=="Retained expanded cohort",reports],
  all(flow$reports==rowSums(flow[,.(nifedipine_only,labetalol_only,both_drugs)])))

count_flags <- function(flags) {
  rbindlist(lapply(names(flags),function(name) {
    mask <- flags[[name]]
    data.table(evidence=name,candidates=sum(mask),excluded=sum(mask & d$excluded),
      retained=sum(mask & !d$excluded),retained_new=sum(mask & !d$excluded & !d$original))
  }))
}
paths <- count_flags(list("Original pregnancy gate"=d$baseline_gate,
  "Reaction"=d$reaction,"Study-drug indication"=d$indication_study_drug,
  "Indication elsewhere or unlinked"=d$indication_elsewhere,
  "Study-drug route"=d$route,"Infant/neonate demographics"=d$infant_demographics,
  "Indication elsewhere only"=d$indication_elsewhere & !d$reaction &
    !d$indication_study_drug & !d$route & !d$infant_demographics & !d$baseline_gate))

term_flags <- unique(rbindlist(list(reaction_hits[,.(caseid,location="Reaction",term,evidence,unrelated)],
  indication_hits[,.(caseid,location,term,evidence,unrelated)])))
rejected <- term_flags[unrelated==TRUE,.(reports=uniqueN(caseid)),by=.(location,term,evidence)]
term_flags <- term_flags[unrelated==FALSE]
term_matches <- term_flags[d[,.(caseid,original,excluded)],on="caseid",nomatch=0L]
terms <- term_matches[
  ,.(candidates=uniqueN(caseid),retained=uniqueN(caseid[!excluded]),
    retained_new=uniqueN(caseid[!excluded & !original])),by=.(location,term,evidence)]
setorder(terms,location,-candidates,term,evidence)
categories <- term_matches[,.(candidates=uniqueN(caseid),retained=uniqueN(caseid[!excluded]),
  retained_new=uniqueN(caseid[!excluded & !original])),
  by=.(category=sub("_spelling$","",evidence))][order(category)]
fuzzy <- terms[endsWith(evidence,"_spelling")]
original_fuzzy <- unique(context[evidence %chin% c("spelling_variant","normalized_exposure_phrase"),
  .(caseid,term,evidence,location=fcase(field=="REAC","Reaction",same_drug_indication,
    "Study-drug indication",default="Indication elsewhere or unlinked"))])
original_fuzzy <- original_fuzzy[d[,.(caseid,original,excluded)],on="caseid",nomatch=0L][
  ,.(candidates=uniqueN(caseid),retained=uniqueN(caseid[!excluded]),
    retained_new=uniqueN(caseid[!excluded & !original])),by=.(location,term,evidence)]
fuzzy <- rbindlist(list(fuzzy,original_fuzzy))
exclusions <- ind[,.(reports=uniqueN(caseid)),by=.(location,evidence,term)]
setorder(exclusions,location,evidence,-reports,term)
retained <- d[excluded==FALSE,caseid]
# Apply the term vocabulary to REAC solely to audit preserved records.
reaction_exclusion_words <- rule("INDI",x$reactions$pt)[
  startsWith(evidence,"expanded_exclude_"),unique(term)]
preserved <- x$reactions[caseid %chin% retained & pt %chin% reaction_exclusion_words,uniqueN(caseid)]
unlinked_only <- ind[location!="Study-drug INDI" & caseid %chin% retained,uniqueN(caseid)]
checks <- data.table(check=c("Original reports absent from new scan",
  "Screened reports removed after unrelated-term review",
  "Retained reports with preterm/tocolysis wording in REAC",
  "Retained reports with preterm/tocolysis wording only on a different or unlinked indication",
  "Retained distinct FDA case IDs"),
  reports=c(sum(!b$demo$caseid %chin% d$caseid),review_only,preserved,unlinked_only,length(retained)))
annual <- d[,.(candidates=.N,excluded=sum(excluded),retained=sum(!excluded),
  retained_new=sum(!excluded & !original)),by=.(year=substr(quarter,1,4))][order(year)]

tables <- list(Cohort_Flow=flow,Evidence_Paths=paths,Evidence_Categories=categories,
  Observed_Expanded_Terms=terms,Spelling_Matches=fuzzy,Excluded_Indication_Terms=exclusions,
  Reviewed_Term_Rejections=rejected,Annual_Cohort_Counts=annual,Reconciliation_Checks=checks)
for (name in names(tables)) fwrite(tables[[name]],file.path(results,paste0("Expanded_",name,".csv")))
stage_dirs <- list.dirs(run,recursive=FALSE,full.names=TRUE)
stage_dirs <- stage_dirs[startsWith(basename(stage_dirs),".pregnancy-evidence-staging-")]
if (length(stage_dirs)==1L) {
  checkpoints <- list.files(stage_dirs,"^evidence-.*\\.rds$",full.names=TRUE)
  if (length(checkpoints)==91L) {
    raw_matches <- rbindlist(lapply(checkpoints,function(path) {
      readRDS(path)[endsWith(evidence,"_spelling") | startsWith(evidence,"expanded_intensive_care") |
        evidence %chin% c("spelling_variant","normalized_exposure_phrase"),
        .(rows=.N),by=.(term,evidence,field)]
    }),idcol="quarter_index")
    raw_audit <- raw_matches[,.(quarter_evidence_rows=sum(rows),
      quarters_with_match=uniqueN(quarter_index)),by=.(field,term,evidence)]
    missing_nicu <- setdiff(c("INDI","REAC"),raw_audit[startsWith(evidence,"expanded_intensive_care"),field])
    if (length(missing_nicu)) {
      raw_audit <- rbindlist(list(raw_audit,data.table(field=missing_nicu,
        term="NICU / neonatal intensive or special care terms queried",
        evidence="expanded_intensive_care",quarter_evidence_rows=0L,quarters_with_match=0L)))
    }
    fwrite(raw_audit[order(field,evidence,-quarter_evidence_rows,term)],
      file.path(results,"Expanded_Raw_Spelling_And_NICU_Audit.csv"))
  }
}
final <- lapply(x,function(table) table[caseid %chin% retained])
final$report_evidence <- d[caseid %chin% retained]
stopifnot(nrow(final$demo)==length(retained),!anyDuplicated(final$demo$caseid))
saveRDS(final,file.path(private,"Expanded_Maternal_Infant_Records.rds"))
print(flow)
print(paths)
print(checks)
