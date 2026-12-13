# Additional raw audits for the peer-revision. Reuse the phase-one source inventory.
review_case_dates <- function(periods,read_table,say,run) {
  d <- readRDS(Sys.getenv("FAERS_REVIEW_COHORT"))$demo
  raw <- rbindlist(lapply(periods,function(q) {
    say("Review date fields ",q)
    read_table(q,"DEMO",c("init_fda_dt","event_dt"))[caseid %chin% d$caseid,
      .(caseid,primaryid,quarter=q,fda_dt,init_fda_dt,event_dt)]
  }))
  full_date <- function(x) {
    good <- grepl("^[0-9]{8}$",x)
    result <- rep("",length(x))
    result[good] <- format(suppressWarnings(as.Date(x[good],format="%Y%m%d")),"%Y%m%d")
    result[is.na(result)] <- ""
    result
  }
  year <- function(x) {
    v <- suppressWarnings(as.integer(substr(x,1,4)))
    v[!grepl("^[0-9]{4}([0-9]{2}){0,2}$",x) | is.na(v) | v<1900L | v>2026L] <- NA_integer_
    v
  }
  raw[, fda_year:=year(fda_dt)]
  years <- raw[!is.na(fda_year),.(earliest_available_fda_year=min(fda_year)),by=caseid]
  last <- unique(raw[d[,.(caseid,primaryid,quarter)],on=.(caseid,primaryid,quarter),nomatch=0L])
  stopifnot(nrow(last)==nrow(d),!anyDuplicated(last$caseid))
  last[, init_fda_year:=year(init_fda_dt)]
  last[, event_date:=full_date(event_dt)]
  last[years,on="caseid",earliest_available_fda_year:=i.earliest_available_fda_year]
  saveRDS(last[,.(caseid,init_fda_year,earliest_available_fda_year,event_date)],
    file.path(run,"case_dates.rds"))
}

review_source_census <- function(periods,read_table,scan_drugs,scratch,deleted,say) {
  checkpoint <- file.path(scratch,"review-census")
  dir.create(checkpoint,showWarnings=FALSE)
  hit <- vector("list",length(periods))
  all_ids <- vector("list",length(periods))
  for (i in seq_along(periods)) {
    q <- periods[i]
    say("Count all study-drug listings ",q)
    demo <- readRDS(file.path(scratch,paste0(q,".rds")))
    all_ids[[i]] <- unique(suppressWarnings(as.integer(demo$caseid)))
    stopifnot(!anyNA(all_ids[[i]]))
    file <- file.path(checkpoint,paste0(q,".rds"))
    if (file.exists(file)) {
      hit[[i]] <- readRDS(file)
      next
    }
    source <- read_table(q,"DRUG")
    # Modern files carry case ID. Legacy ISR keys are joined after matching.
    matches <- unique(scan_drugs(source,audit_names=FALSE)[,.(primaryid,caseid,ingredient)])
    keys <- unique(demo[,.(primaryid,caseid)])
    if (q<"2012Q4") {
      keys <- keys[,if (.N==1L) .(caseid=caseid),by=primaryid]
      matches[,caseid:=NULL]
      matches <- keys[matches,on="primaryid",nomatch=0L]
    } else {
      matches <- matches[keys,on=.(primaryid,caseid),nomatch=0L]
    }
    hit[[i]] <- matches[,quarter:=q]
    saveRDS(hit[[i]],file)
  }
  matched <- rbindlist(hit)
  caseids <- setdiff(unique(matched$caseid),deleted)
  versions <- rbindlist(lapply(periods,function(q) {
    readRDS(file.path(scratch,paste0(q,".rds")))[caseid %chin% caseids][,quarter:=q]
  }))
  versions[, modern:=quarter>="2012Q4"]
  versions[, version:=suppressWarnings(as.numeric(caseversion))]
  versions[, date:=suppressWarnings(as.numeric(fda_dt))]
  versions[, n_digits:=nchar(primaryid)]
  versions[, first_key:=fifelse(modern,version,date)]
  versions[, second_key:=fifelse(modern,date,version)]
  setorderv(versions,c("caseid","modern","first_key","second_key","n_digits","primaryid","quarter"),
    c(1L,-1L,-1L,-1L,-1L,-1L,-1L),na.last=TRUE)
  latest <- versions[!duplicated(caseid),.(caseid,primaryid,quarter)]
  listed <- unique(matched[latest,on=.(caseid,primaryid,quarter),nomatch=0L])
  totals <- listed[,.(labetalol=any(ingredient=="labetalol"),
    nifedipine=any(ingredient=="nifedipine")),by=caseid]
  census <- data.table(
    all_distinct_fda_case_ids=length(setdiff(unique(unlist(all_ids,use.names=FALSE)),as.integer(deleted))),
    with_study_drug_in_latest_report=nrow(totals),
    labetalol_only=totals[labetalol & !nifedipine,.N],nifedipine_only=totals[nifedipine & !labetalol,.N],
    both_drugs=totals[labetalol & nifedipine,.N])
  fwrite(census,Sys.getenv("FAERS_REVIEW_CENSUS"))
  saveRDS(totals,file.path(checkpoint,"latest_study_listings.rds"))
}
