suppressPackageStartupMessages(library(data.table))
root <- normalizePath(Sys.getenv("FAERS_STUDY_ROOT"),winslash="/",mustWork=TRUE)
run <- file.path(root,"follow_up","expanded_maternal_infant")
out <- file.path(run,"peer_review_results")
write <- function(name,x) fwrite(x,file.path(out,paste0(name,".csv")))
x <- readRDS(file.path(run,"data","processed","Expanded_Maternal_Infant_Records.rds"))
t <- readRDS(file.path(run,"review_audit","dates","case_dates.rds"))
stopifnot(nrow(t)==nrow(x$demo),setequal(t$caseid,x$demo$caseid))
p <- parse(file.path(root,"02_analysis.R"),encoding="UTF-8")
base <- new.env()
eval(p[-length(p)],base)
key <- base$term_key
groups <- c("Labetalol only","Nifedipine only","Both drugs")
members <- unique(x$case_drug[,.(caseid,drug)])[,.(group=if (.N==2L) groups[3L] else
  if (drug=="labetalol") groups[1L] else groups[2L]),by=caseid]
d <- base$characterize(x,members)$demo
d[t,on="caseid",c("init_year","earliest_year","event_date"):=
  .(i.init_fda_year,i.earliest_available_fda_year,i.event_date)]
d[, extract_year:=as.integer(substr(quarter,1,4))]
d[, first_year:=fcoalesce(init_year,earliest_year,extract_year)]
d[, year_basis:=fcase(!is.na(init_year),"INIT_FDA_DT",!is.na(earliest_year),
  "Earliest available FDA_DT",default="Retained extract quarter")]
stopifnot(!anyNA(d$first_year))
annual <- rbindlist(list(d[,.(reports=.N,series="First FDA year"),by=.(year=first_year,group)],
  d[,.(reports=.N,series="Retained extract year"),by=.(year=extract_year,group)]))
write("Annual_Reporting",annual[order(series,year,group)])
write("Date_Field_Audit",d[,.(reports=.N,shifted=sum(first_year!=extract_year),
  before_2004=sum(first_year<2004)),by=.(group,year_basis)])

rx <- unique(x$reactions[,.(caseid,pt_key=key(pt))])[nzchar(pt_key)]
signature <- rx[order(pt_key),.(reaction_signature=paste(pt_key,collapse="|")),by=caseid]
d[signature,on="caseid",reaction_signature:=i.reaction_signature]
d[, country:=key(occr_country)]
d[!(grepl("^[A-Z]{2}$",country) & !country %chin% c("ZZ","XX","NA","UN")),
  country:=key(reporter_country)]
d[, age_key:=paste(age, key(age_cod),sep=" ")]
d[, eligible_match:=nzchar(event_date) & !is.na(age_years) &
  reported_sex %chin% c("Female","Male") & grepl("^[A-Z]{2}$",country) &
  !country %chin% c("ZZ","XX","NA","UN") & !is.na(reaction_signature)]
duplicate_group <- c("event_date","age_key","reported_sex","country","reaction_signature","group")
duplicates <- d[eligible_match==TRUE][order(nchar(caseid),caseid)]
duplicates[, retained_position:=seq_len(.N),by=duplicate_group]
duplicates[, cluster_size:=.N,by=duplicate_group]
remove_ids <- duplicates[retained_position>1L,caseid]
write("Potential_Duplicates",duplicates[,.(eligible_records=.N,
  flagged_records=sum(cluster_size>1L),candidate_clusters=sum(retained_position==1L & cluster_size>1L),
  additional_records=sum(retained_position>1L)),by=group][d[,.(retained=.N),by=group],on="group"])
s <- d[!caseid %chin% remove_ids]
counts <- s[,.(N=.N),by=group]
lookup <- fread(file.path(out,"Clinical_Endpoint_Terms.csv"))
matched <- unique(lookup[rx,on="pt_key",nomatch=0L,.(caseid,endpoint)])
matched <- matched[s[,.(caseid,group)],on="caseid",nomatch=0L]
denom <- counts[match(groups[1:2],group),N]
values <- rbindlist(lapply(unique(lookup$endpoint),function(ep) {
  a <- matched[endpoint==ep & group==groups[1L],.N]
  c <- matched[endpoint==ep & group==groups[2L],.N]
  cells <- c(a,denom[1L]-a,c,denom[2L]-c)
  est <- rep(NA_real_,3)
  if (all(cells>0L) && max(a,c)>=3L) {
    logr <- log(cells[1L])+log(cells[4L])-log(cells[2L])-log(cells[3L])
    est <- exp(logr+c(0,-1,1)*qnorm(.975)*sqrt(sum(1/cells)))
  }
  data.table(analysis="Remove exact duplicate candidates",endpoint=ep,n_first=denom[1L],n_second=denom[2L],
    events_first=a,events_second=c,ror=est[1L],lower=est[2L],upper=est[3L])
}))
write("Duplicate_Sensitivity",values)
print(d[,.(reports=.N,shifted=sum(first_year!=extract_year)),by=year_basis])
print(fread(file.path(out,"Potential_Duplicates.csv")))
