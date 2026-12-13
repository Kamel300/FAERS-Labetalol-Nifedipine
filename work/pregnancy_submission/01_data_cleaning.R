# Pregnancy evidence for nifedipine and labetalol from AERS/FAERS ASCII.
# R >= 4.3 and data.table are required. FAERS_DRUG_DICTIONARY points to
# the sourced v4 CSV. FAERS_REVIEWED_DRUG_VARIANTS may point to adjudicated
# field-specific spelling variants (field, normalized_value, drug, rationale).
# Set FAERS_RAW_DIR to a folder of annual source directories. Set FAERS_RUN_DIR
# to an existing, separate destination. FAERS_SUPPLEMENTAL_DIR optionally supplies
# additional annual source directories. Run with Rscript --vanilla 01_data_cleaning.R.
# FAERS_COHORT_SOURCE and FAERS_COHORT_MANIFEST optionally reuse a completed v4
# extract and its source manifest for the manuscript linkage step.
# This extract uses one retained version per case across the 2004Q1–2026Q3 freeze.
# A reaction term and drug listing co-occur at report level.
suppressPackageStartupMessages(library(data.table))
setDTthreads(min(4L,getDTthreads()))
options(warn=1)

drug_key <- function(x) {
  x[is.na(x)] <- ""
  latin <- which(Encoding(x)=="latin1" & grepl("[^ -~]",x,useBytes=TRUE))
  if (length(latin)) {
    original <- iconv(x[latin],to="latin1")
    decoded <- iconv(original,from="UTF-8",to="UTF-8",sub=NA)
    good <- !is.na(decoded)
    x[latin[good]] <- decoded[good]
  }
  x <- chartr(
    "\u00c0\u00c1\u00c2\u00c3\u00c4\u00c5\u00c7\u00c8\u00c9\u00ca\u00cb\u00cc\u00cd\u00ce\u00cf\u00d1\u00d2\u00d3\u00d4\u00d5\u00d6\u00d9\u00da\u00db\u00dc\u00dd\u00e0\u00e1\u00e2\u00e3\u00e4\u00e5\u00e7\u00e8\u00e9\u00ea\u00eb\u00ec\u00ed\u00ee\u00ef\u00f1\u00f2\u00f3\u00f4\u00f5\u00f6\u00f9\u00fa\u00fb\u00fc\u00fd",
    "AAAAAACEEEEIIIINOOOOOUUUUYAAAAAACEEEEIIIINOOOOOUUUUY", enc2utf8(x))
  x <- chartr("abcdefghijklmnopqrstuvwxyz","ABCDEFGHIJKLMNOPQRSTUVWXYZ",x)
  x <- chartr("\u03b4\u03b5\u03b7","\u0394\u0395\u0397",x)
  trimws(gsub("[^\\p{L}\\p{N}]+"," ",x,perl=TRUE))
}

# Remove trailing strengths and formulations whose tokens are explicitly
# recognized. Names containing these words elsewhere are kept intact.
without_strength <- function(x) {
  strength <- "[0-9]+(?: [0-9]+)? *(?:MCG|MG|G|ML|IU|UNITS?|PERCENT)(?![A-Z])"
  x <- sub(paste0(" ",strength,"(?:[ /]",strength,")*(?= |$)"), " ", x, perl=TRUE)
  trimws(gsub(" +"," ",x))
}

without_form <- function(x) {
  x <- sub("((?:ER|XR|XL|SR|CR|LA|CC|MR|OROS|GITS|RETARD)) [0-9]+$","\\1",x,perl=TRUE)
  x <- sub(" (?:VIA MOTHER|UNKNOWN)$","",x,perl=TRUE)
  x <- sub("^(?:ORAL|INTRAVENOUS) ","",x,perl=TRUE)
  form <- paste0("(?:TABLETS?|CAPSULES?|INJECTION|INJECTABLE|SOLUTION|SUSPENSION|",
    "ORAL|INTRAVENOUS|EXTENDED RELEASE|SUSTAINED RELEASE|PROLONGED RELEASE|",
    "MODIFIED RELEASE|CONTROLLED RELEASE|SLOW RELEASE|ER|XR|XL|SR|CR|LA|CC|MR|OROS|GITS|RETARD)")
  sub(paste0("(?: ",form,")+$"),"",x,perl=TRUE)
}

make_dictionary_matcher <- function(path, review_path, drugs) {
  dictionary <- fread(path,colClasses="character",encoding="UTF-8")
  required <- c("canonical_ingredient","term","normalized_term","matching_status","term_type")
  stopifnot(all(required %chin% names(dictionary)), all(dictionary$canonical_ingredient %chin% drugs),
    all(drugs %chin% dictionary$canonical_ingredient),
    all(drug_key(dictionary$term)==dictionary$normalized_term))
  reviewed <- data.table(field=character(),normalized_value=character(),drug=character())
  if (nzchar(review_path)) {
    reviewed <- fread(review_path,colClasses="character",encoding="UTF-8")
    stopifnot(all(c("field","normalized_value","drug","rationale") %chin% names(reviewed)),
      all(reviewed$field %chin% c("DRUGNAME","PROD_AI")), all(reviewed$drug %chin% drugs),
      all(nzchar(reviewed$rationale)), all(drug_key(reviewed$normalized_value)==reviewed$normalized_value),
      !anyDuplicated(reviewed[,.(field,normalized_value)]))
  }
  if (!"decision" %chin% names(reviewed)) reviewed[,decision:=rep("accept",.N)]
  stopifnot(all(reviewed$decision %chin% c("accept","require ingredient confirmation","withhold")))
  keys <- dictionary[,.(key=normalized_term,drug=canonical_ingredient,matching_status)]
  flagged <- union(keys[matching_status %chin% c("requires spelling confirmation",
    "requires ingredient confirmation"),unique(key)],
    reviewed[decision=="require ingredient confirmation",normalized_value])
  known <- unique(keys[!key %chin% flagged,.(key,drug)])
  if (anyDuplicated(known$key)) stop("An unflagged normalized dictionary name maps to multiple study drugs.")
  known[,compact:=gsub(" ","",key,fixed=TRUE)]
  compact <- known[,.(drug=unique(drug)),by=compact][,n:=.N,by=compact][n==1L]
  accepted <- reviewed[decision=="accept"]
  alias <- setNames(known$drug,known$key)
  stems <- unique(known[,.(key=without_form(key),drug)])[nchar(key)>=5L & !key %chin% flagged]
  stems <- stems[,n:=.N,by=key][n==1L & !key %chin% known$key]
  stem_alias <- setNames(stems$drug,stems$key)
  compact_alias <- setNames(compact$drug[!compact$compact %chin% gsub(" ","",flagged,fixed=TRUE)],
    compact$compact[!compact$compact %chin% gsub(" ","",flagged,fixed=TRUE)])
  look_up <- function(value,field_name) {
    clean <- drug_key(value)
    strength_removed <- without_strength(clean)
    core <- without_form(strength_removed)
    hit <- unname(alias[clean])
    if (anyNA(hit)) hit <- fcoalesce(hit,unname(alias[strength_removed]),unname(alias[core]))
    compact_key <- gsub(" ","",core,fixed=TRUE)
    compact_hit <- fifelse(nchar(compact_key)>=5L,unname(compact_alias[compact_key]),NA_character_)
    hit <- fcoalesce(hit,compact_hit,unname(stem_alias[core]))
    withheld <- reviewed[field==field_name & decision=="withhold",normalized_value]
    blocked_names <- union(flagged,withheld)
    blocked <- clean %chin% blocked_names | strength_removed %chin% blocked_names |
      core %chin% blocked_names
    hit[blocked] <- NA_character_
    initial <- hit
    review <- accepted[field==field_name]
    if (nrow(review)) {
      manual <- unname(setNames(review$drug,review$normalized_value)[clean])
      stopifnot(!any(!is.na(manual) & !is.na(hit) & manual!=hit))
      hit <- fcoalesce(hit,manual)
    }
    list(drug=hit,core=core,clean=clean,reviewed=is.na(initial) & !is.na(hit),blocked=blocked)
  }
  add_generic_matches <- function(matches, lookup) {
    for (drug in drugs) {
      generic <- !lookup$blocked &
        grepl(paste0("(^| )",toupper(drug),"( |$)"),lookup$clean,perl=TRUE)
      matches[generic] <- lapply(matches[generic],union,y=drug)
    }
    matches
  }
  # Exact matching to delimiter-separated names handles multi-ingredient
  # entries. Leave alternatives for the report-level audit.
  resolve <- function(value,field) {
    direct <- look_up(value,field)
    matches <- lapply(direct$drug,function(x) if (is.na(x)) character() else x)
    separators <- grepl("[;+/,\\\\()[\\]]",value,perl=TRUE)
    whole <- direct
    whole$blocked <- whole$blocked | separators
    matches <- add_generic_matches(matches,whole)
    split <- which(separators & !direct$blocked)
    if (length(split)) {
      pieces <- strsplit(value[split],"[;+,/\\\\()[\\]]",perl=TRUE)
      piece <- look_up(unlist(pieces,use.names=FALSE),field)
      hits_by_piece <- lapply(piece$drug,function(x) if (is.na(x)) character() else x)
      hits_by_piece <- add_generic_matches(hits_by_piece,piece)
      row <- rep.int(seq_along(split),lengths(pieces))
      hits <- base::split(unlist(hits_by_piece,use.names=FALSE),rep.int(row,lengths(hits_by_piece)))
      if (length(hits)) {
        indices <- split[as.integer(names(hits))]
        matches[indices] <- Map(union,matches[indices],unname(hits))
      }
    }
    direct$matches <- matches
    direct
  }
  list(resolve=resolve,dictionary=dictionary,flagged=flagged,reviewed=reviewed)
}

review_candidate_names <- function(queries,dictionary) {
  queries <- copy(queries)
  queries[,compact:=gsub(" ","",core,fixed=TRUE)]
  keys <- unique(dictionary[,.(dictionary_term=normalized_term,drug=canonical_ingredient)])
  keys[,reference:=gsub(" ","",dictionary_term,fixed=TRUE)]
  keys[,size:=nchar(reference)]
  observed <- unique(queries[nzchar(compact),compact])
  observed_size <- nchar(observed)
  hits <- rbindlist(lapply(sort(unique(keys$size)),function(n) {
    terms <- unique(keys[size==n,reference])
    eligible <- observed[abs(observed_size-n)<=1L]
    if (!length(eligible)) return(NULL)
    distances <- adist(eligible,terms)
    where <- which(distances<=1L,arr.ind=TRUE)
    close <- data.table(compact=eligible[where[,1]],reference=terms[where[,2]],
      distance=as.integer(distances[where]))
    swapped <- rbindlist(lapply(terms,function(term) {
      letters <- strsplit(term,"",fixed=TRUE)[[1]]
      transposed <- vapply(seq_len(length(letters)-1L),function(i) {
        copy_letters <- letters
        copy_letters[c(i,i+1L)] <- letters[c(i+1L,i)]
        paste(copy_letters,collapse="")
      },"")
      matches <- intersect(transposed[transposed!=term],eligible)
      if (!length(matches)) return(NULL)
      data.table(compact=matches,reference=term,distance=1L)
    }))
    unique(rbindlist(list(close,swapped)))
  }))
  hits <- keys[hits,on="reference",allow.cartesian=TRUE][,.(compact,dictionary_term,drug,distance)]
  out <- hits[queries,on="compact",nomatch=0L,allow.cartesian=TRUE]
  out[,compact:=NULL]
  setorder(out,field,-distinct_cases,distance,normalized_value,drug,dictionary_term)
  out
}

main <- function() {
  say <- function(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  digits <- function(x) !is.na(x) & grepl("^[0-9]+$",x,useBytes=TRUE) &
    !grepl("^0+$",x,useBytes=TRUE)
  id_key <- function(x) ifelse(digits(x),sub("^0+(?=[0-9])","",x,perl=TRUE),NA_character_)
  normalize <- function(x) {
    x[is.na(x)] <- ""
    trimws(gsub("[^A-Z0-9]+"," ",chartr("abcdefghijklmnopqrstuvwxyz",
      "ABCDEFGHIJKLMNOPQRSTUVWXYZ",enc2utf8(x)),useBytes=TRUE))
  }
  local_file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  expanded <- Sys.getenv("FAERS_EXPANDED_CONTEXT")=="1"
  if (expanded) {
    sys.source(file.path(dirname(local_file),"follow_up","expanded_term_rules.R"),envir=environment())
    classify_expansion <- make_expanded_rules(normalize)
  }
  raw <- normalizePath(Sys.getenv("FAERS_RAW_DIR"),winslash="/",mustWork=TRUE)
  supplement <- Sys.getenv("FAERS_SUPPLEMENTAL_DIR", "")
  if (nzchar(supplement)) supplement <- normalizePath(supplement,winslash="/",mustWork=TRUE)
  destination <- Sys.getenv("FAERS_RUN_DIR","")
  if (!nzchar(destination)) destination <- dirname(normalizePath(local_file,winslash="/",mustWork=TRUE))
  run <- normalizePath(destination,winslash="/",mustWork=TRUE)
  prefix <- function(path) paste0(tolower(path),"/")
  inputs <- c(raw, supplement[nzchar(supplement)])
  if (any(startsWith(prefix(run),prefix(inputs)) | startsWith(prefix(inputs),prefix(run)))) {
    stop("Use a destination outside the raw-data tree.")
  }
  if (nzchar(supplement) && (startsWith(prefix(supplement),prefix(raw)) ||
      startsWith(prefix(raw),prefix(supplement)))) stop("Use separate supplemental and primary input folders.")
  lock <- file.path(run,".pregnancy-evidence-lock")
  if (!dir.create(lock,showWarnings=FALSE)) stop("The destination is locked or unwritable.")
  resume <- Sys.getenv("FAERS_PREGNANCY_STAGE_DIR","")
  scratch <- if (nzchar(resume)) normalizePath(resume,winslash="/",mustWork=TRUE) else
    tempfile(".pregnancy-evidence-staging-",tmpdir=run)
  if (nzchar(resume) && (!startsWith(prefix(scratch),prefix(run)) ||
    !startsWith(basename(scratch),".pregnancy-evidence-staging-"))) {
    stop("The checkpoint must be a staging directory under the current run folder.")
  }
  finished <- FALSE
  retain_checkpoint <- Sys.getenv("FAERS_RETAIN_CHECKPOINT")=="1"
  on.exit({
    if (finished && !retain_checkpoint && dir.exists(scratch)) {
      resolved <- normalizePath(scratch,winslash="/",mustWork=TRUE)
      if (resolved!=run && startsWith(prefix(resolved),prefix(run))) unlink(resolved,recursive=TRUE)
    }
    if (dir.exists(lock)) {
      resolved <- normalizePath(lock,winslash="/",mustWork=TRUE)
      if (identical(tolower(resolved),paste0(tolower(run),"/.pregnancy-evidence-lock"))) {
        unlink(resolved,recursive=TRUE)
      }
    }
  },add=TRUE)
  if (!dir.exists(scratch) && !dir.create(scratch)) stop("Cannot create temporary staging.")
  periods <- c(as.vector(t(outer(2004:2025,1:4,function(y,q) paste0(y,"Q",q)))),
    "2026Q1","2026Q2","2026Q3")
  fields <- c("DEMO","REAC","INDI","DRUG")
  index_drugs <- c("labetalol","nifedipine")
  target_pt <- "EXPOSURE DURING PREGNANCY"
  year <- unique(substr(periods,1,4))
  year_files <- setNames(lapply(year,function(y) list.files(file.path(inputs,y),
    full.names=TRUE,recursive=TRUE)),year)
  rel <- function(p) {
    path <- normalizePath(p,winslash="/",mustWork=TRUE)
    if (startsWith(prefix(path),prefix(raw))) return(substring(path,nchar(raw)+2L))
    if (!nzchar(supplement) || !startsWith(prefix(path),prefix(supplement))) stop("Unexpected input path.")
    paste0("FDA_supplement/",substring(path,nchar(supplement)+2L))
  }
  selected_paths <- setNames(vector("list",length(periods)),periods)

  inventory <- rbindlist(lapply(periods,function(q) {
    suffix <- substr(q,3,6)
    files <- year_files[[substr(q,1,4)]]
    rbindlist(lapply(fields,function(kind) {
      standard <- paste0(kind,suffix,".TXT")
      # The retained 2018 Q1 archive uses this alternate FDA DEMO filename.
      # When both names exist, require identical contents before choosing a copy.
      alternate <- if (q=="2018Q1" && kind=="DEMO") "DEMO18Q1_NEW.TXT" else character()
      paths <- files[toupper(basename(files)) %chin% c(standard,alternate)]
      if (!length(paths)) stop("Missing ",q," ",kind," input.")
      relative <- vapply(paths,rel,"")
      ord <- order(nchar(relative),relative,method="radix")
      paths <- paths[ord]
      relative <- relative[ord]
      checks <- if (length(paths)>1L) unname(tools::md5sum(paths)) else NA_character_
      if (length(paths)>1L && (anyNA(checks) || uniqueN(checks)!=1L)) {
        stop("Different copies available for ",q," ",kind,". Inspect the source versions.")
      }
      group <- selected_paths[[q]]
      group[[kind]] <- paths[1]
      selected_paths[[q]] <<- group
      props <- file.info(paths)
      data.table(quarter=q,table=kind,source=relative,path=paths,bytes=props$size,
        modified_utc=format(props$mtime,tz="UTC",usetz=TRUE),
        copy_md5=checks,selected=seq_along(paths)==1L)
    }))
  }))
  say("Inventoried ",length(periods)," complete quarters with ",sum(inventory$selected)," selected files.")

  rx_delete <- "^DELETE[0-9]{2}Q[1-4]\\.TXT$"
  year_contents <- unlist(year_files,use.names=FALSE)
  candidates <- unique(c(year_contents,list.files(file.path(raw,"Deleted"),full.names=TRUE,recursive=TRUE),
    list.files(raw,full.names=TRUE)))
  loose <- candidates[grepl(rx_delete,toupper(basename(candidates)))]
  in_window <- function(names) paste0("20",substr(toupper(basename(names)),7,10)) %chin% periods
  read_delete <- function(lines,label,name) {
    lines <- trimws(sub("^\ufeff","",lines))
    valid <- id_key(lines)
    unexpected <- is.na(valid) & nzchar(lines) &
      !toupper(lines) %chin% c("CASEID","CASE ID","CASE_ID","CASE")
    if (any(unexpected)) stop("Unrecognized case list in ",label)
    keys <- sort(unique(na.omit(valid)),method="radix")
    data.table(source=label,quarter=paste0("20",substr(toupper(basename(name)),7,10)),
      ids=list(keys),distinct_case_ids=length(keys))
  }
  deletion <- lapply(loose[in_window(loose)],function(p)
    read_delete(readLines(p,warn=FALSE,encoding="UTF-8"),rel(p),p))
  archives <- year_contents[grepl("\\.ZIP$",toupper(year_contents))]
  for (archive in archives) {
    entries <- utils::unzip(archive,list=TRUE)
    names <- entries$Name[grepl(rx_delete,toupper(basename(entries$Name)))]
    for (name in names[in_window(names)]) {
      unpack <- tempfile("deleted-",tmpdir=scratch)
      if (!dir.create(unpack)) stop("Cannot stage deletion file from ",rel(archive))
      utils::unzip(archive,files=name,exdir=unpack,junkpaths=TRUE,overwrite=FALSE)
      contents <- readLines(file.path(unpack,basename(name)),warn=FALSE,encoding="UTF-8")
      deletion[[length(deletion)+1L]] <- read_delete(contents,paste0(rel(archive),"!",name),name)
    }
  }
  del <- if (length(deletion)) rbindlist(deletion) else data.table(source=character(),
    quarter=character(),ids=list(),distinct_case_ids=integer())
  for (q in unique(del$quarter)) {
    sets <- del[quarter==q,ids]
    if (!all(vapply(sets,identical,logical(1),sets[[1]]))) stop("Deletion list content differs in ",q)
  }
  deleted <- unique(unlist(del$ids,use.names=FALSE))
  say("Validated case-deletion lists from ",uniqueN(del$quarter)," quarters.")

  bad <- list()
  audit <- list()
  read_table <- function(q,kind,extra=character()) {
    path <- selected_paths[[q]][[kind]]
    hdr <- readLines(path,n=1L,warn=FALSE,encoding="latin1")
    columns <- tolower(trimws(strsplit(hdr,"$",fixed=TRUE)[[1]]))
    columns[1] <- sub("^(\ufeff|\u00ef\u00bb\u00bf)","",columns[1])
    if (anyDuplicated(columns)) stop("Duplicate column in ",q," ",kind)
    expected_age <- if (q<"2012Q4") "AERS" else "FAERS"
    alias <- list(primaryid=c("primaryid","isr"),caseid=c("caseid","case"),
      caseversion=c("caseversion","foll_seq"),fda_dt="fda_dt",pt="pt",
      drugname="drugname",prod_ai="prod_ai",role="role_cod",
      indi_pt="indi_pt", drug_seq="drug_seq", indi_drug_seq=c("indi_drug_seq","drug_seq"),
      age="age",age_cod="age_cod",age_grp="age_grp",sex=c("sex","gndr_cod","gndr"),
      event_dt="event_dt",init_fda_dt="init_fda_dt",
      occp_cod="occp_cod",rept_cod="rept_cod",reporter_country="reporter_country",
      occr_country="occr_country",route="route",dose_form="dose_form",
      outc_cod=c("outc_cod","outc_code"))
    base_fields <- switch(kind,DEMO=c("primaryid","caseid","caseversion","fda_dt"),
      REAC=c("primaryid","caseid","pt"),INDI=c("primaryid","caseid","indi_drug_seq","indi_pt"),
      DRUG=c("primaryid","caseid","drug_seq","drugname","prod_ai","role"),
      OUTC=c("primaryid","caseid","outc_cod"))
    wanted <- c(base_fields,extra)
    indices <- setNames(vapply(wanted,function(name) {
      keys <- match(alias[[name]],columns)
      available <- keys[!is.na(keys)]
      if (length(available)) available[1] else NA_integer_
    },0L),wanted)
    required <- setdiff(base_fields,c("prod_ai",
      if (expected_age=="AERS" && kind!="DEMO") "caseid" else character()))
    if (anyNA(indices[required])) stop("Missing required columns in ",q," ",kind)
    version_id_column <- if (expected_age=="AERS") "isr" else "primaryid"
    if (columns[indices[["primaryid"]]]!=version_id_column) stop("Unexpected report-ID schema in ",q," ",kind)
    chosen_fields <- indices[!is.na(indices)]
    read_once <- function(input) {
      warning_messages <- character()
      y <- withCallingHandlers(fread(input,sep="$",quote="",header=TRUE,fill=FALSE,
        colClasses="character",select=unname(chosen_fields),encoding="Latin-1",
        blank.lines.skip=TRUE,showProgress=FALSE,na.strings=NULL),
        warning=function(w) {
          warning_messages <<- c(warning_messages,conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      setnames(y,names(chosen_fields))
      list(data=y,warnings=warning_messages)
    }
    attempt <- read_once(path)
    n_bad <- 0L
    n_legacy_trailers <- 0L
    n_split_records <- 0L
    if (length(attempt$warnings)) {
      sanitized <- file.path(scratch,"sanitized.txt")
      input <- file(path,"rb")
      output <- file(sanitized,"wb")
      problems <- list()
      tryCatch({
        writeLines(readLines(input,1L,warn=FALSE,encoding="latin1"),output,useBytes=TRUE)
        carry <- character()
        repeat {
          more <- readLines(input,50000L,warn=FALSE,encoding="latin1")
          lines <- c(carry,more)
          if (!length(lines)) break
          if (kind=="DRUG") {
            # Empty lines can occur between the two pieces of a split record.
            lines <- lines[nzchar(trimws(lines))]
            if (!length(lines)) {
              carry <- character()
              next
            }
          }
          nfields <- nchar(lines,type="bytes")-
            nchar(gsub("$","",lines,fixed=TRUE),type="bytes")+1L
          legacy_extra <- expected_age=="AERS" && (kind=="DRUG" ||
            (kind=="DEMO" && tail(columns,1)=="reporter_country"))
          if (kind=="DRUG") {
            starts_key <- grepl("^[0-9]+\\$",lines,perl=TRUE,useBytes=TRUE)
            tails <- which(nzchar(lines) & !starts_key)
            tails <- tails[tails>1L]
            combined <- nfields[tails-1L]+nfields[tails]-1L
            rebuild <- starts_key[tails-1L] & nfields[tails-1L]<length(columns) &
              (combined==length(columns) |
                (legacy_extra & combined==length(columns)+1L & endsWith(lines[tails],"$")))
            tails <- tails[rebuild]
            lines[tails-1L] <- paste(lines[tails-1L],lines[tails])
            nfields[tails-1L] <- combined[rebuild]
            lines[tails] <- ""
            n_split_records <- n_split_records+length(tails)
          }
          carry <- character()
          if (kind=="DRUG" && length(more) && nzchar(tail(lines,1L)) &&
              tail(nfields,1L)<length(columns)) {
            carry <- tail(lines,1L)
            lines <- head(lines,-1L)
            nfields <- head(nfields,-1L)
          }
          if (legacy_extra) {
            # Some legacy DEMO exports add an unnamed empty field after the
            # declared reporter-country field. The earlier fields are intact.
            extra <- nfields==length(columns)+1L & endsWith(lines,"$")
            lines[extra] <- sub("\\$$","",lines[extra])
            nfields[extra] <- length(columns)
            n_legacy_trailers <- n_legacy_trailers+sum(extra)
          }
          flag <- nzchar(lines) & nfields!=length(columns)
          if (any(flag)) {
            affected <- strsplit(lines[flag],"$",fixed=TRUE)
            get_key <- function(field) {
              idx <- indices[[field]]
              if (is.na(idx)) rep(NA_character_,length(affected)) else
                vapply(affected,function(x) x[idx],"")
            }
            problems[[length(problems)+1L]] <- data.table(
              primaryid=id_key(get_key("primaryid")),caseid=id_key(get_key("caseid")))
          }
          writeLines(lines[nzchar(lines) & !flag],output,useBytes=TRUE)
        }
      },finally={close(input);close(output)})
      records <- rbindlist(problems)
      n_bad <- nrow(records)
      if (!n_bad && !n_legacy_trailers && !n_split_records)
        stop("Unresolved ASCII parser warning in ",q," ",kind,": ",attempt$warnings[1])
      if (n_bad) {
        if (any(is.na(records$primaryid) & is.na(records$caseid))) {
          stop("Malformed row lacks a recoverable report or case key in ",q," ",kind)
        }
        bad[[paste(q,kind)]] <<- records[,.(primaryid,caseid,quarter=q,table=kind)]
      }
      attempt <- read_once(sanitized)
      if (length(attempt$warnings)) stop("Parser warning remains after repair in ",q," ",kind)
    }
    y <- attempt$data
    for (missing in names(indices)[is.na(indices)]) set(y,j=missing,value=rep("",nrow(y)))
    for (key in c("primaryid","caseid")) set(y,j=key,value=id_key(y[[key]]))
    audit[[paste(q,kind)]] <<- data.table(quarter=q,table=kind,schema=expected_age,
      parsed_rows=nrow(y),quarantined_rows=n_bad,rows_without_report_id=sum(is.na(y$primaryid)),
      rows_without_case_id=if (is.na(indices[["caseid"]])) NA_integer_ else sum(is.na(y$caseid)),
      legacy_trailing_fields_repaired=n_legacy_trailers,split_records_repaired=n_split_records,
      product_ingredient_field_present=if (kind=="DRUG") !is.na(indices[["prod_ai"]]) else NA)
    y
  }

  if (Sys.getenv("FAERS_REVIEW_AUDIT_TASK")=="dates") {
    sys.source(file.path(dirname(local_file),"follow_up","expanded_maternal_infant",
      "review_raw_audit.R"),envir=environment())
    review_case_dates(periods,read_table,say,run)
    finished <- TRUE
    return(invisible(NULL))
  }

  study_extract <- function(extract) {
    cases <- extract$case_drug
    name_rows <- extract$drug_name_evidence
    stopifnot(is.data.table(cases),is.data.table(name_rows),
      !anyDuplicated(cases[,.(caseid,drug)]))
    cases[,eligible:=exact_reaction | spelling_variant | other_exposure | linked_indication]
    if (expanded) cases[,eligible:=eligible | expanded_context]
    study_ids <- unique(cases[eligible==TRUE,.(quarter,caseid,primaryid)])
    stopifnot(nrow(study_ids)>0L,!anyDuplicated(study_ids$caseid))
    studies <- file.path(run,"data","processed")
    validation <- file.path(run,"results","data_validation")
    dir.create(studies,recursive=TRUE,showWarnings=FALSE)
    dir.create(validation,recursive=TRUE,showWarnings=FALSE)
    output_files <- vector("list",length(periods))
    outc_inventory <- vector("list",length(periods))
    linkage <- vector("list",length(periods))
    study_parts <- file.path(run,".manuscript-linkage-v2")
    dir.create(study_parts,showWarnings=FALSE)
    target <- cases[caseid %chin% study_ids$caseid]
    names_used <- name_rows[caseid %chin% study_ids$caseid]
    for (i in seq_along(periods)) {
      q <- periods[i]
      keys <- study_ids[quarter==q,.(primaryid,caseid)]
      if (!nrow(keys)) next
      raw_names <- unique(names_used[caseid %chin% keys$caseid,.(caseid,drug,drugname,prod_ai)])
      files <- year_files[[substr(q,1,4)]]
      paths <- files[toupper(basename(files))==paste0("OUTC",substr(q,3L,6L),".TXT")]
      if (!length(paths)) stop("Missing ",q," OUTC input.")
      paths <- paths[order(nchar(vapply(paths,rel,"")),vapply(paths,rel,""))]
      hashes <- unname(tools::md5sum(paths))
      stopifnot(!anyNA(hashes),uniqueN(hashes)==1L)
      selected_paths[[q]][["OUTC"]] <<- paths[1]
      outc_inventory[[i]] <- data.table(quarter=q,source=vapply(paths,rel,""),
        bytes=file.info(paths)$size,md5=hashes,selected=seq_along(paths)==1L)
      checkpoint <- file.path(study_parts,paste0(q,".rds"))
      identity <- list(keys=keys,names=raw_names,files=copy(inventory[quarter==q & selected==TRUE]),
        outc=outc_inventory[[i]],version="manuscript-2")
      if (file.exists(checkpoint)) {
        saved <- readRDS(checkpoint)
        stopifnot(identical(as.list(saved$identity$keys),as.list(keys)),
          identical(as.list(saved$identity$names),as.list(raw_names)),
          identical(as.list(saved$identity$files),as.list(identity$files)),
          identical(as.list(saved$identity$outc),as.list(identity$outc)),
          identical(saved$identity$version,identity$version))
        output_files[[i]] <- saved$tables
        linkage[[i]] <- saved$linkage
        next
      }
      say("Link manuscript records from the raw files ",q)
      mismatches <- list()
      imports <- list()
      linked <- function(kind, extra=character()) {
        data <- read_table(q,kind,extra)
        if (q<"2012Q4" && kind!="DEMO") {
          data <- data[,!"caseid"][keys,on="primaryid",nomatch=0L]
          mismatches[[kind]] <<- 0L
        } else {
          data <- data[primaryid %chin% keys$primaryid]
          mismatches[[kind]] <<- nrow(data[!keys,on=.(primaryid,caseid)])
          data <- data[keys,on=.(primaryid,caseid),nomatch=0L]
        }
        malformed <- bad[[paste(q,kind)]]
        affected <- if (is.null(malformed)) 0L else
          nrow(malformed[primaryid %chin% keys$primaryid | caseid %chin% keys$caseid])
        imports[[kind]] <<- data.table(quarter=q,table=kind,selected_rows=nrow(data),
          selected_cases=uniqueN(data$caseid),wrong_case_rows=mismatches[[kind]],selected_malformed_rows=affected)
        if (affected>0L || mismatches[[kind]]>0L) stop("Selected records have unresolved linkage in ",q," ",kind)
        unique(data)
      }
      demo <- linked("DEMO",c("age","age_cod","age_grp","sex","occp_cod","rept_cod",
        "reporter_country","occr_country"))
      stopifnot(!anyDuplicated(demo$caseid),nrow(demo)==nrow(keys))
      demo[,quarter:=q]
      reactions <- linked("REAC")[nzchar(trimws(pt)),.(caseid,pt=trimws(pt))]
      outcomes <- linked("OUTC")[nzchar(trimws(outc_cod)),.(caseid,outc_cod=normalize(outc_cod))]
      indications <- linked("INDI")[nzchar(trimws(indi_pt)),
        .(caseid,drug_seq=id_key(indi_drug_seq),indi_pt=trimws(indi_pt))]
      drugs <- linked("DRUG",c("route","dose_form"))
      for (name in c("prod_ai","drugname")) set(drugs,i=which(is.na(drugs[[name]])),j=name,value="")
      drugs <- unique(drugs[raw_names,on=.(caseid,drugname,prod_ai),nomatch=0L,allow.cartesian=TRUE,
        .(caseid,drug,drug_seq=id_key(drug_seq),role=normalize(role),route=trimws(route),
          dose_form=trimws(dose_form))])
      selected_drugs <- target[caseid %chin% keys$caseid,.(caseid,drug)]
      stopifnot(nrow(selected_drugs[!drugs,on=.(caseid,drug)])==0L,
        nrow(drugs[!selected_drugs,on=.(caseid,drug)])==0L)
      output_files[[i]] <- list(demo=demo,reactions=unique(reactions),outcomes=unique(outcomes),
        drugs=drugs,indications=unique(indications))
      linkage[[i]] <- rbindlist(imports)
      staging_file <- paste0(checkpoint,".tmp")
      saveRDS(list(identity=identity,tables=output_files[[i]],linkage=linkage[[i]]),staging_file)
      stopifnot(file.rename(staging_file,checkpoint))
    }
    files <- Filter(Negate(is.null),output_files)
    linked_tables <- lapply(names(files[[1]]),function(n)
      rbindlist(lapply(files,"[[",n),use.names=TRUE))
    names(linked_tables) <- names(files[[1]])
    stopifnot(uniqueN(linked_tables$demo$caseid)==nrow(study_ids))
    linked_tables$case_drug <- target
    linked_tables$term_evidence <- extract$term_evidence[caseid %chin% study_ids$caseid]
    saveRDS(linked_tables,file.path(studies,"Pregnancy_Analysis_Records.rds"))
    fwrite(rbindlist(linkage),file.path(validation,"Manuscript_Linkage_Audit.csv"))
    fwrite(rbindlist(outc_inventory),file.path(validation,"OUTC_Source_Manifest.csv"))
    writeLines("Raw manuscript linkage complete.",file.path(validation,"LINKAGE_COMPLETE"))
    say("Linked raw manuscript records for ",nrow(study_ids)," distinct cases.")
  }
  prior_cohort <- Sys.getenv("FAERS_COHORT_SOURCE","")
  if (expanded && nzchar(prior_cohort)) stop("Expanded extraction requires a new raw scan.")
  if (nzchar(prior_cohort)) {
    prior_manifest <- Sys.getenv("FAERS_COHORT_MANIFEST","")
    if (!nzchar(prior_manifest)) stop("Supply FAERS_COHORT_MANIFEST with the prior extract.")
    observed <- fread(prior_manifest,colClasses="character",na.strings=NULL)
    scan <- inventory[,!"path"]
    stopifnot(identical(names(observed),names(scan)),nrow(observed)==nrow(scan))
    for (col in setdiff(names(observed),"copy_md5"))
      stopifnot(identical(observed[[col]],as.character(scan[[col]])))
    stopifnot(identical(observed[!is.na(copy_md5) & nzchar(copy_md5),copy_md5],
      scan[!is.na(copy_md5),copy_md5]))
    study_extract(readRDS(prior_cohort))
    finished <- TRUE
    return(invisible(NULL))
  }

  # Classify the distinct verbatim coded terms, then join classes to rows.
  target_compact <- gsub(" ","",target_pt,fixed=TRUE)
  chars <- strsplit(target_compact,"",fixed=TRUE)[[1]]
  transposed <- vapply(seq_len(length(chars)-1L), function(i) {
    swapped <- chars
    swapped[c(i,i+1L)] <- chars[c(i+1L,i)]
    paste(swapped,collapse="")
  }, "")
  outside <- paste0("(^| )(PATERNAL|FATHER|PRECONCEPTION|PRE CONCEPTION|PRE PREGNANCY|",
    "BEFORE (THE )?PREGNANCY|PRIOR TO (THE )?PREGNANCY|POSTPARTUM|POST PARTUM|",
    "POSTNATAL|POST NATAL|LACTAT(ION|ING)|BREAST ?FEED(ING)?|BREAST ?MILK)( |$)")
  negative <- paste0("(^| )(PREGNANCY TEST NEGATIVE|NEGATIVE PREGNANCY TEST|FALSE POSITIVE|",
    "FALSE NEGATIVE|NO PREGNANCY|NOT PREGNANT|PREGNANCY EXCLUDED|PREGNANCY RULED OUT|",
    "PREGNANCY TEST|PREGNANCY TEST INDETERMINATE|PREGNANCY TEST UNKNOWN|",
    "PREGNANCY TEST NOT PERFORMED|PREGNANCY TEST ABNORMAL|PREGNANCY TEST QUESTIONABLE|",
    "PLANNED PREGNANCY|PREGNANCY PLANNING|PREGNANCY DESIRE|PREGNANCY DESIRED|",
    "PREGNANCY PREVENTION|PREVENTION OF PREGNANCY|PREGNANCY RISK|HISTORY OF|",
    "FAMILY HISTORY|FALSE PREGNANCY|PSEUDOCYESIS)( |$)")
  prenatal <- paste0("(^| )(PREGNAN(CY|CIES|T)|PRE ?NATAL|ANTE ?NATAL|ANTE ?PARTUM|",
    "IN UTERO|TRANS ?PLACENTAL|GESTATION(AL)?|TRIMESTER|GRAVIDARUM)( |$)")
  exposure <- paste0("(^| )(EXPOSURE|EXPOSED|DRUG USE|MEDICATION USE|",
    "MATERNAL IMMUNI[ZS]ATION|MATERNAL (FOETAL|FETAL) THERAPY|",
    "MATERNAL THERAPY TO ENHANCE (FOETAL|FETAL) LUNG MATURITY|",
    "MATERNAL DRUGS AFFECTING (FETUS|FOETUS))( |$)")
  specific_exposure <- paste0("(^| )(MATERNAL DRUGS AFFECTING (FETUS|FOETUS)|",
    "MATERNAL IMMUNI[ZS]ATION|MATERNAL (FOETAL|FETAL) THERAPY|",
    "MATERNAL THERAPY TO ENHANCE (FOETAL|FETAL) LUNG MATURITY|",
    "MATERNAL EXPOSURE DURING (DELIVERY|LABOU?R|CHILDBIRTH)|",
    "TRANS ?PLACENTAL EXPOSURE)( |$)")
  obstetric <- paste0("(^| )(PREECLAMPSIA|PRE ECLAMPSIA|ECLAMPSIA|HELLP|TOCOLYSIS|",
    "PRETERM LABOU?R|PREMATURE LABOU?R|THREATENED LABOU?R|LABOU?R PREMATURE|",
    "PRETERM DELIVERY|PREMATURE DELIVERY|DELIVERY PREMATURE|EARLY DELIVERY|",
    "PREMATURE (BABY|INFANT|BIRTH|RUPTURE OF MEMBRANES)|",
    "PRETERM (BABY|INFANT|BIRTH|RUPTURE OF MEMBRANES)|",
    "INFANT PREMATURE|OBSTETRIC|GRAVIDA|LABOU?R INDUCTION|",
    "LIVE BIRTH|STILL ?BIRTH|MISCARRIAGE|SPONTANEOUS ABORTION|ABORTION SPONTANEOUS|",
    "MISSED ABORTION|THREATENED ABORTION|ECTOPIC GESTATION|",
    "ABORTION (INDUCED|INCOMPLETE|COMPLETE|FAILED|SEPTIC|MISSED|THREATENED)|",
    "AMNIOTIC|OLIGOHYDRAMNIOS|POLYHYDRAMNIOS|PLACENTAL|PLACENTA|",
    "CHORIOAMNIONITIS|CAESAREAN SECTION|CESAREAN SECTION|",
    "FETAL|FOETAL|FETUS|FOETUS|INTRAUTERINE|INTRA UTERINE)( |$)")
  nonspecific <- paste0("(^| )(FETAL H[AE]+MOGLOBIN|FOETAL H[AE]+MOGLOBIN|",
    "ALPHA ?FETO ?PROTEIN|PREGNANCY EXPOSURE REGISTRY|GESTATIONAL CARRIER|",
    "PLACENTAL GROWTH FACTOR)( |$)")
  classify <- function(field, values) {
    x <- data.table(term=unique(values))
    x <- x[!is.na(term) & nzchar(term)]
    x[, clean:=normalize(term)]
    x[, compact:=gsub(" ","",clean,fixed=TRUE)]
    close_length <- abs(nchar(x$compact)-nchar(target_compact))<=1L
    close <- rep(FALSE,nrow(x))
    if (any(close_length)) close[close_length] <-
      as.vector(adist(x$compact[close_length], target_compact, ignore.case=FALSE))<=1L |
      x$compact[close_length] %chin% transposed
    x[, evidence:=NA_character_]
    x[clean==target_pt,evidence:="normalized_exposure_phrase"]
    x[close & is.na(evidence),evidence:="spelling_variant"]
    exact_label <- if (field=="REAC") "exact_reaction" else "exact_indication_phrase"
    x[toupper(trimws(term))==target_pt,evidence:=exact_label]
    x[, eligible:=!grepl(outside,clean,perl=TRUE) &
      (!grepl(negative,clean,perl=TRUE) |
        grepl("(^| )(POSITIVE PREGNANCY TEST|PREGNANCY TEST POSITIVE)( |$)",clean,perl=TRUE)) &
      !grepl(nonspecific,clean,perl=TRUE)]
    x[is.na(evidence) & eligible &
      (grepl(specific_exposure,clean,perl=TRUE) |
        ((grepl(prenatal,clean,perl=TRUE) |
          grepl("(^| )(FETAL|FOETAL|FETUS|FOETUS)( |$)",clean,perl=TRUE)) &
          grepl(exposure,clean,perl=TRUE))),
      evidence:="other_exposure_term"]
    x[is.na(evidence) & eligible & (clean=="ABORTION" | grepl(prenatal,clean,perl=TRUE) |
      grepl(obstetric,clean,perl=TRUE)),evidence:="pregnancy_context"]
    x[!is.na(evidence),.(term,evidence)]
  }
  evidence_path <- function(q) file.path(scratch,paste0("evidence-",q,".rds"))
  stage_file <- file.path(scratch,"pregnancy-evidence-checkpoint.rds")
  phase <- if (expanded) "maternal-infant-context-1" else "pregnancy-evidence-1"
  staged_fields <- c("raw_hits","unmatched","ambiguous_cases","candidate_cases",
    "before_delete","pregnancy_latest","audit","bad")
  if (file.exists(stage_file)) {
    staged <- readRDS(stage_file)
    stopifnot(identical(staged$phase,phase),
      identical(as.list(staged$inventory),as.list(inventory)),identical(staged$deleted,deleted),
      all(file.exists(vapply(periods,evidence_path,""))))
    list2env(staged[staged_fields],envir=environment())
    say("Restored verified pregnancy and case history checkpoint.")
  } else {
  raw_hits <- setNames(vector("list",length(periods)),periods)
  for (q in periods) {
    say("Pregnancy terms and spelling variants in raw REAC and INDI ",q)
    e <- rbindlist(lapply(c("REAC","INDI"),function(field) {
      source <- read_table(q,field)
      if (field=="REAC") {
        setnames(source,"pt","term")
        source[,drug_seq:=rep(NA_character_,.N)]
      } else {
        setnames(source,c("indi_pt","indi_drug_seq"),c("term","drug_seq"))
        source[,drug_seq:=id_key(drug_seq)]
      }
      dictionary <- classify(field,source$term)
      if (expanded) dictionary <- unique(rbindlist(list(dictionary,classify_expansion(field,source$term))))
      source[dictionary,on="term",nomatch=0L,allow.cartesian=TRUE,
        .(primaryid,caseid,drug_seq,term,evidence,field=rep(field,.N))]
    }))
    if (expanded) {
      # Route and demographic rows are additional discovery paths and are retained
      # with explicit source labels. Route eligibility is checked against drug sequence.
      d_route <- read_table(q,"DRUG","route")
      d_route[, route_key:=gsub(" ","",normalize(route),fixed=TRUE)]
      routes <- d_route[route_key %chin% c("TRANSPLACENTAL","TRANSMAMMARY") &
        !is.na(id_key(drug_seq)),.(primaryid,caseid,drug_seq=id_key(drug_seq),term=route,
          evidence="expanded_route",field="DRUG")]
      d_age <- read_table(q,"DEMO",c("age","age_cod","age_grp"))
      age_units <- c(YR=1,MON=1/12,WK=7/365.25,DY=1/365.25,HR=1/(24*365.25))
      d_age[, years:=suppressWarnings(as.numeric(age))*unname(age_units[normalize(age_cod)])]
      ages <- d_age[normalize(age_grp) %chin% c("N","I","NEONATE","INFANT") |
        (!is.na(years) & years>=0 & years<1),
        .(primaryid,caseid,drug_seq=NA_character_,term="Age under 1 year or neonate / infant age group",
          evidence="expanded_demographics",field="DEMO")]
      e <- unique(rbindlist(list(e,routes,ages)))
      rm(d_route,d_age,routes,ages)
    }
    keys <- unique(e[!is.na(primaryid),.(primaryid,caseid)])
    variants <- unique(e[!is.na(primaryid) &
      evidence %chin% c("normalized_exposure_phrase","spelling_variant"),
      .(primaryid,caseid,field,term,evidence)])[,.(distinct_report_keys=.N),by=.(field,term,evidence)]
    raw_hits[[q]] <- list(rows=nrow(e),keys=keys,unkeyed=sum(is.na(e$primaryid)),
      variants=variants)
    saveRDS(unique(e[!is.na(primaryid)]),evidence_path(q),compress=FALSE)
  }

  linked <- setNames(vector("list",length(periods)),periods)
  unmatched <- setNames(integer(length(periods)),periods)
  ambiguous_cases <- character()
  cache <- function(q) file.path(scratch,paste0(q,".rds"))
  for (q in periods) {
    say("Case keys and version history in raw DEMO ",q)
    census <- read_table(q,"DEMO")
    slim <- unique(census[!is.na(primaryid) & !is.na(caseid)])
    saveRDS(slim,cache(q),compress=FALSE)
    hits <- raw_hits[[q]]$keys
    if (!nrow(hits)) {
      linked[[q]] <- data.table(primaryid=character(),caseid=character(),quarter=character())
      next
    }
    demo_key <- unique(slim[primaryid %chin% hits$primaryid,.(primaryid,caseid)])
    collisions <- demo_key[,.(case_count=uniqueN(caseid)),by=primaryid][case_count>1L,primaryid]
    ambiguous_cases <- union(ambiguous_cases,demo_key[primaryid %chin% collisions,caseid])
    demo_key <- demo_key[!primaryid %chin% collisions]
    if (q<"2012Q4") {
      good <- demo_key[hits[,.(primaryid)],on=.(primaryid),nomatch=0L]
    } else {
      mismatching <- hits[!demo_key,on=.(primaryid,caseid)]
      suspect_ids <- intersect(mismatching$primaryid,demo_key$primaryid)
      ambiguous_cases <- union(ambiguous_cases,c(mismatching[primaryid %chin% suspect_ids,caseid],
        demo_key[primaryid %chin% suspect_ids,caseid]))
      good <- demo_key[hits,on=.(primaryid,caseid),nomatch=0L]
    }
    unmatched[q] <- nrow(hits)-nrow(good)
    linked[[q]] <- unique(good)[,quarter:=q]
  }

  tag_index <- rbindlist(linked)
  candidate_cases <- unique(tag_index$caseid)
  legacy_hits <- unique(tag_index[quarter<"2012Q4",primaryid])
  modern_hits <- unique(tag_index[quarter>="2012Q4",primaryid])
  inventory_versions <- rbindlist(lapply(periods,function(q) {
    d <- readRDS(cache(q))
    ids <- if (q<"2012Q4") legacy_hits else modern_hits
    d[caseid %chin% candidate_cases | primaryid %chin% ids][,quarter:=q]
  }))
  inventory_versions[,schema:=fifelse(quarter<"2012Q4","AERS","FAERS")]
  shares <- unique(inventory_versions[,.(schema,primaryid,caseid)])
  collision <- shares[,.(case_count=uniqueN(caseid)),by=.(schema,primaryid)][case_count>1L]
  if (nrow(collision)) {
    ambiguous_cases <- union(ambiguous_cases,shares[collision,on=.(schema,primaryid),caseid])
  }
  structural <- rbindlist(bad,fill=TRUE)
  if (nrow(structural)) {
    ambiguous_cases <- union(ambiguous_cases,structural[table %chin% c("DEMO","REAC","INDI"),caseid])
    structural[,schema:=fifelse(quarter<"2012Q4","AERS","FAERS")]
    lookup <- unique(structural[table %chin% c("DEMO","REAC","INDI") & !is.na(primaryid),.(schema,primaryid)])
    ambiguous_cases <- union(ambiguous_cases,shares[lookup,on=.(schema,primaryid),nomatch=0L,caseid])
  }
  ambiguous_cases <- intersect(candidate_cases,na.omit(ambiguous_cases))
  all_versions <- inventory_versions[caseid %chin% candidate_cases & !caseid %chin% ambiguous_cases]
  all_versions[,version:=suppressWarnings(as.numeric(caseversion))]
  all_versions[,status_date:=fifelse(grepl("^[0-9]{8}$",fda_dt),fda_dt,"")]
  all_versions[,num_chars:=nchar(primaryid)]
  # FAERS uses case version. For legacy ISR submissions use FDA receipt date
  # and follow-up sequence, then numeric ISR to resolve order within a case.
  all_versions[,primary_order:=fifelse(schema=="FAERS",version,as.numeric(status_date))]
  all_versions[,secondary_order:=fifelse(schema=="FAERS",as.numeric(status_date),version)]
  setorderv(all_versions,c("caseid","schema","primary_order","secondary_order","num_chars",
    "primaryid","quarter"),c(1L,-1L,-1L,-1L,-1L,-1L,-1L),na.last=TRUE)
  latest <- all_versions[!duplicated(caseid)]
  pregnancy_latest <- latest[tag_index,on=.(caseid,primaryid,quarter),nomatch=0L]
  stopifnot(!anyDuplicated(pregnancy_latest$caseid))
  before_delete <- nrow(pregnancy_latest)

  pregnancy_latest <- pregnancy_latest[!caseid %chin% deleted]
  say("Resolved ",nrow(pregnancy_latest)," unique latest cases with a pregnancy term across all drugs.")
  saveRDS(c(list(phase=phase,inventory=inventory,deleted=deleted),
    mget(staged_fields,inherits=FALSE)),stage_file,compress=FALSE)
  }
  if (Sys.getenv("FAERS_STAGE_ONLY")=="1") {
    say("Saved pregnancy and case history checkpoint in ",basename(scratch))
    return(invisible(NULL))
  }

  dictionary_path <- Sys.getenv("FAERS_DRUG_DICTIONARY","")
  if (!nzchar(dictionary_path)) stop("Set FAERS_DRUG_DICTIONARY to the sourced dictionary CSV.")
  review_path <- Sys.getenv("FAERS_REVIEWED_DRUG_VARIANTS","")
  matcher <- make_dictionary_matcher(dictionary_path,review_path,index_drugs)

  scan_drugs <- function(d,audit_names=TRUE) {
    terms <- unique(d[,.(prod_ai,drugname)])
    na_names <- c("prod_ai","drugname")
    for (name in na_names) set(terms,i=which(is.na(terms[[name]])),j=name,value="")
    terms <- unique(terms)
    active <- matcher$resolve(terms$prod_ai,"PROD_AI")
    label <- matcher$resolve(terms$drugname,"DRUGNAME")
    terms[, id:=.I]
    disjunction <- "(^| )(OR|PLACEBO|WITHOUT|NOT TAKEN|DID NOT TAKE|NO (LABETALOL|NIFEDIPINE))( |$)"
    terms[, alternative:=grepl(disjunction,active$clean) | grepl(disjunction,label$clean)]
    terms[, conflict:=mapply(function(a,b) length(a)>0L && length(b)>0L &&
        !all(a %chin% b) && !all(b %chin% a),active$matches,label$matches)]
    terms[, unconfirmed_ingredient:=lengths(active$matches)==0L & lengths(label$matches)>0L &
      !active$clean %chin% c("","NA","N A","NONE","UNKNOWN","UNSPECIFIED","NOT REPORTED",
      "NOT SPECIFIED","NOT AVAILABLE","MISSING","UNK","NULL","UNKNOWN INGREDIENT")]
    terms[, status:=fcase(alternative,"alternative names",conflict,"conflicting study drugs",
      unconfirmed_ingredient,"unconfirmed recorded ingredient",default="resolved")]
    terms[, source:=fcase(active$reviewed,"reviewed PROD_AI",
      lengths(active$matches)>0L,"PROD_AI",label$reviewed,"reviewed DRUGNAME",default="DRUGNAME")]
    terms[, ingredients:=Map(function(a,b) if (length(a)) a else b,active$matches,label$matches)]
    terms[, flagged_name:=active$clean %chin% matcher$flagged | label$clean %chin% matcher$flagged |
      active$core %chin% matcher$flagged | label$core %chin% matcher$flagged]
    terms[flagged_name & lengths(ingredients)==0L & status=="resolved",
      status:="ingredient confirmation required"]
    for (name in na_names) set(d,i=which(is.na(d[[name]])),j=name,value="")
    keyed <- terms[d,on=.(prod_ai,drugname),.(id,primaryid,caseid,drug_seq,role,prod_ai,drugname)]
    unresolved <- terms[(status!="resolved" & lengths(ingredients)>0L) |
      (flagged_name & lengths(ingredients)==0L),.(id,prod_ai,drugname,status,flagged_name)]
    selected <- terms[status=="resolved" & lengths(ingredients)>0L,
      .(ingredient=unlist(ingredients,use.names=FALSE)),by=.(id,source)]
    matched <- keyed[selected,on="id",nomatch=0L,allow.cartesian=TRUE]
    if (!audit_names) return(matched)
    distinct <- keyed[,.(distinct_cases=uniqueN(caseid)),by=id][order(id)]
    stopifnot(identical(distinct$id,terms$id))
    unresolved <- unresolved[distinct,on="id",nomatch=0L]

    collect <- function(field, result, other) {
      other_ingredient <- vapply(other$matches,paste,"",collapse="|")
      x <- data.table(id=terms$id,field=field,raw_value=if (field=="PROD_AI") terms$prod_ai else terms$drugname,
        normalized_value=result$clean,core=result$core,other_field_match=other_ingredient)
      missing <- !lengths(result$matches) & nzchar(result$core)
      if (!any(missing)) return(NULL)
      keys <- unique(keyed[x[missing],on="id",nomatch=0L,
        .(caseid,field,raw_value,normalized_value,core,other_field_match)])
      keys[,.(distinct_cases=uniqueN(caseid)),by=.(field,raw_value,normalized_value,core,other_field_match)]
    }
    candidates <- rbindlist(list(collect("DRUGNAME",label,active),collect("PROD_AI",active,label)))
    list(drugs=matched,unresolved=keyed[id %in% unresolved$id,caseid],
      unresolved_names=unresolved[,!"id"], review_inputs=candidates)
  }

  if (Sys.getenv("FAERS_REVIEW_AUDIT_TASK")=="census") {
    sys.source(file.path(dirname(local_file),"follow_up","expanded_maternal_infant",
      "review_raw_audit.R"),envir=environment())
    review_source_census(periods,read_table,scan_drugs,scratch,deleted,say)
    finished <- TRUE
    return(invisible(NULL))
  }

  match_parts <- list()
  term_parts <- list()
  name_parts <- list()
  review_parts <- list()
  unresolved_parts <- list()
  unresolved <- character()
  for (q in sort(unique(pregnancy_latest$quarter))) {
    say("Link named drugs and pregnancy evidence ",q)
    keys <- pregnancy_latest[quarter==q,.(primaryid,caseid)]
    ev <- readRDS(evidence_path(q))
    audit_key <- paste(q,"DRUG")
    cache_path <- file.path(scratch,paste0("drug-context-",q,".rds"))
    if (file.exists(cache_path)) {
      cached <- readRDS(cache_path)
      d <- cached$rows
      unresolved <- union(unresolved,cached$unresolved)
      audit[[audit_key]] <- cached$audit
    } else {
      source <- read_table(q,"DRUG")
      source[,drug_seq:=id_key(drug_seq)]
      bad_keys <- character()
      if (q<"2012Q4") {
        d <- source[,!"caseid"][keys,on=.(primaryid),nomatch=0L]
      } else {
        wrong <- source[primaryid %chin% keys$primaryid][!keys,on=.(primaryid,caseid),primaryid]
        bad_keys <- keys[primaryid %chin% wrong,caseid]
        d <- source[keys,on=.(primaryid,caseid),nomatch=0L]
      }
      discarded <- bad[[audit_key]]
      if (!is.null(discarded)) bad_keys <- union(bad_keys,
        keys[primaryid %chin% discarded$primaryid | caseid %chin% discarded$caseid,caseid])
      unresolved <- union(unresolved,bad_keys)
      if (retain_checkpoint) {
        staged_cache <- paste0(cache_path,".tmp")
        saveRDS(list(rows=d,unresolved=bad_keys,audit=audit[[audit_key]]),staged_cache,compress=FALSE)
        stopifnot(file.rename(staged_cache,cache_path))
      }
      rm(source)
    }
    ev <- if (q<"2012Q4") ev[,!"caseid"][keys,on=.(primaryid),nomatch=0L] else
      ev[keys,on=.(primaryid,caseid),nomatch=0L]
    if (!nrow(d)) next
    mapped <- scan_drugs(d)
    unresolved <- union(unresolved,mapped$unresolved)
    review_parts[[q]] <- mapped$review_inputs
    unresolved_parts[[q]] <- mapped$unresolved_names
    target <- unique(mapped$drugs[ingredient %chin% index_drugs,.(primaryid,caseid,drug_seq,
      drug=ingredient,role=normalize(role),drugname,prod_ai,mapping_field=source)])
    if (!nrow(target)) next
    name_parts[[q]] <- target[,.(caseid,drug,drugname,prod_ai,mapping_field)]
    listing <- target[,.(suspect=any(role %chin%
      c("PS","SS","PRIMARY SUSPECT","SECONDARY SUSPECT"))),by=.(primaryid,caseid,drug)]
    e <- ev[listing,on=.(primaryid,caseid),nomatch=0L,allow.cartesian=TRUE]
    seqmap <- unique(target[!is.na(drug_seq),.(primaryid,caseid,drug_seq,drug)])
    e[, same_drug_indication:=FALSE]
    e[seqmap,on=.(primaryid,caseid,drug_seq,drug),
      same_drug_indication:=field=="INDI"]
    term_parts[[q]] <- unique(e[,.(caseid,drug,field,term,evidence,same_drug_indication)])
    e[, original_indication:=same_drug_indication & !startsWith(evidence,"expanded_")]
    if (expanded) {
      e[, same_study_route:=FALSE]
      e[seqmap,on=.(primaryid,caseid,drug_seq,drug),same_study_route:=field=="DRUG"]
      e[, expanded_context:=(evidence=="pregnancy_context" |
        (startsWith(evidence,"expanded_") & !startsWith(evidence,"expanded_exclude_"))) &
        (field!="DRUG" | same_study_route)]
    }
    match_parts[[q]] <- e[,.(exact_reaction=any(evidence=="exact_reaction"),
      spelling_variant=any(evidence %chin% c("normalized_exposure_phrase","spelling_variant")),
      other_exposure=any(evidence %chin% c("other_exposure_term","exact_indication_phrase")),
      linked_indication=any(original_indication),
      reaction_context=any(field=="REAC" & evidence=="pregnancy_context"),
      other_indication_context=any(field=="INDI" & !same_drug_indication),
      suspect=any(suspect)),by=.(caseid,primaryid,drug)][,quarter:=q]
    if (expanded) {
      paths <- e[,.(expanded_context=any(expanded_context),
        expanded_reaction=any(expanded_context & field=="REAC"),
        expanded_study_indication=any(expanded_context & same_drug_indication),
        expanded_other_indication=any(expanded_context & field=="INDI" & !same_drug_indication),
        expanded_route=any(expanded_context & field=="DRUG"),
        expanded_demographics=any(expanded_context & field=="DEMO"),
        exclude_tocolysis=any(same_drug_indication & startsWith(evidence,"expanded_exclude_tocolysis")),
        exclude_preterm=any(same_drug_indication & startsWith(evidence,"expanded_exclude_preterm"))),
        by=.(caseid,primaryid,drug)]
      match_parts[[q]] <- merge(match_parts[[q]],paths,by=c("caseid","primaryid","drug"))
    }
  }
  observed <- rbindlist(match_parts)
  if (!expanded) observed[,expanded_context:=FALSE]
  stopifnot(nrow(observed)>0L,!anyDuplicated(observed[,.(caseid,drug)]))
  observed[,tier:=fcase(exact_reaction,"Exact exposure reaction",
    spelling_variant,"Normalized or one-edit exposure phrase",
    other_exposure,"Other explicit pregnancy exposure term",
    linked_indication,"Pregnancy indication linked to the study drug",
    expanded_context,"Expanded maternal, fetal or neonatal context",
    reaction_context,"Other pregnancy-related reaction",
    default="Pregnancy indication elsewhere on the report")]
  if (!expanded) {
    stopifnot(all(observed$exact_reaction | observed$spelling_variant | observed$other_exposure |
      observed$linked_indication | observed$reaction_context | observed$other_indication_context))
    observed[,expanded_context:=NULL]
  }
  observed[,year:=substr(quarter,1,4)]
  observed[,any_unresolved_drug_row:=caseid %chin% unresolved]
  term_evidence <- rbindlist(term_parts)
  drug_name_evidence <- unique(rbindlist(name_parts))
  names_audit <- drug_name_evidence[,.(distinct_cases=uniqueN(caseid)),
    by=.(drug,drugname,prod_ai,mapping_field)][order(drug,-distinct_cases,drugname)]
  say("Check spelling candidates in both raw DRUG fields.")
  empty_review <- data.table(field=character(),raw_value=character(),normalized_value=character(),
    core=character(),other_field_match=character(),distinct_cases=integer())
  candidate_inputs <- rbindlist(c(list(empty_review),review_parts))[,.(distinct_cases=sum(distinct_cases)),
    by=.(field,raw_value,normalized_value,core,other_field_match)]
  candidates <- review_candidate_names(candidate_inputs,matcher$dictionary)
  empty_conflicts <- data.table(prod_ai=character(),drugname=character(),status=character(),
    flagged_name=logical(),distinct_cases=integer())
  conflicts <- rbindlist(c(list(empty_conflicts),unresolved_parts))[,.(distinct_cases=sum(distinct_cases)),
    by=.(prod_ai,drugname,status,flagged_name)][order(-distinct_cases)]
  terms <- term_evidence[,.(distinct_cases=uniqueN(caseid)),
    by=.(drug,field,term,evidence,same_drug_indication)][order(drug,field,-distinct_cases,term)]
  cohort <- observed[,.(nifedipine=any(drug=="nifedipine"),labetalol=any(drug=="labetalol")),
    by=.(caseid,quarter,year)]
  report_by <- function(d,key) d[,.(unique_cases=.N,nifedipine=sum(nifedipine),
    labetalol=sum(labetalol),both=sum(nifedipine & labetalol),
    nifedipine_without_labetalol=sum(nifedipine & !labetalol),
    labetalol_without_nifedipine=sum(labetalol & !nifedipine)),by=key]
  full_periods <- function(d,key,values) {
    empty <- data.table(period=values)
    setnames(empty,"period",key)
    out <- merge(empty,report_by(d,key),by=key,all.x=TRUE)
    for (f in setdiff(names(out),key)) set(out,i=which(is.na(out[[f]])),j=f,value=0L)
    out
  }
  quarterly <- full_periods(cohort,"quarter",periods)
  annual <- full_periods(cohort,"year",year)
  totals <- report_by(cohort[,scope:="2004Q1-2026Q3"],"scope")
  windows <- rbindlist(list(totals,
    report_by(copy(cohort[quarter>="2015Q1" & quarter<="2021Q1"])[,scope:="2015Q1-2021Q1"],"scope")))
  tiers <- observed[,.(unique_cases=.N),by=.(drug,tier)][order(drug,tier)]
  direct <- observed[,.(total=.N,exact_exposure_reaction=sum(exact_reaction),
    spelling_or_format_on_any_row=sum(spelling_variant),
    spelling_or_format_without_exact_reaction=sum(spelling_variant & !exact_reaction),
    other_explicit_exposure_on_any_row=sum(other_exposure),
    pregnancy_indication_linked_to_study_drug=sum(linked_indication),
    any_explicit_exposure_or_linked_indication=sum(exact_reaction | spelling_variant | other_exposure | linked_indication),
    pregnancy_context_only=sum(!(exact_reaction | spelling_variant | other_exposure | linked_indication)),
    with_unresolved_drug_row=sum(any_unresolved_drug_row)),by=drug][order(drug)]
  near <- terms[evidence %chin% c("normalized_exposure_phrase","spelling_variant")]
  raw_near <- rbindlist(lapply(raw_hits,"[[","variants"))
  raw_near <- raw_near[,.(distinct_quarter_report_keys=sum(distinct_report_keys)),
    by=.(field,term,evidence)][order(field,-distinct_quarter_report_keys,term)]
  stopifnot(sum(quarterly$unique_cases)==nrow(cohort),sum(annual$unique_cases)==nrow(cohort),
    sum(tiers$unique_cases)==nrow(observed),sum(direct$total)==nrow(observed),
    totals$nifedipine+totals$labetalol-totals$both==totals$unique_cases)
  rec_audit <- data.table(quarter=periods,
    pregnancy_related_rows=vapply(raw_hits,function(x) x$rows,0L),
    distinct_report_keys=vapply(raw_hits,function(x) nrow(x$keys),0L),
    rows_without_report_id=vapply(raw_hits,function(x) x$unkeyed,0L),
    report_keys_not_linked_to_demo=as.integer(unmatched))
  extraction_checks <- data.table(local_quarters=length(periods),selected_raw_files=sum(inventory$selected),
    duplicate_raw_copies=sum(!inventory$selected),candidate_cases_on_any_version=length(candidate_cases),
    candidate_cases_with_ambiguous_keys=length(ambiguous_cases),
    latest_pregnancy_cases_before_deletions=before_delete,
    latest_pregnancy_cases_removed_by_deletion_lists=before_delete-nrow(pregnancy_latest),
    latest_pregnancy_cases_all_drugs=nrow(pregnancy_latest),quarters_with_deletion_lists=uniqueN(del$quarter))
  observed_info <- file.info(inventory$path)
  stopifnot(identical(observed_info$size,inventory$bytes),
    identical(format(observed_info$mtime,tz="UTC",usetz=TRUE),inventory$modified_utc))

  results_dir <- file.path(run,"results")
  private_dir <- file.path(run,"data","processed")
  dir.create(results_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(private_dir,recursive=TRUE,showWarnings=FALSE)
  metadata_files <- c(dictionary_path,review_path[nzchar(review_path)])
  matching_inputs <- data.table(input=c("drug dictionary","reviewed aliases")[seq_along(metadata_files)],
    file=basename(metadata_files),md5=unname(tools::md5sum(metadata_files)))
  products <- list(Pregnancy_Drug_Totals=totals,Pregnancy_Drug_By_Quarter=quarterly,
    Pregnancy_Drug_By_Year=annual,Pregnancy_Drug_By_Window=windows,
    Pregnancy_Drug_Evidence_Summary=direct,Pregnancy_Drug_Evidence_Tiers=tiers,
    Pregnancy_Terms_Observed=terms,Spelling_And_Format_Variants=near,
    All_Raw_Spelling_And_Format_Candidates=raw_near,Drug_Names_Observed=names_audit,
    Pregnancy_Extraction_Checks=extraction_checks,Pregnancy_Source_Key_Audit=rec_audit,
    Raw_Table_Import_Audit=rbindlist(audit,fill=TRUE),Source_Manifest=inventory[,!"path"],
    Deletion_List_Sources=del[,!"ids"],Drug_Spelling_Candidates=candidates,
    Drug_Name_Conflicts=conflicts,Reviewed_Drug_Spelling_Variants=matcher$reviewed,
    Drug_Matching_Inputs=matching_inputs)
  for (name in names(products)) fwrite(products[[name]],file.path(results_dir,paste0(name,".csv")))
  broad_extract <- list(case_drug=observed,term_evidence=term_evidence,drug_name_evidence=drug_name_evidence)
  saveRDS(broad_extract,file.path(private_dir,"Pregnancy_Drug_Case_Extract.rds"))
  writeLines(capture.output(sessionInfo()),file.path(results_dir,"R_Session.txt"))
  writeLines(c("Pregnancy term and spelling-variant extraction",
    paste(first(periods),"through",last(periods))),file.path(results_dir,"EXTRACTION_COMPLETE"))
  if (Sys.getenv("FAERS_BROAD_ONLY")!="1") study_extract(broad_extract)
  finished <- TRUE
  print(totals)
  print(direct)
  print(tiers)
}
main()
