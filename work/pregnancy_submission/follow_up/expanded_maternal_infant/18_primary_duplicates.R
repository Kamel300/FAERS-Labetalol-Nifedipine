root<-Sys.getenv("FAERS_STUDY_ROOT");run<-file.path(root,"follow_up/expanded_maternal_infant")
source(file.path(run,"11_infant_context.R"),encoding="UTF-8")
primary_ids<-d[independent_evidence & group %chin% groups[1:2],caseid]
code<-readLines(file.path(run,"08_review_dates_and_duplicates.R"),encoding="UTF-8")
idx<-grep("^duplicates <- d",code);code<-c(head(code,idx-1),"d <- d[caseid %chin% primary_ids]",tail(code,-(idx-1)))
tempout<-"outputs/Drug_Safety_Revised";code<-sub('write\\("Potential_Duplicates",','fwrite(',code);code<-sub('on="group"\\]\\)','on="group"],file.path(tempout,"Primary_duplicate_coverage.csv"))',code);code<-sub('write\\("Duplicate_Sensitivity",values\\)','fwrite(values,file.path(tempout,"Primary_duplicate_results.csv"))',code)
code<-code[!grepl('^write\\("(Annual_Reporting|Date_Field_Audit)',code)]
eval(parse(text=code[!grepl("^  before_2004=",code)]))
