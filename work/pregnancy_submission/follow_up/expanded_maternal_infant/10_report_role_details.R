library(data.table)
root <- normalizePath(Sys.getenv("FAERS_STUDY_ROOT"), mustWork=TRUE)
run <- file.path(root,"follow_up","expanded_maternal_infant")
out <- file.path(run,"peer_review_results")
# Use the original definitions through construction of the four linked indication categories.
code <- parse(file.path(run,"07_review_analysis.R"), encoding="UTF-8")
stop_at <- which(vapply(code,function(e) is.call(e) && identical(e[[1]],quote(`<-`)) && identical(e[[2]],quote(feature_expr)),logical(1)))
stopifnot(length(stop_at)==1)
eval(code[seq_len(stop_at-1L)])
loss <- events[endpoint=="Spontaneous abortion",caseid]
d[,role_category:=fcase(role_PS,"Primary suspect",role_SS,"Secondary suspect without primary suspect",
  role_C & !role_I,"Concomitant without suspect or interacting role",
  role_C & role_I,"Concomitant and interacting without suspect role",
  role_I,"Interacting without suspect role",default="Unclassified")]
role <- d[group %chin% groups[1:2],.(reports=.N,spontaneous_abortion=sum(caseid %chin% loss)),by=.(group,role_category)]
stopifnot(sum(role$reports)==5749L,sum(role$spontaneous_abortion)==214L)
fwrite(role,file.path(out,"Spontaneous_Abortion_by_Study_Drug_Role.csv"))
other <- linked[placeholder==FALSE & exposure_wording==FALSE & !grepl(paste(top_ind,collapse="|"),term),unique(caseid)]
tab <- rbindlist(lapply(c("Pregnancy","Infant and neonatal"),function(label){
 s <- if(label=="Pregnancy") d[allocated_pregnancy==TRUE] else d[allocated_infant==TRUE]
 s[,.(other_indication=sum(caseid %chin% other),other_reporter=sum(!reporter %chin% c("Health professional","Consumer")),denominator=.N),by=group][,population:=label]
}))
fwrite(tab,file.path(out,"Characteristics_Other_Categories.csv"))
print(role)
