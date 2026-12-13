source(file.path(Sys.getenv("FAERS_STUDY_ROOT"),"follow_up/expanded_maternal_infant/11_infant_context.R"),encoding="UTF-8")
s<-d[independent_evidence==TRUE & group %chin% groups[1:2]]
a<-s[,.(reports=.N,prematurity=sum(caseid %chin% events[endpoint=="Premature baby",caseid]),miscarriage=sum(caseid %chin% events[endpoint=="Spontaneous abortion",caseid])),by=.(group,age_recorded=!is.na(age_years))]
stopifnot(sum(a$reports)==4891,sum(a[age_recorded==TRUE,prematurity])==237)
print(a)
fwrite(a,"Age_completeness.csv")
