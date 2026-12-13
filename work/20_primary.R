source(file.path(Sys.getenv("FAERS_STUDY_ROOT"),"follow_up/expanded_maternal_infant/11_infant_context.R"),encoding="UTF-8")
s<-d[independent_evidence==TRUE & group %chin% groups[1:2]]
tab<-s[,.(Total=.N,Age_available=sum(!is.na(age_years)),Infant_marker=sum(infant_age),Female=sum(reported_sex=="Female"),Male=sum(reported_sex=="Male"),Primary=sum(role_PS),Secondary=sum(role_SS),Concomitant=sum(role_C),Missing_indication=sum(linked_missing),Oral=sum(route_group=="Oral documented"),IV=sum(route_group=="Intravenous documented"),Missing_route=sum(route_group=="Unrecorded or unknown"),Health_professional=sum(reporter=="Health professional"),US=sum(geography=="United States"),Serious=sum(serious)),by=group]
fwrite(tab,"Primary_characteristics.csv")
a<-s[,.(reports=.N,prematurity=sum(caseid %chin% events[endpoint=="Premature baby",caseid]),miscarriage=sum(caseid %chin% events[endpoint=="Spontaneous abortion",caseid])),by=.(group,recorded=!is.na(age_years))]
fwrite(a,"Age_strata.csv")
