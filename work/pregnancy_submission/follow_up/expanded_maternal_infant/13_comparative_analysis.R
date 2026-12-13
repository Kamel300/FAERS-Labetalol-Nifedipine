# Post-review exploratory analyses. The primary comparison uses outcome-independent entry.
source(file.path(Sys.getenv("FAERS_STUDY_ROOT"),"follow_up","expanded_maternal_infant","11_infant_context.R"))
dates <- readRDS(file.path(run,"review_audit","dates","case_dates.rds"))
d[dates,on="caseid",first_year:=fcoalesce(i.init_fda_year,i.earliest_available_fda_year,as.integer(substr(quarter,1,4)))]
d[, age_band:=fcase(is.na(age_years),"Unknown",age_years<1,"Infant",age_years<15,"1-14",age_years<45,"15-44",default="45+")]
d[, role_band:=fcase(role_PS,"Primary",role_SS,"Secondary",default="Other")]
co <- fread(file.path(run,"review_audit","other_suspects.csv"),colClasses=c(caseid="character"))
stopifnot(all(co$caseid %chin% d$caseid))
d[, other_suspect:=caseid %chin% co$caseid]
principal <- d[independent_evidence==TRUE & group %chin% groups[1:2]]
names_rank <- unique(co[caseid %chin% principal$caseid & name!="UNSPECIFIED",.(caseid,name)])[,.(reports=.N),by=name][order(-reports,name)]
top <- head(names_rank,3)
for(i in 1:3) set(principal,j=paste0("cosuspect",i),value=principal$caseid %chin% co[name==top$name[i],caseid])
fwrite(top,file.path(out,"Adjustment_Cosuspect_Names.csv"))
ht <- c("HYPERTENSION","ESSENTIAL HYPERTENSION","CHRONIC HYPERTENSION","GESTATIONAL HYPERTENSION","PREGNANCY INDUCED HYPERTENSION","PRE ECLAMPSIA","PREECLAMPSIA","SUPERIMPOSED PRE ECLAMPSIA","ECLAMPSIA","HELLP SYNDROME","HYPERTENSIVE CRISIS","HYPERTENSIVE EMERGENCY","HYPERTENSIVE URGENCY","RENAL HYPERTENSION","SECONDARY HYPERTENSION","MALIGNANT HYPERTENSION","DIASTOLIC HYPERTENSION","SYSTOLIC HYPERTENSION","RENOVASCULAR HYPERTENSION","LABILE HYPERTENSION","HYPERTENSIVE ENCEPHALOPATHY","HYPERTENSIVE HEART DISEASE","HYPERTENSIVE NEPHROPATHY","HYPERTENSIVE END ORGAN DAMAGE")
principal[, hypertension:=caseid %chin% linked[term %chin% ht,caseid]]
fwrite(data.table(term=ht),file.path(out,"Hypertension_Indication_Definition.csv"))
checks <- rbindlist(list(calculate(principal,def,events,"Outcome-independent entry"),
calculate(principal[hypertension==TRUE],def,events,"Documented systemic hypertension and independent entry"),
calculate(principal[role_PS==TRUE],def,events,"Primary suspect and independent entry")))
fwrite(checks,file.path(out,"Primary_and_Restricted_Comparisons.csv"))
principal[, labetalol:=as.integer(group=="Labetalol only")]
adjusted <- rbindlist(lapply(c("Spontaneous abortion","Premature baby"),function(ep){
 principal[,event:=as.integer(caseid %chin% events[endpoint==ep,caseid])]
 X <- model.matrix(~labetalol+I(first_year-2015)+factor(age_band)+factor(geography)+factor(reporter)+factor(role_band)+other_suspect+cosuspect1+cosuspect2+cosuspect3,principal)
 y <- principal$event
 fitfun <- function(beta,grad=FALSE){
  eta<-drop(X%*%beta); p<-plogis(eta); w<-plogis(eta)*plogis(-eta)
  I<-crossprod(X,w*X); U<-try(chol(I),silent=TRUE)
  if(inherits(U,"try-error"))return(if(grad) rep(0,ncol(X)) else 1e20)
  if(!grad)return(-sum(y*eta-pmax(eta,0)-log1p(exp(-abs(eta))))-sum(log(diag(U))))
  h<-w*rowSums((X%*%chol2inv(U))*X)
  -drop(crossprod(X,y-p+h*(.5-p)))
 }
 fit<-optim(rep(0,ncol(X)),fitfun,function(b)fitfun(b,TRUE),method="BFGS",control=list(reltol=1e-13,maxit=500))
 score<-max(abs(fitfun(fit$par,TRUE)));stopifnot(fit$convergence==0,score<0.02,nrow(X)==4891)
 k<-match("labetalol",colnames(X));eta<-drop(X%*%fit$par);w<-plogis(eta)*plogis(-eta)
 se<-sqrt(chol2inv(chol(crossprod(X,w*X)))[k,k])
 ci<-exp(fit$par[k]+c(0,-1,1)*qnorm(.975)*se)
 data.table(endpoint=ep,n=nrow(X),events=sum(y),adjusted=ci[1],lower=ci[2],upper=ci[3],max_abs_score=score)
}))
fwrite(adjusted,file.path(out,"Adjusted_Reporting_Odds.csv"))
print(checks[endpoint %chin% c("Spontaneous abortion","Premature baby")]);print(adjusted);print(top)
