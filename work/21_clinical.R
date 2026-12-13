source(file.path(Sys.getenv("FAERS_STUDY_ROOT"),"follow_up/expanded_maternal_infant/11_infant_context.R"),encoding="UTF-8")
ht<-fread(file.path(out,"Hypertension_Indication_Definition.csv"),sep=",")$term
pe<-c("PRE ECLAMPSIA","PREECLAMPSIA","SUPERIMPOSED PRE ECLAMPSIA","HELLP SYNDROME","ECLAMPSIA")
gh<-c("GESTATIONAL HYPERTENSION","PREGNANCY INDUCED HYPERTENSION")
words<-c("EXPOSURE DURING PREGNANCY","DRUG EXPOSURE DURING PREGNANCY","MATERNAL EXPOSURE DURING PREGNANCY","FOETAL EXPOSURE DURING PREGNANCY")
ids<-function(v) unique(linked[term %chin% v,caseid])
pren<-unique(c(e[term %chin% words & (field=="REAC"|same_drug_indication),caseid],x$drugs$caseid[route_key=="TRANSPLACENTAL"],ids(c(pe,gh,"HYPEREMESIS GRAVIDARUM","CHOLESTASIS OF PREGNANCY"))))
s<-d[independent_evidence==TRUE & group %chin% groups[1:2] & caseid %chin% pren]
s[,type:=fcase(caseid %chin% ids(pe),"Preeclampsia spectrum",caseid %chin% ids(gh),"Gestational hypertension",caseid %chin% ids(ht),"Other systemic hypertension",default="Other or unrecorded")]
h<-s[type!="Other or unrecorded"]
co<-fread(file.path(run,"review_audit/other_suspects.csv"),colClasses=c(caseid="character"))
part<-list(Prenatal=s,Hypertension=h,Oral_HTN=h[route_group=="Oral documented"],Suspect_HTN=h[role_PS|role_SS],Linked_prenatal=s[caseid %chin% unique(c(ids(c(pe,gh,words)),x$drugs$caseid[route_key=="TRANSPLACENTAL"]))])
for(t in unique(h$type))part[[t]]<-h[type==t]
z<-rbindlist(lapply(names(part),function(n)calculate(part[[n]],def,events,n)))
fwrite(z,"Clinical_comparisons.csv")
fwrite(s[,.(reports=.N,oral=sum(route_group=="Oral documented"),iv=sum(route_group=="Intravenous documented"),unknown_route=sum(route_group=="Unrecorded or unknown"),PS=sum(role_PS),age_available=sum(!is.na(age_years))),by=.(group,type)],"Clinical_profile.csv")
s[,loss:=caseid %chin% events[endpoint=="Spontaneous abortion",caseid]]
fwrite(unique(co[caseid %chin% s[loss==TRUE,caseid],.(caseid,name)])[s,on="caseid",nomatch=0L][,.(n=.N),by=.(name,group)][order(-n)][1:20],"Loss_cosuspects.csv")

s[,combo:=caseid %chin% co[name=="EFAVIRENZ",caseid] & caseid %chin% co[name=="INSULIN ASPART",caseid]]
s[,burden:=0L];s[co[,.(k=uniqueN(name)),by=caseid],on="caseid",burden:=i.k]

for(n in c(5,10,20,50))part[[paste0("Below_",n)]]<-s[burden<n]
part[["No_other_suspect"]]<-s[burden==0]
part[["Other_or_unrecorded"]]<-s[type=="Other or unrecorded"]
part[["PS_SS"]]<-s[role_PS|role_SS]
z<-rbindlist(lapply(names(part),function(n)calculate(part[[n]],def,events,n)))
fwrite(z,"Clinical_comparisons.csv")
fwrite(s[,.(reports=.N,losses=sum(loss)),by=.(group,band=cut(burden,c(-1,0,4,9,19,49,Inf)))],"Burden.csv")
s[,delivery:=caseid %chin% events[endpoint=="Premature delivery",caseid]]
s[,baby:=caseid %chin% events[endpoint=="Premature baby",caseid]]
fwrite(s[,.(reports=.N,delivery_only=sum(delivery & !baby),baby_only=sum(baby & !delivery),both=sum(baby & delivery),either=sum(baby|delivery)),by=.(group,type)],"Overlap_clinical.csv")
fwrite(s[,.(n=.N,combination=sum(combo),combination_loss=sum(combo & loss),combination_ht=sum(combo & type!="Other or unrecorded"),combination_PS_loss=sum(combo & loss & role_PS)),by=group],"Clinical_cluster.csv")
part[["Exclude_pair"]]<-s[combo==FALSE]
part[["No_indication"]]<-s[linked_missing==TRUE]
part[["IV_HTN"]]<-h[route_group=="Intravenous documented"]
fwrite(rbindlist(lapply(names(part),function(n)calculate(part[[n]],def,events,n))),"Clinical_comparisons.csv")
dates<-readRDS(file.path(run,"review_audit","dates","case_dates.rds"))
principal<-copy(s[type!="Other or unrecorded"])
principal[dates,on="caseid",first_year:=fcoalesce(i.init_fda_year,i.earliest_available_fda_year,as.integer(substr(quarter,1,4)))]
principal[,labetalol:=as.integer(group=="Labetalol only")]
principal[,role_band:=fcase(role_PS,"Primary",role_SS,"Secondary",default="Other")]
principal[,age_band:=fcase(is.na(age_years),"Unknown",age_years<1,"Infant",age_years<15,"1-14",age_years<45,"15-44",default="45+")]
principal[,other_count:=log1p(burden)]
outcomes<-c("Premature delivery","Premature baby","Spontaneous abortion")
terms<-c("factor(type)","I(first_year-2015)","factor(geography)","factor(reporter)","factor(role_band)","other_count","factor(age_band)")
fits<-list()
dest<-"."
for(ep in outcomes)for(j in 1:3){
 s<-principal
 tt<-if(j==1)terms[1] else if(j==2)terms else c(terms,"factor(route_group)")
 X<-model.matrix(reformulate(c("labetalol",tt)),s);X<-X[,sort(qr(X)$pivot[seq_len(qr(X)$rank)]),drop=FALSE];y<-as.numeric(s$caseid %chin% events[endpoint==ep,caseid]);k<-match("labetalol",colnames(X))
 ev<-function(b,details=FALSE){eta<-drop(X%*%b);p<-plogis(eta);w<-plogis(-eta)*p;I<-crossprod(X,w*X);U<-tryCatch(chol(I),error=function(e)NULL);if(is.null(U))return(-Inf);ll<-sum(y*eta-pmax(eta,0)-log1p(exp(-abs(eta))))+sum(log(diag(U)));if(!details)return(ll);A<-chol2inv(U);h<-w*rowSums((X%*%A)*X);list(ll=ll,I=I,g=drop(crossprod(X,y-p+h*(.5-p))))}
 solvefit<-function(b,fix=FALSE){idx<-if(fix)setdiff(seq_along(b),k) else seq_along(b);for(i in 1:50){z<-ev(b,TRUE);if(max(abs(z$g[idx]))<1e-4)break;delta<-solve(z$I[idx,idx,drop=FALSE],z$g[idx]);step<-1;repeat{v<-b;v[idx]<-b[idx]+step*delta;if(ev(v)>=z$ll-1e-10)break;step<-step/2;if(step<1e-9)stop("line search")};b<-v};if(i==50){fn<-function(v){b[idx]<-v;-ev(b)};gr<-function(v){b[idx]<-v;-ev(b,TRUE)$g[idx]};opt<-optim(b[idx],fn,gr,method="BFGS",control=list(reltol=1e-12,maxit=500));b[idx]<-opt$par;stopifnot(max(abs(gr(opt$par)))<0.002)};b}
 b<-solvefit(rep(0,ncol(X))); peak<-ev(b); cut<-qchisq(.95,1)/2
 prof<-function(v){bb<-b;bb[k]<-v;ev(solvefit(bb,TRUE))-peak+cut}
 limits<-sapply(c(-1,1),function(side){delta<-.25;while(prof(b[k]+side*delta)>0)delta<-delta*2;uniroot(prof,sort(c(b[k],b[k]+side*delta)),tol=.00002)$root})
 fits[[length(fits)+1]]<-data.table(endpoint=ep,model=j,covariates=paste(tt,collapse="+"),population=if(j==12)"recorded age" else "all",n=nrow(s),events=sum(y),ror=exp(b[k]),lower=exp(limits[1]),upper=exp(limits[2]))
 fwrite(rbindlist(fits),file.path(dest,"Clinical_models.csv"))
}

