source(file.path(Sys.getenv("FAERS_STUDY_ROOT"),"follow_up/expanded_maternal_infant/13_comparative_analysis.R"),encoding="UTF-8")
dest<-"outputs/Referee_revision"
pathsets<-list(exposure=e[term %chin% life_context & (field=="REAC"|same_drug_indication),caseid],indication=linked_preg_tf,transplacental=x$drugs$caseid[route_key=="TRANSPLACENTAL"],transmammary=x$drugs$caseid[route_key=="TRANSMAMMARY"],infant=d[infant_age==TRUE,caseid],oral=principal[route_group=="Oral documented",caseid])
outcomes<-c("Spontaneous abortion","Premature baby")
ans<-rbindlist(lapply(names(pathsets),function(n)calculate(principal[caseid %chin% pathsets[[n]]],def,events,n)))
fwrite(ans,file.path(dest,"Pathways_and_oral.csv"))
z<-checks[analysis=="Outcome-independent entry"];z[,se:=sqrt(1/events_first+1/(n_first-events_first)+1/events_second+1/(n_second-events_second))];z[,c("family_lower","family_upper"):=.(exp(log(ror)-qnorm(1-.05/24)*se),exp(log(ror)+qnorm(1-.05/24)*se))];fwrite(z,file.path(dest,"Multiplicity.csv"))
counts<-principal[,.(n=.N,missing=sum(linked_missing),missing_prem=sum(linked_missing & caseid %chin% events[endpoint=="Premature baby",caseid])),by=group];fwrite(counts,file.path(dest,"Bias_inputs.csv"))
terms<-c("I(first_year-2015)","factor(age_band)","factor(geography)","factor(reporter)","factor(role_band)","other_suspect","cosuspect1","cosuspect2","cosuspect3")
fits<-list()
meta<-fread(file.path(run,"review_audit/report_sources_checked.csv"),colClasses="character")
principal<-merge(principal,meta,by="caseid",all.x=TRUE)
for(code in c("LIT","SDY","CSM","CR"))principal[,(code):=grepl(paste0("(^|[|])",code,"([|]|$)"),sources)]
principal[,sender_known:=!is.na(sender)&sender!=""];principal[,source_known:=!is.na(sources)&sources!=""]
print(principal[,.(available=sum(source_known),total=.N),by=group]);set.seed(427)
clusters<-list()
for(ep in outcomes)for(var in c("sender","citation")){
 id<-principal[[var]];id[is.na(id)|id==""]<-paste0("#",principal$caseid[is.na(id)|id==""])
 y<-principal$caseid %in% events[endpoint==ep,caseid];L<-principal$labetalol==1
 mat<-rowsum(cbind(L & y,L & !y,(!L) & y,(!L) & (!y))*1,id)
 stopifnot(sum(mat)==nrow(principal),sum(mat[,1])==sum(L & y),sum(mat[,3])==sum(!L & y)); boots<-replicate(2000,{v<-colSums(mat[sample.int(nrow(mat),replace=TRUE),,drop=FALSE]);v[1]*v[4]/(v[2]*v[3])})
 clusters[[length(clusters)+1]]<-data.table(endpoint=ep,cluster=var,clusters=nrow(mat),largest=max(rowSums(mat)),interval_low=quantile(boots,.025,na.rm=TRUE),interval_high=quantile(boots,.975,na.rm=TRUE))
}
fwrite(rbindlist(clusters),file.path(dest,"Cluster_intervals.csv"))
for(ep in outcomes)for(j in 13:13){
 s<-if(j==12)principal[age_band!="Unknown"] else principal
 tt<-if(j<10)head(terms,j) else if(j==10)setdiff(terms,"factor(role_band)") else if(j==11)c(terms,"factor(route_group)") else c(terms,"LIT","SDY","CSM","CR","sender_known","source_known")
 X<-model.matrix(reformulate(c("labetalol",tt)),s);X<-X[,sort(qr(X)$pivot[seq_len(qr(X)$rank)]),drop=FALSE];y<-as.numeric(s$caseid %chin% events[endpoint==ep,caseid]);k<-match("labetalol",colnames(X))
 ev<-function(b,details=FALSE){eta<-drop(X%*%b);p<-plogis(eta);w<-plogis(-eta)*p;I<-crossprod(X,w*X);U<-tryCatch(chol(I),error=function(e)NULL);if(is.null(U))return(-Inf);ll<-sum(y*eta-pmax(eta,0)-log1p(exp(-abs(eta))))+sum(log(diag(U)));if(!details)return(ll);A<-chol2inv(U);h<-w*rowSums((X%*%A)*X);list(ll=ll,I=I,g=drop(crossprod(X,y-p+h*(.5-p))))}
 solvefit<-function(b,fix=FALSE){idx<-if(fix)setdiff(seq_along(b),k) else seq_along(b);for(i in 1:150){z<-ev(b,TRUE);if(max(abs(z$g[idx]))<1e-5)break;delta<-solve(z$I[idx,idx,drop=FALSE],z$g[idx]);step<-1;repeat{v<-b;v[idx]<-b[idx]+step*delta;if(ev(v)>=z$ll-1e-10)break;step<-step/2;if(step<1e-9)stop("line search")};b<-v};stopifnot(i<150);b}
 b<-solvefit(rep(0,ncol(X))); peak<-ev(b); cut<-qchisq(.95,1)/2
 prof<-function(v){bb<-b;bb[k]<-v;ev(solvefit(bb,TRUE))-peak+cut}
 limits<-sapply(c(-1,1),function(side){delta<-.25;while(prof(b[k]+side*delta)>0)delta<-delta*2;uniroot(prof,sort(c(b[k],b[k]+side*delta)),tol=.00002)$root})
 fits[[length(fits)+1]]<-data.table(endpoint=ep,model=j,covariates=paste(tt,collapse="+"),population=if(j==12)"recorded age" else "all",n=nrow(s),events=sum(y),ror=exp(b[k]),lower=exp(limits[1]),upper=exp(limits[2]))
 fwrite(rbindlist(fits),file.path(dest,"Source_models.csv"))
}


