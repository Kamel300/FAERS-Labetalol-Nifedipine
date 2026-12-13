# Run with Rscript --vanilla 02_analysis.R after 01_data_cleaning.R.
# Set FAERS_RUN_DIR to the same directory. Requires R >= 4.3 and data.table.
# Outputs contain aggregate report-level results and figures.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)

term_key <- function(x) {
  x[is.na(x)] <- ""
  trimws(gsub("[^A-Z0-9]+"," ",chartr("abcdefghijklmnopqrstuvwxyz",
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ",enc2utf8(x)),useBytes=TRUE))
}

groups <- c("Nifedipine only","Labetalol only","Both drugs","Both listed, one qualifies")
main_groups <- groups[1:3]
palette <- setNames(c("#126B70","#AA4A27","#63558A"),main_groups)
display_groups <- setNames(c("Nifedipine only","Labetalol only","Both listed, eligible",
  "Both listed, partial"),groups)
indication_levels <- c("Systemic or obstetric hypertension wording","Tocolysis or preterm labor wording",
  "Both treatment contexts","Other recorded indication","Pregnancy exposure wording only",
  "No informative linked indication")

outcome_definitions <- function() {
  data.table(
    domain=c(rep("Hemodynamic",3),rep("Obstetric and fetal",6),rep("Neonatal",3)),
    endpoint=c("Hypotension","Bradycardia","Pulmonary oedema","Premature delivery",
      "Fetal growth restriction","Fetal death","Stillbirth","Spontaneous abortion",
      "Low birth weight baby","Neonatal hypoglycaemia","Neonatal bradycardia","Premature baby"),
    terms=list("Hypotension","Bradycardia",c("Pulmonary oedema","Acute pulmonary oedema","Pulmonary edema",
      "Acute pulmonary edema"),"Premature delivery",c("Foetal growth restriction","Fetal growth restriction"),
      c("Foetal death","Fetal death"),"Stillbirth","Abortion spontaneous","Low birth weight baby",
      c("Hypoglycaemia neonatal","Hypoglycemia neonatal","Neonatal hypoglycaemia","Neonatal hypoglycemia"),
      c("Bradycardia neonatal","Neonatal bradycardia"),"Premature baby"),
    signal=c(rep(TRUE,5),rep(FALSE,4),TRUE,TRUE,FALSE)
  )
}

characterize <- function(x, members) {
  d <- copy(x$demo)
  d[members,on="caseid",group:=i.group]
  stopifnot(!anyDuplicated(d$caseid),all(d$group %chin% groups))
  age_multiplier <- c(YR=1,MON=1/12,WK=7/365.25,DY=1/365.25,HR=1/(24*365.25),DEC=10)
  d[, age_years:=suppressWarnings(as.numeric(age))*unname(age_multiplier[term_key(age_cod)])]
  d[!is.finite(age_years) | age_years<0 | age_years>120,age_years:=NA_real_]
  d[, age_band:=as.character(cut(age_years,c(0,1,12,18,35,56,Inf),right=FALSE,
    labels=c("Under 1 year","1–11 years","12–17 years","18–34 years","35–55 years","56 years or older")))]
  d[is.na(age_band),age_band:="Unrecorded or invalid"]
  d[, reported_sex:=fcase(term_key(sex) %chin% c("F","FEMALE"),"Female",
    term_key(sex) %chin% c("M","MALE"),"Male",term_key(sex) %chin% c("","UNK","UNKNOWN","U","UNSPECIFIED",
      "NOT SPECIFIED","NA","N A","NS"),"Unrecorded or unknown",default="Other")]
  d[, reporter:=fcase(term_key(occp_cod) %chin% c("MD","PH","OT","HP","RN"),"Health professional",
    term_key(occp_cod)=="CN","Consumer",term_key(occp_cod)=="LW","Lawyer",
    term_key(occp_cod) %chin% c("","UN","UNK","UNKNOWN","NA","N A"),"Unrecorded or unknown",default="Other code")]
  missing_country <- c("","XX","ZZ","UNK","UNKNOWN","NA","N A","UN")
  d[, geography:=fcase(term_key(reporter_country) %chin% c("US","USA","UNITED STATES",
    "UNITED STATES OF AMERICA","U S","U S A"),"United States",
    term_key(reporter_country) %chin% missing_country,"Unrecorded or unknown",default="Other reported country")]
  d[, year:=substr(quarter,1,4)]
  patient_group <- term_key(d$age_grp)
  known_infant <- (!is.na(d$age_years) & d$age_years<1) |
    (is.na(d$age_years) & patient_group %chin% c("N","I","NEONATE","INFANT"))
  d[, infant_context:=known_infant]

  index <- unique(x$drugs)
  normalized_route <- term_key(index$route)
  index[, route_group:=fcase(normalized_route %chin% c("ORAL","ORAL USE","PO","BY MOUTH"),"Oral documented",
    normalized_route %chin% c("IV","I V","INTRAVENOUS","INTRAVENOUS BOLUS","INTRAVENOUS DRIP",
      "INTRAVENOUS INFUSION","INTRAVENOUS NOT OTHERWISE SPECIFIED","INTRAVENOUS USE"),"Intravenous documented",
    normalized_route=="TRANSPLACENTAL","Transplacental recorded",
    normalized_route %chin% c("","UNK","UNKNOWN","NOT REPORTED","NOT SPECIFIED","NA","N A"),"",
    default="Other documented route code")]
  recorded <- index[,.(documented=uniqueN(route_group[nzchar(route_group)]),
    route_group=paste(unique(route_group[nzchar(route_group)]),collapse=" | "),
    suspect=any(role %chin% c("PS","SS","PRIMARY SUSPECT","SECONDARY SUSPECT"))),by=caseid]
  recorded[documented==0L,route_group:="Unrecorded or unknown"]
  recorded[documented>1L,route_group:="Multiple recorded routes"]
  d[recorded,on="caseid",c("route_group","suspect"):=.(i.route_group,i.suspect)]

  out <- unique(x$outcomes[nzchar(outc_cod)])
  serious_codes <- c("DE","LT","HO","DS","CA","RI","OT")
  d[, serious:=caseid %chin% out[outc_cod %chin% serious_codes,caseid]]
  d[, outcome_missing:=!serious]
  d[, death:=caseid %chin% out[outc_cod=="DE",caseid]]
  d[, hospitalized:=caseid %chin% out[outc_cod=="HO",caseid]]
  d[, life_threatening:=caseid %chin% out[outc_cod=="LT",caseid]]
  d[, congenital_flag:=caseid %chin% out[outc_cod=="CA",caseid]]
  d[, disability:=caseid %chin% out[outc_cod=="DS",caseid]]
  d[, intervention:=caseid %chin% out[outc_cod=="RI",caseid]]
  d[, other_serious:=caseid %chin% out[outc_cod=="OT",caseid]]
  d[, any_reac:=caseid %chin% x$reactions$caseid]

  linked <- unique(x$indications[unique(index[!is.na(drug_seq),.(caseid,drug_seq)]),
    on=.(caseid,drug_seq),nomatch=0L,.(caseid,indi_pt)])
  linked[, indication:=term_key(indi_pt)]
  explicit_indi <- unique(term_key(x$term_evidence[field=="INDI" &
    evidence %chin% c("exact_indication_phrase","spelling_variant","normalized_exposure_phrase",
      "other_exposure_term"),term]))
  linked[, placeholder:=indication %chin% c("","UNKNOWN","INDICATION UNKNOWN",
    "DRUG USE FOR UNKNOWN INDICATION","PRODUCT USED FOR UNKNOWN INDICATION",
    "NO ADVERSE EVENT","NOT REPORTED","INDICATION NOT REPORTED","NOT SPECIFIED","NA","N A")]
  linked[, exposure_wording:=indication %chin% explicit_indi]
  linked[, nonsystemic_hypertension:=
    grepl("(^| )(PULMONARY|PORTAL|OCULAR|INTRACRANIAL)( |$)",indication) &
    grepl("(^| )HYPERTENSION( |$)",indication)]
  linked[, hypertension:=!nonsystemic_hypertension &
    grepl(paste0("(^| )(HYPERTENSION|HIGH BLOOD PRESSURE|HYPERTENSIVE (CRISIS|EMERGENCY|URGENCY)|",
      "PREECLAMPSIA|PRE ECLAMPSIA|ECLAMPSIA|HELLP)( |$)"),indication)]
  linked[, tocolysis:=grepl(paste0("(^| )(TOCOLYSIS|PRETERM LABOU?R|PREMATURE LABOU?R|",
    "THREATENED LABOU?R|LABOU?R PREMATURE)( |$)"),indication)]
  stopifnot(!any(linked[(placeholder | exposure_wording),hypertension | tocolysis]))
  flags <- linked[,.(htn=any(hypertension),tocolysis=any(tocolysis),
    exposure=any(exposure_wording),other=any(!placeholder & !exposure_wording)),by=caseid]
  d[, indication_group:=indication_levels[6L]]
  d[flags,on="caseid",indication_group:=fcase(i.htn & i.tocolysis,indication_levels[3L],
    i.htn,indication_levels[1L],i.tocolysis,indication_levels[2L],i.other,indication_levels[4L],
    i.exposure,indication_levels[5L],default=indication_levels[6L])]
  list(demo=d,linked=linked,outcomes=out)
}

tabulate_features <- function(d) {
  counts <- d[,.(denominator=.N),by=group]
  flag <- function(section,level,selected) {
    stopifnot(!anyNA(selected))
    values <- d[,.(n=sum(selected[.I])),by=group]
    x <- values[counts,on="group"]
    x[,.(section=section,level=level,group,n,denominator,percent=100*n/denominator)]
  }
  category <- function(section,column,levels) rbindlist(lapply(levels,function(level)
    flag(section,level,d[[column]]==level)))
  rbindlist(list(
    flag("Report characteristics","At least one index drug marked suspect",d$suspect),
    category("Reported age","age_band",c("Under 1 year","1–11 years","12–17 years","18–34 years",
      "35–55 years","56 years or older","Unrecorded or invalid")),
    category("Reported sex","reported_sex",c("Female","Male","Other","Unrecorded or unknown")),
    category("Reporter occupation","reporter",c("Health professional","Consumer","Lawyer","Other code",
      "Unrecorded or unknown")),
    category("Reporter geography","geography",c("United States","Other reported country","Unrecorded or unknown")),
    category("Recorded index drug route","route_group",c("Oral documented","Intravenous documented","Transplacental recorded",
      "Other documented route code","Multiple recorded routes","Unrecorded or unknown")),
    category("Drug-linked indication","indication_group",indication_levels),
    flag("Reported seriousness","At least one FDA seriousness code",d$serious),
    flag("Reported seriousness","Hospitalization",d$hospitalized),
    flag("Reported seriousness","Life-threatening outcome",d$life_threatening),
    flag("Reported seriousness","Death recorded",d$death),
    flag("Reported seriousness","Congenital anomaly code",d$congenital_flag),
    flag("Reported seriousness","Disability code",d$disability),
    flag("Reported seriousness","Intervention to prevent permanent impairment",d$intervention),
    flag("Reported seriousness","Other serious outcome code",d$other_serious),
    flag("Reported seriousness","No recognized seriousness code",d$outcome_missing)
  ))
}

mixture_fit <- function(n,e) {
  stopifnot(length(n)==length(e),all(n>=0),all(e>0))
  lower <- log(c(.005,.015,.005,.015))
  upper <- log(c(1000,100,1000,100))
  lo <- c(lower,qlogis(.001))
  hi <- c(upper,qlogis(.999))
  likelihood <- function(theta) {
    p <- exp(theta[1:4])
    w <- plogis(theta[5])
    a <- log(w)+dnbinom(n,size=p[1],mu=e*p[2],log=TRUE)
    b <- log1p(-w)+dnbinom(n,size=p[3],mu=e*p[4],log=TRUE)
    maximum <- pmax(a,b)
    -sum(maximum+log(exp(a-maximum)+exp(b-maximum)))
  }
  starts <- list(c(.2,.45,4,1.3,.3),c(.5,.6,8,1.4,.5),c(1,.8,1,2,.7),
    c(6,.8,.5,2,.7),c(2,1,20,1,.65),c(.4,.5,1,1.7,.8),c(1,.6,8,1.1,.2),
    c(5,.9,10,1.1,.7),c(.1,.5,1,3,.9))
  fits <- lapply(starts,function(s) optim(c(log(s[1:4]),qlogis(s[5])),likelihood,
    method="L-BFGS-B",lower=lo,upper=hi,control=list(maxit=2500,factr=1e7)))
  converged <- Filter(function(x) x$convergence==0L && is.finite(x$value),fits)
  if (!length(converged)) return(list(parameters=NULL,diagnostic=data.table(
    status="Fit unavailable",cells=length(n),zero_cells=sum(n==0L),starts=length(starts),
    converged=0L,near_optimum=0L)))
  values <- vapply(converged,"[[",0.0,"value")
  best <- converged[[which.min(values)]]
  p <- exp(best$par[1:4])
  w <- plogis(best$par[5])
  if (p[2]>p[4]) {
    p <- p[c(3,4,1,2)]
    w <- 1-w
  }
  list(parameters=c(p,w),diagnostic=data.table(status="Converged",cells=length(n),
    zero_cells=sum(n==0L),starts=length(starts),converged=length(values),
    near_optimum=sum(abs(values-best$value)<.01),log_likelihood=-best$value,
    shape1=p[1],rate1=p[1]/p[2],shape2=p[3],rate2=p[3]/p[4],weight1=w,
    parameter_boundary=any(pmin(abs(best$par-lo),abs(best$par-hi))<.002)))
}

posterior <- function(n,e,p) {
  if (is.null(p) || !is.finite(e) || e<=0) return(rep(NA_real_,3))
  shapes <- p[c(1,3)]
  means <- p[c(2,4)]
  rates <- shapes/means
  logs <- log(c(p[5],1-p[5]))+dnbinom(n,size=shapes,mu=e*means,log=TRUE)
  weights <- exp(logs-max(logs))
  weights <- weights/sum(weights)
  shapes <- shapes+n
  rates <- rates+e
  cdf <- function(q) sum(weights*pgamma(q,shape=shapes,rate=rates))
  bound <- max(qgamma(.999999,shape=shapes,rate=rates))
  values <- c(exp(sum(weights*(digamma(shapes)-log(rates)))),
    vapply(c(.05,.95),function(t) uniroot(function(q) cdf(q)-t,c(0,bound),tol=1e-10)$root,0.0))
  stopifnot(values[2]<=values[1],values[1]<=values[3],
    abs(cdf(values[2])-.05)<1e-5,abs(cdf(values[3])-.95)<1e-5)
  values
}

compare_reporting <- function(events, denominators, rx, selected_terms, definitions) {
  contrasts <- list(
    c("Labetalol only","Nifedipine only"),
    c("Both drugs","Nifedipine only"),
    c("Both drugs","Labetalol only")
  )
  pt_cells <- unique(rx[!pt_key %chin% selected_terms & group %chin% main_groups,
    .(caseid,group,pt_key)])[,.(cases=.N),by=.(group,pt_key)]
  rows <- list()
  diagnostics <- list()
  for (i in seq_along(contrasts)) {
    sides <- contrasts[[i]]
    label <- paste(sides,collapse=" vs ")
    denom <- denominators[match(sides,group),reaction_denominator]
    stopifnot(length(denom)==2L,all(denom>0L))
    relevant <- pt_cells[group %chin% sides]
    pooled <- relevant[,.(total=sum(cases)),by=pt_key]
    train <- merge(CJ(group=sides,pt_key=pooled$pt_key),relevant,all.x=TRUE,by=c("group","pt_key"))
    train[is.na(cases),cases:=0L]
    train[pooled,on="pt_key",expected:=i.total*denom[match(group,sides)]/sum(denom)]
    stopifnot(max(abs(train[,sum(expected),by=pt_key]$V1-pooled[match(train[,unique(pt_key)],pt_key),total]))<1e-8)
    fitted <- mixture_fit(train$cases,train$expected)
    diagnostics[[i]] <- fitted$diagnostic[,contrast:=label]
    rows[[i]] <- rbindlist(lapply(which(definitions$signal),function(j) {
      ep <- definitions$endpoint[j]
      pairs <- events[endpoint==ep & group %chin% sides]
      event <- vapply(sides,function(g) pairs[group==g,.N],1L)
      cells <- c(event[1],denom[1]-event[1],event[2],denom[2]-event[2])
      expected <- sum(event)*denom/sum(denom)
      estimable <- all(cells>0L) && max(event)>=3L
      ror <- c(NA_real_,NA_real_,NA_real_)
      if (estimable) {
        logr <- log(cells[1])+log(cells[4])-log(cells[2])-log(cells[3])
        ror <- exp(logr+c(0,-1,1)*qnorm(.975)*sqrt(sum(1/cells)))
      }
      eb <- if (event[1]>=3L) posterior(event[1],expected[1],fitted$parameters) else rep(NA_real_,3)
      eb_ref <- if (event[2]>=3L) posterior(event[2],expected[2],fitted$parameters) else rep(NA_real_,3)
      signal <- "Neither direction met both criteria"
      if (!estimable || (all(is.na(eb)) && all(is.na(eb_ref)))) signal <- "Sparse or model unavailable"
      if (isTRUE(ror[2]>1 && eb[2]>1)) signal <- sides[1]
      if (isTRUE(ror[3]<1 && eb_ref[2]>1)) signal <- sides[2]
      data.table(contrast=label,numerator=sides[1],comparator=sides[2],
        domain=definitions$domain[j],endpoint=ep,a=cells[1],b=cells[2],c=cells[3],d=cells[4],
        ror=ror[1],ror_low=ror[2],ror_high=ror[3],expected_numerator=expected[1],
        ebgm=eb[1],eb05=eb[2],eb95=eb[3],expected_comparator=expected[2],
        comparator_ebgm=eb_ref[1],comparator_eb05=eb_ref[2],comparator_eb95=eb_ref[3],
        concordance=signal)
    }))
  }
  list(estimates=rbindlist(rows),fits=rbindlist(diagnostics,fill=TRUE))
}

save_figure <- function(directory,stem,width,height,draw) {
  render <- function(open_device, filename, ...) {
    open_device(filename,width,height,...)
    device <- dev.cur()
    on.exit(dev.off(which=device),add=TRUE)
    draw()
  }
  render(pdf,file.path(directory,paste0(stem,".pdf")),useDingbats=FALSE)
  render(png,file.path(directory,paste0(stem,".png")),units="in",res=320)
}

flow_plot <- function(flow,group_counts,evidence) {
  par(mar=c(.2,.2,.2,.2),xpd=NA,bg="white")
  plot.new()
  candidates <- flow[stage=="Cases with broad pregnancy evidence on any version",cases]
  plot.window(c(0,10),c(1.16,if (length(candidates)) 10.03 else 8.35),xaxs="i",yaxs="i")
  number <- function(x) paste0("n = ",format(x,big.mark=",",scientific=FALSE,trim=TRUE))
  box <- function(x,y,w,head,sub,fill="#F4F7F7",stroke="#7A8C8D",cex=.89) {
    rect(x-w/2,y-.49,x+w/2,y+.49,border=stroke,col=fill,lwd=1.2)
    text(x,y+.16,head,font=2,cex=cex,col="#18282A")
    text(x,y-.22,sub,cex=cex*.93,col="#354447")
  }
  link <- function(x0,y0,x1,y1) arrows(x0,y0,x1,y1,length=.07,lwd=1.15,col="#6F7C7D")
  upstream <- flow[stage=="Latest cases with broad pregnancy evidence, any drug",cases]
  if (length(candidates)) {
    box(5,9.48,7.15,"Cases with broad pregnancy evidence on any report version",number(candidates))
    link(5,8.98,5,8.23)
    count_ambiguous <- flow[stage=="Candidates excluded for ambiguous case keys",cases]
    count_lost <- flow[stage=="Retained version without broad pregnancy evidence",cases]
    count_deleted <- flow[stage=="Cases removed by available FDA deletion lists",cases]
    text(5.16,8.88,paste("Ambiguous keys excluded",number(count_ambiguous),sep="  "),adj=0,cex=.66)
    text(5.16,8.60,paste("Evidence absent in latest version",number(count_lost),sep="  "),adj=0,cex=.66)
    text(5.16,8.32,paste("Removed by FDA deletion lists",number(count_deleted),sep="  "),adj=0,cex=.66)
  }
  if (length(upstream)) {
    box(5,7.72,7.0,"Latest cases with broad pregnancy evidence across all drugs",number(upstream))
    link(5,7.22,5,6.75)
  }
  box(5,6.25,6.65,"Cases with broad pregnancy evidence listing either study drug",
    number(flow[stage=="Broad screening cases",cases]))
  box(3.55,4.70,5.0,"Explicit exposure or linked pregnancy indication",
    number(flow[stage=="Included cases",cases]),"#E8F3F1","#568B8A")
  box(8,4.70,3.55,"Pregnancy context evidence only",
    number(flow[stage=="Context only",cases]),cex=.80)
  link(4.8,5.73,3.55,5.21)
  link(5.8,5.73,8,5.21)
  e <- evidence[,.(cases=sum(cases)),by=source]
  p <- c("Explicit exposure only","Linked pregnancy indication only","Explicit exposure and linked indication")
  parts <- number(e[match(p,source),cases])
  link(5,4.20,5,3.93)
  text(5,3.72,paste0("Explicit exposure only  ",parts[1],"     |     Linked indication only  ",
    parts[2],"     |     Both pathways  ",parts[3]),cex=.72,col="#354447")
  xpos <- c(1.32,3.78,6.23,8.68)
  counts <- group_counts[match(groups,group),cases]
  labels <- unname(display_groups)
  for (i in seq_along(xpos)) {
    link(5,3.42,xpos[i],2.58)
    box(xpos[i],2.06,2.34,labels[i],number(counts[i]),
      c("#EAF5F3","#F8EFE9","#F0EDF7","#F5F5F5")[i],cex=.80)
  }
}

annual_plot <- function(annual) {
  par(mar=c(3.9,4.8,1.1,1.0),mgp=c(2.50,.70,0),las=1,bg="white")
  ymax <- max(annual[group %chin% main_groups,cases])
  plot(NA,xlim=c(2004,2026.45),ylim=c(0,ymax*1.2),xlab="Year of retained report extract",ylab="Unique cases",
    xaxt="n",bty="l",cex.axis=.82,cex.lab=.95)
  abline(h=axTicks(2),col="#E5ECEE",lwd=.65)
  abline(v=2025.5,col="#BBC7C8",lty=3)
  abline(v=2012.75,col="#849397",lty=3)
  axis(1,at=seq(2004,2026,2),labels=c(seq(2004,2024,2),"2026*"),cex.axis=.78)
  for (i in seq_along(main_groups)) {
    g <- main_groups[i]
    d <- annual[group==g][order(year)]
    a <- d[year<2026]
    lines(a$year,a$cases,col=palette[g],lwd=2.0,lty=i)
    points(a$year,a$cases,col=palette[g],pch=c(16,17,15)[i],cex=.60)
    points(d[year==2026,year],d[year==2026,cases],col=palette[g],pch=c(1,2,0)[i],cex=.9,lwd=1.4)
  }
  legend("topleft",unname(display_groups[main_groups]),col=palette,lty=1:3,lwd=2,pch=c(16,17,15),bty="n",cex=.82)
}

context_plot <- function(features) {
  d <- features[section=="Drug-linked indication" & group %chin% main_groups]
  sequence <- indication_levels
  t <- dcast(d,level~group,value.var="percent")
  t <- t[match(sequence,level)]
  count_table <- dcast(d,level~group,value.var="n")
  count_table <- count_table[match(sequence,level)]
  order <- rev(main_groups)
  values <- as.matrix(t[,order,with=FALSE])
  counts <- as.matrix(count_table[,order,with=FALSE])
  par(mar=c(4.2,11.7,3.2,.7),mgp=c(2.35,.72,0),las=1,bg="white",xpd=NA)
  b <- barplot(t(values[nrow(values):1,]),horiz=TRUE,beside=TRUE,space=c(.14,1.05),
    col=palette[order],border=NA,xlim=c(0,75),names.arg=rep("",length(sequence)),xlab="Percentage of cases",
    cex.axis=.78,cex.lab=.91)
  labels <- c("Systemic/obstetric hypertension","Tocolysis/preterm labor","Both treatment contexts",
    "Other recorded indication","Pregnancy exposure wording only","No informative linked indication")
  axis(2,at=colMeans(b),labels=rev(labels),tick=FALSE,cex.axis=.76)
  rounded <- t(values[nrow(values):1,])
  nums <- t(counts[nrow(counts):1,])
  text(as.vector(rounded)+.85,as.vector(b),
    sprintf("%s (%.1f%%)",format(as.vector(nums),big.mark=",",trim=TRUE),as.vector(rounded)),
    adj=0,cex=.60,col="#263136")
  denominators <- d[,.(n=unique(denominator)),by=group]
  group_labels <- paste0(display_groups[main_groups]," (n = ",
    format(denominators[match(main_groups,group),n],big.mark=",",trim=TRUE),")")
  legend("top",inset=c(0,-.095),horiz=TRUE,legend=group_labels,fill=palette,border=NA,bty="n",cex=.62)
}

forest_plot <- function(signals) {
  levels <- unique(signals$endpoint)
  contrasts <- unique(signals$contrast)
  cap <- c(.125,4)
  layout(matrix(seq_along(contrasts),ncol=1))
  par(oma=c(3.6,.5,.6,1),mgp=c(1.8,.62,0),bg="white",xpd=NA)
  for (i in seq_along(contrasts)) {
    last_panel <- i==length(contrasts)
    par(mar=c(if (last_panel) 2 else .5,10.0,1.8,7.8),xpd=NA)
    contrast_name <- contrasts[i]
    d <- signals[contrast==contrast_name][match(levels,endpoint)]
    y <- rev(seq_len(nrow(d))*2)
    first_group <- display_groups[d$numerator[1L]]
    second_group <- tolower(display_groups[d$comparator[1L]])
    title <- paste0(LETTERS[i],"   ",first_group," vs ",second_group)
    plot(NA,log="x",xlim=cap,ylim=c(1,2*length(levels)+1),xaxt="n",yaxt="n",
      xlab="",ylab="",main=title,bty="n",cex.main=.90)
    abline(h=y,col="#E8EDED",lwd=.7)
    abline(v=1,col="#657171",lty=2)
    if (last_panel) axis(1,at=c(.125,.25,.5,1,2,4),labels=c("0.125","0.25","0.5","1","2","4"),cex.axis=.81)
    label <- sub("oedema","edema",levels,fixed=TRUE)
    label <- sub("hypoglycaemia","hypoglycemia",label,fixed=TRUE)
    label <- sub("Premature delivery","Preterm delivery",label,fixed=TRUE)
    axis(2,at=y,labels=label,las=1,tick=FALSE,cex.axis=.78)
    text(4.46,max(y)+.82,"Events, first / second",adj=0,cex=.61,font=2)
    for (j in seq_len(nrow(d))) {
      row <- d[j]
      text(4.46,y[j],paste(row$a,row$c,sep=" / "),adj=0,cex=.69)
      if (is.na(row$ror)) {
        text(.135,y[j],"Not estimable",cex=.58,adj=0,col="#657171")
        next
      }
      agreed <- row$concordance %chin% main_groups
      ror_only <- !agreed && ((row$ror_low>1 && row$a>=3L) || (row$ror_high<1 && row$c>=3L))
      tone <- if (agreed) "#126B70" else if (ror_only) "#A65A23" else "#585F62"
      low <- max(cap[1],row$ror_low)
      high <- min(cap[2],row$ror_high)
      if (low<=high) segments(low,y[j],high,y[j],col=tone,lwd=1.35)
      if (row$ror_low<cap[1] && cap[1]<high) arrows(min(high,cap[1]*1.28),y[j],cap[1],y[j],
        length=.045,col=tone,angle=25)
      if (row$ror_high>cap[2] && cap[2]>low) arrows(max(low,cap[2]/1.28),y[j],cap[2],y[j],
        length=.045,col=tone,angle=25)
      points(pmin(pmax(row$ror,cap[1]),cap[2]),y[j],pch=if (agreed) 16 else if (ror_only) 17 else 1,
        cex=.89,col=tone,lwd=1.25)
    }
  }
  mtext("More reported in second group                         More reported in first group",
    side=1,outer=TRUE,line=.45,cex=.68)
  mtext("Reporting odds ratio with 95% confidence interval",side=1,outer=TRUE,line=1.56,cex=.78)
  mtext("Filled circle: both criteria   |   Triangle: ROR criterion only   |   Open circle: ROR criterion not met",
    side=1,outer=TRUE,line=2.68,cex=.59)
}

main <- function() {
  destination <- Sys.getenv("FAERS_RUN_DIR","")
  if (!nzchar(destination)) stop("Set FAERS_RUN_DIR to the completed linkage folder.")
  run <- normalizePath(destination,winslash="/",mustWork=TRUE)
  result <- file.path(run,"results")
  validation <- file.path(result,"data_validation")
  stopifnot(file.exists(file.path(validation,"LINKAGE_COMPLETE")))
  tables <- file.path(result,"tables")
  supplement <- file.path(result,"supplementary")
  figures <- file.path(result,"figures")
  for (directory in c(tables,supplement,figures)) dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  x <- readRDS(file.path(run,"data","processed","Pregnancy_Analysis_Records.rds"))
  case_drugs <- x$case_drug
  stopifnot(!anyDuplicated(case_drugs[,.(caseid,drug)]),all(!is.na(case_drugs$eligible)),
    all(case_drugs[,eligible==(exact_reaction | spelling_variant | other_exposure | linked_indication)]))
  members <- case_drugs[,.(listed=.N,qualifies=sum(eligible),
    first_drug=drug[1L],explicit=any(eligible & (exact_reaction | spelling_variant | other_exposure)),
    linked=any(eligible & linked_indication),unresolved=any(any_unresolved_drug_row),
    marked_suspect=any(suspect)),by=caseid]
  stopifnot(all(members$qualifies>=1),all(members$listed %in% 1:2))
  members[, group:=fcase(listed==2L & qualifies==2L,groups[3],listed==2L,groups[4],
    first_drug=="nifedipine",groups[1],default=groups[2])]
  characterized <- characterize(x,members)
  d <- characterized$demo
  stopifnot(setequal(d$caseid,members$caseid))
  drug_resolution <- members[,.(cases=.N,with_unresolved_drug_row=sum(unresolved),
    no_study_drug_marked_suspect=sum(!marked_suspect)),by=group][match(groups,group)]
  group_counts <- d[,.(cases=.N,reaction_denominator=sum(any_reac)),by=group]
  group_counts <- group_counts[match(groups,group)]
  broad_file <- file.path(run,"results","Pregnancy_Drug_Totals.csv")
  if (!file.exists(broad_file)) broad_file <- Sys.getenv("FAERS_BROAD_SUMMARY","")
  if (!nzchar(broad_file)) stop("Provide the verified broad summary via FAERS_BROAD_SUMMARY.")
  n_broad <- fread(broad_file)$unique_cases[1]
  stopifnot(is.finite(n_broad),n_broad>=nrow(d))
  flow <- rbindlist(list(data.table(stage=c("Broad screening cases","Context only","Included cases"),
    cases=c(n_broad,n_broad-nrow(d),nrow(d))),group_counts[,.(stage=group,cases)]))
  screening_audit <- file.path(dirname(broad_file),"Pregnancy_Extraction_Checks.csv")
  if (file.exists(screening_audit)) {
    upstream <- fread(screening_audit)
    before_deletions <- upstream$latest_pregnancy_cases_before_deletions
    retained <- upstream$latest_pregnancy_cases_all_drugs
    candidates <- upstream$candidate_cases_on_any_version
    ambiguous <- upstream$candidate_cases_with_ambiguous_keys
    deleted <- upstream$latest_pregnancy_cases_removed_by_deletion_lists
    stopifnot(nrow(upstream)==1L, candidates>=ambiguous+before_deletions,
      before_deletions==retained+deleted,retained>=n_broad)
    flow <- rbindlist(list(data.table(stage=c("Cases with broad pregnancy evidence on any version",
      "Candidates excluded for ambiguous case keys","Retained version without broad pregnancy evidence",
      "Retained version with broad pregnancy evidence, before deletion lists",
      "Cases removed by available FDA deletion lists","Latest cases with broad pregnancy evidence, any drug"),
      cases=c(candidates,ambiguous,candidates-ambiguous-before_deletions,before_deletions,deleted,retained)),flow))
  }
  features <- tabulate_features(d)
  years <- CJ(group=groups,year=2004:2026)
  years[d[,.(cases=.N),by=.(group,year=as.integer(year))],on=.(group,year),cases:=i.cases]
  years[is.na(cases),cases:=0L]
  years[, quarters_covered:=fifelse(year==2026L,3L,4L)]

  definitions <- outcome_definitions()
  dictionary <- definitions[,.(pt=unlist(terms,use.names=FALSE)),by=.(domain,endpoint,signal)]
  dictionary[,pt_key:=term_key(pt)]
  stopifnot(!anyDuplicated(dictionary$pt_key))
  rx <- x$reactions[d[,.(caseid,group)],on="caseid",nomatch=0L,.(caseid,group,pt,pt_key=term_key(pt))]
  rx <- rx[nzchar(pt_key)]
  selected_terms <- unique(term_key(x$term_evidence[field=="REAC" & evidence %chin%
    c("exact_reaction","normalized_exposure_phrase","spelling_variant","other_exposure_term"),term]))
  events <- unique(dictionary[rx,on="pt_key",nomatch=0L,.(caseid,group,endpoint,domain)])
  dictionary[, recorded:=pt_key %chin% rx$pt_key]
  outcome_counts <- merge(CJ(endpoint=definitions$endpoint,group=groups),
    events[,.(cases=.N),by=.(endpoint,group)],by=c("endpoint","group"),all.x=TRUE)
  outcome_counts[is.na(cases),cases:=0L]
  outcome_counts[group_counts,on="group",reaction_denominator:=i.reaction_denominator]
  outcome_counts[definitions,on="endpoint",c("domain","signal_scope"):=.(i.domain,i.signal)]
  outcome_counts[,percent:=100*cases/reaction_denominator]
  outcome_counts[,sort_order:=match(endpoint,definitions$endpoint)]
  setorder(outcome_counts,sort_order,group)
  outcome_counts[,sort_order:=NULL]
  screening <- compare_reporting(events,group_counts,rx,selected_terms,definitions)
  signals <- screening$estimates
  stopifnot(sum(group_counts$cases)==nrow(d),sum(years$cases)==nrow(d),
    all(outcome_counts$cases<=outcome_counts$reaction_denominator),
    all(signals$a+signals$b==group_counts[match(signals$numerator,group),reaction_denominator]),
    all(signals$c+signals$d==group_counts[match(signals$comparator,group),reaction_denominator]))

  profile <- members[d[,.(caseid,group)],on="caseid",.(caseid,group,explicit,linked)]
  profile[, source:=fcase(explicit & linked,"Explicit exposure and linked indication",
    explicit,"Explicit exposure only",default="Linked pregnancy indication only")]
  evidence <- profile[,.(cases=.N),by=.(group,source)]
  selected_evidence <- x$term_evidence[field=="REAC" & evidence %chin%
      c("exact_reaction","normalized_exposure_phrase","spelling_variant","other_exposure_term") |
      field=="INDI" & (same_drug_indication | evidence %chin% c("other_exposure_term","exact_indication_phrase"))]
  evidence_terms <- unique(selected_evidence[d[,.(caseid,group)],on="caseid",nomatch=0L,
    .(caseid,group,drug,field,term,evidence,same_drug_indication)])[,.(cases=uniqueN(caseid)),
    by=.(group,drug,field,term,evidence,same_drug_indication)]
  clinical_evidence <- x$term_evidence
  explicit_kinds <- c("exact_reaction","exact_indication_phrase","normalized_exposure_phrase",
    "spelling_variant","other_exposure_term")
  evidence_flags <- clinical_evidence[,.(explicit_reac=any(field=="REAC" & evidence %chin% explicit_kinds),
    linked_indi=any(same_drug_indication),
    explicit_unlinked_indi=any(field=="INDI" & !same_drug_indication &
      evidence %chin% explicit_kinds)),by=caseid]
  both_links <- clinical_evidence[same_drug_indication==TRUE,.(n_drug_links=uniqueN(drug)),by=caseid]
  selection <- d[,.(caseid,group,report_type=term_key(rept_cod))]
  selection[evidence_flags,on="caseid",c("explicit_reac","linked_indi","explicit_unlinked_indi"):=
    .(i.explicit_reac,i.linked_indi,i.explicit_unlinked_indi)]
  stopifnot(!anyNA(selection$linked_indi))
  selection[, links_both_study_drugs:=caseid %chin% both_links[n_drug_links==2L,caseid]]
  selection[, has_separate_reaction_term:=caseid %chin% rx[!pt_key %chin% selected_terms,caseid]]
  selection_audit <- selection[,.(cases=.N,explicit_reaction=sum(explicit_reac),
    any_linked_pregnancy_indication=sum(linked_indi),
    both_study_drugs_linked_to_pregnancy_indication=sum(links_both_study_drugs),
    explicit_unlinked_indication_only=sum(explicit_unlinked_indi & !explicit_reac & !linked_indi),
    exposure_terms_only_in_reactions=sum(!has_separate_reaction_term),
    expedited=sum(report_type=="EXP"),periodic=sum(report_type=="PER"),direct=sum(report_type=="DIR"),
    other_report_type=sum(!report_type %chin% c("EXP","PER","DIR"))),by=group][match(groups,group)]
  role_rows <- unique(x$drugs[,.(caseid,drug,role=term_key(role))])
  role_rows[d[,.(caseid,group)],on="caseid",group:=i.group]
  role_rows[!role %chin% c("PS","SS","C","I"),role:="Other or missing"]
  role_audit <- role_rows[,.(cases=uniqueN(caseid)),by=.(group,drug,role)][order(group,drug,role)]
  role_sets <- role_rows[group %chin% groups[3:4],.(roles=paste(sort(unique(role)),collapse=" + ")),
    by=.(group,caseid,drug)]
  joint_roles <- dcast(role_sets,group+caseid~drug,value.var="roles")[
    ,.(cases=.N),by=.(group,labetalol,nifedipine)][order(group,-cases,labetalol,nifedipine)]
  iv_names <- d[group==groups[1L] & route_group=="Intravenous documented",caseid]
  iv_audit <- x$drugs[caseid %chin% iv_names,.(cases=uniqueN(caseid)),
    by=.(reported_route=route,reported_dose_form=dose_form)][order(-cases,reported_route,reported_dose_form)]
  overlap <- rx[pt_key %chin% c("PREMATURE DELIVERY","PREMATURE BABY"),
    .(terms=uniqueN(pt_key)),by=.(group,caseid)][,.(cases_with_both_terms=sum(terms==2L)),by=group]
  edema_other <- rx[grepl("PULMONARY (OEDEMA|EDEMA)",pt_key) &
      grepl("NEONATAL|NON CARDIOGENIC|NONCARDIOGENIC",pt_key),
    .(cases=uniqueN(caseid)),by=.(group,pt_key)][order(pt_key,group)]
  indications <- characterized$linked
  indication_counts <- unique(indications[d[,.(caseid,group)],on="caseid",nomatch=0L,
    .(caseid,group,indi_pt,hypertension,tocolysis,placeholder,exposure_wording,nonsystemic_hypertension)])[
      ,.(cases=.N),by=.(group,indi_pt,hypertension,tocolysis,placeholder,exposure_wording,nonsystemic_hypertension)]
  other_indications <- indications[d[indication_group=="Other recorded indication",.(caseid,group)],
    on="caseid",nomatch=0L,.(caseid,group,indication,placeholder,exposure_wording)]
  other_indications <- unique(other_indications)[,.(cases=.N),by=.(group,indication)]
  setorder(other_indications,group,-cases,indication)
  patient_context <- d[,.(cases=.N),by=.(group,infant_context,age_band,reported_sex)]
  context_cases <- d[,.(caseid,group,indication_group,infant_context)]
  by_context <- events[context_cases,on=.(caseid,group),nomatch=0L]
  by_context <- by_context[,.(cases=.N),by=.(group,indication_group,infant_context,endpoint)]
  context_denoms <- d[any_reac==TRUE,.(reaction_denominator=.N),by=.(group,indication_group,infant_context)]
  by_context[context_denoms,on=.(group,indication_group,infant_context),
    reaction_denominator:=i.reaction_denominator]
  stopifnot(sum(evidence$cases)==nrow(d),sum(d$serious)+sum(d$outcome_missing)==nrow(d),
    all(d[any_reac==TRUE,caseid] %chin% rx$caseid))
  outputs <- list(Table_1_Case_Characteristics=features,Table_2_Reported_Outcomes=outcome_counts,
    Table_3_Pregnancy_Evidence=evidence,Table_4_Reporting_Disproportionality=signals)
  extras <- list(Cohort_Flow=flow,Group_Counts=group_counts,Annual_Case_Counts=years,
    Pregnancy_Evidence_Paths=evidence,Outcome_PT_Dictionary=dictionary,
    Pregnancy_Evidence_Terms=evidence_terms,
    Drug_Linked_Indication_Terms=indication_counts,Outcomes_By_Indication_And_Infant_Context=by_context,
    Other_Recorded_Indication_Terms=other_indications,
    Reported_Age_Sex_By_Infant_Indicator=patient_context,GPS_Fit_Diagnostics=screening$fits,
    Study_Drug_Row_Resolution=drug_resolution,Eligibility_And_Report_Type_Audit=selection_audit,
    Study_Drug_Roles=role_audit,Co_Listing_Role_Combinations=joint_roles,
    Nifedipine_Intravenous_Route_Audit=iv_audit,Preterm_PT_Overlap=overlap,
    Pulmonary_Edema_Outside_Endpoint_Audit=edema_other)
  for (n in names(outputs)) fwrite(outputs[[n]],file.path(tables,paste0(n,".csv")),bom=TRUE)
  for (n in names(extras)) fwrite(extras[[n]],file.path(supplement,paste0(n,".csv")),bom=TRUE)
  save_figure(figures,"Figure_1_Case_Flow",7.7,5.6,function() flow_plot(flow,group_counts,evidence))
  save_figure(figures,"Figure_2_Annual_Reporting",7.3,4.3,function() annual_plot(years))
  save_figure(figures,"Figure_3_Linked_Indication_Context",7.3,4.4,function() context_plot(features))
  save_figure(figures,"Figure_4_Reporting_Odds_Ratios",8.4,8.8,function() forest_plot(signals))
  writeLines(capture.output(sessionInfo()),file.path(validation,"R_Analysis_Session.txt"))
  writeLines("Manuscript tables and figures generated and reconciled.",
    file.path(validation,"ANALYSIS_COMPLETE"))
  print(flow)
  print(group_counts)
  print(screening$fits)
  print(signals[,.(contrast,endpoint,a,c,ror,ebgm,concordance)])
}

main()
