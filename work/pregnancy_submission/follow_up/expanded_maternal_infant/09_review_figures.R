suppressPackageStartupMessages(library(data.table))
root <- normalizePath(Sys.getenv("FAERS_STUDY_ROOT"),winslash="/",mustWork=TRUE)
run <- file.path(root,"follow_up","expanded_maternal_infant")
input <- file.path(run,"peer_review_results")
out <- file.path(input,"figures")
dir.create(out,showWarnings=FALSE)
p <- parse(file.path(root,"02_analysis.R"),encoding="UTF-8")
base <- new.env()
eval(p[-length(p)],base)
load <- function(name) fread(file.path(input,paste0(name,".csv")))
save <- function(name,w,h,draw) base$save_figure(out,name,w,h,draw)
n <- function(x) format(x,trim=TRUE,big.mark=",",scientific=FALSE)
palette <- c("#086F73","#965036","#5D687B")
groups <- c("Labetalol only","Nifedipine only","Both drugs")
flow <- load("Extraction_Flow")
step <- function(label) flow[stage==label,reports]
alloc <- load("Allocation")
census <- fread(file.path(run,"review_audit","Source_Census.csv"))
fwrite(census,file.path(input,"Source_Census.csv"))

save("Figure_1_Cohort_Flow",9.2,7.1,function() {
  par(mar=rep(.15,4),family="serif",xpd=NA)
  plot.new()
  plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  box <- function(x,y,w,h,head,sub,color="#EDF3F6") {
    rect(x-w/2,y-h/2,x+w/2,y+h/2,col=color,border="#495A66")
    text(x,y+.015,head,font=2,cex=.9,col="#192933")
    text(x,y-.019,sub,cex=.77,col="#192933")
  }
  line <- function(x,y,z,w) arrows(x,y,z,w,length=.063,col="#52636D")
  left <- .343
  box(left,.934,.63,.079,paste(n(census$all_distinct_fda_case_ids),"AERS and FAERS case IDs"),
    "2004 Q1 to 2026 Q3 after available FDA deletions")
  line(left,.894,left,.861)
  box(left,.821,.63,.079,paste(n(census$with_study_drug_in_latest_report),"with a study drug listed"),
    "Labetalol, nifedipine, or both on the latest report")
  line(left,.781,left,.748)
  box(left,.708,.63,.079,paste(n(step("Reports screened before term review")),"screened as relevant"),
    "Pregnancy, fetal, infant, neonatal or lactational context")
  line(.66,.708,.694,.708)
  box(.843,.708,.29,.079,"Term review",paste(n(step("Removed after unrelated-term review")),"unrelated matches"),"#F4F1EC")
  line(left,.668,left,.635)
  box(left,.595,.63,.079,paste(n(step("Expanded candidates before indication exclusions")),"after term review"),
    "One report per retained case ID")
  line(.66,.595,.694,.595)
  box(.843,.595,.29,.079,"Linked indication exclusion",
    paste(n(step("Total excluded by study-drug indications")),"tocolysis or preterm"),"#F4F1EC")
  line(left,.555,left,.512)
  box(left,.466,.63,.09,paste(n(step("Retained expanded cohort")),"in adverse event analysis"),
    "Labetalol 2,809 only, nifedipine 2,940 only, both 1,073")
  line(left,.421,left,.375)
  box(left,.330,.63,.088,"Allocate every retained report for characteristics",
    "Reported outcomes first, then report context")
  segments(left,.286,left,.242,col="#52636D")
  segments(.178,.242,.822,.242,col="#52636D")
  for (xx in c(.178,.5,.822)) line(xx,.242,xx,.193)
  labels <- c("Pregnancy table only","Both tables","Infant and neonatal table only")
  for (i in seq_along(labels)) {
    label <- labels[i]
    box(c(.178,.5,.822)[i],.148,.30,.088,label,
      paste(n(sum(alloc[allocation==label,reports])),"reports"),"#DFEFF0")
  }
  text(.5,.045,"Pregnancy characteristics 5,032   |   Infant and neonatal characteristics 2,866",
    cex=.88,font=2,col="#192933")
})
save("Figure_2_Annual_Reporting",8.6,4.45,function() {
  raw <- load("Annual_Reporting")[series=="First FDA year" & year>=2004]
  z <- merge(CJ(year=2004:2026,group=groups),raw,by=c("year","group"),all.x=TRUE)
  z[is.na(reports),reports:=0L]
  par(mar=c(4.1,4.5,1.45,1.3),family="serif")
  plot(NA,xlim=c(2004,2026),ylim=c(0,1.10*max(z$reports)),axes=FALSE,
    xlab="First FDA receipt year",ylab="Reports")
  grid <- seq(2004,2026L,2L)
  axis(1,at=grid,labels=ifelse(grid==2026,"2026*",grid),cex.axis=.84)
  axis(2,las=1,cex.axis=.84)
  abline(h=pretty(c(0,max(z$reports))),col="#DDE6E9")
  for (j in seq_along(groups)) {
    g <- groups[j]
    lines(z[group==g & year<2026,year],z[group==g & year<2026,reports],col=palette[j],lwd=2)
    lines(z[group==g & year>=2025,year],z[group==g & year>=2025,reports],col=palette[j],lwd=2,lty=2)
  }
  legend("topleft",groups,col=palette,lwd=2,bty="n",ncol=3,cex=.86)
  mtext("*2026 includes Q1–Q3",side=1,adj=1,line=2.9,cex=.80)
})

forest <- function(z,fname,h,title_text) {
  save(fname,9.45,h,function() {
    par(mar=c(4,10.5,2.3,22),xpd=NA,family="serif")
    y <- rev(seq_len(nrow(z)))
    valid <- is.finite(z$ror)
    lim <- 2^c(floor(log2(min(z$ror_low[valid],.80))),ceiling(log2(max(z$ror_high[valid],1.20))))
    ticks <- 2^seq(log2(lim[1]),log2(lim[2]))
    plot(NA,log="x",xlim=lim,ylim=c(.46,max(y)+.78),xaxt="n",yaxt="n",bty="n",xlab="",ylab="",
      xaxs="i",yaxs="i")
    segments(lim[1],y,lim[2],y,col="#E1E9EC")
    segments(1,.46,1,max(y)+.78,col="#53646D",lty=2)
    axis(1,at=ticks,labels=format(ticks,trim=TRUE,scientific=FALSE),cex.axis=.83)
    axis(2,at=y,labels=sub("^Premature delivery$","Preterm delivery",z$endpoint),
      las=1,tick=FALSE,line=-.5,cex.axis=.86)
    segments(z$ror_low[valid],y[valid],z$ror_high[valid],y[valid],col=palette[1],lwd=2)
    points(z$ror[valid],y[valid],pch=18,cex=1.15,col=palette[1])
    col1 <- grconvertX(.625,from="ndc",to="user")
    col2 <- grconvertX(.822,from="ndc",to="user")
    text(col1,max(y)+.5,"Reports with event",font=2,adj=0,cex=.84)
    text(col2,max(y)+.5,"ROR (95% CI)",font=2,adj=0,cex=.84)
    text(col1,y,sprintf("%d/%s vs %d/%s",z$a,n(z$a+z$b),z$c,n(z$c+z$d)),adj=0,cex=.83)
    estimates <- ifelse(valid,sprintf("%.2f (%.2f\u2013%.2f)",z$ror,z$ror_low,z$ror_high),"Sparse")
    text(col2,y,estimates,adj=0,cex=.83)
    mtext(title_text,side=3,line=.78,font=2,cex=.96)
    mtext("Reporting odds ratio on a logarithmic scale",side=1,line=2.48)
  })
}
main <- load("Reporting_Odds_Ratios")[contrast=="Labetalol only vs Nifedipine only"]
forest(main[outcome_section!="Infant and neonatal"],"Figure_3_Pregnancy_and_General_Reporting",
  5.05,"Pregnancy and general hemodynamic terms")
forest(main[outcome_section=="Infant and neonatal"],"Figure_4_Infant_and_Neonatal_Reporting",
  3.75,"Infant and neonatal terms")
