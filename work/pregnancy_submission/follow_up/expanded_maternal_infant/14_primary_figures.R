args<-commandArgs(TRUE);dat<-read.csv(args[1]);out<-args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
prim<-dat[dat$analysis=="Outcome-independent entry",]
for(num in 3:4)for(ext in c("png","eps")){
 f<-file.path(out,paste0("Fig",num,".",ext))
 if(ext=="png")png(f,2250,1350,res=300) else postscript(f,width=7.5,height=4.5,horizontal=FALSE,onefile=FALSE,paper="special")
 z<-if(num==3)prim[1:8,] else prim[9:12,]
 par(mar=c(3.5,.5,.8,.5),family="");n<-nrow(z);yy<-rev(seq_len(n))
 plot.new();plot.window(xlim=c(0,1),ylim=c(.2,n+1.0),xaxs="i")
 conv<-function(x).40+.36*(log2(x)+2)/4
 segments(conv(1),.7,conv(1),n+.4,col="grey65",lty=2)
 text(.005,n+.8,"Reported reaction",adj=0,font=2)
 text(.99,n+.8,"ROR (95% CI)",adj=1,font=2)
 text(.005,yy,sub("Premature delivery","Preterm delivery",z$endpoint),adj=0,cex=.9)
 segments(conv(z$lower),yy,conv(z$upper),yy,lwd=2)
 points(conv(z$ror),yy,pch=15,cex=.86)
 text(.99,yy,sprintf("%.2f (%.2f-%.2f)",z$ror,z$lower,z$upper),adj=1,cex=.88)
 axis(1,at=conv(c(.25,.5,1,2,4)),labels=c(".25",".5","1","2","4"),tck=-.018)
 mtext("Reporting odds ratio, labetalol versus nifedipine",side=1,line=2)
 dev.off()
}
for(ext in c("png","eps")){
 f<-file.path(out,paste0("Fig1.",ext))
 if(ext=="png") png(f,2250,1530,res=300) else postscript(f,width=7.5,height=5.1,horizontal=FALSE,onefile=FALSE,paper="special")
 par(mar=rep(.25,4));plot.new();plot.window(c(0,1),c(0,1))
 boxline<-function(y,s){rect(.04,y-.047,.96,y+.047,border="#435467");text(.5,y,s,cex=.95)}
 boxline(.94,"20,951,280 distinct FDA case identifiers in 91 quarterly releases")
 boxline(.79,"81,225 listed labetalol, nifedipine, or both")
 boxline(.64,"7,402 met broad pregnancy or infant screening criteria")
 text(.53,.558,"Excluded: 15 unrelated terms and 565 linked to tocolysis or preterm treatment",cex=.80)
 boxline(.47,"6,822 retained: 2,809 labetalol only, 2,940 nifedipine only, 1,073 both")
 boxline(.31,"5,903 met the narrower entry criteria, including 1,012 listing both drugs")
 boxline(.15,"4,891 in primary comparison: 2,469 labetalol only and 2,422 nifedipine only")
 for(pair in list(c(.885,.849),c(.735,.699),c(.59,.525),c(.412,.368),c(.253,.206)))arrows(.08,pair[1],.08,pair[2],length=.06)
 text(.5,.027,"Descriptive groups overlap: 5,032 pregnancy or fetal, 2,866 infant or neonatal, 1,076 in both.",cex=.78)
 dev.off()
}
