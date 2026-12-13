a<-read.csv("Clinical_comparisons.csv")
z<-a[a$analysis=="Hypertension",];z<-z[c(4,12,5,9,8,6,7,10,11,1,2,3),]
for(ext in c("png","eps")){
 f<-paste0("outputs/Clinical/Fig5.",ext)
 if(ext=="png") png(f,2700,2100,res=300) else postscript(f,width=9,height=7,horizontal=FALSE,onefile=FALSE,paper="special")
 par(mar=c(3.5,0,1,0));plot.new();plot.window(c(0,1),c(0,13),xaxs="i",yaxs="i")
 pos<-function(x).46+.32*(log10(x)+2)/3.2
 yy<-12:1
 for(i in seq(1,12,2))rect(.002,i-.45,.998,i+.45,border=NA,col="#F0F4F6")
 segments(pos(1),.45,pos(1),12.4,col="gray45",lty=2)
 text(.008,12.78,"Reported event",adj=0,font=2);text(.345,12.78,"L / N",font=2);text(.99,12.78,"ROR (95% CI)",font=2,adj=1)
 text(.008,yy,sub("Premature delivery","Preterm delivery",z$endpoint),adj=0,cex=.93)
 text(.345,yy,paste(z$events_first,z$events_second,sep=" / "),cex=.93)
 segments(pos(z$lower),yy,pos(z$upper),yy,lwd=1.5,col="#164769");points(pos(z$ror),yy,pch=15,col="#164769")
 text(.99,yy,sprintf("%.2f (%.2f-%.2f)",z$ror,z$lower,z$upper),adj=1,cex=.92)
 axis(1,at=pos(c(.01,.1,1,10)),labels=c("0.01","0.1","1","10"));mtext("Reporting odds ratio for labetalol versus nifedipine",side=1,line=2.25)
 dev.off()
}
