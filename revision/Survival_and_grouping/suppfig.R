
library(survival)
blue="#21536B";orange="#C95407";gray="#798994"
pngfile=function(i,w,h,pt=10)png(paste0('sf',i,'.png'),width=w,height=h,units="in",res=420,pointsize=pt,bg="white")
g=read.csv('grouped_validation.csv')
pngfile(6,7.1,3.8)
par(mar=c(3.6,5.1,2.2,.8),las=1,mgp=c(2,.6,0),col.axis=blue)
y=rev(seq_len(nrow(g)))
plot(0,type='n',xlim=c(0,184),ylim=c(.3,12),axes=FALSE,xlab='',ylab='',xaxs='i')
rect(0,y-.32,g$high,y+.32,col=orange,border=NA)
rect(g$high,y-.32,g$cells,y+.32,col=blue,border=NA)
axis(2,at=y,labels=sprintf("Fold %02d",seq_len(nrow(g))),tick=FALSE)
axis(1,at=seq(0,120,20))
text(152,12,'Held-out AUC',font=2)
text(152,y,ifelse(is.na(g$AUC),'One label',sprintf('%.4f',g$AUC)),col=ifelse(is.na(g$AUC),gray,blue))
legend(0,12.95,c("pEMT-high","Epithelial-like"),horiz=T,fill=c(orange,blue),border=NA,bty='n',xpd=NA)
mtext("Labelled malignant cells",side=1,line=2.3,at=60)
dev.off()
co=read.csv("estimates.csv");co=subset(co,months==0 & model=='adjusted')
labs=c(pEMT_specificity='Classifier',P_pEMT_high='P(pEMT-high)',GS76='76GS',KS='KS',hallmark_EMT='Hallmark EMT',puram_pemt='Full pEMT',puram_epi_dif_1='Differentiation',MLR_mu='MLR-EMT')
forest=function(d,title,left,clr,lim=c(.45,3.3)){
 y=rev(seq_len(nrow(d)))
 plot(d$HR,y,type='n',log='x',axes=F,xlim=lim,ylim=c(.4,max(y)+.6),xlab='Adjusted HR per SD',ylab='',main=title,cex.main=1.05)
 abline(v=1,col=gray,lty=2);segments(d$CI_low,y,d$CI_up,y,col=clr,lwd=1.4);points(d$HR,y,col=clr,pch=15,cex=1.1)
 if(!is.null(left))axis(2,at=y,labels=left,tick=F,cex.axis=.92)
 x=c(.5,1,2,3);axis(1,at=x,labels=x)
}
pngfile(8,8,5.9)
par(mfrow=c(2,2),mgp=c(1.95,.55,0),las=1,cex=1)
for (i in c(3,2)){
 id=if(i==3)'GSE65858' else 'GSE41613'
 k=read.csv(paste0('km',i,'.csv'));k$tertile=factor(ceiling(3*rank(k$pEMT_specificity,ties.method='first')/nrow(k)))
 k$years=k$OS_time/365.25
 f=survfit(Surv(years,OS_event)~tertile,data=k)
 p=pchisq(survdiff(Surv(years,OS_event)~tertile,data=k)$chisq,2,lower.tail=FALSE)
 par(mar=c(3.3,3.9,2.25,.3))
 plot(f,conf.int=FALSE,mark.time=FALSE,col=c(blue,gray,orange),lwd=1.7,main=paste(if(i==3)'a   ' else 'c   ',id,', n = ',nrow(k),sep=''),xlab='Years',ylab='Overall survival',ylim=0:1,cex.main=1.05)
 legend('bottomleft',legend=c('Low','Middle','High'),col=c(blue,gray,orange),lwd=2,bty='n',cex=.83)
 text(2.65,.073,sprintf('Log-rank P = %.2f',p),cex=.85)
 print(c(id,p))
 d=subset(co,cohort==id);d=d[match(names(labs),d$score),]
 par(mar=c(3.3,7.9,2.25,.5))
 forest(d,paste0(if(i==3)'b   ' else 'd   ',id,', n = ',d$n[1]),labs,c(orange,orange,rep(blue,6)))
}
dev.off()
# For Supplementary Fig. 10, run supplementary_plots.R from the archive root.
