# Supplementary Fig. 22. Rscript plot_contrasts.R Tissue_summary.tsv Cell_summary.tsv Supplementary_Fig_22.png
args <- commandArgs(TRUE)
tissue <- read.delim(args[1],check.names=FALSE)
cells <- read.delim(args[2],check.names=FALSE)
png(args[3],width=4040,height=1270,res=600,type="cairo",bg="white",pointsize=7.1)
layout(matrix(1:2,1),widths=c(1,1))
par(family="sans",las=1,mgp=c(1.7,.45,0),tcl=-.23,lwd=.75,mar=c(3.75,7.8,2.8,.9))
forest <- function(d,labels,title,xlab,panel) {
  v <- range(c(0,d$CI_low,d$CI_high))
  limits <- range(pretty(v,n=4))
  tick <- pretty(limits,n=4)
  y <- rev(seq_along(labels))
  plot(0,0,type="n",xaxt="n",yaxt="n",xlim=limits,ylim=c(.45,length(y)+.65),bty="n",xlab="",ylab="")
  abline(v=0,lty=3,col="#555555")
  axis(1,at=tick)
  axis(2,at=y,labels=labels,lwd=0,cex.axis=.84)
  segments(d$CI_low,y,d$CI_high,y,lwd=1.7,col="#235C75")
  points(d$median_paired,y,pch=19,cex=.88,col="#235C75")
  mtext(title,3,line=.66,font=2,cex=.92)
  mtext(xlab,1,line=1.73,cex=.88)

}
tt <- subset(tissue,test %in% c("HPVneg/all/disjoint","HPVpos/all/disjoint") & second %in% c("TBS_fib","TBS_pEMT"))
tt <- tt[order(tt$first,tt$test),]
forest(tt,c("Fibroblast, HPV-","Fibroblast, HPV+","pEMT, HPV-","pEMT, HPV+"),"Malignant tissue spots","Core minus budding signature (coefficient)","a")
cc <- subset(cells,first=="core" & second=="TBS")
forest(cc,paste0(cc$test," (",cc$n,")"),"Held-out malignant cells","Core minus budding signature (partial correlation)","b")
par(fig=c(0,1,0,1),new=TRUE,mar=c(0,0,0,0))
plot.new(); plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
text(c(.018,.513),c(.907,.907),c("a","b"),font=2,cex=1.15)
invisible(dev.off())

