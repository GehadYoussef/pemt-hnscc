# Common-reference sensitivity figure (Supplementary Fig. 23). Run after spatial_check.py.
d <- subset(read.csv("spatial_coefficients.csv"),reference=="common" & HPV=="HPVneg")
stopifnot(nrow(d)==60)
lev <- c("full","full_without_stromal14","core","TBS")
cols <- c("#2C4662","#62859B","#CA5100","#00796E")
plotit <- function(){
 par(mar=c(4.9,3.8,2.85,.45),mgp=c(2.2,.5,0),mfrow=c(1,2),family="sans",col="#162D44",col.axis="#162D44",col.lab="#162D44",fg="#162D44",tcl=-.2,las=1)
 for (k in 1:2){
  end <- c("fib","pemt")[k]
  y <- sapply(lev,function(g){b <- d[d$score==g,];b[order(b$sample),end]})
  plot.new()
  plot.window(c(.54,4.46),c(-.22,1.08),xaxs="i",yaxs="i")
  at <- seq(-.2,1,.2)
  abline(h=at,lwd=.6,col="#E4E9ED")
  abline(h=0,col="#97A6B1",lty=2)
  axis(2,at=at,cex.axis=.92)
  mtext("Standardised coefficient",side=2,las=0,line=2.22,cex=.8)
  mtext(c("Fibroblast reference","Malignant pEMT reference")[k],side=3,line=.8,font=2,cex=1)
  mtext(letters[k],side=3,line=.8,adj=-.15,font=2,cex=1)
  for(j in 1:nrow(y))lines(1:4,y[j,],col="#B1BEC9",lwd=.82)
  for(i in 1:4){
   points(rep(i,nrow(y)),y[,i],pch=16,col=cols[i],cex=.95)
   segments(i-.16,median(y[,i]),i+.16,median(y[,i]),lwd=2.7,col="#122333")
   mtext(sprintf("%.2f",median(y[,i])),side=1,at=i,line=.25,font=2,cex=.84,col=cols[i])
   mtext(c("Full","Full minus","Malignant","Budding")[i],side=1,at=i,line=1.65,cex=.72)
   mtext(c("pEMT","14 stromal","core","signature")[i],side=1,at=i,line=2.65,cex=.72)
  }
 }
}
for(res in c(160,600)){
 png(if(res==160)"contrast.png" else "Spatial_comparison.png",width=170,height=86,units="mm",res=res,pointsize=10,bg="white")
 plotit()
 dev.off()
}
