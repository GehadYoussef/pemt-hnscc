# Rscript plot_head_to_head.R GeoMx_Q3.tsv TCGA_patients.tsv Figure_7.png
args <- commandArgs(TRUE)
p <- read.delim(args[1])
t <- read.delim(args[2])
png(args[3], width=170, height=146, units="mm", res=600, pointsize=9, type="cairo", bg="white")
par(mfrow=c(2,2), family="sans", mgp=c(1.95,.48,0), tcl=-.23, las=1,
    mar=c(3.6,4.35,3.1,1.0), lwd=.73)
par(cex=1)
stopifnot(nrow(t)==292, nrow(p)==23, sum(p$core_bud>p$core_bulk)==14, sum(p$TBS_bud>p$TBS_bulk)==23)
blue <- "#0072B2"
orange <- "#BC540C"
titles <- c("12-gene malignant core","28-gene budding signature")
axis_names <- expression("Mean gene z-score", "Mean log"[2]~"expression")
headings <- function(letter, name, detail) {
  mtext(name, 3, line=1.12, font=2, cex=.98)
  mtext(detail, 3, line=.03, cex=.83)
  mtext(letter, 3, adj=-.14, line=1.12, font=2, cex=1.14)
}
for (i in 1:2) {
  name <- c("core","TBS")[i]
  bulk <- p[[paste0(name,"_bulk")]]
  bud <- p[[paste0(name,"_bud")]]
  plot(c(1,2),range(bulk,bud),type="n",xlim=c(.7,2.3),xaxt="n",xlab="",ylab="",bty="l")
  axis(1,at=1:2,labels=c("Matched bulk","Tumour buds"))
  segments(1,bulk,2,bud,col=adjustcolor("#546470",.57),lwd=.8)
  points(rep(1,length(bulk)),bulk,pch=16,col=adjustcolor(blue,.8),cex=.72)
  points(rep(2,length(bud)),bud,pch=16,col=adjustcolor(orange,.84),cex=.72)
  centers <- c(median(bulk),median(bud))
  segments(c(.91,1.91),centers,c(1.09,2.09),centers,lwd=2)
  mtext(axis_names[i],2,line=2.65,las=0)
  headings(letters[i], titles[i],sprintf("GeoMx: higher in buds in %d of %d pairs",sum(bud>bulk),length(bud)))
}
for (i in 1:2) {
  score <- t[[c("core","TBS")[i]]]
  plot(score,t$buds,pch=16,col=adjustcolor(blue,.43),cex=.68,bty="l",xlab="",ylab="")
  mtext(axis_names[i],1,line=2.0)
  mtext("Buds in 10 high-power fields",2,line=2.65,las=0)
  headings(letters[i+2],titles[i],sprintf("TCGA: %d patients, Spearman \u03c1 = %.2f",nrow(t),cor(score,t$buds,method="spearman")))
}
invisible(dev.off())

