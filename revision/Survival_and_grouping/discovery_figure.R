# Run from this directory after patient_check.py with the release root as first argument.
src <- commandArgs(TRUE)[1]
d <- read.csv('regrouped_profiles.csv')
a <- read.delim(file.path(src,'results/sc_classifier_validation/pseudobulk_probabilities.tsv'),row.names=1)
meta <- read.delim(file.path(src,'config/patient_metadata/puram_tableS1_patients.tsv'),row.names=1)
stopifnot(nrow(d)==29)
cols <- c("#D55E00","#0072B2","#009E73")
ink <- "#152E41"
P <- c("pEMT_high","epithelial_like","fibroblast_stromal_like")
colnames(a)[match(paste0("P_",P),names(a))] <- P
a <- a[a$dataset_id!="HNSC_GSE103322",]
a$group <- paste(sub("_outgroup$","",sub(".*GSE","",a$dataset_id)),substr(a$standard_cell_type,1,1))
d$group <- paste("103322",substr(d$lineage,1,1))
pb <- rbind(d[c("group",P)],a[c("group",P)])
grp <- c("103322 m","103322 f","172577 m","150321 m","150321 f","150430 m","162025 m","148673 m","148673 f")
stopifnot(all(pb$group %in% grp))
draw <- function(){
 par(family="sans",fg=ink,col=ink,col.axis=ink,col.lab=ink,las=1,mgp=c(2.4,.36,0),tcl=-.2)
 layout(matrix(c(1,1,1,2,3,4),nrow=2,byrow=TRUE),heights=c(1.12,1))
 par(cex=1,mar=c(4.6,4.3,3.6,.5))
 plot.new()
 plot.window(c(0,sum(pmax(11,table(pb$group)))+19),c(0,1),xaxs="i",yaxs="i")
 axis(2,at=seq(0,1,.25))
 title(ylab="Class probability")
 mtext("a",side=3,at=-3.5,font=2,line=.6,cex=1)
 legend("top",inset=c(0,-.21),xpd=NA,legend=c("pEMT-high","Epithelial-like","Fibroblast"),fill=cols,border=NA,horiz=TRUE,bty="n",cex=1)
 pos=1
 centers=c()
 for(i in seq_along(grp)){
  g <- pb[pb$group==grp[i],P,drop=FALSE]
  g <- g[order(-g[,1]),]
  x <- pos+max(0,(11-nrow(g))/2)+seq_len(nrow(g))-.5
  centers[i] <- mean(x)
  b <- rep(0,nrow(g))
  for(j in 1:3){rect(x-.45,b,x+.45,b+g[,j],col=cols[j],border=NA); b=b+g[,j]}
  mtext(paste0(if(grepl(" m",grp[i]))"M" else "F"," (",nrow(g),")"),side=1,line=.32,at=mean(x),cex=.78)
  pos <- pos+max(11,nrow(g))+ifelse(i %in% c(1,4,8),1.4,2.3)
 }
 for(i in 1:6){
  at <- mean(centers[list(1:2,3,4:5,6,7,8:9)[[i]]])
  mtext(c("HNSCC","Oral","Laryngeal","NPC","NPC","Thyroid")[i],side=1,at=at,line=1.64,font=2,cex=.78)
  mtext(paste0("GSE",c(103322,172577,150321,150430,162025,148673)[i]),side=1,at=at,line=2.8,cex=.75)
 }
 m <- d[d$lineage=="malignant",]
 prim <- m[m$site=="Primary",]
 a <- m[m$site=="Lymph node",]
 b <- prim[match(a$patient,prim$patient),]
 stopifnot(nrow(prim)==11,nrow(a)==5)
 par(mar=c(4.2,4.3,2.5,.55))
 panel <- function(letter,heading,xlim){
  plot.new()
  plot.window(xlim,c(-.04,1.04))
  axis(2,at=c(0,.25,.5,.75,1),cex.axis=.9)
  mtext("P(pEMT-high)",side=2,line=2.35,las=0,cex=.86)
  title(main=heading,cex.main=1.02,line=.85)
  mtext(letter,side=3,adj=-.27,font=2,line=.85,cex=1)
 }
 panel("b","Discovery profiles",c(-1.1,1.1))
 axis(1,at=c(-1,0,1))
 title(xlab="Full signature score",cex.lab=.93)
 points(m$signature,m$pEMT_high,col=ifelse(m$site=="Primary",cols[2],cols[1]),pch=16,cex=1.3)
 text(0,.68,expression(rho == 0.82),cex=.9)
 legend("center",inset=c(0,0),legend=c("Primary","Lymph node"),col=cols[2:1],pch=16,bty="n",cex=.85,y.intersp=.95)
 panel("c","Nodal status",c(.5,2.5))
 axis(1,at=1:2,labels=c("N0 (4)","N+ (7)"),cex.axis=.94)
 for(i in 0:1){
  y <- sort(prim$pEMT_high[meta[prim$patient,"N_positive"]==i])
  points(1+i+seq(-.24,.24,length.out=length(y)),y,col=cols[2],pch=16,cex=1.25)
  segments(.72+i,median(y),1.28+i,median(y),lwd=1.1)
 }
 text(1.5,.5,"Exact P = 0.006",cex=.9)
 panel("d","Matched sites",c(.6,2.4))
 axis(1,at=1:2,labels=c("Primary","Node"),cex.axis=.94)
 segments(1,b$pEMT_high,2,a$pEMT_high,col="#788690",lwd=1.25)
 points(rep(1,5),b$pEMT_high,col=cols[2],pch=16,cex=1.25)
 points(rep(2,5),a$pEMT_high,col=cols[1],pch=16,cex=1.25)
 text(1.73,.72,"5 patients",cex=.9)
}

png("Figure_3.png",width=170,height=143,units="mm",res=600,pointsize=10,bg="white")
draw()
dev.off()
