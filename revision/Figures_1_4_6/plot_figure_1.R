# Usage: Rscript plot_figure_1.R [output_directory] [dpi]
# Run from this directory with R >=4.2, Cairo graphics.
# See README.txt for the provenance of the tabular inputs.

if (!l10n_info()[["UTF-8"]]) try(Sys.setlocale("LC_CTYPE", if(.Platform$OS.type=="windows") ".UTF-8" else "C.UTF-8"))
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)>=1) args[1] else "."
if (!dir.exists(out)) dir.create(out,recursive=TRUE)
dpi <- if(length(args)>=2) as.numeric(args[2]) else 600
readtab <- function(file) read.delim(file.path("input",paste0(file,".tsv")),quote="",comment.char="",stringsAsFactors=FALSE)
getrows <- function(df,names){
  i <- match(names,df$score)
  stopifnot(!anyNA(i), !anyDuplicated(df$score))
  df[i,,drop=FALSE]
}
ink <- "#152C40"; secondary <- "#466175"; blue <- "#006DA8"; red <- "#C54C08"
green <- "#007E65"; ochre <- "#B56A00"; gray <- "#62696E"; rule <- "#B7C7D2"
start <- function(n,h){
  png(file.path(out,paste0("Figure_",n,".png")), width=170,height=h,units="mm",
      res=dpi,type="cairo",pointsize=8,bg="white",family="sans")
  par(mar=rep(0,4),xaxs="i",yaxs="i",col=ink,fg=ink,ps=8,xpd=NA)
  plot.new();plot.window(xlim=c(0,170),ylim=c(h,0))
}
# Coordinates are millimetres from the top left. Type sizes are final print points.
tx <- function(x,y,s,pt=7,align=.5,col=ink,bold=FALSE,rot=0) {
  stopifnot(all(pt>=7))
  text(rep_len(x,max(length(x),length(y))),rep_len(y,max(length(x),length(y))),s,adj=c(align,.5),font=if(bold)2 else 1,cex=pt/8,col=col,srt=rot)
}
tag <- function(x,y,s) tx(x,y,s,10,0,bold=TRUE)
ln <- function(x,y,u,v,col=ink,w=.75,t=1) segments(x,y,u,v,col=col,lwd=w,lty=t,lend="butt")
pt <- function(x,y,c=ink,shape=16,size=.78) points(rep_len(x,max(length(x),length(y))),rep_len(y,max(length(x),length(y))),col=c,pch=shape,cex=size)
ticks <- function(x,y,labs) {ln(x,y,x,y+1.1); tx(x,y+3,labs)}
yticks <- function(x,y,labs){ln(x-1,y,x,y);tx(x-1.8,y,labs,align=1)}
scale_to <- function(a,b,l,r) function(z) l+(z-a)*(r-l)/(b-a)
f2 <- function(z) sprintf("%.2f",z)
### Figure 1
p <- readtab("partition")
p <- p[order(p$share_malignant,decreasing=TRUE),]
repdata <- readtab("replication")
d <- merge(subset(repdata,dataset=="GSE103322"),subset(repdata,dataset=="GSE181919"),by=c("gene","family"))
co <- readtab("coefficients"); oral <- readtab("oral"); cohorts <- readtab("cohorts")
stopifnot(nrow(p)==95,nrow(d)==94,nrow(co)==15,nrow(oral)==4,all(cohorts$patients==c(4,14,7,7)))
stopifnot(all((p$share_malignant>p$share_CAF)==(p$arm=="malignant-expressed")))
start(1,178)
# a. Segment widths use all cells as the denominator.
tag(1,3,"a");tx(27,3,"GSE103322",8,bold=TRUE)
xx <- scale_to(0,1,8,45)
step <- 47.5/nrow(p)
y <- 7+(seq_len(nrow(p))-.5)*step
x1 <- xx(p$share_malignant); x2 <- xx(p$share_malignant+p$share_CAF)
rect(8,7,45,54.5,col="#CBD0D3",border=NA)
rect(8,y-step/2,x2,y+step/2,col=green,border=NA)
rect(8,y-step/2,x1,y+step/2,col=red,border=NA)
ln(xx(.5),7,xx(.5),54.5,ink,.9,2)
tx(2.6,30.75,"95 genes ranked by malignant share",7.5,rot=90)
genes <- c("COL17A1","ITGA6","MMP2")
idx <- match(genes,p$gene)
ln(45,y[idx],46.4,y[idx],secondary)
tx(46.9,y[idx],genes,align=0)
t <- seq(0,1,.25)
ln(8,54.5,45,54.5)
ticks(xx(t),54.5,t*100)
tx(26.5,61.5,"Share of expression (%)",7.5)
pt(c(3,21,39),66.5,c(red,green,"#CBD0D3"),15,1.1)
tx(c(5,23,41),66.5,c("Malignant","Fibroblast","Other"),align=0)
# b. Gene families follow the published gene annotations.
tag(1+59,3,"b");tx(82,3,"Gene families",8,bold=TRUE)
xx <- scale_to(0,1,62,102)
ln(62,54.5,102,54.5);ticks(xx(t),54.5,t*100)
tx(82,61.5,"Malignant share (%)",7.5)
fam <- c("classical mesenchymal","other pEMT gene","hemidesmosome / laminin-332")
for (i in 1:3){
  vals <- p$share_malignant[p$family==fam[i]]
  y0 <- c(15.5,31,47.5)[i]
  tx(82,y0-7,c("Mesenchymal (1)","Other (89)","Hemidesmosome / laminin-332 (5)")[i],7)
  ln(xx(.5),y0-4.6,xx(.5),y0+5,secondary,.9,2)
  jitter <- if(length(vals)>1)((seq_along(vals)*.618033989)%%1-.5)*6 else 0
  pt(xx(vals),y0+jitter,adjustcolor(blue,.76),16,.8)
  ln(xx(median(vals)),y0-3.9,xx(median(vals)),y0+3.9,ink,1.9)
}
# c. Share in tissue vs induction within malignant cells.
tag(106,3,"c");tx(138,3,"Malignant cells",8,bold=TRUE)
xx <- scale_to(0,1,117,154)
yy <- scale_to(-1.5,6.25,54.5,7)
ln(117,7,117,54.5);ln(117,54.5,154,54.5)
ln(xx(.5),7,xx(.5),54.5,secondary,.9,2)
ln(117,yy(0),154,yy(0),rule)
yticks(117,yy(-1:6),-1:6)
ticks(xx(t),54.5,t*100)
tx(135.5,61.5,"Malignant share (%)",7.5)
tx(107,31,"Fold change (log base 2),",7,rot=90)
tx(110.5,31,"pEMT-high vs epithelial-like",7,rot=90)
idx <- match(c("COL17A1","MMP10","LAMC2","LAMB3","PLAU","ITGA6"),p$gene)
labY <- c(8,12,16,20,24.3,34.5)
k <- idx[-5]
ln(xx(p$share_malignant[k]),yy(p$log2FC_pEMT_high_vs_epithelial[k]),155.5,labY[-5],secondary,.65)
# Route the PLAU leader between neighbouring points.
lines(c(xx(c(p$share_malignant[idx[5]],.645,.738)),155.5),
      c(yy(c(p$log2FC_pEMT_high_vs_epithelial[idx[5]],2.58,2.58)),labY[5]),col=secondary,lwd=.65)
tx(156,labY,p$gene[idx],align=0)
pt(xx(p$share_malignant),yy(p$log2FC_pEMT_high_vs_epithelial),ifelse(p$share_malignant>p$share_CAF,red,green),16,.79)
pt(c(110,140),66.5,c(red,green))
tx(c(112,142),66.5,c("Malignant > fibroblast","Fibroblast > malignant"),align=0)
# d. Share of per-cell means in two datasets, pooled across patients.
tag(1,73,"d");tx(31,73,"Malignant share per cell",8,bold=TRUE)
xx <- scale_to(0,1,13,51); yy <- scale_to(0,1,109.5,78)
ln(13,78,13,109.5);ln(13,109.5,51,109.5)
ticks(xx(t),109.5,t*100);yticks(13,yy(t),t*100)
ln(xx(.5),78,xx(.5),109.5,gray,.9,2);ln(13,yy(.5),51,yy(.5),gray,.9,2)
tx(2.5,93.75,"GSE181919 (%)",7.5,rot=90)
tx(32,117,"GSE103322 (%)",7.5)
tx(14,80.2,sprintf("\u03c1 = %.2f",cor(d$share_per_cell.x,d$share_per_cell.y,method="spearman")),align=0)
idx <- match(c("COL1A1","VIM"),d$gene)
ln(xx(d$share_per_cell.x[idx]),yy(d$share_per_cell.y[idx]),c(15.5,20),c(86,90),secondary,.7)
tx(c(14,19),c(84.5,88.5),d$gene[idx],align=0)
col <- ifelse(d$family!="other",red,ifelse(d$gene %in% c("COL1A1","VIM"),green,"#8B989F"))
j <- order(col=="#8B989F",decreasing=TRUE)
pt(xx(d$share_per_cell.x[j]),yy(d$share_per_cell.y[j]),col[j],16,.77)
# e and f. Paired standardised coefficients in the 15 HPV-negative tumours.
paired <- function(l,r,yy,a,b,labels,bottom){
  x <- l+(r-l)*c(.23,.77)
  ln(x[1],yy(a),x[2],yy(b),"#A2ACB4",.9)
  pt(x[1],yy(a),blue,16,.87);pt(x[2],yy(b),red,16,.87)
  y <- yy(c(median(a),median(b)))
  ln(x-2.8,y,x+2.8,y,ink,2)
  tx(x,bottom,labels,7)
}
for(i in 1:2){
  l <- 68+(i-1)*55; r <- l+43
  tag(l-12,73,letters[4+i]);tx((l+r)/2,73,c("Fibroblast reference","Malignant pEMT reference")[i],8,bold=TRUE)
  yy <- scale_to(-.2,1,110,78)
  t <- seq(0,1,.25)
  ln(l,78,l,110);yticks(l,yy(t),t);ln(l,yy(0),r,yy(0),rule,.9,2)
  tx(l-10.4,94,"Adjusted coefficient",7.5,rot=90)
  paired(l,r,yy,co[[i]],co[[i+2]],c("Full signature","Malignant core"),114.5)
}
# g. Correlations with the malignant pEMT reference in four patients.
tag(1,124,"g");tx(35,124,"Oral carcinoma",8,bold=TRUE)
yy <- scale_to(-.55,.8,166,129)
ln(12,129,12,166);ln(12,yy(0),62,yy(0),rule,.9,2)
t <- seq(-.5,.75,.25);yticks(12,yy(t),t)
tx(2,147.5,"Within-patient correlation",7.5,rot=90)
paired(12,62,yy,oral$Basal_rho_depth_adjusted,oral$core_rho_depth_adjusted,c("Basal","12-gene core"),170)
# h. Point and interval estimates of patient medians and matched panels.
tag(66,124,"h");tx(121,124,"Core and matched control panels",8,bold=TRUE)
xx <- scale_to(-.2,.8,94,166)
y <- c(132,140,148,156)
ln(xx(0),128,xx(0),160.5,rule,.9,2)
ln(94,160.5,166,160.5)
t <- seq(-.2,.8,.2);ticks(xx(t),160.5,t)
tx(130,167.5,"Basal-adjusted partial correlation",7.5)
tx(92,y,sprintf("%s (%d)",cohorts$cohort,cohorts$patients),align=1)
ln(xx(cohorts$lo),y-1,xx(cohorts$hi),y-1,red,1.4)
pt(xx(cohorts$partial_core),y-1,red,16,.85)
ln(xx(cohorts$null_025),y+1,xx(cohorts$null_975),y+1,gray,1.4)
pt(xx(cohorts$median_null),y+1,gray,15,.78)
pt(c(106,123),173,c(red,gray),c(16,15))
tx(c(108,125),173,c("Core","Matched panels"),align=0)
dev.off()
