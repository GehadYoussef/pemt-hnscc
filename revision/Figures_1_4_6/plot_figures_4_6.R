# Usage: Rscript plot_figures_4_6.R [output_directory] [dpi]
# Run from this directory with R >=4.2, Cairo graphics and survival.
# See README.txt for the provenance of the tabular inputs.
suppressPackageStartupMessages(library(survival))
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
scorekeys <- c("GS76","KS","hallmark_EMT","puram_pemt","puram_epi_dif_1","MLR_mu")
labels <- c("76GS","KS","Hallmark EMT","Full signature","Puram epithelial","MLR-EMT")
### Figure 4
scores <- readtab("tcga")
cox <- getrows(readtab("joint"),scorekeys)
sub <- scores[c("OS_time","OS_event","pEMT_specificity","puram_pemt")]
sub <- sub[complete.cases(sub) & sub$OS_time>0,]
stopifnot(nrow(scores)==520, 
          nrow(sub)==519, sum(sub$OS_event)==221, all(cox$n==424), all(cox$events==178))
meta <- getrows(subset(read.csv("input/meta.csv"),model=="adjusted"& months==0 & pooling=="random" & cohort_left_out=="none"),
                c("puram_pemt","malignant_arm_core","stromal_arm_core","pEMT_specificity","hallmark_EMT","MLR_mu","GS76"))
stopifnot(all(meta$n_total==875),all(meta$events_total==353),all(meta$k==4))
start(4,179)
tag(1,2.7,"a")
tx(2.5,15,"pEMT specificity",rot=90)
xt <- list(c(-100,-50,0),c(-.5,0,.5),-1:1,-1:1,c(-2,0,1),c(.8,1,1.2,1.4))
for (i in 1:6){
  x <- scores[[scorekeys[i]]]; y <- scores$pEMT_specificity
  l <- 12.5+(i-1)*26.35; r <- l+23
  xx <- scale_to(min(x)-.035*diff(range(x)),max(x)+.035*diff(range(x)),l,r)
  yy <- scale_to(-1.05,1.05,24.5,5.5)
  pt(xx(x),yy(y),adjustcolor(secondary,alpha.f=.43),16,.31)
  ln(l,5.5,l,24.5);ln(l,24.5,r,24.5)
  if(i==1)yticks(l,yy(-1:1),-1:1)
  ticks(xx(xt[[i]]),24.5,xt[[i]])
  tx(mean(c(l,r)),31.3,labels[i],bold=TRUE)
  tx(mean(c(l,r)),2.7,sprintf("\u03c1 = %.2f",cor(x,y,method="spearman")))
}
# Kaplan-Meier steps and risk tables computed using time in days.
for (i in 1:2){
  l <- 15+(i-1)*84; r <- l+67; base <- 66.5
  tag(l-14,37,letters[i+1])
  tx((l+r)/2,37,c("pEMT specificity","Full signature")[i],8,bold=TRUE)
  z <- sub[[c("pEMT_specificity","puram_pemt")[i]]]
  g <- cut(z,quantile(z,seq(0,1,1/3)),include.lowest=TRUE,labels=FALSE)
  lr <- survdiff(Surv(OS_time,OS_event)~g,data=sub)
  xx <- scale_to(0,10,l,r); yy <- scale_to(0,1,base,40)
  ln(l,40,l,base);ln(l,base,r,base)
  yticks(l,yy(seq(0,1,.25)),c("0","0.25","0.5","0.75","1"))
  if(i==1)tx(2.4,53,"Overall survival",rot=90)
  tx(l+1.6,base-2.5,sprintf("Log-rank p = %.3f",pchisq(lr$chisq,2,lower.tail=FALSE)),align=0)
  tx(l-12.15,72.8,"At risk",rot=90)
  tm <- seq(0,10,2)
  for(j in 1:3){
    s <- sub[g==j,]; stopifnot(nrow(s)==173)
    km <- survfit(Surv(OS_time,OS_event)~1,data=s)
    col <- c(blue,gray,red)[j]
    tt <- c(0,km$time/365.25); ss <- c(1,km$surv)
    lines(xx(pmin(tt,10)),yy(ifelse(tt>10,ss[max(which(tt<=10))],ss)),type="s",col=col,lwd=1.3)
    group <- c("Low","Mid","High")[j]
    y <- 40.9+(j-1)*3.45
    ln(r-33,y,r-28,y,col,1.55)
    tx(r-27,y,sprintf("%s (n = %d, e = %d)",group,nrow(s),sum(s$OS_event)),align=0)
    y <- 69.1+(j-1)*3.4
    tx(l-3.7,y,group,align=1,col=col)
    tx(xx(tm),y,sapply(tm,function(k)sum(s$OS_time>=k*365.25)),col=col)
  }
  ln(l,78,r,78); ticks(xx(tm),78,tm);tx((l+r)/2,84.7,"Years from diagnosis",7.5)
}
tag(1,90,"d")
pt(34,90,red);tx(36,90,"pEMT specificity adjusted for comparator",align=0)
pt(101,90,ink,15);tx(103,90,"Comparator adjusted for pEMT specificity",align=0)
xx <- scale_to(.7,1.45,28,166)
ln(xx(1),93,xx(1),122,secondary,.8,2)
y <- 95.4+4.8*(0:5)
tx(26.3,y,labels,align=1)
err <- function(ctr,lo,hi,y,col,shape){
  ln(xx(lo),y,xx(hi),y,col,1.05)
  ln(xx(lo),y-.55,xx(lo),y+.55,col,.95);ln(xx(hi),y-.55,xx(hi),y+.55,col,.95)
  pt(xx(ctr),y,col,shape,.72)
}
with(cox,err(HR_pEMT_specificity_given_score,CI_low_pEMT,CI_up_pEMT,y-.85,red,16))
with(cox,err(HR_score_given_pEMT_specificity,CI_low_score,CI_up_score,y+.85,ink,15))
ln(28,122,166,122)
ticks(xx((7:14)/10),122,sprintf("%.1f",(7:14)/10))
tx(97,128.7,"Adjusted HR per SD (95% CI)",7.5)
tag(1,134,"e")
tx(9,134,"Score",7.5,0,bold=TRUE)
tx(75,134,"Pooled adjusted HR per SD",7.5,bold=TRUE)
tx(130,134,"HR (95% CI)",7.5,bold=TRUE)
tx(164,134,"I\u00b2",7.5,1,bold=TRUE)
xx <- function(z) scale_to(log(.55),log(1.85),42,108)(log(z))
ln(8,136.7,165,136.7,rule)
rect(8,137.4,165,152.1,col="#EFF5F8",border=NA)
ln(xx(1),137.4,xx(1),172,secondary,.8,2)
y <- 139.8+4.9*(0:6)
nm <- c("Full signature","Malignant core","Stromal core","Classifier","Hallmark EMT","MLR-EMT","76GS")
for(i in 1:7)tx(9,y[i],nm[i],7.5,0,bold=i<4)
cols <- c(ink,red,green,rep(secondary,4))
ln(xx(meta$HK_low),y,xx(meta$HK_up),y,cols,1.2)
pt(xx(meta$HR),y,cols,18,1.1)
tx(130,y,with(meta,sprintf("%.2f (%.2f\u2013%.2f)",HR,HK_low,HK_up)),7.5)
tx(164,y,sprintf("%.0f%%",meta$I2_percent),7.5,1)
ln(42,172,108,172)
t <- c(.6,.8,1,1.25,1.6)
ticks(xx(t),172,t)
dev.off()
### Figure 6
patients <- readtab("patients")
assoc <- readtab("scores")
arms <- getrows(readtab("arms"), c("malignant_arm_core","malignant_arm","malignant_consensus","stromal_arm_core","stromal_arm","stromal_consensus"))
basal <- getrows(readtab("basal"),"basal_score")
pdx <- readtab("pdx")
classifier <- getrows(assoc,"pEMT_specificity")
zhou <- getrows(assoc,"zhou2025_predictive")
long <- patients$long_pfs==1
stopifnot(nrow(patients)==40,sum(long)==14)
start(6,158)
tag(1,3,"a"); tx(28,3,"GSE65021",8,bold=TRUE)
tx(28,8,sprintf("Two-sided p = %.3f",classifier$p_two_sided))
tx(28,12,sprintf("Rank-biserial r = %+.2f",classifier$rank_biserial))
yy <- scale_to(-1.1,1.1,59,15)
ln(12,15,12,59);ln(12,59,45,59)
yticks(12,yy((-2:2)/2),(-2:2)/2)
tx(2,37,"pEMT specificity",7.5,rot=90)
for(j in 1:2){
  x <- c(20,37)[j]
  vals <- patients$pEMT_specificity[long==(j==2)]
  quart <- quantile(vals,c(.25,.5,.75))
  lims <- range(vals[vals>=quart[1]-1.5*IQR(vals)& vals<=quart[3]+1.5*IQR(vals)])
  col <- c(blue,red)[j]
  ln(x,yy(lims),x,yy(quart[c(1,3)]),w=1)
  ln(x-2.2,yy(lims),x+2.2,yy(lims),w=1)
  rect(x-5,yy(quart[1]),x+5,yy(quart[3]),col=adjustcolor(col,alpha.f=.2),border=NA)
  pt(x+7.6*(((rank(vals)*.61803398875)%%1)-.5),yy(vals),col,16,.7)
  ln(x-5,yy(quart[2]),x+5,yy(quart[2]),ink,1.2)
  tx(x,62.6,c("Short PFS","Long PFS")[j],7.5)
  tx(x,66.5,sprintf("n = %d",length(vals)))
}
tag(48,3,"b");tx(75,3,"Long PFS",8,bold=TRUE)
xx <- scale_to(0,1,60,94);yy <- scale_to(0,1,44,10)
ln(60,10,60,44);ln(60,44,94,44)
t <- c(0,.5,1)
ticks(xx(t),44,t);yticks(60,yy(t),t)
tx(50,27,"True positive rate",7.5,rot=90)
tx(77,51.1,"False positive rate",7.5)
ln(60,44,94,10,rule,1,3)
roc <- function(s,expected,col,lty){
  thresholds <- c(Inf,sort(unique(s),decreasing=TRUE))
  fp <- sapply(thresholds,function(t) mean(s[!long]>=t))
  tp <- sapply(thresholds,function(t) mean(s[long]>=t))
  stopifnot(abs(sum(diff(fp)*(tp[-1]+tp[-length(tp)])/2)-expected)<1e-8)
  lines(xx(fp),yy(tp),col=col,lty=lty,lwd=1.65)
}
roc(patients$zhou2025_predictive,zhou$AUC,gray,2)
roc(patients$pEMT_specificity,classifier$AUC,red,1)
ln(50,56,56,56,red,1.6)
tx(58,56,sprintf("pEMT specificity   %.2f",classifier$AUC),align=0,col=red,bold=TRUE)
tx(58,60,sprintf("95%% CI %.2f\u2013%.2f",classifier$AUC_low_95,classifier$AUC_up_95),align=0)
ln(50,64,56,64,gray,1.6,2)
tx(58,64,sprintf("Zhou nine-gene   %.2f",zhou$AUC),align=0,col=gray,bold=TRUE)
tx(58,68,"Derived in this cohort",align=0)
tag(99,3,"c");tx(135,3,"Arm definitions",8,bold=TRUE)
xx <- scale_to(.15,1,127.5,159)
y <- c(15,22,29,41,48,55)
ln(xx(.5),8,xx(.5),59,secondary,.8,2)
ln(127.5,8,127.5,59);ln(127.5,59,159,59)
ln(100,32.8,168,32.8,rule)
tx(100,c(9,35.8),c("Malignant arm","Stromal arm"),7.5,0,c(red,green),TRUE)
cols <- rep(c(red,green),each=3)
tx(126,y,c("Core (12)","Total share (52)","Consensus (16) \u2020","Core (14)","Total share (43)","Consensus (58) \u2020"),align=1)
ln(xx(arms$AUC_low),y,xx(arms$AUC_up),y,cols,1.45)
pt(xx(arms$AUC),y,cols,16,.9)
tx(168,y,f2(arms$AUC),align=1,col=cols)
t <- c(.25,.5,.75,1)
ticks(xx(t),59,t)
tx(144,66.5,"AUC for long PFS (95% CI)",7.5)
tag(1,76,"d")
tx(38,76,"GSE65021",8,bold=TRUE)
xx <- scale_to(-.55,.75,32,67)
tx(xx(-.31),82,"Higher in")
tx(xx(-.31),85.5,"short PFS")
tx(xx(.37),82,"Higher in")
tx(xx(.37),85.5,"long PFS")
names <- c("Puram epithelial","P(pEMT-high)","76GS","Tumour budding","pEMT specificity","Invasive gene network","EGFR invasion fDEGs","Full signature","EGFR-induced EMT","Hallmark EMT","MLR-EMT","KS")
dd <- getrows(assoc,c("puram_epi_dif_1","P_pEMT_high","GS76","ourailidis2026_tbs","pEMT_specificity","zhou2025_invgrn","zhou2025_fdeg","puram_pemt","schinke2022_egfr_emt","hallmark_EMT","MLR_mu","KS"))
stopifnot(all(diff(dd$rank_biserial)<0))
y <- 90+4.65*(0:11)
tx(30.5,y,names,align=1)
cols <- ifelse(dd$score %in% c("pEMT_specificity","P_pEMT_high"),red,ink)
rect(xx(0),y-1.48,xx(dd$rank_biserial),y+1.48,col=cols,border=NA)
ln(xx(0),87,xx(0),145,gray)
ln(32,87,32,145);ln(32,145,67,145)
t <- c(-.5,0,.5)
ticks(xx(t),145,t)
tx(49.5,152,"Rank-biserial correlation",7.5)
tx(49.5,155.5,"with long PFS",7.5)
tag(71,76,"e")
tx(121,76,"Patient and xenograft cohorts",8,bold=TRUE)
y <- c(99,112,125,138)
cols <- c(blue,red,ochre,green)
tx(91.5,y,c("Basal centroid","Malignant core","pEMT specificity","Stromal core"),align=1,col=cols)
ids <- c("GSE65021","GSE84713","GSE183881")
for(i in 1:3){
  l <- 93.5+(i-1)*25; r <- l+17.7; xx <- scale_to(.2,1,l,r)
  if(i==1){
    est <- rbind(basal[,c("AUC","AUC_low","AUC_up")],arms[1,c("AUC","AUC_low","AUC_up")],
                 data.frame(AUC=classifier$AUC,AUC_low=classifier$AUC_low_95,AUC_up=classifier$AUC_up_95),
                 arms[4,c("AUC","AUC_low","AUC_up")])
  }else{
    est <- getrows(pdx[pdx$cohort==ids[i],],c("basal_score","malignant_arm_core","pEMT_specificity","stromal_arm_core"))
    stopifnot(all(est$n_responders==c(14,17,12)[i]),all(est$n_non_responders==c(26,9,5)[i]))
  }
  tx(l+11.4,81,ids[i],bold=TRUE)
  tx(l+11.4,84.7,c("Patients","Xenografts","Xenografts")[i])
  tx(l+11.4,88.4,c("14 long PFS","17 responders","12 sensitive")[i])
  tx(l+11.4,92,c("26 short PFS","9 non-responders","5 resistant")[i])
  ln(l,94,l,145);ln(l,145,r,145)
  ln(xx(.5),94,xx(.5),145,secondary,.8,2)
  ln(xx(est$AUC_low),y,xx(est$AUC_up),y,cols,1.45)
  pt(xx(est$AUC),y,cols,16,.88)
  tx(r+6,y,f2(est$AUC),align=1,col=cols)
  ticks(xx(c(.2,.5,1)),145,c(.2,.5,1))
}
tx(128,152.5,"AUC (95% CI)",7.5)
dev.off()
