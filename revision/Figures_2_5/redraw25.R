# Figures 2 and 5. Use Rscript redraw25.R (R 4.4, Arial, Cairo).
# The PNGs are drawn directly from the tabulated results. No image input.
# The optional --preview flag also writes previews at 160 dpi.
args=commandArgs()
base=dirname(normalizePath(sub("^--file=","",grep("^--file=",args,value=TRUE)[1])))
tab=function(x) read.delim(file.path(base,paste0("F",x,".tsv")),check.names=FALSE,stringsAsFactors=FALSE)
ink="#121920"; navy="#142E44"; grey="#41586A"; grid="#D8E0E5"
red="#D55E00"; blue="#0072B2"; green="#008361"; gold="#E69F00"
cls=c(red,blue,green)
start=function(n,h,dpi){
  png(file.path(base,paste0(if(dpi==600)"Figure_" else "check",n,".png")),
      width=170,height=h,units="mm",res=dpi,pointsize=8,bg="white",
      type="cairo",antialias="gray")
  par(mar=rep(0,4),family="Arial",xaxs="i",yaxs="i",xpd=NA)
  plot.new();plot.window(c(0,170),c(h,0))
}
txt=function(x,y,s,pt=7,a=.5,col=ink,b=1,rot=0) {
  stopifnot(pt>=7)
  text(x,y,s,cex=pt/8,adj=c(a,.5),col=col,font=b,srt=rot)
}
line=function(x,y,u,v,col=ink,w=.6) segments(x,y,u,v,col=col,lwd=w,lend="butt")
bar=function(x,y,u,v,col,border=NA,w=.5)rect(x,y,u,v,col=col,border=border,lwd=w)
tag=function(x,y,s)txt(x,y,s,10,0,ink,2)
title1=function(x,y,s)txt(x,y,s,8,.5,navy,2)
key=function(x,y,col,s) {
  bar(x,y-1,x+3.4,y+1,col)
  txt(x+4.5,y,s,7,0)
}
xt=function(x,y,s) {
  line(x,y,x,y+.85)
  txt(x,y+2.9,s)
}
yt=function(x,y,s){
  line(x-.85,y,x,y)
  txt(x-1.6,y,s,7,1)
}
draw2=function(dpi) {
  start(2,174,dpi)
  # a. Study overview, with cohort sizes.
  tag(1,3,"a")
  x=seq(21,153,length.out=5)
  title1(x,3.4,c("Single-cell data","Spatial analysis","Classifier","Overall survival","Treatment cohorts"))
  txt(x,8,c("7 datasets","20 + 23 patients","3 cell classes","875 tumours, 353 deaths","40 patients, 2 PDX panels"),7,.5,grey)
  line(x[-5]+16.5,1,x[-5]+16.5,10.4,"#AFC0CD")
  # b. Single-cell datasets
  z=tab("2b"); tag(1,15,"b")
  title1(42,15,"Cells after QC")
  key(63,15,gold,"Malignant");key(81,15,green,"Fibroblast / stromal")
  ds=c("HNSCC GSE103322","OSCC GSE172577","Laryngeal SCC GSE150321","NPC GSE150430",
       "NPC GSE162025","Thyroid GSE148673","HNSCC GSE181919")
  stopifnot(all(sub(".* ","",ds)==sub(".*(GSE[0-9]+).*","\\1",z$dataset)))
  x=function(n)35+n*.0061
  y=seq(21,54,5.5)
  for(i in seq_along(y)) {
    yy=y[i]
    bar(35,yy-1.87,x(z$malignant[i]),yy-.08,gold)
    if(z$stromal[i]>0) bar(35,yy+.08,x(z$stromal[i]),yy+1.87,green)
    txt(33.5,yy,ds[i],7,1)
    txt(x(z$malignant[i])+1.2,yy,z$role[i],7,0,grey)
  }
  line(35,18.4,35,57);line(35,57,x(8000),57)
  xt(x((0:4)*2000),57,c("0","2,000","4,000","6,000","8,000"))
  # c. Labelled pseudobulks
  tag(110,15,"c"); title1(142,15,"Pseudobulks (100 cells each)")
  z=tab("2c")
  y=function(n)52-n*.062
  line(120,18.5,120,52);line(120,52,168,52)
  yt(120,y(0:5*100),0:5*100)
  for(i in 1:2){
    x=c(132,156)[i]
    cnt=as.numeric(z[i,2:4]);bb=y(c(0,cumsum(cnt)))
    for(j in 1:3) {
      bar(x-7,bb[j],x+7,bb[j+1],cls[j])
      txt(x,mean(bb[j:(j+1)]),cnt[j],7.5,.5,"white",2)
    }
    txt(x,55,c("HNSCC","Laryngeal SCC")[i])
    txt(x,58.4,c("GSE103322","GSE150321")[i])
  }
  key(110,62.7,red,"pEMT-high");key(128,62.7,blue,"Epithelial-like");key(149,62.7,green,"Fibroblast")
  # d. Fold-level performance. Each pair of markers is offset horizontally
  # so that equal results remain visible. Mean bars use the unshifted x.
  tag(1,68,"d");title1(42,68,"Scaling from the training fold");title1(130,68,"Scaling within the held-out dataset")
  z=tab("2d")
  y=function(v)73+(1-v)*54
  for(i in 1:2) {
    left=c(9,96)[i];right=left+72
    v=seq(.5,1,.1)
    line(left,y(v),right,y(v),grid,.45);yt(left,y(v),sprintf("%.1f",v))
    line(left,y(1.03),left,100);line(left,100,right,100)
    for(j in 1:5) {
      x=left+(j-.5)*14.4
      txt(x,102.7,c("Elastic","Ridge","Random","LightGBM","LightGBM")[j])
      txt(x,105.9,c("net","","forest","","2k")[j])
      g=z[z$setting==unique(z$setting)[i] & z$model==unique(z$model)[j],]
      stopifnot(nrow(g)==2)
      for(k in 1:2) {
        h=g[[c("accuracy","auroc")[k]]]
        xc=x+c(-2.7,2.7)[k]
        points(xc+c(-.91,.91),y(h),pch=c(15,16)[k],col=c(blue,red)[k],cex=.91)
        line(xc-2.05,y(mean(h)),xc+2.05,y(mean(h)),ink,1)
      }
    }
  }
  points(40,110,pch=15,col=blue,cex=.95);txt(42,110,"Three-class accuracy",7,0)
  points(71,110,pch=16,col=red,cex=.95);txt(73,110,"AUROC, pEMT-high vs rest",7,0)
  line(108,110,112,110,ink,1);txt(113.4,110,"Fold mean",7,0)
  # e-g. The 15 largest positive elastic-net coefficients per class
  z=tab("2efg")
  for(i in 1:3) {
    left=16+56.6*(i-1)
    tag(left-15,115.5,letters[i+4])
    m=c(.08,.06,.04)[i]; ticks=seq(0,m,by=c(.02,.02,.01)[i])
    g=z[z$class==unique(z$class)[i],]
    title1(left+13,115.5,paste0(c("pEMT-high","Epithelial-like","Fibroblast")[i],
                      " (",g$nonzero[1]," non-zero genes)"))
    x=function(v)left+36.3*v/m
    yy=seq(120,162,by=3)
    bar(left,yy-1.02,x(g$coef),yy+1.02,cls[i]);txt(left-1,yy,g$gene,7,1)
    line(left,118.3,left,163.6);line(left,163.6,x(m),163.6)
    txt(left+18,171,"Standardised coefficient",7.5)
    xt(x(ticks),163.6,sprintf("%.2f",ticks))
  }
  dev.off()
}
for(res in if("--preview" %in% args)c(160,600) else 600) draw2(res)

# Placement of gene labels on alternating sides of each gene strip.
# Enforce padding in device millimetres, preserving the left-to-right order.
spread=function(x,s,left,right) {
  w=strwidth(s,cex=7/8)+1.15
  stopifnot(sum(w)<right-left)
  z=cumsum(w)-w/2
  z+pmax(left,pmin(right-sum(w),isoreg(seq_along(x),x-z)$yf))
}
draw5=function(dpi){
  start(5,149,dpi)
  # a. Gene-level Spearman coefficients; retain all 40 genes.
  tag(1,3,"a");title1(43,3,"Gene correlations with pEMT specificity in TCGA")
  z=tab("5a")
  cat1=c("Hemidesmosome","ERBB ligands","Basal","Classical","Fibroblast /")
  cat2=c("and laminin-332","and EGFR","keratinocyte","mesenchymal EMT","ECM stroma")
  col=c(red,gold,"#F0E442",blue,"#8B959D")
  x=function(r)27+(r+.25)*49.5
  line(x(0),6,x(0),68,grid,.8)
  for(i in 1:5) {
    y=12+12.4*(i-1)
    txt(24.9,y-1.55,cat1[i],7,1)
    txt(24.9,y+1.55,cat2[i],7,1)
    g=z[z$class==unique(z$class)[i],]
    g=g[order(g$rho),]
    xpos=x(g$rho)
    for(j in 1:2){
      a=seq(j,8,2)
      dy=c(-1,1)[j]
      xtxt=spread(xpos[a],g$gene[a],26,82)
      line(xpos[a],y+dy*.66,xtxt,y+dy*2.25,"#8495A1",.5)
      txt(xtxt,y+dy*3.75,g$gene[a])
    }
    points(xpos,y+rep(c(-.66,.66),4),pch=21,cex=.91,bg=col[i],lwd=.5,col=ink)
    line(median(xpos),y-1.5,median(xpos),y+1.5,ink,1.3)
  }
  line(27,68,x(.85),68)
  t=seq(-.2,.8,.2);xt(x(t),68,sprintf("%.1f",t))
  txt(54,75.6,"Spearman correlation",7.5)
  # b. Retain three decimal places as supplied in the correlation table.
  tag(84.4,3,"b");title1(128,3,"Published programmes and scores in TCGA")
  z=tab("5bc");p=unique(z$programme);s=unique(z$score)
  stopifnot(length(p)==5,length(s)==8,nrow(z)==160)
  labs=c("pEMT specificity","P(pEMT-high)","76GS","KS (Tan)","Hallmark EMT",
         "Full signature","Puram epi. diff.","MLR")
  grad=colorRampPalette(c("#174982","#4B8DBE","#F6F8F9","#D76147","#790326"))(2001)
  colour=function(r) grad[round(r*1000)+1001]
  x0=107;unit=12.35;cell=6.3
  for(i in 1:8){
    y=7+(i-1)*cell
    txt(x0-1.6,y+cell/2,labs[i],7,1)
    for(j in 1:5){
      r=z$rho[z$cohort=="TCGA-HNSC"&z$score==s[i]&z$programme==p[j]]
      x=x0+(j-1)*unit
      bar(x,y,x+unit,y+cell,colour(r))
      txt(x+unit/2,y+cell/2,sprintf("%.3f",r),7,.5,if(abs(r)>=.52)"white" else ink)
    }
  }
  labels=function(xs,y) {
    txt(xs,y,c("EGFR-","EGFR","Invasive","Cetuximab","Tumour"))
    txt(xs,y+3.2,c("induced EMT","invasion","network","PFS","budding"))
    txt(xs,y+6.4,c("171 genes","46 genes","59 genes","9 genes","28 genes"),7,.5,grey)
  }
  labels(x0+(.5:4.5)*unit+c(-1.4,0,0,0,0),60.5)
  txt(111,72.2,"Spearman correlation",7.2,1)
  for(i in 0:399) bar(115+i*.13,71,115.15+i*.13,73.5,colour(i/200-1))
  txt(seq(115,167,length.out=5),76.2,c("-1.0","-0.5","0","0.5","1.0"))
  # c. Programme correlations with specificity by cohort
  tag(1,82,"c");title1(43,82,"pEMT specificity across four cohorts")
  cohorts=c("TCGA-HNSC","GSE41613","CPTAC_HNSCC","GSE65858")
  keys=c(red,gold,"#E5D330",blue)
  for(i in 1:4)key(c(6,27,47,64)[i],87,keys[i],c("TCGA-HNSC","GSE41613","CPTAC-3","GSE65858")[i])
  y=function(r)136-42*r
  line(11,94,11,136);line(11,136,82,136)
  v=seq(0,1,by=.2)
  yt(11,y(v),sprintf("%.1f",v))
  txt(2,115,"Spearman correlation",7.5,rot=90)
  for(i in 1:5){
    x=11+14.2*(i-.5)
    for(j in 1:4){
      r=z$rho[z$cohort==cohorts[j]&z$score==s[1]&z$programme==p[i]]
      xc=x+(j-2.5)*2.98
      bar(xc-1.39,136,xc+1.39,y(r),keys[j])
    }
  }
  labels(11+14.2*(.5:4.5)+c(-.8,0,0,0,0),139.5)
  # d. Subtype distributions using the sample standard deviation.
  tag(84.4,82,"d");title1(129,82,"TCGA expression subtypes")
  keys=c(red,gold,blue,"#8B959D")
  key(97,87,red,"pEMT specificity");key(128,87,gold,"Cetuximab PFS (9 genes)")
  key(97,91,blue,"Full signature");key(128,91,keys[4],"Hallmark EMT")
  z=tab("5d")
  y=function(r)136-42*(r+3)/5.5
  line(96,94,96,136);line(96,136,169,136);line(96,y(0),169,y(0),grid)
  yt(96,y(-3:2),-3:2)
  txt(87.7,115,"Standardised score",7.5,rot=90)
  for(i in 1:4) {
    g=z[z$subtype==unique(z$subtype)[i],]
    x=96+18.25*(i-.5)
    txt(x,139.5,g$subtype[1])
    txt(x,143,paste0("(n = ",g$n[1],")"))
    for(j in 1:4){
      xc=x+(j-2.5)*3.85
      a=y(g$lower[j]);b=y(g$upper[j])
      line(xc,a,xc,b)
      line(xc-.86,a,xc+.86,a);line(xc-.86,b,xc+.86,b)
      bar(xc-1.57,y(g$q1[j]),xc+1.57,y(g$q3[j]),keys[j],ink)
      line(xc-1.57,y(g$median[j]),xc+1.57,y(g$median[j]),ink,1.1)
    }
  }
  dev.off()
}
for(res in if("--preview" %in% args)c(160,600) else 600) draw5(res)
