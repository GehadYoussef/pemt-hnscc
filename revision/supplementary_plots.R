# Rebuild Supplementary Figures 4, 7, 9, 10 and 17 from the detailed local results.
# Rscript --vanilla supplementary_plots.R PROJECT/results OUTPUT
# Run from the software archive root. Licensed input is required for Fig. 17 only.
args=commandArgs(TRUE)
stopifnot(length(args)>=2)
root=normalizePath(args[1],mustWork=TRUE)
dest=args[2]
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
fg="#163247";navy="#144E70";blue="#0072B2";orange="#C95508";teal="#00836C";gray="#61717B";line="#C6D1D9"
rd=function(...) read.delim(file.path(root,...),check.names=FALSE,quote="",stringsAsFactors=FALSE)
page=function(id,h){
 print(id)
 png(file.path(dest,paste0("sf",id,".png")),width=160,height=h,units="mm",res=480,pointsize=9,type="cairo",bg="white")
 par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",fg=fg,col=fg)
 plot.new();plot.window(xlim=c(0,160),ylim=c(0,h))
}
tx=function(x,y,label,size=8,side=.5,font=1,col=fg,...){
 n=max(length(x),length(y),length(label));text(rep_len(x,n),rep_len(y,n),label,adj=c(side,.5),cex=size/9,font=font,col=col,...)
}
ln=function(x,y,x2,y2,col=line,lwd=.9,lty=1)segments(x,y,x2,y2,col=col,lwd=lwd,lty=lty)
pt=function(x,y,col=blue,cex=.6,pch=16){
 if(length(x)==1 && length(y)>1)x=rep(x,length(y))
 if(length(y)==1 && length(x)>1)y=rep(y,length(x))
 stopifnot(length(x)==length(y));points(x,y,pch=pch,cex=cex,col=col)
}
panel=function(x,y,l)tx(x,y,l,11,0,2)
draw4=function(){
 ids=c("HNSC_GSE103322","OSCC_GSE172577","LSCC_GSE150321","NPC_GSE150430","NPC_GSE162025","THCA_GSE148673_outgroup")
 n=c(3949,7914,6623,4586,2860,8350)
 titles=c("Head and neck  /  GSE103322","Oral cavity  /  GSE172577","Larynx  /  GSE150321","Nasopharynx  /  GSE150430","Nasopharynx  /  GSE162025","Thyroid outgroup  /  GSE148673")
 for (k in 1:2){
  page(paste0("4",letters[k]),164)
  for (i in 1:3){
   j=i+3*(k-1)
   d=rd("sc_classifier_validation",paste0("per_cell_emt_scores_",ids[j],".tsv"))
   stopifnot(nrow(d)==n[j],all(is.finite(d$UMAP_1)),all(is.finite(d$UMAP_2)))
   top=161-(i-1)*55
   if(i>1)ln(0,top+3,160,top+3)
   tx(0,top,titles[j],9,0,2)
   mal=d$standard_cell_type=="malignant"
   stopifnot(all(d$standard_cell_type %in% c("malignant","fibroblast_stromal")))
   pt(89,top,"#D38A00",.86,15);tx(91.5,top,paste("Malignant",sum(mal)),7.6,0)
   pt(121,top,teal,.86,15);tx(123.5,top,paste("Fibroblast",sum(!mal)),7.6,0)
   X=d$UMAP_1;Y=d$UMAP_2
   sc=min(42/diff(range(X)),35/diff(range(Y)))
   y=(Y-mean(range(Y)))*sc+top-28.5
   for(p in 1:3){
    xc=c(24,73,128)[p];x=(X-mean(range(X)))*sc+xc
    tx(xc,top-6.5,c("Cell type","P(pEMT-high)","Puram pEMT (mean z)")[p],8,.5,2)
    if(p==1)pt(x,y,ifelse(mal,"#D38A00",teal),.245)
    if(p>1){
     z=if(p==2)d$P_pEMT_high else d$puram_pemt
     stopifnot(all(is.finite(z)))
     rng=if(p==2)c(0,1) else range(z)
     lim=if(p==2)c(0,1) else c(floor(rng[1]*10)/10,ceiling(rng[2]*10)/10)
     pal=hcl.colors(200,if(p==2)"viridis" else "plasma")
     ind=1+pmin(199,floor(200*(z-lim[1])/diff(lim)))
     ord=order(z);pt(x[ord],y[ord],pal[ind[ord]],.245)
     bx=xc+22.5; yy=seq(top-45,top-12,length.out=201)
     rect(bx,yy[-201],bx+1.85,yy[-1]+.01,col=pal,border=NA)
     vals=if(p==2)c(0,.5,1) else c(lim[1],0,lim[2])
     tx(bx+2.6,top-45+(vals-lim[1])/diff(lim)*33,sprintf("%.1f",vals),6.9,0)
    }
   }
  }
  dev.off()
 }
}
draw7=function(){
 d=rd("tyler_tirosh","tcga_scores_with_tyler_tirosh.tsv")
 a=c("pEMT_specificity","P_pEMT_high","GS76","MLR_mu","puram_pemt","KS","hallmark_EMT")
 b=c("TT_cancer_EMT","TT_caf_EMT")
 rho=cor(d[a],d[b],method="spearman")
 stopifnot(nrow(d)==520,round(rho[1,1],4)==-.0015)
 page(7,93);panel(.35,90,"a");panel(87,90,"b")
 tx(43,90,"Compartment correlations",9,.5,2)
 tx(126,90,"TCGA primary tumours",9,.5,2)
 x=function(v) 55+25*v;y=seq(78,24,length.out=7)
 for(i in c(-1,-.5,0,.5,1))ln(x(i),19,x(i),83,if(i==0)gray else "#E4EBEF")
 tx(28,y,c("pEMT specificity","P(pEMT-high)","76GS","MLR-EMT","Full pEMT","KS","Hallmark EMT"),7.9,1)
 for(j in 1:2){
  ym=y+if(j==1)-1.65 else 1.65
  rect(x(0),ym-1.38,x(rho[,j]),ym+1.38,border=NA,col=c(orange,teal)[j])
 }
 ln(x(-1),19,x(1),19,fg)
 tx(x(seq(-1,1,.5)),16,seq(-1,1,.5),7.5)
 tx(55,11,"Spearman correlation",8.2)
 pt(c(10,46),4,c(orange,teal),1.1,15);tx(c(13,49),4,c("Cancer compartment","Fibroblast compartment"),7.3,0)
 xx=function(v) 99+(v+2.25)/3.5*59
 yy=function(v) 19+(v+1.05)/2.1*64
 ln(xx(0),19,xx(0),83,line,1,2);ln(99,yy(0),158,yy(0),line,1,2)
 pt(xx(d$TT_cancer_EMT),yy(d$pEMT_specificity),adjustcolor(blue,.60),.42)
 ln(99,19,158,19,fg);ln(99,19,99,83,fg)
 tx(xx(seq(-2,1,.5)),16,seq(-2,1,.5),7.4);tx(97,yy(seq(-1,1,.5)),seq(-1,1,.5),7.4,1)
 tx(89,51,"pEMT specificity",8.2,srt=90)
 tx(128.5,11,"Cancer compartment score",8.2)
 tx(128.5,4,sprintf("Spearman \u03c1 = %.4f     n = %d",rho[1,1],nrow(d)),8.3,.5,2)
 dev.off()
}
draw9=function(){
 library(survival)
 d=rd("tcga_projection","tcga_master_trait_table.tsv")
 d=d[,c("sample_type","OS_time","OS_event","pEMT_specificity")]
 d=d[d$sample_type=="primary" & is.finite(d$OS_time) & d$OS_time>0 & is.finite(d$OS_event),]
 d=d[order(d$pEMT_specificity),]
 stopifnot(nrow(d)==519)
 d$group=rep(1:3,each=173)
 stopifnot(all(tapply(d$OS_event,d$group,sum)==c(65,67,89)))
 fit=survdiff(Surv(OS_time,OS_event)~group,data=d)
 pv=pchisq(fit$chisq,2,lower.tail=FALSE)
 a=rd("tcga_projection","cox_multivariable_M2.tsv")
 stopifnot(all(a$n==424),all(a$events==178),a$covariate[2]=="stage_num",a$p_value[2]<.001)
 print(a[,c("covariate","HR","p_value")])
 page(9,161);panel(0,158,"a");tx(7,158,"Overall survival by tertile of pEMT specificity",9,0,2)
 x=function(v)28+v*12.5;y=function(v)104+v*45
 for(i in seq(0,1,.25))ln(28,y(i),153,y(i),"#E6EBEF")
 ln(28,104,153,104,fg);ln(28,104,28,149,fg)
 tx(25,y(seq(0,1,.25)),seq(0,1,.25),8,1)
 tx(5,126,"Overall survival",8.5,srt=90)
 tx(x(seq(0,10,2)),101,seq(0,10,2),8)
 tx(90,96.5,"Years from diagnosis",8.2)
 tx(0,91,"At risk",8.1,0,2)
 for(i in 1:3){
  z=d[d$group==i,];col=c(blue,gray,orange)[i];lab=c("Low","Middle","High")[i]
  f=survfit(Surv(OS_time,OS_event)~1,data=z)
  q=f$time/365.25;ix=q<=10
  lines(x(c(0,q[ix],min(max(q),10))),y(c(1,f$surv[ix],tail(f$surv[ix],1))),type="s",col=col,lwd=1.5)
  tx(0,91-i*4.3,lab,8,0,2,col)
  tx(x(seq(0,10,2)),91-i*4.3,sapply(seq(0,10,2),function(t)sum(z$OS_time>=365.25*t)),8,.5,1,col)
  ln(110,153-i*4.8,116,153-i*4.8,col,1.7);tx(118,153-i*4.8,paste0(lab,"  (",sum(z$OS_event)," deaths)"),7.6,0,1,col)
 }
 tx(31,108,sprintf("Log-rank P = %.3f",pv),8,0)
 ln(0,74,160,74);panel(0,69,"b");tx(7,69,"Adjusted Cox model",9,0,2);tx(159,69,"424 tumours, 178 deaths",8.2,1)
 tx(0,61,"Covariate",8.1,0,2);tx(119,61,"HR (95% CI)",8.1,.5,2);tx(152,61,"P",8.1,.5,2)
 ln(0,57.3,160,57.3);y=seq(52,15,length.out=6)
 x=function(v)48+log(v/.2)/log(11)*47
 ln(x(1),11,x(1),56,gray,1,2)
 tx(0,y,c("pEMT specificity","Pathological stage","Age (years)","HPV positive","Oral cavity","Larynx / hypopharynx"),8.3,0)
 co=c(orange,rep(navy,5));ln(x(a$HR_low_95),y,x(a$HR_up_95),y,co,1.4);pt(x(a$HR),y,co,.83,15)
 tx(119,y,sprintf("%.2f (%.2f\u2013%.2f)",a$HR,a$HR_low_95,a$HR_up_95),8.1)
 tx(152,y,ifelse(a$p_value<.001,"<0.001",sprintf("%.3f",a$p_value)),8.1)
 ln(x(.2),10,x(2.2),10,fg)
 tx(x(c(.25,.5,1,2)),7,c(.25,.5,1,2),7.6);tx(71,2,"Hazard ratio",8)
 dev.off()
}
draw10=function(){
 z=read.csv("Survival_and_grouping/subgroups.csv")
 page(10,120)
 for(i in 1:3){
  d=z[z$score==c("pEMT_specificity","puram_pemt","hallmark_EMT")[i],]
  y=seq(103,17,length.out=nrow(d))
  if (i==1){
   lab=gsub("No documented dual positivity","no dual+",paste(gsub("TCGA-HNSC","TCGA",gsub("CPTAC_HNSCC","CPTAC",d$cohort)),d$subgroup))
   tx(0,114,"Cohort and subgroup",8.4,0,2)
   tx(0,y,lab,7.8,0)
   ln(0,109,160,109)
   for(j in which(diff(as.numeric(factor(d$cohort)))!=0))ln(0,mean(y[c(j,j+1)]),160,mean(y[c(j,j+1)]),"#DDE5EA")
  }
  l=49+(i-1)*38;lim=range(z$CI_low,z$CI_up,.45,3.25)
  xf=function(v)l+log(v/lim[1])/log(lim[2]/lim[1])*33
  tx(l+16.5,114,c("pEMT specificity","Full pEMT","Hallmark EMT")[i],8.1,.5,2)
  ln(xf(1),13,xf(1),107,gray,.95,2)
  co=ifelse(d$events<30,"#8999A3",navy)
  ln(xf(d$CI_low),y,xf(d$CI_up),y,co,1.5)
  pt(xf(d$HR_per_SD),y,co,.74,15)
  ln(l,12,l+33,12,fg)
  tx(xf(c(.5,1,2,3)),8,c(.5,1,2,3),7.5)
 }
 tx(103,2.4,"Adjusted hazard ratio per SD (95% CI)",8.3)
 dev.off()
}
draw17=function(){
 ds=c("canonical_pEMT","pEMT_axis","classifier_pEMT_high")
 page(17,167)
 for(i in 1:3){
  d=rd("network_analysis",ds[i],"drug_proximity_drugbank_seeds.tsv")
  d=d[as.logical(d$approved),];d=d[order(d$z),]
  d$is_hit=as.logical(d$is_hit);d$robust_hit=as.logical(d$robust_hit)
  nh=sum(d$is_hit);nr=sum(d$robust_hit)
  stopifnot(nh==c(16,1,18)[i],nr==c(13,0,4)[i])
  v=head(d,14);l=if(i==2)82 else 0;t=if(i==3)86 else 164
  panel(l,t,letters[i]);tx(l+6,t,c("Puram pEMT (M06)","pEMT axis (M13)","Classifier pEMT-high")[i],8.7,0,2)
  tx(l+6,t-4.6,sprintf("%d approved %s, %d seed-stable",nh,if(nh==1)"hit" else "hits",nr),7.5,0,1,navy)
  xx=function(x) l+39+(x+8.25)*38/10.75
  y=t-10.2-4.10*(0:13)
  ln(xx(0),t-66,xx(0),t-8,gray,1)
  ln(xx(-1.96),t-66,xx(-1.96),t-8,gray,1,2)
  ln(xx(rep(0,14)),y,xx(v$z),y,"#D7DFE4")
  co=ifelse(v$robust_hit,orange,ifelse(v$is_hit,"#DB9400","#8899A3"))
  tmp=v$z_leave_one_anchor_out
  print(c(ds[i],range(tmp[v$is_hit],na.rm=TRUE)))
  pick=v$is_hit & is.finite(tmp)
  ln(xx(v$z[pick]),y[pick],xx(tmp[pick]),y[pick],co[pick],1.35)
  pt(xx(v$z),y,co,.78)
  for(k in 1:14){
   sz=min(7.3,7.3*37.6/strwidth(v$name[k],cex=7.3/9))
   tx(l+38,y[k],v$name[k],sz,1)
  }
  ln(l+39,t-66,l+77,t-66,fg)
  tx(xx(seq(-8,2,2)),t-69,seq(-8,2,2),7)
  tx(l+58,t-73,"Proximity z-score",7.6)
 }
 panel(82,86,"d");tx(88,86,"Classifier hits by seed gene",8.7,0,2)
 v=d[d$is_hit,];tab=table(v$anchor_whose_removal_hurts_most,v$robust_hit)
 tab=tab[order(-rowSums(tab)),];stopifnot(sum(tab)==18)
 y=seq(76,27,length.out=nrow(tab));tx(99,y,rownames(tab),7.7,1)
 for(j in 1:nrow(tab)){
  x=102
  for(k in 1:2){
   w=tab[j,k]*7.35
   if(w>0)rect(x,y[j]-2.15,x+w,y[j]+2.15,border=NA,col=c("#DB9400",orange)[k])
   x=x+w
  }
 }
 ln(102,20,156,20,fg);tx(102+7.35*(0:7),17,0:7,7.2)
 tx(129,12,"Approved hits",7.7)
 ln(0,8.5,160,8.5)
 pt(c(1.5,40,79),4,c(orange,"#DB9400","#8899A3"),.93)
 tx(c(4,43,82),4,c("Seed-stable hit","Seed-sensitive hit","Non-hit"),7.6,0)
 ln(103,4,110,4,orange,1.4);tx(112,4,"After seed removal",7.6,0)
 dev.off()
}
for (id in if(length(args)>2) args[-(1:2)] else c("4","7","9","10","17")) do.call(paste0("draw",id),list())

