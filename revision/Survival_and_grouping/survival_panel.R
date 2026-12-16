# Run in this directory after sensitivity.R. Uses R base graphics.
d <- subset(read.csv("pooled_sensitivity.csv"),scenario=="age_bands")
a <- subset(read.csv("survival_sensitivity.csv"),scenario=="age_bands")
nameset <- c(puram_pemt="Full pEMT",malignant_arm_core="Malignant core",stromal_arm_core="Stromal core",pEMT_specificity="Classifier",hallmark_EMT="Hallmark EMT",MLR_mu="MLR-EMT",GS76="76GS")
d <- d[match(names(nameset),d$score),]
stopifnot(all(d$n==875),all(d$events==353))
loo <- list()
for (s in unique(a$score)){
 for (cid in unique(a$cohort)){
  g <- subset(a,score==s & cohort!=cid)
  y <- g$logHR
  w <- 1/g$se^2
  q <- sum(w*(y-weighted.mean(y,w))^2)
  tau <- max(0,(q-2)/(sum(w)-sum(w^2)/sum(w)))
  w <- 1/(g$se^2+tau)
  mu <- weighted.mean(y,w)
  delta <- qt(.975,2)*sqrt(sum(w*(y-mu)^2)/2/sum(w))
  loo[[length(loo)+1]] <- data.frame(score=s,omitted=cid,n=sum(g$n),events=sum(g$events),HR=exp(mu),lower=exp(mu-delta),upper=exp(mu+delta))
 }
}
l <- do.call(rbind,loo)
print(subset(l,score=="puram_pemt"))
write.csv(l,"leave_one_out.csv",row.names=FALSE)
panel <- function(){
 par(mar=c(0,0,0,0),family="sans",fg="#192F43",col="#192F43",xaxs="i",yaxs="i")
 plot.new()
 plot.window(c(0,100),c(0,10.1))
 xp <- function(x) 44+32*log(x)
 rect(0,5.92,100,8.87,border=NA,col="#F1F6F9")
 text(0,9.55,"Score",adj=0,font=2)
 text(44,9.55,"Adjusted HR per SD",font=2)
 text(78,9.55,"HR (95% CI)",font=2)
 text(99,9.55,expression(bold(I^2)),adj=1)
 segments(0,9.08,100,9.08,col="#92A6B6")
 segments(44,1.45,44,8.9,lty=2,col="#778A98")
 ticks <- c(.6,.8,1,1.25,1.6)
 segments(xp(.57),1.4,xp(1.85),1.4,col="#92A6B6")
 for(t in ticks){
  segments(xp(t),1.4,xp(t),1.2,col="#92A6B6")
  text(xp(t),.65,as.character(t),cex=.90)
 }
 for(i in 1:nrow(d)){
  y <- 9.4-i
  clr <- c("#273E54","#C75600","#00836B",rep("#516D81",4))[i]
  text(0,y,nameset[i],adj=0,font=if(i<=3)2 else 1)
  segments(xp(d$low[i]),y,xp(d$high[i]),y,lwd=1.8,col=clr)
  points(xp(d$HR[i]),y,pch=18,col=clr,cex=1.45)
  text(78,y,sprintf("%.2f (%.2f\u2013%.2f)",d$HR[i],d$low[i],d$high[i]))
  text(99,y,sprintf("%.0f%%",d$I2[i]),adj=1)
 }
}
png("Survival_panel.png",width=170,height=70,units="mm",res=600,pointsize=9,bg="white")
panel()
dev.off()
png("panel.png",width=170,height=70,units="mm",res=160,pointsize=9,bg="white")
panel()
dev.off()
