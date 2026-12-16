# Run from this directory with Rscript --vanilla time_varying.R PROJECT/results
library(survival)
src <- commandArgs(TRUE)[1]
d <- read.delim(file.path(src,'tcga_projection/external/GSE41613_scores.tsv'),row.names=1)
stopifnot(sum(is.na(d$age))==6)
# sensitivity.R verifies the six blank fields against the GEO series matrix.
d$ageband <- factor(ifelse(is.na(d$age),"19-39",as.character(d$age)))
out <- list()
for (s in c("puram_pemt","pEMT_specificity","malignant_arm_core","stromal_arm_core")){
  arm <- read.delim(file.path(src,'arm_scores/GSE41613_arm_scores.tsv'),row.names=1)
  d$marker <- as.numeric(scale(if(s %in% names(d))d[[s]] else arm[rownames(d),s]))
  fit <- coxph(Surv(OS_time,OS_event)~marker+stage_num+strata(ageband)+tt(marker),data=d,tt=function(x,t,...)x*log(t/365.25))
  b <- coef(fit);v <- vcov(fit)
  for(y in c(1,3,5)){
   w <- c(1,0,log(y))
   hr <- exp(sum(w*b)+c(0,-1,1)*1.96*sqrt(drop(t(w)%*%v%*%w)))
   out[[length(out)+1]] <- data.frame(score=s,years=y,at_risk=sum(d$OS_time>=365.25*y),HR=hr[1],low=hr[2],high=hr[3],p_log_time=summary(fit)$coef[3,5])
  }
}
r <- do.call(rbind,out)
print(r)
write.csv(r,'time_varying.csv',row.names=FALSE)
