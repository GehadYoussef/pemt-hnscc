# Run from this directory with Rscript --vanilla refit.R PROJECT/results
library(survival)
src <- commandArgs(TRUE)[1]
gettab <- function(f) read.delim(file.path(src,f),row.names=1,check.names=FALSE,quote="",comment.char="",na.strings=c("","NA"))
t <- gettab("tcga_projection/tcga_master_trait_table.tsv")
t <- t[substr(rownames(t),14,15)=="01",]
t$age <- t$age_at_index.demographic
t$stage_num <- unname(c(I=1,II=2,III=3,IVA=4,IVB=4,IVC=4)[sub("Stage ","",t$ajcc_pathologic_stage.diagnoses)])
t$hpv_positive <- match(t$hpv_status,c("HPV-","HPV+"))-1
site <- tolower(t$tissue_or_organ_of_origin.diagnoses)
site <- ifelse(grepl("base of tongue|tonsil|oropharynx",site),0,ifelse(grepl("tongue|floor of mouth|mouth|cheek|gum|lip|palate|retromolar|mandible",site),1,ifelse(grepl("larynx|supraglottis|glottis|hypopharynx",site),2,NA)))
t$site_oral_cavity <- as.numeric(site==1)
t$site_larynx_hypopharynx <- as.numeric(site==2)
t$puram_pemt <- gettab("tcga_projection/emt_score_panel_scores.tsv")[rownames(t),"puram_pemt"]

geo <- function(id){
 path <- file.path(src,"..","data","raw","external_cohorts",paste0(id,"_series_matrix.txt.gz"))
 con <- gzfile(path,"rt")
 on.exit(close(con))
 lines <- readLines(con,n=160,warn=FALSE)
 getfield <- function(label){
  x <- grep(label,lines,value=TRUE,fixed=TRUE)
  stopifnot(length(x)==1)
  gsub('"','',strsplit(x,"\t",fixed=TRUE)[[1]][-1],fixed=TRUE)
 }
 ids <- getfield("!Sample_geo_accession")
 function(label) setNames(sub(paste0("^",label,": "),"",getfield(paste0('"',label,': '))),ids)
}
g41 <- geo("GSE41613")
g65 <- geo("GSE65858")
ageband <- g41("age")
rna <- g65("hpv16_dna_rna")
dna <- g65("hpv_dna")
stopifnot(sum(ageband=="19-39")==6)
panel <- gettab("tcga_projection/emt_score_panel_scores.tsv")
for (v in c("puram_epi_dif_1","GS76","KS","hallmark_EMT","MLR_mu")) t[[v]] <- panel[rownames(t),v]


sat <- read.delim(file.path(src,"specificity_saturation/per_sample_summaries.tsv"))
sat$cohort[sat$cohort=="CPTAC-3"] <- "CPTAC_HNSCC"
scores <- c("puram_pemt","malignant_arm_core","stromal_arm_core","pEMT_specificity","GS76","KS","hallmark_EMT","MLR_mu","malignant_arm","stromal_arm","malignant_consensus","stromal_consensus","P_pEMT_high","puram_epi_dif_1","logit_specificity","logit_P_pEMT_high")
rows <- list()
cohorts <- c("TCGA-HNSC","GSE41613","GSE65858","CPTAC_HNSCC")
for (id in cohorts) {
 d <- if(id=="TCGA-HNSC") t else gettab(paste0("tcga_projection/external/",id,"_scores.tsv"))
 arms <- gettab(paste0("arm_scores/",id,"_arm_scores.tsv"))
 s <- subset(sat,cohort==id)
 stopifnot(all(rownames(d)%in%rownames(arms)),all(rownames(d)%in%s$sample))
 d <- cbind(d,arms[rownames(d),,drop=FALSE],s[match(rownames(d),s$sample),c("logit_specificity","logit_P_pEMT_high")])
 if(id=="GSE41613"){
  d$age <- factor(ageband[rownames(d)],levels=c("19-39","40-49","50-59","60-88"))
  stopifnot(!anyNA(d$age),sum(d$age=="19-39")==6)
  write.csv(data.frame(sample=rownames(d),age_band=d$age),"age.csv",row.names=FALSE)
 }
 if(id=="GSE65858"){
  lab <- rna[rownames(d)]
  stopifnot(!anyNA(lab),all((lab=="DNA+RNA+")==d$hpv_positive))
  write.csv(data.frame(sample=rownames(d),HPV16_result=ifelse(lab=="NA","unresolved",lab)),"hpv.csv",row.names=FALSE)
 }
 adj <- intersect(c("age","stage_num","site_oral_cavity","site_larynx_hypopharynx","hpv_positive"),names(d))
 for(sc in scores){
  d$marker <- as.numeric(scale(d[[sc]]))
  for(m in c("univariable","adjusted"))for(cut in c(0,36,60)){
   if(cut>0 && (m=="univariable" || !sc %in% c("pEMT_specificity","GS76","KS","hallmark_EMT","MLR_mu","puram_pemt")))next
   limit <- if(cut==0)Inf else cut*ifelse(id=="CPTAC_HNSCC",1,30.44)
   d$time <- pmin(d$OS_time,limit)
   d$event <- as.integer(d$OS_event==1 & d$OS_time<=limit)
   f <- reformulate(c("marker",if(m=="adjusted")adj),response="Surv(time,event)")
   fit <- coxph(f,data=d,subset=time>0,x=TRUE,model=TRUE)
   b <- coef(fit)[1];v <- vcov(fit)[1,1];se <- sqrt(v)
   ph <- cox.zph(fit)
   rows[[length(rows)+1]] <- data.frame(score=sc,model=m,cohort=id,months=cut,log_HR=b,se=se,var=v,n=fit$n,events=fit$nevent,HR=exp(b),CI_low=exp(b-qnorm(.975)*se),CI_up=exp(b+qnorm(.975)*se),p=2*pnorm(-abs(b/se)),PH_marker=ph$table["marker","p"],PH_global=ph$table["GLOBAL","p"])
  }
 }
}
a <- do.call(rbind,rows)
write.csv(a,"estimates.csv",row.names=FALSE)
pool <- function(g,method,omit){
 y <- g$log_HR
 w <- 1/g$se^2
 q <- sum(w*(y-weighted.mean(y,w))^2)
 k <- length(y)-1
 tau <- if(method=="fixed")0 else max(0,(q-k)/(sum(w)-sum(w^2)/sum(w)))
 w <- 1/(g$se^2+tau)
 mu <- weighted.mean(y,w)
 se <- 1/sqrt(sum(w))
 s <- sqrt(sum(w*(y-mu)^2)/k/sum(w))
 data.frame(score=g$score[1],model=g$model[1],months=g$months[1],pooling=method,cohort_left_out=omit,n_total=sum(g$n),events_total=sum(g$events),k=k+1,HR=exp(mu),DL_low=exp(mu-qnorm(.975)*se),DL_up=exp(mu+qnorm(.975)*se),DL_p=2*pnorm(-abs(mu/se)),HK_low=exp(mu-qt(.975,k)*s),HK_up=exp(mu+qt(.975,k)*s),HK_p=2*pt(-abs(mu/s),k),I2_percent=max(0,1-k/q)*100,tau2=tau,Q=q,df=k,p_heterogeneity=pchisq(q,k,lower.tail=FALSE))
}
p <- list()
for(g in split(a,list(a$score,a$model,a$months),drop=TRUE)){
 for(omit in c("none",cohorts)){
  p[[length(p)+1]] <- pool(g[g$cohort!=omit,],"random",omit)
 }
 p[[length(p)+1]] <- pool(g,"fixed","none")
}
p <- do.call(rbind,p)
write.csv(p,"pooled.csv",row.names=FALSE)
print(subset(p,score=="puram_pemt" & model=="adjusted" & cohort_left_out=="none"))
