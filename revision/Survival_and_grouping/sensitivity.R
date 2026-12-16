# Run from this directory with Rscript --vanilla sensitivity.R PROJECT/results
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
for (v in c("GS76","KS","hallmark_EMT","MLR_mu")) t[[v]] <- panel[rownames(t),v]

res <- list()
for(scenario in c("as_archived","age_bands","age_proxy","age_stratified","unknown_HPV_category","strict_HPV","missing_HPV16_excluded")){
for (id in c("TCGA-HNSC","GSE41613","GSE65858","CPTAC_HNSCC")) {
 d <- if(id=="TCGA-HNSC") t else gettab(paste0("tcga_projection/external/",id,"_scores.tsv"))
 arms <- gettab(paste0("arm_scores/",id,"_arm_scores.tsv"))
 stopifnot(all(rownames(d)%in%rownames(arms)))
 d <- cbind(d,arms[rownames(d),,drop=FALSE])
 adj <- intersect(c("age","stage_num","site_oral_cavity","site_larynx_hypopharynx","hpv_positive"),names(d))

 if(id=="GSE41613"){
  band <- ageband[rownames(d)]
  stopifnot(all(is.na(d$age)==(band=="19-39")),sum(d$OS_event[is.na(d$age)])==3)
  if(scenario!="as_archived")d$age <- factor(band)
  if(scenario=="age_proxy")d$age <- unname(c("19-39"=29,"40-49"=45,"50-59"=55,"60-88"=70)[band])
  if(scenario=="age_stratified")adj[adj=="age"] <- "strata(age)"
 }
 if(id=="GSE65858"){
  lab <- rna[rownames(d)]
  dt <- dna[rownames(d)]
  stopifnot(!anyNA(lab),all((lab=="DNA+RNA+")==d$hpv_positive))
  if(scenario=="unknown_HPV_category") d$hpv_positive <- factor(ifelse(lab=="NA","unresolved",ifelse(d$hpv_positive==1,"positive","negative")))
  if(scenario=="strict_HPV")d$hpv_positive[lab=="NA"] <- NA
  if(scenario=="missing_HPV16_excluded")d$hpv_positive[lab=="NA" & dt!="Other HPV"] <- NA
 }

 for (score in c("puram_pemt","malignant_arm_core","stromal_arm_core","pEMT_specificity","GS76","KS","hallmark_EMT","MLR_mu","malignant_arm","stromal_arm","malignant_consensus","stromal_consensus")){
  d$marker <- as.numeric(scale(d[[score]]))
  f <- reformulate(c("marker",adj),response="Surv(OS_time,OS_event)")
  fit <- coxph(f,data=d,subset=OS_time>0,x=TRUE,model=TRUE)
  ph <- cox.zph(fit)
  follow <- model.response(model.frame(fit))
  fu <- survfit(Surv(follow[,1],1-follow[,2])~1)
  res[[length(res)+1]] <- data.frame(scenario=scenario,cohort=id,score=score,n=fit$n,events=fit$nevent,HR=exp(coef(fit)[1]),logHR=coef(fit)[1],se=sqrt(vcov(fit)[1,1]),PH_marker=ph$table["marker","p"],PH_global=ph$table["GLOBAL","p"],reverse_KM_months=unname(summary(fu)$table["median"])/ifelse(id=="CPTAC_HNSCC",1,30.44))
  if(id=="GSE41613" && scenario=="age_bands" && score %in% c("puram_pemt","pEMT_specificity"))print(ph)
 }
}
}
a <- do.call(rbind,res)

write.csv(a,"survival_sensitivity.csv",row.names=FALSE)
pool <- function(g){
 y <- g$logHR
 w <- 1/g$se^2
 q <- sum(w*(y-weighted.mean(y,w))^2)
 k <- length(y)-1
 tau <- max(0,(q-k)/(sum(w)-sum(w^2)/sum(w)))
 w <- 1/(g$se^2+tau)
 mu <- weighted.mean(y,w)
 s <- sqrt(sum(w*(y-mu)^2)/k/sum(w))
 data.frame(scenario=g$scenario[1],n=sum(g$n),events=sum(g$events),score=g$score[1],HR=exp(mu),low=exp(mu-qt(.975,k)*s),high=exp(mu+qt(.975,k)*s),p=2*pt(-abs(mu/s),k),I2=max(0,1-k/q)*100)
}
p <- do.call(rbind,lapply(split(a,list(a$scenario,a$score)),pool))
print(p[p$score=="puram_pemt",])
write.csv(p,"pooled_sensitivity.csv",row.names=FALSE)
