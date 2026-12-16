args <- commandArgs(TRUE)
m <- readRDS(file.path(args[1],"merged_metadata_Extend.rds"))
s <- readRDS(file.path(args[1],"samples_metadata.rds"))
write.table(as.data.frame(m)[,c("Sample","SpotID","binCNAstatus","EpiStroma","CNAsignal","Zone","array_row","array_col")],file.path(args[2],"spots.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(as.data.frame(s)[,c("Sample","HPV")],file.path(args[2],"samples.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

