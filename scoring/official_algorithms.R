# Package interfaces are deliberately separate from the score attribution methods.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
source(file.path(args[1],"net_score_attribution.R"))
mat <- read_expression(file.path(args[2],"expression.tsv"))
sets <- lapply(read_sets(file.path(args[2],"sets.gmt")),function(x) intersect(x,rownames(mat)))
sets <- sets[lengths(sets)>0 & lengths(sets)<nrow(mat)]
mat <- mat[rowSums(abs(mat-mat[,1]))>0,,drop=FALSE]
sets <- lapply(sets,intersect,y=rownames(mat))
set.seed(20261127)
gsva_result <- GSVA::gsva(GSVA::gsvaParam(mat,sets,kcdf="Gaussian"),verbose=FALSE)
ssgsea_result <- GSVA::gsva(GSVA::ssgseaParam(mat,sets,alpha=.25,normalize=FALSE),verbose=FALSE)
ranked <- singscore::rankGenes(mat,tiesMethod="average")
sing_result <- t(vapply(sets,function(set) singscore::simpleScore(ranked,upSet=set,
                      centerScore=TRUE,knownDirection=TRUE)$TotalScore,numeric(ncol(mat))))
colnames(sing_result) <- colnames(mat)
ranking <- AUCell::AUCell_buildRankings(mat,plotStats=FALSE,verbose=FALSE)
auc_result <- AUCell::getAUC(AUCell::AUCell_calcAUC(sets,ranking,aucMaxRank=ceiling(.05*nrow(mat)),verbose=FALSE))
as_long <- function(x,method) {
  data.frame(panel=rep(rownames(x),ncol(x)),sample_id=rep(colnames(x),each=nrow(x)),
             method=method,score=as.vector(x),features=nrow(mat))
}
records <- do.call(rbind,list(as_long(gsva_result,"GSVA"),
                              as_long(ssgsea_result,"GSVA_ssGSEA"),
                              as_long(sing_result,"singscore"),
                              as_long(as.matrix(auc_result),"AUCell")))
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
write.table(records,file.path(args[3],"package_scores.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(c(R.version.string,vapply(c("GSVA","singscore","AUCell"),
           function(p) paste(p,as.character(packageVersion(p))),character(1))),file.path(args[3],"versions.txt"))
