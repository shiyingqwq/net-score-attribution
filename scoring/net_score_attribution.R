script_path <- function() {
  grep("^--file=", commandArgs(), value=TRUE) |> sub(pattern="^--file=", replacement="")
}

read_expression <- function(path) {
  raw <- read.delim(path, check.names=FALSE,colClasses="character")
  mat <- as.matrix(raw[-1])
  storage.mode(mat) <- "double"
  rownames(mat) <- raw[[1]]
  stopifnot(nrow(mat)>0, ncol(mat)>0, !anyDuplicated(rownames(mat)), !anyDuplicated(colnames(mat)),
            !anyNA(rownames(mat)), all(nzchar(rownames(mat))), all(nzchar(colnames(mat))),
            is.numeric(mat), all(is.finite(mat)))
  mat
}

read_sets <- function(path) {
  rows <- strsplit(readLines(path, encoding="UTF-8"), "\t", fixed=TRUE)
  ids <- vapply(rows, `[[`, character(1), 1)
  stopifnot(!anyDuplicated(ids), all(lengths(rows)>=3), all(nzchar(ids)),
            all(vapply(rows,function(row) all(nzchar(row[-c(1,2)])),logical(1))))
  setNames(lapply(rows, function(row) unique(row[-c(1,2)])), ids)
}

est_interval <- function(value, sample_ref, sample_exp, paired) {
  if (all(is.na(value))) return(list(mean=NA_real_, lower=NA_real_, upper=NA_real_, interval="unavailable"))
  estimate <- mean(value)
  if (paired) {
    half <- qt(.975,length(value)-1)*sd(value)/sqrt(length(value))
    type <- "paired_t"
  } else {
    a <- tapply(value,sample_ref,mean)
    b <- tapply(value,sample_exp,mean)
    va <- var(a)/length(a)
    vb <- var(b)/length(b)
    df <- if (va+vb==0) Inf else (va+vb)^2/(va^2/(length(a)-1)+vb^2/(length(b)-1))
    half <- qt(.975,df)*sqrt(va+vb)
    type <- "two_way_influence_t"
  }
  list(mean=estimate,lower=estimate-half,upper=estimate+half,interval=type)
}

attribute_scores <- function(mat, metadata, sets, reference, exposed, paired=FALSE, external=NULL) {
  stopifnot(reference!=exposed, !anyNA(metadata$sample_id), !anyDuplicated(metadata$sample_id))
  a <- subset(metadata, condition==reference)
  b <- subset(metadata, condition==exposed)
  meta <- metadata[metadata$condition %in% c(reference,exposed),]
  stopifnot(min(nrow(a),nrow(b))>=2, all(meta$sample_id %in% colnames(mat)))
  mat <- mat[,meta$sample_id,drop=FALSE]
  if (paired) {
    stopifnot("unit" %in% names(metadata), !anyNA(c(a$unit,b$unit)), !anyDuplicated(a$unit),
              !anyDuplicated(b$unit), setequal(a$unit,b$unit))
    pairs <- data.frame(sample_ref=a$sample_id, sample_exp=b$sample_id[match(a$unit,b$unit)])
  } else {
    pairs <- expand.grid(sample_exp=b$sample_id,sample_ref=a$sample_id)[c("sample_ref","sample_exp")]
  }
  if (!is.null(external)) {
    stopifnot(setequal(rownames(mat),rownames(external)), all(colnames(mat) %in% colnames(external)))
    external <- external[rownames(mat),colnames(mat),drop=FALSE]
  }
  base <- rowMeans(mat[,a$sample_id,drop=FALSE])
  methods <- c("rank_score","equal_weight","ssgsea_raw","singscore","aucell_top5","fixed_reference_percentile")
  metrics <- c("member_expression","member_rank","background_rank","interaction","member_alone",
               "background_alone","total","scale_effect")
  rows <- lapply(names(sets), function(panel) {
    mask <- rownames(mat) %in% sets[[panel]]
    k <- sum(mask)
    common <- data.frame(panel=panel,covered=k,total_members=length(sets[[panel]]),coverage=k/length(sets[[panel]]))
    if (!k || k==nrow(mat)) {
      return(list(scores=NULL,comparisons=NULL,summary=cbind(common,method=methods,
                  status="ineligible_gene_universe",metric=NA,mean=NA,lower=NA,upper=NA,interval=NA,
                  n_ref=NA,n_exp=NA,n_pairs=NA,direction_fraction=NA)))
    }
    scores <- cbind(common,method=rep(methods,each=ncol(mat)),
                    sample_id=rep(colnames(mat),times=length(methods)),
                    score=as.vector(t(score_profiles(mat,mask,base))))
    comparisons <- do.call(rbind,lapply(seq_len(nrow(pairs)), function(i) {
      ref <- as.character(pairs$sample_ref[i])
      exp <- as.character(pairs$sample_exp[i])
      x <- mat[,ref]
      y <- mat[,exp]
      s <- score_profiles(cbind(x,ifelse(mask,y,x),ifelse(mask,x,y),y),mask,base)
      mem <- s[,2]-s[,1]
      bg <- s[,3]-s[,1]
      total <- s[,4]-s[,1]
      inter <- total-mem-bg
      member_delta <- mean(y[mask]-x[mask])
      scale <- if (is.null(external)) NA_real_ else member_delta-mean(external[mask,exp]-external[mask,ref])
      cbind(common,method=methods,sample_ref=ref,sample_exp=exp,member_expression=member_delta,
            member_rank=mem+inter/2,background_rank=bg+inter/2,interaction=inter,member_alone=mem,
            background_alone=bg,total=total,scale_effect=scale,direction_agrees=sign(total)==sign(member_delta))
    }))
    summary <- do.call(rbind,lapply(methods, function(m) {
      group <- comparisons[comparisons$method==m,]
      do.call(rbind,lapply(metrics, function(key) {
        ci <- est_interval(group[[key]],group$sample_ref,group$sample_exp,paired)
        cbind(common,method=m,status="ok",metric=key,as.data.frame(ci),
              n_ref=nrow(a),n_exp=nrow(b),n_pairs=if (paired) nrow(group) else 0,
              direction_fraction=mean(group$direction_agrees))
      }))
    }))
    list(scores=scores,comparisons=comparisons,summary=summary)
  })
  common <- c("panel","covered","total_members","coverage","method")
  schemas <- list(scores=c(common,"sample_id","score"),
                  comparisons=c(common,"sample_ref","sample_exp",metrics,"direction_agrees"),
                  summary=c(common,"status","metric","mean","lower","upper","interval",
                            "n_ref","n_exp","n_pairs","direction_fraction"))
  setNames(lapply(names(schemas), function(key) {
    schema <- schemas[[key]]
    out <- do.call(rbind,lapply(rows,`[[`, key))
    if (is.null(out)) return(setNames(as.data.frame(replicate(length(schema),character(0),simplify=FALSE)),schema))
    out[schema]
  }),names(schemas))
}

main <- function(args) {
  defaults <- c("--expression","--samples","--sets","--output","--reference","--exposed")
  options <- list(paired=FALSE,counts=FALSE)
  while (length(args)) {
    key <- sub("^--","",args[1])
    if (key %in% c("paired","counts")) {
      options[[key]] <- TRUE
      args <- args[-1]
    } else {
      stopifnot(paste0("--",key) %in% c(defaults,"--external-expression"),length(args)>1)
      options[[key]] <- args[2]
      args <- args[-c(1,2)]
    }
  }
  stopifnot(all(sub("^--","",defaults) %in% names(options)))
  script <- script_path()
  source(file.path(dirname(script),"..","attribution","score_attribution.R"))
  mat <- read_expression(options$expression)
  if (options$counts) {
    stopifnot(min(mat)>=0, all(colSums(mat)>0))
    mat <- log2(1+sweep(mat,2,colSums(mat),"/")*1e6)
  }
  meta <- read.delim(options$samples,check.names=FALSE,colClasses="character")
  external <- if (is.null(options[["external-expression"]])) NULL else read_expression(options[["external-expression"]])
  result <- attribute_scores(mat,meta,read_sets(options$sets),options$reference,options$exposed,options$paired,external)
  dir.create(options$output,recursive=TRUE,showWarnings=FALSE)
  for (key in names(result)) {
    write.table(result[[key]],file.path(options$output,paste0(key,".tsv")),
                sep="\t",row.names=FALSE,quote=FALSE,na="")
  }
}

if (sys.nframe()==0L) main(commandArgs(trailingOnly=TRUE))
