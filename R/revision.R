#' Read a published aggregate result table
#' @param sheet Supplement sheet code, for example "S3", "S4A" or "S6A".
#' @return A data frame matching the Codex revision workbook.
#' @export
benchmark_table <- function(sheet="S4A") {
  dir <- system.file("extdata", package="UroICIbench")
  tables <- sub("\\.csv$","",list.files(dir,pattern="^S[0-9].*\\.csv$"))
  sheet <- match.arg(sheet,tables)
  utils::read.csv(file.path(dir,paste0(sheet,".csv")),check.names=FALSE,
                  stringsAsFactors=FALSE,na.strings=c("","NA"))
}

#' Decode a binary source event field
#' @param x Source status strings or binary values.
#' @param event_value Value identifying an observed event.
#' @return Integer event indicators. Missing values remain missing.
#' @export
decode_event <- function(x,event_value=1L) {
  stopifnot(length(event_value)==1L,event_value %in% 0:1)
  s <- trimws(as.character(x))
  s[s %in% c("","NA","[Not Available]","Not Available")] <- NA_character_
  if(any(!is.na(s) & !grepl("^[01](:.*)?$",s))) stop("Unknown event code.")
  as.integer(substr(s,1,1)==as.character(event_value))
}

align_clinical <- function(mat,clinical) {
  if(ncol(mat)!=nrow(clinical)) stop("Expression and clinical dimensions differ.")
  if(is.null(colnames(mat)) || !"sample_id" %in% names(clinical)) return(clinical)
  ix <- match(colnames(mat),clinical$sample_id)
  if(anyNA(ix)||anyDuplicated(colnames(mat))||anyDuplicated(clinical$sample_id))
    stop("Sample identifiers do not map one-to-one.")
  clinical[ix,,drop=FALSE]
}

check_endpoint <- function(time,status) {
  ep <- function(name) sub("^(pfs|os).*", "\\1", tolower(name))
  if(ep(time) %in% c("pfs","os") && ep(status) %in% c("pfs","os") && ep(time)!=ep(status))
    stop("Time and status must refer to the same endpoint.")
}

read_event_column <- function(clinical,status) {
  decode_event(clinical[[status]],event_value=if(status=="PFS_P_CNSR") 0L else 1L)
}

harmonize_events <- function(cl,trial,raw_dir=NULL) {
  if(trial=="IMmotion150" && !"PFS_STATUS" %in% names(cl) && !is.null(raw_dir)) {
    folder <- file.path(raw_dir,"raw","rcc_iatlas_immotion150_2018")
    paths <- file.path(folder,c("data_clinical_sample.txt","data_clinical_patient.txt"))
    if(all(file.exists(paths))) {
      raw <- lapply(paths,utils::read.delim,comment.char="#",check.names=FALSE)
      joint <- merge(raw[[1]],raw[[2]],by="PATIENT_ID")
      ix <- match(cl$sample_id,joint$SAMPLE_ID)
      if(anyNA(ix)||anyDuplicated(joint$SAMPLE_ID)) stop("Source ID mismatch.")
      cl$PFS_STATUS <- joint$PFS_STATUS[ix]
    }
  }
  for(ep in c("PFS","OS")) {
    field <- paste0(ep,"_STATUS")
    target <- paste0(tolower(ep),"_event")
    if(field %in% names(cl)) cl[[target]] <- decode_event(cl[[field]])
    if(target %in% names(cl)) cl[[target]] <- decode_event(cl[[target]])
  }
  if(trial=="IMmotion150" && !"PFS_STATUS" %in% names(cl) && nrow(cl)==263 &&
     all(cl$pfs_event==1,na.rm=TRUE)) stop("Legacy IMmotion150 cache: supply source PFS_STATUS or the raw cBioPortal tables.")
  if(trial=="JAVELIN101" && "PFS_P_CNSR" %in% names(cl)) cl$pfs_event <- decode_event(cl$PFS_P_CNSR,0)
  if(trial=="CheckMate025" && "OS_CNSR" %in% names(cl)) cl$os_event <- decode_event(cl$OS_CNSR)
  cl
}

#' Exact-size single-arm random gene-set controls
#' @param expr Full cohort expression matrix, genes by samples.
#' @param clinical Cohort metadata with matching sample identifiers.
#' @param scores Optional legacy matrix selecting signature names. Scores are recomputed.
#' @param signatures Named gene sets. Defaults to the package catalogue.
#' @param time,status Matched time and binary event column names.
#' @param n_perm Draws per exact effective length.
#' @param seed Fixed sampling seed. Publication seeds are 210501, 210502 and 210504.
#' @param arm_value If supplied, restrict to this arm after cohort-wide expression QC.
#' @return Single-arm C-index, counts, empirical P and context-adjusted q values.
#' @export
eval_random_control <- function(expr,clinical,scores=NULL,signatures=NULL,
                                time="pfs_time",status="pfs_event",n_perm=1000L,
                                seed=42L,arm_value=NULL) {
  if(!is.null(arm_value) && length(arm_value)!=1) stop("Select one treatment arm.")
  check_endpoint(time,status)
  fore <- c(time,status,if(!is.null(arm_value)) "arm_group")
  stopifnot(all(fore %in% names(clinical)),length(n_perm)==1,is.finite(n_perm),n_perm==as.integer(n_perm),n_perm>=1)
  clinical <- align_clinical(expr,clinical)
  if(is.null(signatures)) {
    env <- new.env()
    utils::data("uro_signatures",package="UroICIbench",envir=env)
    signatures <- env$uro_signatures
  }
  if(!is.null(scores)) {
    ids <- rownames(scores)
    if(is.null(ids)||!all(ids %in% names(signatures))) stop("Unknown signature selection.")
    signatures <- signatures[ids]
  }
  mat <- impute_row_median(expr[rowMeans(!is.na(expr))>=.8,,drop=FALSE])
  event <- read_event_column(clinical,status)
  ok <- is.finite(clinical[[time]]) & clinical[[time]]>0 & !is.na(event)
  if(!is.null(arm_value)) ok <- ok & clinical$arm_group %in% arm_value
  if("arm_group" %in% names(clinical) && length(unique(clinical$arm_group[ok]))>1)
    stop("Select one arm with arm_value for single-arm random controls.")
  if(sum(ok)<2 || !any(event[ok]==1)) stop("Insufficient evaluable survival observations.")
  z <- t(scale(t(mat[,ok,drop=FALSE])))
  z <- z[is.finite(z[,1]),,drop=FALSE]
  y <- survival::Surv(clinical[[time]][ok],event[ok])
  measure <- function(x) unname(survival::concordancefit(y,x,timewt="n",std.err=FALSE)$concordance)
  available <- lapply(signatures,intersect,rownames(z))
  sizes <- sort(unique(lengths(available)))
  sizes <- sizes[sizes>0]
  set.seed(seed)
  null <- lapply(sizes,function(k) replicate(n_perm,
    abs(measure(colMeans(z[sample.int(nrow(z),k),,drop=FALSE]))-.5)))
  rows <- lapply(names(available),function(s) {
    k <- length(available[[s]])
    cc <- extreme <- quant <- NA_real_
    if(k>0) {
      cc <- measure(colMeans(z[available[[s]],,drop=FALSE]))
      nd <- null[[match(k,sizes)]]
      extreme <- sum(nd>=abs(cc-.5))
      quant <- .5+unname(stats::quantile(nd,.95))
    }
    data.frame(sig_id=s,n_genes=k,obs_cindex=cc,null_95th=quant,perm_p=(1+extreme)/(1+n_perm),
               extreme=extreme,draws=n_perm,eligible_genes=nrow(z),n=sum(ok),events=sum(event[ok]),
               endpoint=toupper(sub("_time$","",time)))
  })
  out <- do.call(rbind,rows)
  out$q_context <- stats::p.adjust(out$perm_p,"BH")
  out[order(out$perm_p),,drop=FALSE]
}

#' Pool per-arm PFS slopes in the two renal combination trials
#' @param slopes Arm-specific models with columns matching table S5B.
#' @return Inverse-variance summaries by signature and regimen class.
#' @export
pool_trial_pfs <- function(slopes=benchmark_table("S5B")) {
  d <- subset(slopes,slopes$endpoint=="PFS" & slopes$trial %in% c("IMmotion150","JAVELIN101") &
              slopes$arm %in% c("ICI_Combo","Targeted"))
  cells <- split(d,list(d$signature,d$arm),drop=TRUE)
  do.call(rbind,lapply(cells,function(x) {
    if(nrow(x)!=2 || length(unique(x$trial))!=2 || any(!is.finite(x$se)|x$se<=0))
      stop("Expected one PFS slope from each of the two trials.")
    w <- 1/x$se^2
    b <- sum(x$beta*w)/sum(w); se <- sqrt(1/sum(w))
    data.frame(signature=x$signature[1],arm=x$arm[1],endpoint="PFS",trials=2L,n=sum(x$n),
               events=sum(x$events),logHR=b,SE=se,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se))
  }))
}

#' Within-trial stratified treatment comparisons
#' @param scores Signature by sample score matrix for the complete trial.
#' @param clinical Aligned clinical table containing sample_id and arm_group.
#' @param signature A signature identifier in the score matrix.
#' @param time,status Matched time and event fields.
#' @param numerator,reference Treatment arms for the pairwise test.
#' @return Counts, HR, confidence interval and separate pairwise and all-arm log-rank tests.
#' @export
eval_stratified_survival <- function(scores,clinical,signature,time="pfs_time",
                                     status="pfs_event",numerator="ICI_Combo",reference="Targeted") {
  check_endpoint(time,status)
  cl <- align_clinical(scores,clinical)
  d <- data.frame(score=as.numeric(scores[signature,]),arm=cl$arm_group,
                  t=cl[[time]],e=read_event_column(cl,status))
  d <- d[stats::complete.cases(d) & d$t>0,,drop=FALSE]
  cut <- stats::median(d$score)
  do.call(rbind,lapply(c("High","Low"),function(stratum) {
    s <- d[if(stratum=="High") d$score>=cut else d$score<cut,,drop=FALSE]
    pair <- s[s$arm %in% c(numerator,reference),,drop=FALSE]
    pair$a <- as.integer(pair$arm==numerator)
    if(length(unique(pair$a))!=2 || !any(pair$e==1)) stop("Unestimable two-arm stratum.")
    f <- survival::coxph(survival::Surv(t,e)~a,data=pair)
    lr <- survival::survdiff(survival::Surv(t,e)~a,data=pair)
    global <- survival::survdiff(survival::Surv(t,e)~arm,data=s)
    ci <- exp(stats::confint(f))
    data.frame(signature=signature,stratum=stratum,cut=cut,n_all=nrow(s),n_pair=nrow(pair),
      events_pair=sum(pair$e),HR=unname(exp(stats::coef(f))),lo=ci[1],hi=ci[2],
      pair_logrank_p=stats::pchisq(lr$chisq,1,lower.tail=FALSE),
      global_logrank_p=stats::pchisq(global$chisq,length(global$n)-1,lower.tail=FALSE),
      global_df=length(global$n)-1)
  }))
}
