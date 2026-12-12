# Mechanical eligibility rule from PLAN.txt (b). Run: Rscript 01_extract_real.R (from code/). RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
suppressMessages(library(metadat))
outdir <- file.path("..","results","real"); dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
items <- data(package="metadat")$results[,"Item"]
excl_names <- c("or","or.lb","or.ub","cases","district","school","article","studyid","Red_M","Red_SD","Control_M","Control_SD","SD_diff","RM_r","pooled","Control_Attractiveness","n_sz","n_hc","Red_N","Control_N","Total.SampleSize","comp","study","difficulty","pairing","stimuli","yi","vi","sei","zi","pval","pvalue","id","study","trial","esid","es_id","effect","outcome","author","authors","year_pub_id","sample","ni","n","N")
excl_regex <- "(^|_)(id|ni|n1i|n2i|ai|bi|ci|di|m1i|m2i|sd1i|sd2i|n1|n2|n|nt|nc|ntot|ntotal)$|^(id|study|trial|n[0-9]*[a-z]*[0-9]*i?)$|size"
man <- data.frame(dataset=character(), status=character(), k=integer(), mods=character(), stringsAsFactors=FALSE)
for (it in items) {
  e <- new.env(); d <- try(get(it, envir=asNamespace("metadat")), silent=TRUE)
  if (inherits(d,"try-error")) { data(list=it, package="metadat", envir=e); d <- e[[it]] }
  if (!is.data.frame(d)) { man[nrow(man)+1,] <- list(it,"not_dataframe",NA,""); next }
  if (!all(c("yi","vi") %in% names(d))) { man[nrow(man)+1,] <- list(it,"no_yi_vi",nrow(d),""); next }
  if (nrow(d) > 150) { man[nrow(man)+1,] <- list(it,"k_gt_150",nrow(d),""); next }
  ok <- is.finite(d$yi) & is.finite(d$vi) & d$vi>0
  k <- sum(ok)
  if (k < 20) { man[nrow(man)+1,] <- list(it,"k_lt_20",k,""); next }
  dd <- d[ok,,drop=FALSE]
  mods <- character()
  for (nm in names(dd)) {
    if (nm %in% excl_names || grepl(excl_regex, nm, ignore.case=TRUE)) next
    x <- dd[[nm]]
    if (!(is.numeric(x) || is.integer(x))) next
    if (length(unique(x[is.finite(x)])) < 8) next
    if (mean(!is.finite(x)) > 0.10) next
    mods <- c(mods, nm)
  }
  if (length(mods) < 2) { man[nrow(man)+1,] <- list(it,"lt2_moderators",k,paste(mods,collapse=";")); next }
  dd$cluster <- if ("studyid" %in% names(dd)) dd$studyid else seq_len(nrow(dd))
  write.csv(dd[, c("yi","vi","cluster",mods)], file.path(outdir, paste0(it,".csv")), row.names=FALSE)
  man[nrow(man)+1,] <- list(it,"eligible",k,paste(mods,collapse=";"))
}
write.csv(man, file.path("..","results","real_manifest.csv"), row.names=FALSE)
print(table(man$status)); print(man[man$status=="eligible",])
# BCG worked example (from counts) + metafor REML cross-check
suppressMessages(library(metafor))
b <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
b$logbr <- log(b$cpos/(b$cpos+b$cneg))
write.csv(b[,c("author","year","yi","vi","ablat","logbr")], file.path(outdir,"_bcg_worked.csv"), row.names=FALSE)
r <- rma(yi, vi, mods=~ablat, data=b, method="REML")
r2 <- rma(yi, vi, mods=~ablat+logbr, data=b, method="REML")
write(sprintf("ablat: intercept %.5f slope %.5f tau2 %.5f\nablat+logbr: %s tau2 %.5f",
  coef(r)[1], coef(r)[2], r$tau2, paste(sprintf("%.5f",coef(r2)),collapse=" "), r2$tau2),
  file.path("..","results","bcg_metafor.txt"))
cat(readLines(file.path("..","results","bcg_metafor.txt")),sep="\n")
cat("metadat", as.character(packageVersion("metadat")), "metafor", as.character(packageVersion("metafor")), "\n")
