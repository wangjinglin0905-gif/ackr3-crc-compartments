# Run after 01_extract.py with the working directory set to this script's folder.
library(survival)
options(stringsAsFactors = FALSE, digits = 15)
save_csv <- function(x, name) write.csv(x, name, row.names = FALSE, na = "")
read_series <- function(id) {
    metadata <- read.csv(paste0(id, "_metadata.csv"), check.names = FALSE)
    expr <- read.csv(paste0(id, "_expression.csv"), check.names = FALSE)
    stopifnot(identical(names(expr)[-(1:2)], metadata$gsm), !anyDuplicated(metadata$title))
    values <- t(as.matrix(expr[, -(1:2)]))
    colnames(values) <- expr$probe
    list(m = metadata, x = values, genes = setNames(expr$gene, expr$probe))
}
fgenes <- c("COL1A1", "COL1A2", "DCN", "LUM")
egenes <- c("PECAM1", "VWF", "CDH5", "EMCN")
marker_scores <- function(x, genes, targets) {
    inscope <- genes %in% targets
    scaled <- scale(x[, inscope, drop = FALSE])
    stopifnot(all(is.finite(scaled)))
    sapply(targets, function(gene) {
        set <- scaled[, genes[inscope] == gene, drop = FALSE]
        if (ncol(set) == 1) return(set[,1])
        apply(set, 1, median)
    })
}
composition <- function(x, genes) {
    scores <- marker_scores(x, genes, c(fgenes, egenes))
    fibro <- rowMeans(scores[, fgenes])
    endo <- rowMeans(scores[, egenes])
    data.frame(fibro = fibro, endo = endo, stroma = (fibro + endo) / 2)
}
probe_set <- function(obj, pm = FALSE) {
    probes <- if (pm) c("212977_PM_at","232746_PM_at") else c("212977_at","232746_at")
    stopifnot(identical(unname(obj$genes[probes]), c("ACKR3","ACKR3")))
    probes
}

# Patient-matched physical sorting.
sorts <- read_series("GSE39396")
sm <- sorts$m
stopifnot(all(table(sm$individual, sm$marker) == 1), nrow(sm) == 24)
sorted_patients <- list()
paired <- list()
for (probe in probe_set(sorts, TRUE)) {
    mat <- xtabs(signal ~ individual + marker,
                 data.frame(signal = sorts$x[,probe], individual = sm$individual, marker = sm$marker))
    patient <- data.frame(patient = rownames(mat), probe = probe,
                          CD31 = mat[,"CD31"], FAP = mat[,"FAP"], EpCAM = mat[,"Epcam"], CD45 = mat[,"CD45"])
    for (key in c("CD31","FAP")) {
        d <- patient[[key]] - patient$EpCAM
        patient[[paste0(key,"_minus_EpCAM")]] <- d
        signs <- as.matrix(expand.grid(rep(list(c(-1,1)),length(d))))
        p <- mean(abs(drop(signs %*% d) / length(d)) >= abs(mean(d)) - 1e-12)
        ci <- t.test(d)$conf.int
        paired[[length(paired)+1]] <- data.frame(probe, comparison = paste0(key,"_minus_EpCAM"),
            n = length(d), positive = sum(d>0), mean_log2_diff = mean(d), ci_low = ci[1], ci_high = ci[2],
            median_diff = median(d), p_signflip = p)
    }
    sorted_patients[[probe]] <- patient
}
paired <- do.call(rbind,paired)
paired$p_holm_two <- ave(paired$p_signflip, paired$probe, FUN = function(x) p.adjust(x,"holm"))
save_csv(paired,"sorted_contrasts.csv")
save_csv(do.call(rbind,sorted_patients),"sorted_patients.csv")
markers <- c(PECAM1="CD31", FAP="FAP", EPCAM="Epcam", PTPRC="CD45")
scores <- marker_scores(sorts$x,sorts$genes,names(markers))
checks <- do.call(rbind,lapply(unique(sm$individual),function(patient) {
    ids <- which(sm$individual == patient)
    data.frame(patient, gene = names(markers), expected = unname(markers),
               highest = sapply(names(markers), function(g) sm$marker[ids[which.max(scores[ids,g])]]))
}))
save_csv(checks,"sorted_marker_qc.csv")

# Budding, keeping LCM samples outside the patient-level correlation.
bud <- read_series("GSE143985")
bm <- bud$m
is_whole <- grepl("^ColonCancer [0-9]{3}$", bm$title)
stopifnot(sum(is_whole)==85, sum(!is_whole)==6)
bx <- bud$x[is_whole,,drop=FALSE]
bpat <- data.frame(gsm = bm$gsm[is_whole], patient = sub("ColonCancer ","",bm$title[is_whole]),
                   stage = bm$Stage[is_whole], budding = bm[["budding (p)"]][is_whole],
                   bx[,probe_set(bud)],composition(bx,bud$genes),check.names = FALSE)
stopifnot(all(complete.cases(bpat)))
save_csv(bpat,"budding_patients.csv")
partial_r <- function(x, y, score) {
    covs <- cbind(1,rank(score))
    cor(lm.fit(covs,rank(x))$residuals,lm.fit(covs,rank(y))$residuals)
}
set.seed(20261130)
n <- nrow(bpat)
indices <- replicate(2000,sample.int(n,n,replace = TRUE))
# Re-estimate the whole expression proxy in each patient bootstrap sample.
bmarkers <- bud$genes %in% c(fgenes, egenes)
bx_marker <- bx[,bmarkers,drop=FALSE]
boot_proxy <- apply(indices,2,function(i) composition(bx_marker[i,,drop=FALSE],bud$genes[bmarkers])$stroma)
bresults <- list()
for (probe in probe_set(bud)) {
    x <- bpat[[probe]]
    y <- bpat$budding
    for (adjust_proxy in c(FALSE,TRUE)) {
        if (adjust_proxy) {
            r <- partial_r(x,y,bpat$stroma)
            p <- 2*pt(-abs(r*sqrt((n-3)/(1-r^2))),df=n-3)
        } else {
            test <- cor.test(x,y,method="spearman",exact=FALSE)
            r <- unname(test$estimate)
            p <- test$p.value
        }
        bs <- vapply(seq_len(ncol(indices)), function(k) {
            i <- indices[,k]
            if (adjust_proxy) partial_r(x[i],y[i],boot_proxy[,k]) else cor(x[i],y[i],method="spearman")
        },numeric(1))
        ci <- quantile(bs,c(.025,.975),names=FALSE)
        bresults[[length(bresults)+1]] <- data.frame(probe,n,adjust_proxy,
                rho=r,ci_low=ci[1],ci_high=ci[2],p_approx=p)
    }
}
bresults <- do.call(rbind,bresults)
save_csv(bresults,"budding_correlations.csv")
lc <- bm[!is_whole,]
lc$patient <- sub("^ColonCancer ([0-9]+)LCM-.*","\\1",lc$title)
lc$region <- ifelse(grepl("invasive front",lc$description),"front",
                    ifelse(grepl("tumor center",lc$description),"center",NA_character_))
stopifnot(all(table(lc$patient,lc$region)==1),all(!is.na(lc$region)),all(lc$patient %in% bpat$patient))
lreport <- do.call(rbind,lapply(probe_set(bud),function(probe) {
    w <- xtabs(expr ~ patient + region,data.frame(lc,expr=bud$x[lc$gsm,probe]))
    data.frame(probe,patient=rownames(w),front_gsm=lc$gsm[match(paste(rownames(w),"front"),paste(lc$patient,lc$region))],
               center_gsm=lc$gsm[match(paste(rownames(w),"center"),paste(lc$patient,lc$region))],
               front=w[,"front"],center=w[,"center"],front_minus_center=w[,"front"]-w[,"center"])
}))
save_csv(lreport,"budding_lcm_pairs.csv")

# Recurrence: the GEO DFS event labels specifically denote cancer recurrence.
surv <- read_series("GSE17536")
m <- surv$m
event_text <- m[["dfs_event (disease free survival; cancer recurrence)"]]
time <- as.numeric(m$dfs_time)
stage_ok <- m$ajcc_stage %in% 2:3
time_ok <- is.finite(time) & time > 0
event_ok <- event_text %in% c("recurrence","no recurrence")
use <- stage_ok & time_ok & event_ok
flow <- data.frame(gsm=m$gsm,patient=m$title,stage=m$ajcc_stage,time=time,source_event=event_text,
                   eligible_stage=stage_ok,eligible_time=time_ok,eligible_event=event_ok,included=use)
save_csv(flow,"recurrence_inclusion.csv")
s <- data.frame(gsm=m$gsm[use], patient=m$title[use],stage=factor(m$ajcc_stage[use]),age=m$age[use],
                time=time[use],event=as.integer(event_text[use]=="recurrence"),surv$x[use,probe_set(surv)],
                composition(surv$x[use,,drop=FALSE],surv$genes),check.names=FALSE)
stopifnot(nrow(s)==111, sum(s$event)==31,all(complete.cases(s)),!anyDuplicated(s$patient))
save_csv(s,"recurrence_patients.csv")
models <- list(crude=Surv(time,event) ~ expression_z,
               clinical=Surv(time,event) ~ expression_z + age + stage,
               clinical_stroma=Surv(time,event) ~ expression_z + age + stage + stroma)
all_terms <- list()
fit_stats <- list()
cox_rows <- list()
for (probe in probe_set(surv)) {
    s$expression_z <- drop(scale(s[[probe]]))
    for (name in names(models)) {
        fit <- coxph(models[[name]],data=s,ties="efron",x=TRUE)
        cf <- as.data.frame(summary(fit)$coefficients)
        ints <- exp(confint(fit))
        all_terms[[length(all_terms)+1]] <- data.frame(probe,model=name,term=rownames(cf),
            beta=cf[,1],SE=cf[,3],z=cf[,4],P=cf[,5],HR=cf[,2],low=ints[,1],high=ints[,2])
        stats <- summary(fit)
        fit_stats[[length(fit_stats)+1]] <- data.frame(probe,model=name,n=fit$n,events=fit$nevent,
            logLik=as.numeric(logLik(fit)),df=length(coef(fit)),AIC=AIC(fit),
            LR=unname(stats$logtest[1]),LR_P=unname(stats$logtest[3]),concordance=unname(stats$concordance[1]))
        coefrow <- summary(fit)$coef["expression_z",]
        ci <- exp(confint(fit)["expression_z",])
        ph <- cox.zph(fit,transform="km")$table
        cox_rows[[length(cox_rows)+1]] <- data.frame(probe,model=name,n=fit$n,events=fit$nevent,
          expression_sd=sd(s[[probe]]),HR=exp(coefrow["coef"]),ci_low=ci[1],ci_high=ci[2],
          p=coefrow["Pr(>|z|)"],ph_p=ph["expression_z","p"],global_ph_p=ph["GLOBAL","p"])
    }
}
cox_rows <- do.call(rbind,cox_rows)
save_csv(cox_rows,"recurrence_models.csv")
save_csv(do.call(rbind,all_terms),"recurrence_all_terms.csv")
save_csv(do.call(rbind,fit_stats),"recurrence_model_fit.csv")
primary_p <- c(bresults$p_approx[bresults$probe=="212977_at" & !bresults$adjust_proxy],
               cox_rows$p[cox_rows$probe=="212977_at" & cox_rows$model=="clinical"])
save_csv(data.frame(endpoint=c("budding","recurrence"),probe="212977_at",
                    raw_p=primary_p,holm_p=p.adjust(primary_p,"holm")),"exploratory_multiplicity.csv")
capture.output(sessionInfo(),file="R_session.txt")
