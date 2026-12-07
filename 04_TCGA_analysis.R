# TCGA-LUSC exploratory cross-omics analyses 

required <- c('survival', 'AnnotationDbi', 'org.Hs.eg.db', 'dplyr')
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop('Missing packages: ', paste(missing, collapse=', '))
library(survival)
if (!exists('final_fit_kscc') || !exists('retained_protein_ids'))
  stop('Run Proteomics_analysis.R first in the same R session.')

# 1. Use full-precision weights from the fitted protein model.
beta <- coef(final_fit_kscc)
beta <- beta[names(beta) != '(Intercept)']
genes <- c("ERGIC2", "PKP1", "PRXL2B", "IDO1", "LGALS7B", "SIGLEC1", "COL5A1", "MRPL2", "GAMT", "CPNE2")
stopifnot(setequal(names(beta), genes))
beta <- beta[genes]
expected_weights <- c(ERGIC2=.068, PKP1=-.540, PRXL2B=-.767, IDO1=-.960,
                      LGALS7B=.581, SIGLEC1=-.315, COL5A1=.394, MRPL2=-.693,
                      GAMT=1.014, CPNE2=-.901)
stopifnot(nobs(final_fit_kscc)==97L, length(beta)==10L,
          setequal(genes,names(expected_weights)))
mf <- model.frame(final_fit_kscc)
stopifnot(all(genes %in% names(mf)), all(vapply(mf[genes],is.numeric,logical(1))))
protein_sds <- vapply(mf[genes],sd,numeric(1))
weights <- beta * protein_sds[genes]
stopifnot(all(is.finite(weights)), all(protein_sds>0))
print(data.frame(Gene=genes,Beta=unname(beta),Protein_SD=unname(protein_sds),
                 Standardized_weight=unname(weights)),digits=12)
if(any(abs(weights-expected_weights[genes])>.001))
  stop('Protein weights differ from the final model. Check the protein analysis before proceeding.')
stopifnot(length(retained_protein_ids)==5293L, !anyDuplicated(retained_protein_ids))

# 2. Reconstruct the expression matrix. Xena values are ALREADY log2(TPM+1).
read_input <- function(name,...) {
  path <- file.path('data',name)
  if(!file.exists(path)) stop('Missing input: ',path)
  read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,...)
}
probemap <- read_input('gencode.v36.annotation.gtf.gene.probemap')
tpm <- read_input('TCGA-LUSC.star_tpm.tsv.gz')
stopifnot(all(c('id','gene') %in% names(probemap)))
primary <- names(tpm)[-1]
primary <- primary[substr(primary,14,15)=='01']
stopifnot(length(primary)==501L,!anyDuplicated(primary))
# Match gene annotation using original IDs, then average duplicate gene symbols.
joined <- merge(probemap[,c('id','gene')], tpm[,c(names(tpm)[1],primary)],
                by.x='id',by.y=names(tpm)[1])
joined <- joined[!is.na(joined$gene) & nzchar(joined$gene),,drop=FALSE]
stopifnot(all(vapply(joined[primary],is.numeric,logical(1))))
expr_by_gene <- aggregate(joined[primary],list(Gene=joined$gene),mean)
rownames(expr_by_gene) <- expr_by_gene$Gene
expr_by_gene$Gene <- NULL
tumor <- t(as.matrix(expr_by_gene))
stopifnot(nrow(tumor)==501L, identical(rownames(tumor),primary))
refs <- c('TP63','KRT5','KRT6A','KRT6B','KRT13','KRT14','KRT15','KRT16','KRT17')
stopifnot(all(c(genes,refs) %in% colnames(tumor)))
# No proxy gene or further transformation: the final recheck used these exact genes.
valid_gene <- vapply(seq_len(ncol(tumor)),function(i){
  x <- tumor[,i]; all(is.finite(x)) && sd(x)>0
},logical(1))
valid_names <- colnames(tumor)[valid_gene]
stopifnot(all(c(genes,refs) %in% valid_names))
z <- scale(tumor[,genes,drop=FALSE])
score <- drop(z %*% weights[genes])
score_unstandardized <- drop(z %*% beta[genes])
score8_genes <- setdiff(genes,c('PKP1','LGALS7B'))
score8 <- drop(z[,score8_genes,drop=FALSE] %*% weights[score8_genes])
print(summary(score)); print(sd(score))
rank_agreement <- cor(score,score_unstandardized,method='spearman')
print(c(Rank_agreement=rank_agreement))
if(round(rank_agreement,3)!=.966) warning('Weight-score rank agreement differs from manuscript.')

# 3. Prespecified gene correlations (BH across nine tests per score).
cor_results <- function(x, indicators) {
  ans <- do.call(rbind,lapply(colnames(indicators),function(g){
    tt <- cor.test(x,indicators[,g],method='spearman',exact=FALSE)
    data.frame(Gene=g,Rho=unname(tt$estimate),P=tt$p.value)
  }))
  ans$BH_P <- p.adjust(ans$P,'BH'); ans
}
reference_matrix <- tumor[,refs,drop=FALSE]
cor10 <- cor_results(score,reference_matrix)
cor8 <- cor_results(score8,reference_matrix)
cat('\nStandardized ten-gene score correlations\n'); print(cor10,digits=10)
cat('\nReduced eight-gene score correlations\n'); print(cor8,digits=10)
expected_rho <- c(.197,.148,.286,.251,.075,.207,.038,.261,.192)
if(any(round(cor10$Rho,3)!=expected_rho))
  warning('Gene correlations differ from the final manuscript. Inspect input data and model weights.')

# 4. Tumor purity and leukocyte fraction, matched at 15-character sample level.
purity_raw <- read_input('TCGA_mastercalls.abs_tables_JSedit.fixed.txt')
leuk_raw <- read_input('TCGA_all_leuk_estimate.masked.20170107.tsv',header=FALSE)
stopifnot(all(c('call status','array','purity') %in% names(purity_raw)),ncol(leuk_raw)==3L)
names(leuk_raw) <- c('Cancer_Type','Sample','Leukocyte_Fraction')
sample_id <- substr(rownames(tumor),1,15)
stopifnot(!anyDuplicated(sample_id))
clean_covariate <- function(ids,values) {
  d <- unique(data.frame(Sample_ID=substr(as.character(ids),1,15),
                         Value=suppressWarnings(as.numeric(values))))
  d <- d[d$Sample_ID %in% sample_id & is.finite(d$Value) & d$Value>=0 & d$Value<=1,,drop=FALSE]
  d <- aggregate(Value~Sample_ID,d,mean)
  d$Value[match(sample_id,d$Sample_ID)]
}
p <- purity_raw[which(purity_raw[['call status']]=='called'),,drop=FALSE]
l <- leuk_raw[which(leuk_raw$Cancer_Type=='LUSC'),,drop=FALSE]
purity <- clean_covariate(p$array,p$purity)
leukocyte <- clean_covariate(l$Sample,l$Leukocyte_Fraction)
stopifnot(sum(is.finite(purity))==465L,sum(is.finite(leukocyte))==500L)
partial_results <- function(covariate) {
  ans <- do.call(rbind,lapply(refs,function(g){
    keep <- is.finite(covariate) & is.finite(score) & is.finite(tumor[,g])
    x <- rank(score[keep]); y <- rank(tumor[keep,g]); c <- rank(covariate[keep])
    n <- length(x); stopifnot(n>3L,sd(c)>0)
    u <- cor.test(x,y,method='pearson')
    r <- cor(residuals(lm(x~c)),residuals(lm(y~c)))
    t_stat <- r*sqrt((n-3)/(1-r^2))
    data.frame(Gene=g,N=n,Unadjusted_r=unname(u$estimate),
               Unadjusted_P=u$p.value,Partial_r=r,Partial_P=2*pt(-abs(t_stat),df=n-3),
               Delta_r=r-unname(u$estimate))
  }))
  ans$Unadjusted_BH_P <- p.adjust(ans$Unadjusted_P,'BH')
  ans$Partial_BH_P <- p.adjust(ans$Partial_P,'BH'); ans
}
partial_purity <- partial_results(purity)
partial_leukocyte <- partial_results(leukocyte)
cat('\nPurity-adjusted correlations\n'); print(partial_purity,digits=10)
cat('\nLeukocyte-adjusted correlations\n'); print(partial_leukocyte,digits=10)

# 5. GO gene-set scores. GOALL includes inherited biological-process annotations.
# Check membership counts against the manuscript before using the benchmark.
if(as.character(utils::packageVersion('org.Hs.eg.db'))!='3.22.0')
  stop('Use org.Hs.eg.db version 3.22.0 as reported in the manuscript.')
db <- org.Hs.eg.db::org.Hs.eg.db
go_ids <- c(Keratinization='GO:0031424',Cornification='GO:0070268')
go_members <- lapply(go_ids,function(id){
  a <- AnnotationDbi::select(db,keys=id,keytype='GOALL',columns='SYMBOL')
  unique(a$SYMBOL[!is.na(a$SYMBOL)])
})
go_sets <- lapply(go_members,function(g) intersect(setdiff(g,genes),valid_names))
print(lengths(go_sets))
if(!identical(as.integer(lengths(go_sets)),c(81L,9L)))
  stop('GO membership differs from manuscript (81/9). Verify the original annotation query and gene mapping.')
go_scores <- vapply(go_sets,function(g) rowMeans(scale(tumor[,g,drop=FALSE])),numeric(nrow(tumor)))
go_cor10 <- cor_results(score,go_scores)
go_cor_unstandardized <- cor_results(score_unstandardized,go_scores)
print(go_cor10,digits=10); print(go_cor_unstandardized,digits=10)
if (any(round(go_cor10$Rho,3)!=c(.225,.172)))
  warning('GO correlations differ from manuscript; verify gene membership.')

# 6. Random-score benchmark: 10,000 scores, seed 2026, plus-one empirical P.
# Historical workflow grouped the expression matrix by gene before sampling.
# dplyr group_by orders character groups; use the same ordering explicitly.
random_pool <- setdiff(intersect(as.character(retained_protein_ids),valid_names),
                       unique(c(genes,refs,unlist(go_sets))))
if (!requireNamespace("dplyr", quietly=TRUE)) stop("Missing package: dplyr")
ordered_pool <- dplyr::group_keys(dplyr::group_by(data.frame(gene=random_pool), gene))$gene
random_pool <- ordered_pool
print(length(random_pool))
if(length(random_pool)!=5232L)
  stop('Random pool differs from manuscript (5232). Verify original protein-to-gene mapping and exclusions.')
random_z <- scale(tumor[,random_pool,drop=FALSE])
indicators <- cbind(reference_matrix,go_scores)
observed <- drop(cor(score,indicators,method='spearman'))
random_cor <- matrix(NA_real_,10000L,ncol(indicators),dimnames=list(NULL,colnames(indicators)))
set.seed(2026)
for(i in seq_len(nrow(random_cor))) {
  g <- random_pool[sample.int(length(random_pool),10L,replace=FALSE)]
  random_score <- drop(random_z[,g,drop=FALSE] %*% unname(weights[genes]))
  random_cor[i,] <- drop(cor(random_score,indicators,method='spearman'))
}
empirical_p <- (1+colSums(sweep(abs(random_cor),2,abs(observed),FUN='>=',check.margin=TRUE)))/(nrow(random_cor)+1)
interval <- apply(random_cor,2,quantile,probs=c(.025,.975))
random_results <- data.frame(Indicator=colnames(indicators),Observed_rho=observed,
                             Random_mean=colMeans(random_cor),
                             Random_SD=apply(random_cor,2,sd),
                             Random_lower=interval[1,],Random_upper=interval[2,],
                             Empirical_P=empirical_p,BH_P=p.adjust(empirical_p,'BH'),row.names=NULL)
print(random_results,digits=10)
expected_empirical <- c(.413,.317,.090,.081,.562,.096,.795,.060,.175,.119,.207)
if(any(random_results$BH_P<=.05) || any(round(empirical_p,3)!=expected_empirical))
  warning('Random benchmark differs from the manuscript. Verify original pool order and annotation membership.')

# 7. Patient-level survival analysis. Recompute scores; never reuse old groups.
score_df <- data.frame(Patient=substr(rownames(tumor),1,12),KSCC_Score=score)
patient_score <- aggregate(KSCC_Score~Patient,score_df,mean)
surv_raw <- read_input('TCGA-LUSC.survival.tsv')
stopifnot(all(c('sample','OS','OS.time') %in% names(surv_raw)))
surv_clean <- data.frame(Patient=substr(as.character(surv_raw$sample),1,12),
                         OS_status=suppressWarnings(as.numeric(surv_raw$OS)),
                         OS_time=suppressWarnings(as.numeric(surv_raw$OS.time)))
surv_clean <- surv_clean[!is.na(surv_clean$Patient)&nzchar(surv_clean$Patient)&
                           is.finite(surv_clean$OS_time)&surv_clean$OS_time>0&
                           surv_clean$OS_status %in% c(0,1),,drop=FALSE]
# Original workflow retained the first eligible survival record per patient.
surv_clean <- surv_clean[!duplicated(surv_clean$Patient),,drop=FALSE]
surv_df <- merge(patient_score,surv_clean,by='Patient')
stopifnot(nrow(surv_df)==493L,sum(surv_df$OS_status)==211L,!anyDuplicated(surv_df$Patient))
cutoff <- median(surv_df$KSCC_Score)
surv_df$KSCC_group <- factor(ifelse(surv_df$KSCC_Score>=cutoff,'High KSCC score','Low KSCC score'),
                             levels=c('Low KSCC score','High KSCC score'))
surv_df$KSCC_Score_z <- as.numeric(scale(surv_df$KSCC_Score))
km <- survfit(Surv(OS_time,OS_status)~KSCC_group,data=surv_df)
lr <- survdiff(Surv(OS_time,OS_status)~KSCC_group,data=surv_df)
logrank_p <- pchisq(lr$chisq,df=length(lr$n)-1,lower.tail=FALSE)
cox <- coxph(Surv(OS_time,OS_status)~KSCC_Score_z,data=surv_df)
cs <- summary(cox); ph <- cox.zph(cox)
survival_results <- data.frame(N=cox$n,Events=cox$nevent,Median_cutoff=cutoff,
                               Logrank_P=logrank_p,HR=cs$conf.int[1,'exp(coef)'],
                               CI_lower=cs$conf.int[1,'lower .95'],CI_upper=cs$conf.int[1,'upper .95'],
                               Cox_P=cs$coefficients[1,'Pr(>|z|)'],C_index=unname(cs$concordance[1]),
                               PH_P=ph$table[1,'p'])
print(with(surv_df,table(KSCC_group,OS_status)))
print(survival_results,digits=12); print(ph)
if(round(logrank_p,3)!=.491 || round(survival_results$HR,3)!=.984 ||
   round(survival_results$Cox_P,3)!=.822)
  warning('Survival statistics differ from the final manuscript; check source data.')
print(sessionInfo())
