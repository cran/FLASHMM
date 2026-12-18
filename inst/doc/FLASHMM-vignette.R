## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----echo = TRUE, results = "hide", message = FALSE---------------------------
##Install FLASHMM from CRAN.
# install.packages("FLASHMM")
##Install the development version from GitHub.
# devtools::install_github("https://github.com/Baderlab/FLASHMM")
##Load the package.
library(FLASHMM)

## ----Simulate dataset, echo = TRUE, message = FALSE---------------------------
##Generate the scRNA-seq data by the simuRNAseq function.
set.seed(2503)
dat <- simuRNAseq(nGenes = 100, nCells = 100000, nsam = 25, ncls = 10, ntrt = 2, nDEgenes = 10)

names(dat)
dim(dat$counts)
head(dat$metadata)

##Samples are nested in one treatment, A or B.
table(dat$metadata[, c("trt", "sam")])

## ----Expression matrix, echo = TRUE, message = FALSE--------------------------
##Gene expression matrix, Y = log2(1 + counts)
Y <- log2(1 + dat$counts)

##Fixed effects: the data have no covariates other than the library size (libsize)
##and the cell types (cls).
fixed <- ~ 0 + log(libsize) + cls + cls:trt
X <- model.matrix(fixed, data = dat$metadata)

##Random effects of subjects (one component)
randomS <- ~ 0 + as.factor(sam)
Z1 <- model.matrix(randomS, data = dat$metadata)

##Random effects of locations (a second component), assigned at random
set.seed(250801)
dat$metadata$location <- sample(LETTERS[1:20], nrow(X), replace = TRUE)
randomL <- ~ 0 + location
Z2 <- model.matrix(randomL, data = dat$metadata)

## ----LMM fitting, echo = TRUE, message = FALSE, warning = FALSE---------------
##LMM with one random-effects component (subjects)
##Option 1: model formulas and cell-level data
fit1 <- flashmm(Y, fixed, random = randomS, data = dat$metadata, is.counts = FALSE)

##Option 2: design matrices and cell-level data
fit <- lmmfit(Y, X, Z = Z1, d = ncol(Z1))
identical(fit1, fit)

##Option 3: summary-level data
##Step 1: compute the summary-level data, equivalent to
##XX <- t(X)%*%X; XY <- t(Y%*%X); ZX <- t(Z1)%*%X; ZY <- t(Y%*%Z1); ZZ <- t(Z1)%*%Z1
##Ynorm <- rowSums(Y*Y); n <- nrow(X)
ss <- computeSS(X, Y, Z = Z1)
XX <- ss$XX; XY <- ss$XY
ZX <- ss$ZX; ZY <- ss$ZY; ZZ <- ss$ZZ
n <- ss$n; Ynorm <- ss$Ynorm
d1 <- ncol(Z1)

##Step 2: fit the LMM by the lmm function
fit <- lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d1)
identical(fit1, fit)
##or, equivalently, from the list of summary-level data
fit <- lmm(summarydata = ss, d = d1)
identical(fit1, fit)

##LMM with two random-effects components (subjects and locations)
fit2 <- flashmm(Y, fixed, random = list(randomS, randomL), data = dat$metadata)
fit <- lmmfit(Y, X, Z = cbind(Z1, Z2), d = c(ncol(Z1), ncol(Z2)))
all.equal(fit2, fit)

names(fit)

## ----echo = TRUE, message = FALSE, warning = FALSE----------------------------
##Genes whose fits converged
fit$epsilon
convg <- (apply(abs(fit$dlogL), 2, max) < fit$epsilon)
sum(convg)

## -----------------------------------------------------------------------------
##t-tests of the fixed effects
test <- lmmtest(fit1)
##identical to the t-values and p-values in the fit
range(test - cbind(t(fit1$coef), t(fit1$t), t(fit1$p)))

fit1$coef[, 1:4]

## ----echo = TRUE, message = FALSE, warning = FALSE----------------------------
##Coefficients, t-values and p-values of the cell-type-specific treatment effects
index <- grep(":", rownames(fit1$coef))
ce <- fit1$coef[index, ]
tv <- fit1$t[index, ]
pv <- fit1$p[index, ]

out <- data.frame(
	gene = rep(colnames(ce), nrow(ce)),
	cluster = rep(rownames(ce), each = ncol(ce)),
	coef = c(t(ce)), t = c(t(tv)), p = c(t(pv)))
out$FDR <- p.adjust(out$p, method = "fdr")

##DE genes with FDR < 0.05 and abs(logFC) > 0.1
out <- out[order(out$p), ]
rownames(out) <- NULL
out[(out$FDR < 0.05) & (abs(out$coef) > 0.1) , ]

##The simulated DE genes
dat$DEgenes

## -----------------------------------------------------------------------------
##Construct the contrast: the mean of the cell-type-specific treatment effects
contrast <- cbind("BvsA" = numeric(nrow(fit1$coef)))
index <- grep(":", rownames(fit1$coef))
contrast[index, ] <- 1/length(index)

##Test the contrast.
test <- lmmtest(fit1, contrast = contrast)
head(test)

## -----------------------------------------------------------------------------
ncls <- length(index)
sumeff <- paste0(paste0("cls", 1:ncls, ":trtB"), collapse = "+")
sumeff <- paste0("(", sumeff, ")/", ncls)
#sumeff
contrast <- contrast.matrix(
            contrast = c(BvsA = sumeff),
            model.matrix.names = rownames(fit1$coef))
test <- lmmtest(fit1, contrast = contrast)
head(test)

## -----------------------------------------------------------------------------
##z-statistics of the variance component of subjects
i <- grep("var1", rownames(fit1$theta))
z <- fit1$theta[i, ]/fit1$se.theta[i, ]

##One-sided p-values
p <- pnorm(z, lower.tail = FALSE)

##Number of genes with a significant variance component (Bonferroni correction)
sum(p < 0.05/length(p))

## -----------------------------------------------------------------------------
##(1) z-test of the second variance component
i <- grep("var2", rownames(fit2$theta))
z <- fit2$theta[i, ]/fit2$se.theta[i, ]
p <- pnorm(z, lower.tail = FALSE)

##Number of significant genes (FDR and Bonferroni correction)
sum(p.adjust(p, method = "fdr") < 0.05)
sum(p < 0.05/length(p))

##(2) LRT of the second variance component
LRT <- 2*(fit2$logLik - fit1$logLik)
pLRT <- pchisq(LRT, df = 1, lower.tail = FALSE)
##the same p-values by the lrtest function
range(pLRT - lrtest(fit2, fit1)$p.value)

##Number of significant genes (FDR and Bonferroni correction)
sum(p.adjust(pLRT, method = "fdr") < 0.05)
sum(pLRT < 0.05/length(pLRT))

## ----fig.width = 7, fig.height = 3.5------------------------------------------
op <- par(mfrow = c(1, 2))
qqplot(runif(length(p)), p, xlab = "Uniform quantile", ylab = "z-test p-value", cex = 0.6)
abline(0, 1, col = "gray")
qqplot(runif(length(pLRT)), pLRT, xlab = "Uniform quantile", ylab = "LRT p-value", cex = 0.6)
abline(0, 1, col = "gray")
par(op)

## ----settest, echo = TRUE, message = FALSE, warning = FALSE-------------------
##Null model: without the cell-type-specific treatment effects
index <- grep(":", colnames(X))
X0 <- X[, -index]
fit0 <- lmmfit(Y, X0, Z = Z1, d = ncol(Z1))

##Score test of the 10 treatment effects jointly (df = 10), for each gene
st <- settest(fit0, Y, X0, Z = Z1, d = ncol(Z1), G = X[, index],
              sets = list(trtB = colnames(X)[index]))

##The same test by the scoretest function: columns ordered as [null, tested],
##with zeros for the tested effects in beta
beta <- rbind(fit0$coef, matrix(0, length(index), ncol(fit0$coef)))
sc <- scoretest(Y, cbind(X0, X[, index]), Z = Z1, d = ncol(Z1), beta = beta,
                theta = fit0$theta, df = length(index), type = "fixed", verbose = FALSE)

range(sc$statistic - st$statistic)
range(sc$p.value - st$p.value)

##Adjust for multiple testing across genes
st$FDR <- p.adjust(st$p.value, method = "fdr")
st <- st[order(st$p.value), ]
rownames(st) <- NULL
head(st, 12)

##Genes with FDR < 0.05, and the simulated DE genes
st$feature[st$FDR < 0.05]
dat$DEgenes$gene

## ----settest-summary, include = FALSE-----------------------------------------
sig <- st$feature[st$FDR < 0.05]
nde <- sum(dat$DEgenes$gene %in% sig)
nfp <- sum(!sig %in% dat$DEgenes$gene)
##DE genes found by the tests in each cell type (FDR < 0.05, abs(logFC) > 0.1)
sig1 <- unique(out$gene[(out$FDR < 0.05) & (abs(out$coef) > 0.1)])
nde1 <- sum(dat$DEgenes$gene %in% sig1)

## ----LMM_ML, echo = TRUE, message = FALSE, warning = FALSE--------------------
##Fit the LMM by ML
fitML <- lmm(XX, XY, ZX, ZY, ZZ, Ynorm = Ynorm, n = n, d = d1, method = "ML")

##Coefficients, t-values and p-values of the cell-type-specific treatment effects
index <- grep(":", rownames(fitML$coef))
ce <- fitML$coef[index, ]
tv <- fitML$t[index, ]
pv <- fitML$p[index, ]
outML <- data.frame(
	gene = rep(colnames(ce), nrow(ce)),
	cluster = rep(rownames(ce), each = ncol(ce)),
	coef = c(t(ce)), t = c(t(tv)), p = c(t(pv)))
outML$FDR <- p.adjust(outML$p, method = "fdr")

##DE genes with FDR < 0.05 and abs(logFC) > 0.1
outML <- outML[order(outML$p), ]
rownames(outML) <- NULL
outML[(outML$FDR < 0.05) & (abs(outML$coef) > 0.1) , ]

##Largest difference in the fixed effects estimated by REML and ML
max(abs(fitML$coef - fit1$coef))
##Ratio of the subject variances estimated by ML and REML
summary(fitML$theta["var1", ] / fit1$theta["var1", ])

## ----gwas-data----------------------------------------------------------------
set.seed(2026)
nfam <- 200; nsib <- 5; n <- nfam*nsib; M <- 1000
maf <- runif(M, 0.05, 0.5)  #minor allele frequencies
fam <- rep(1:nfam, each = nsib)
##Haplotypes of the parents, and the alleles inherited by the children
parent <- function() matrix(rbinom(nfam*M, 1, rep(maf, each = nfam)), nfam, M)
inherit <- function(a1, a2) {
  s <- matrix(rbinom(n*M, 1, 0.5), n, M)
  a1[fam, ]*s + a2[fam, ]*(1 - s)
}
##n x M genotypes (0/1/2)
G <- inherit(parent(), parent()) + inherit(parent(), parent()) 
colnames(G) <- paste0("snp", 1:M)

causal <- c(100, 300, 500, 700, 900)
pheno <- data.frame(
  family = factor(fam), 
  sex = rbinom(n, 1, 0.5), 
  age = round(runif(n, 20, 70)))
pheno$y <- 0.3*pheno$sex + 0.01*pheno$age + 
  G[, causal] %*% c(0.4, -0.35, 0.3, -0.3, 0.45) +
  rnorm(nfam, sd = 0.7)[fam] + rnorm(n)

## ----gwas-null----------------------------------------------------------------
Y <- t(pheno$y)
X <- model.matrix(~ sex + age, data = pheno)
Z <- model.matrix(~ 0 + family, data = pheno)
d <- ncol(Z)

fit0 <- lmmfit(Y, X, Z, d = d, method = "ML")
##family (var1) and residual (var0) variances
fit0$theta

## ----gwas-scan----------------------------------------------------------------
scan <- settest(fit0, Y, X, Z, d = d, G = G)
head(scan, 3)

##Genomic inflation factor (close to 1 when the test is calibrated)
median(scan$statistic[-causal]) / qchisq(0.5, df = 1)

##SNPs passing the Bonferroni threshold
scan[scan$p.value < 0.05/M, ]

## ----gwas-manhattan, fig.width = 7, fig.height = 4----------------------------
plot(-log10(scan$p.value), pch = 20, cex = 0.6, col = "grey40",
     xlab = "SNP", ylab = expression(-log[10](p)))
points(causal, -log10(scan$p.value[causal]), pch = 19, col = "red")
abline(h = -log10(0.05/M), lty = 2, col = "blue")
legend("topleft", c("causal SNP", "Bonferroni threshold"), pch = c(19, NA),
       lty = c(NA, 2), col = c("red", "blue"), cex = 0.8)

## ----gwas-check---------------------------------------------------------------
j <- causal[1]
g <- G[, j]
SS <- computeSS(cbind(X, snp = g), Y, Z)
s <- scoretest(summarydata = SS, d = d, beta = rbind(fit0$coef, 0), theta = fit0$theta,
               df = 1, method = "ML", type = "fixed", verbose = FALSE)
c(settest = scan$statistic[j], scoretest = unname(s$statistic))

fit1 <- lmmfit(Y, cbind(X, snp = g), Z, d = d, method = "ML", output.FIM = TRUE)
c(score = scan$p.value[j], LRT = lrtest(fit1, fit0)$p.value,
  Wald = waldtest(fit1, index.beta = ncol(X) + 1)$p.value)

## ----gwas-sets----------------------------------------------------------------
sets <- split(colnames(G), sprintf("set%03d", rep(1:100, each = 10)))
st <- settest(fit0, Y, X, Z, d = d, G = G, sets = sets)
head(st, 3)

##Sets passing the Bonferroni threshold
st[st$p.value < 0.05/length(sets), ]
##Sets that contain a causal SNP
sprintf("set%03d", (causal - 1) %/% 10 + 1)

## ----gwas-sets-summary, include = FALSE---------------------------------------
cset <- sprintf("set%03d", (causal - 1) %/% 10 + 1)
sigset <- st$set[st$p.value < 0.05/length(sets)]
ncs <- sum(cset %in% sigset)
nfs <- sum(!sigset %in% cset)
nsnp <- sum(scan$p.value[causal] < 0.05/M)

## ----echo = TRUE, message = TRUE----------------------------------------------
sessionInfo()

