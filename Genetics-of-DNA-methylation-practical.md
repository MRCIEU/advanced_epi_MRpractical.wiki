---
Evaluation of causal effect of DNAm on triglycerides using Mendelian randomization
---

We will perform Mendelian Randomization (MR) analysis of DNAm on triglycerides. To evaluate causal effects, we will utilize the following steps:
1. **Identify genetic instruments** for the DNA methylation (exposure).
2. **Extract summary statistics for genetic instruments** for their associations with triglyceride levels (outcome).
3. **Evaluate causal effect** of DNAm (exposure) on triglycerides (outcome) using Mendelian randomization.
4. **Test possible causal hypotheses** consistent with MR analyses
5. (Optional) **Determine if the genetic factors for exposure and outcome are shared** using colocalization.

To get started, open RStudio Cloud and load the required libraries for the practical.

```{r}
library(ieugwasr)
library(TwoSampleMR)
library(httr)
library(ggplot2)
library(meffil)
library(dplyr)
library(tidyr)
library(coloc)
```

## 1. **Identify genetic instruments** for DNA methylation (exposure).
GoDMC published a large meta-analysis of genetic influences on DNA methylation levels. They generated a [mQTL resource](http://mqtldb.godmc.org.uk/) where mQTLs of >400,000 CpG sites in blood were meta-analysed across 36 European cohorts. In this practical we are going to look at a subset of 14 probes.

```{r}
probe<-c("cg24032190","cg13598010","cg17839216","cg14628260","cg15723468","cg00574958","cg17058475","cg06500161","cg09737197","cg01082498","cg22171829","cg10192877","cg11024682","cg27243685")
probe
```

The mQTL statistics can also be obtained from the [GoDMC API](http://api.godmc.org.uk/v0.1). We are going to use the API to download mQTL statistics for 17 probes with a pvalue<1e-4. We are only going to download clumped SNPs for each CpG site.

```{r}
query <- list(
    cpgs = probe,
    pval = 1e-4,
    clumped = 1
)
query
res <- POST("http://api.godmc.org.uk/v0.1/query", body = query, encode = "json")
clumped<-content(res) %>% lapply(., as_tibble) %>% bind_rows
```
> Q1. What does the term effect allele mean? 

> What is the effect allele and effect size of the rs76131938-cg24032190 mQTL in `clumped`? 

> See below for descriptions of the columns of the GoDMC data.

The most relevant column names in `clumped` are the following:

| column name | description |
|----+----|
|cpg|450k CpG probe identifier|
|snp|{CHR}:{POS}:{SNP/INDEL} (positions are on build 37, A,C,T,G alleles are coded as SNPs)|
|beta_a1|Regression coefficient of allele 1 from fixed effects meta analysis|
|se|Standard error fixed effects meta analysis|
|pval|Pvalue fixed effects meta analysis|
|samplesize|Samplesize used in fixed effects meta analysis|
|a1|Effect allele|
|a2|Non effect allele|
|freq_a1|Effect allele frequency|
|cistrans|If cistrans==1, then distance between SNP-CpG <1 MB|
|num_studies|Number of studies used in fixed effects meta analysis|
|direction|Direction for each of 36 cohorts|
|hetisq|heterogeneity statistic I^2 from mQTL meta-analysis|
|clumped|If clumped==TRUE, then only the 'index' mQTL is provided|

**HINT:** You can address the question by using the following command.

```{r}
clumped[which(clumped$cpg%in%c("cg24032190")),]
```
To use this data in genetic colocalisation later, we need to add the genomic location of each CpG site. 

To add chromosome and position for each CpG site, we use [meffil](https://github.com/perishky/meffil/wiki/Extracting-CpG-annotations) as follows:

```{r}
y<-meffil.get.features("450k")
m<-match(clumped$cpg,y$name)
clumped<-data.frame(clumped,y[m,c("chromosome","position")])
```

We will use this data to perform 2-sample Mendelian randomization using the [TwoSampleMR](https://mrcieu.github.io/TwoSampleMR/) R package. 
The package requires the data to be in a specific format eg. you need to indicate which columns in the `clumped` mQTL data represent `rsid`,`beta`,`se`,`pval`,`eaf`, `effect allele` and `other allele`.

```{r}
exposure_dat <- TwoSampleMR::format_data(
    dat=clumped,
    snp_col="rsid", 
    phenotype_col="cpg",
    beta_col="beta_a1",
    se_col="se",
    effect_allele_col="a1",
    other_allele_col="a2",
    pval_col="pval",
    samplesize_col="samplesize",
    eaf="freq_a1")
head(exposure_dat)
```

> Q2. How many probes have at least one mQTL detected in whole blood from the GoDMC meta analysis results. 

```{r}
length(unique(probe))
length(unique(exposure_dat$exposure))
```

> Q3. How many probes with a mQTL have multiple mQTLs?

```{r}
table(exposure_dat$exposure)
table(table(exposure_dat$exposure))
```

## 2. **Extract statistics for genetic instruments** for their associations with triglyceride levels (outcome). 

We will obtain these statistics from the GWAS of triglyceride levels produced by the Global Lipids Genetics Consortium (GLGC).
Statistics for most GWAS can be conveniently obtained from **OpenGWAS** ([https://gwas.mrcieu.ac.uk/](https://gwas.mrcieu.ac.uk/)),
an online database of manually curated GWAS summary statistics developed and hosted in Bristol at the MRC IEU. 

In the database, each GWAS has a unique identifier. A complete list can obtained from the website (https://gwas.mrcieu.ac.uk/). 
The identifier for the GLGC triglyceride GWAS is "ieu-a-302". Information about this GWAS can be obtained as follows:

```{r}
gwasinfo("ieu-a-302")
```
> Q4. What is the sample size of the GLGC triglyceride GWAS?

We download the GWAS summary statistics for our list of mQTLs as follows:

```{r}
outcome_dat <-extract_outcome_data(exposure_dat$SNP, "ieu-a-302") 
```
> Q5. For how many of the mQTLs did we obtain GWAS summary statistics? Were there any proxies found?

## 3. **Evaluate causal effect** of DNAm (exposure) on triglycerides (outcome) using Mendelian randomization.

To perform MR, the effects of the SNPs in the exposure and outcome datasets, `exposure_dat` and `outcome_dat`, respectively, 
must be harmonised to be relative to the same allele. To do this you need to have `SNP`, `beta`, `se`, `effect_allele`, `other allele` and `effect allele frequency` in both your exposure and your outcome data.

```{r}
dat <- harmonise_data(exposure_dat, outcome_dat, action=1)
```
Here `action 1` means that all alleles are coded on the forward strand, i.e. alleles are not "flipped".

We now have harmonised effects and standard errors for each instrument SNP available for the exposure and outcome traits.

We will perform MR using the `mr()` function for each exposure-outcome pair in the data, 
in this case for each CpG site and triglycerides. 
We use the `TwoSampleMR::mr` function as follows.

```{r}
res <- mr(dat, method_list=c("mr_ivw", "mr_wald_ratio"))
```
The MR function returns a data frame of estimates of the causal effect of the exposure on the outcome for a range of different MR methods for each CpG. We will use two MR methods: `inverse variance weighted` method and `wald ratio`. 
- `mr_wald_ratio` calculates the causal estimate for each single genetic variant by dividing association 
  of the instrument with the outcome (triglycerides) by the association with the exposure (CpG site)
- `mr_iv2` meta-analyses the wald ratios for individual CpG sites that have multiple independent genetic variants 

We can visualise these causal estimates using a "miamiplot".
Here, the x-axis represents the cpg position (chromosomes are shown at the top) 
and the y-axis represents the causal estimates (`b`).

For this plot, we will need chromosomal locations.
```{r}
idx <- match(res$exposure, clumped$cpg)
res$cpgchr <- clumped$chromosome[idx]
res$position <- clumped$position[idx]
```
We also want to identify associations that survive adjustment for multiple tests (FDR < 0.05).
```{r}
res$fdr <- p.adjust(res$pval, "fdr")
```
Finally we are ready to generate the plot.
```{r}
ggplot(res, aes(x=position, y=b)) +
  geom_point(aes(b, colour=fdr < 0.05, shape=method)) +
  facet_grid(outcome ~ cpgchr, scale="free_x", space="free_x") +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), legend.position="bottom") +
  labs(x="DNAm site location", y="MR estimate")
```

> Q6. How many MR associations are statistically significant at FDR<0.05?

```{r}
res[res$fdr < 0.05,c("exposure", "method","b","pval","fdr")]
```

## 4. Test possible causal hypotheses consistent with MR analyses

Up to this point, we have uncovered evidence that triglyceride levels and DNAm 
may be influenced by common genetic variants.

This finding is consistent with two potential hypotheses:

1. *Vertical pleiotropy*: There is a causal relationship where the DNAm level is on the causal path from genetic variant to trait. (Genotype -> DNAm -> Triglycerides)

2. *Horizontal pleiotropy*: There is a noncausal relationship where the SNP influences the trait and DNAm independently through independent different pathways. (DNAm <- Genotype -> triglycerides)

The 'vertical pleiotropy' hypothesis implies that the effect estimates of DNAm on triglyceride levels
should be consistent for different mQTLs. 
Thus, for CpG sites with multiple mQTLs, we can evaluate this hypothesis.

Hence, we apply 2-sample MR to each SNP-CpG pair for CpG sites with multiple mQTLs.
First we perform 2 sample MR on each SNP individually. This will give the `wald ratio` for each SNP and `inverse variance weighted` estimates across all instruments.

```{r}
sites.with.multiple.mqlts <- names(which(table(dat$exposure)>1))
res2 <- TwoSampleMR::mr_singlesnp(
  dat[dat$exposure %in% sites.with.multiple.mqlts,], 
  all_method="mr_ivw")
```
> Q7. Are there any CpG sites where single SNP estimates are similar?

```{r}
res2.single <- res2[grepl("^rs",res2$SNP),]
res2.single[order(res2.single$exposure,res2.single$p),c("exposure","SNP","b","p")]
```

We will formulate the analysis by hypothesising that the IVW association for `DNAm -> triglycerides` is substantially stronger when combined across all instruments, then if we use any one instrument alone.

```{r}
res2.ivw <- res2[grepl("^All",res2$SNP),c("exposure","b","p")]
idx <- match(res2.single$exposure, res2.ivw$exposure)
res2.single$ivw.b <- res2.ivw$b[idx]
res2.single$ivw.p <- res2.ivw$p[idx]
res2.single[order(res2.single$exposure,res2.single$p),c("exposure","SNP","b","p","ivw.b","ivw.p")]
```

> Q8. We can now compare MR effects and pvalues from one instrument vs all meta-analysed instruments.
In how many instances is the IVW association stronger than the MR estimate of a single SNP? What does this tell you?

## 4. Genetic colocalization (Optional)

The MR analysis doesn't necessarily support a causal role of DNAm on triglycerides, however this analysis could be expanded by performing colocalization of DNAm and triglycerides at the mQTLs that genetically associate with triglycerides. Genetic colocalization analysis will evaluate  the extent to which a mQTL SNP and a GWA SNP were due to shared genetic factors (and not, for example, linkage disequilibrium between independent causal variants). If you find evidence of colocalization then a causal effect of genotype with DNA methylation on triglycerides as a consequence of linkage disequilibrium can be excluded.

_Colocalization will test 5 different hypotheses:_

_H0: neither trait (triglycerides and DNAm) has a genetic association in the region_

_H1: only trait 1 has a genetic association in the region._

_H2: only trait 2 has a genetic association in the region._

_H3: both traits are associated, but with different causal variants._

_H4: both traits are associated, and share a single causal variant._

For each of the hypothesis coloc will give you a probability. The H4 probability will give you evidence for colocalization as both traits share a single variant. We will consider a H4 probability above 0.8 as evidence of colocalization.

We are going to generate a list of DNAm-SNP sets to perform colocalization on. The command below will i) grep all rsids from the SNP column from the MR results ii) perform a multiple testing adjustment on the SNPs iii) keep only SNPs with fdr<0.05.

```{r}
res2.single$fdr <- p.adjust(res2.single$p,"fdr")
tocoloc <- res2.single[res2.single$fdr < 0.05,]
```
> Q9. How many SNP-CpG pairs have you selected for the coloc analysis?

For colocalization, we will need summary statistics for all SNPs near these CpG sites, not just the 
mQTLs that remain following clumping. We use the GoDMC API to extract these mQTL statistics.

```{r}
unclumped <- lapply(unique(tocoloc$exposure), function(cpg)
  {
    o <- POST("http://api.godmc.org.uk/v0.1/query", body = list(cpgs=cpg), encode = "json")
    content(o) %>% lapply(., as_tibble) %>% bind_rows
  })
```

The output `unclumped` is a list containing a data frame of mQTL summary statistics for each CpG site.
We merge these into a single data frame.

For each region, for example `o[[1]]`, mQTL estimates are extracted.
After extracting these data from API we now need to reformat it for the colocalization analysis. We will extract SNP chromosome and position from the SNP identifier. 

```{r}
cpgregions <- bind_rows(unclumped)
cpgregions$snpchr <- as.numeric(sub("chr(.*):.*:.*", "\\1", cpgregions$name))
cpgregions$snppos <- as.numeric(sub(".*:(.*):.*", "\\1", cpgregions$name))
cpgregions$snptype <- sub(".*:.*:(.*)", "\\1", cpgregions$name)
head(cpgregions)
```

We perform colocalization for each SNP-CpG pair that associated with triglycerides GWAS in the MR analysis above. For each region we will select SNPs that are in a 1 Mb region around the index SNP. We will only conduct colocalization if we have mQTL estimates on 10 or more SNPs.

```{r, message=FALSE, echo=FALSE}
dist <- 1000000
colocres <- lapply(1:nrow(tocoloc), function(i) {
  ID <- tocoloc$id.outcome[i]
  CPG <- tocoloc$exposure[i]
  RSID <- tocoloc$SNP[i]
  CHR <- cpgregions$snpchr[cpgregions$rsid==RSID][1]
  POS <- cpgregions$snppos[cpgregions$rsid==RSID][1]
  region <- cpgregions[with(cpgregions, cpg==CPG & snpchr==CHR & snppos > (POS-dist) & snppos < (POS+dist)),]
  if (nrow(region) < 10)
    return(NULL)
  out.dat <- suppressMessages(extract_outcome_data(region$rsid, ID))
  region.dat <- format_data(region, snp_col="rsid", beta_col="beta_a1", se_col="se", effect_allele_col = "a1", other_allele_col = "a2", samplesize_col = "samplesize", phenotype_col = "cpg", eaf_col = "freq_a1")
  coloc.dat <- suppressMessages(harmonise_data(region.dat, out.dat, action=1))
  if(nrow(coloc.dat) < 10)
    return(NULL)
  exp.dat <- with(coloc.dat, list(beta=beta.exposure, varbeta=se.exposure^2, type="quant", N=samplesize.exposure, sdY=1, snp=SNP, pvalues=pval.exposure))
  out.dat <- with(coloc.dat, list(beta=beta.outcome, varbeta=se.outcome^2, type="quant", N=samplesize.outcome, sdY=1, snp=SNP, pvalues=pval.outcome))
  maf <- coloc.dat$eaf.exposure
  maf[maf > 0.5] <- 1 - maf[maf > 0.5]
  cr <- suppressWarnings(coloc.abf(exp.dat, out.dat, MAF=maf))
  x <- tibble(rsid=RSID, cpg=CPG, chr=CHR, pos=POS, outcome=tocoloc$outcome[i], h4=cr$summary['PP.H4.abf'])
  return(x)
}) %>% bind_rows()
```
`colocres` contains your colocalization results. We now check the probabilities for hypothesis H4 (see above).

```{r}
ggplot(colocres, aes(x=h4)) + geom_histogram() +
  facet_grid(. ~ outcome) +
  labs(x="Coloc P(H4)")
```

> Q10. How many of the 5 regions colocalize at p(h4) > 0.8? Some regions might be missing due to the low number of SNPs.




