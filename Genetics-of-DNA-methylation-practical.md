---
Evaluation of causal effect of DNAm on triglycerides using Mendelian randomization
---

We will perform Mendelian Randomization (MR) analysis of DNAm on triglycerides. To evaluate causal effects, we will utilize the following steps:
1. **Identify genetic instruments** for the DNA methylation (exposure).
2. **Extract summary statistics for genetic instruments** for their associations with triglyceride levels (outcome).
3. **Evaluate causal effect** of DNAm (exposure) on triglycerides (outcome) using Mendelian randomization.
4. Test if MR analyses support causal influence of DNAm on triglycerides.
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
exposure_dat <- clumped %>%
  ungroup() %>%
  {TwoSampleMR::format_data(
    dat=.,
    snp_col="rsid", 
    phenotype_col="cpg",
    beta_col="beta_a1",
    se_col="se",
    effect_allele_col="a1",
    other_allele_col="a2",
    pval_col="pval",
    samplesize_col="samplesize",
    eaf="freq_a1"
  )}
head(exposure_dat)
```

Q3. How many probes have at least one mQTL detected in whole blood from the GoDMC meta analysis results. 

```{r}
length(unique(probe))
length(unique(exposure_dat$exposure))
```

Q4. How many probes with a mQTL have multiple mQTLs?
The command below will first calculate the number of mQTLs for each probe and then summarise the number of mQTLs per probe.

```{r}
exposure_dat %>%
  group_by(exposure) %>%
  dplyr::summarise(n_mqtl=n()) %>%
  group_by(n_mqtl) %>%
  dplyr::summarise(number_probes=n())
```

### c. Extract mQTL variants from Triglycerides GWAS

## 1. Gather and organise data

### a. Get GWAS and mQTL data

OpenGWAS is a resource developed at the MRC IEU. This resource is a manually curated collection of complete GWAS summary datasets made available as open source files for download, or by querying a database of the complete data. You can search for your GWAS of interest here https://gwas.mrcieu.ac.uk/. In the practical we will use the triglycerides GWAS from the Global Lipids Genetics Consortium.

Q1. In OpenGWAS [https://gwas.mrcieu.ac.uk/](https://gwas.mrcieu.ac.uk/) you can find several triglycerides studies. We are going to use triglycerides from GLGC. What is the sample size of this study?

You can check the study characteristics like this:

```{r}
gwasinfo("ieu-a-302")
```
## 1. Gather and organise data

### a. Get GWAS and mQTL data

OpenGWAS is a resource developed at the MRC IEU. This resource is a manually curated collection of complete GWAS summary datasets made available as open source files for download, or by querying a database of the complete data. You can search for your GWAS of interest here https://gwas.mrcieu.ac.uk/. In the practical we will use the triglycerides GWAS from the Global Lipids Genetics Consortium.

Q1. In OpenGWAS [https://gwas.mrcieu.ac.uk/](https://gwas.mrcieu.ac.uk/) you can find several triglycerides studies. We are going to use triglycerides from GLGC. What is the sample size of this study?

You can check the study characteristics like this:

```{r}
gwasinfo("ieu-a-302")
```

We are now going to extract the 17 mQTL variants from the triglycerides GWAS using the openGWAS resource.

```{r}
outcome_dat <-extract_outcome_data(exposure_dat$SNP, "ieu-a-302")
  
```
Q5. How many variants have you extracted from the triglycerides GWAS?

### d. Harmonise exposure and outcome data
In order to perform MR the effect of a SNP on an outcome and exposure must be harmonised to be relative to the same allele. To do this you need to have `SNP`, `beta`, `se`, `effect_allele`, `other allele` and `effect allele frequency` in both your exposure and your outcome data. `Action 1` means that all alleles are coded on the forward strand, i.e. do not attempt to flip alleles.

```{r}
dat <- harmonise_data(exposure_dat, outcome_dat, action=1)
```
Once the exposure and outcome data are harmonised, we have effects and standard errors for each instrument SNP available for the exposure and outcome traits. We can use this information to perform Mendelian randomization.

## 2. Perform basic MR analysis of each DNAm site on Triglycerides (DNAm --> triglycerides)

The `mr()` function will perform each MR method for each combination of exposure-outcome traits eg, for each probe MR will be run. The MR function returns a data frame of estimates of the causal effect of the exposure on the outcome for a range of different MR methods. We will select `inverse variance weighted` method and `wald ratio`. The `wald ratio` is the causal estimate for a single genetic variant. It is gene-outcome effect scaled to a unit change in the gene-exposure effect, e.g. if gene-outcome = 0.5 & gene-exposure = 0.5, then exposure-outcome effect due to G is 1 eg beta triglycerides divided by beta cpg. If there are multiple additional independent mQTLs then the Wald ratios are meta-analyzed using the inverse variance weighted (IVW) method.

```{r}
res <- mr(dat, method_list=c("mr_ivw", "mr_wald_ratio"))
```
We are now going to merge the MR results with the cpg annotations and adjust the results for multiple testing and format the cpg chromosome column.

```{r}
res <- inner_join(
  res, 
  clumped %>% select(cpg, position,chromosome) %>% filter(!duplicated(cpg)), by=c("exposure"="cpg")) %>% 
  mutate(cpgchr = as.numeric(gsub("chr", "", chromosome)), fdr=p.adjust(pval, "fdr"))
```

We are now going to plot the MR estimates in a miamiplot. The x-axis represents the cpg position (chromosomes are shown at the top) whereas the y-axis represents the MR estimates (betas). 

```{r}
ggplot(res %>% filter(method %in% c("Inverse variance weighted", "Wald ratio")), aes(x=position, y=b)) +
  geom_point(aes(b, colour=fdr < 0.05, shape=method)) +
  facet_grid(outcome ~ cpgchr, scale="free_x", space="free_x") +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), legend.position="bottom") +
  labs(x="DNAm site location", y="MR estimate")
ggsave("fig_mr_miami.pdf", width=10, height=5)
```

Q6. How many MR associations show a FDR<0.05?

## 3. Test if MR analyses support causal influence of DNAm on triglycerides

The MR results indicate that some of the DNAm sites that are genetically influenced by genetic factors also influence triglycerides.

One model is that there is a causal path (vertical pleiotropy) eg a causal relationship where the DNAm level is on the pathway from genetic variant to trait.

```
Genotype -> DNAm -> Triglycerides
```

Another model is horizontal pleiotropy eg. a noncausal relationship where the variant influences the trait and DNAm independently through independent different pathways.

```
DNAm <- Genotype -> triglycerides
```

Under the vertical pleiotropy model, we would expect that the effect estimates of DNAm on triglycerides are consistent when estimated using different instruments for DNAm. Many of the DNAm sites do have multiple independent instruments, so we can try to perform this analysis.

We will formulate the analysis by hypothesising that the IVW association for `DNAm -> triglycerides` is substantially stronger when combined across all instruments, than if we use any one instrument alone.
 
First we perform 2 sample MR on each SNP individually. This will give the `wald ratio` for each SNP and `inverse variance weighted` estimates across all instruments.

```{r}
res2 <- mr_singlesnp(dat, all_method="mr_ivw")
```
Q7. Please check `res2`. Are there any probes with multiple SNPs where both single SNP estimates are strong and have the same direction of effect?
```{r}
res2[which(res2$p<0.05),]
```


Next we want to compare the MR estimates eg compare MR estimates from one instrument vs all instruments.

```{r}
mcpg <- filter(res2, grepl("All", SNP))$exposure %>% unique
comparison <- res2 %>% 
  filter(exposure %in% mcpg) %>%
  filter(!is.na(p)) %>%
  group_by(exposure, outcome) %>%
  do({
    x <- .
    t1 <- x %>% 
      filter(!grepl("All", SNP)) %>%
      {tibble(exposure=.$exposure[1], minpval=min(.$p), n=nrow(.))}
    t2 <- x %>%
      filter(grepl("All", SNP)) %>%
      {tibble(exposure=.$exposure[1], ivwpval=.$p[1])}
    inner_join(t1, t2, by="exposure")
  })
str(comparison)
```
Q8. Please check `comparison`. In how many instances is the IVW association is stronger than the strongest Wald ratio? What does this tell you?

```{r}
sum(comparison$minpval > comparison$ivwpval)
```
## 4. Genetic colocalization (Optional)

The MR analysis doesn't necessarily support a causal role of DNAm on triglycerides, however this analysis could be expanded by performing colocalization of DNAm and triglycerides at the mQTLs that genetically associate with triglycerides. Genetic colocalization analysis will evaluate  the extent to which a mQTL SNP and a GWA SNP were due to shared genetic factors (and not, for example, LD between independent causal variants). If you find evidence of colocalization then a causal effect of genotype with DNA methylation on triglycerides as a consequence of linkage disequilibrium will be excluded.

_Colocalization will test 5 different hypotheses:_

_H0: neither trait (triglycerides and DNAm) has a genetic association in the region_

_H1: only trait 1 has a genetic association in the region._

_H2: only trait 2 has a genetic association in the region._

_H3: both traits are associated, but with different causal variants._

_H4: both traits are associated, and share a single causal variant._

For each of the hypothesis coloc will give you a probability. The H4 probability will give you evidence for colocalization as both traits share a single variant. We will consider a H4 probability above 0.8 as evidence of colocalization.

We are going to generate a list of DNAm-SNP sets to perform colocalization on. The command below will i) grep all rsids from the SNP column from the MR results ii) perform a multiple testing adjustment on the SNPs iii) keep only SNPs with fdr<0.05.

```{r}
tocoloc <- res2 %>%
  filter(!grepl("All", SNP)) %>%
  mutate(fdr = p.adjust(p, "fdr")) %>%
  filter(fdr < 0.05)
```
Q9. How many SNP-CpG pairs have you selected for the coloc analysis?

From the MR analysis, we now have CpGs with mQTLs that are potentially causal on triglycerides. For colocalization you need summary statistics for all SNPs in the region (not only the index SNPs). We are now going to extract all mQTL estimates from GoDMC API for these cpgs. 

```{r}
o <- lapply(unique(tocoloc$exposure), function(cpg)
  {
    o <- POST("http://api.godmc.org.uk/v0.1/query", body = list(cpgs=cpg), encode = "json")
    content(o) %>% lapply(., as_tibble) %>% bind_rows
  })
```

For each region, for example `o[[1]]`, mQTL estimates are extracted.
After extracting these data from API we now need to reformat it for the colocalization analysis. We will extract SNP chromosome and position from the SNP identifier. 

```{r}
cpgregions <- o %>% bind_rows() %>%
  separate(name, into=c("snpchr", "snppos", "snptype"), sep=":") %>%
  mutate(
    snpchr=as.numeric(gsub("chr", "", snpchr)),
    snppos=as.numeric(snppos)
  )
head(cpgregions)
```

We perform colocalization for each DNAm-SNP set that associated with triglycerides GWAS. For each region we will select SNPs that are in a 1 Mb region around the index SNP. We will only conduct colocalization if we have mQTL estimates on 10 or more SNPs.

```{r, message=FALSE, echo=FALSE}
colocres <- lapply(1:nrow(tocoloc), function(i)
{
  CPG <- tocoloc$exposure[i]
  RSID <- tocoloc$SNP[i]
  a <- subset(cpgregions, cpg == CPG)
  CHR <- subset(a, rsid == RSID)$snpchr
  POS <- subset(a, rsid == RSID)$snppos
  region <- paste0(CHR, ":", POS-1000000, "-", POS+1000000)
  a <- subset(a, snpchr==CHR & snppos > (POS-1000000) & snppos < (POS+1000000))
  if(nrow(a) < 10)
  {
    return(NULL)
  }
  out <- suppressMessages(extract_outcome_data(a$rsid, tocoloc$id.outcome[i]))
  aexp <- format_data(a, snp_col="rsid", beta_col="beta_a1", se_col="se", effect_allele_col = "a1", other_allele_col = "a2", samplesize_col = "samplesize", phenotype_col = "cpg", eaf_col = "freq_a1")
  colocdat <- suppressMessages(harmonise_data(aexp, out, action=1))
  if(nrow(colocdat) < 10)
  {
    return(NULL)
  }
  d1 <- list(beta=colocdat$beta.exposure, varbeta=colocdat$se.exposure^2, type="quant", N=colocdat$samplesize.exposure, sdY=1, snp=colocdat$SNP, pvalues=colocdat$pval.exposure)
  d2 <- list(beta=colocdat$beta.outcome, varbeta=colocdat$se.outcome^2, type="quant", N=colocdat$samplesize.outcome, sdY=1, snp=colocdat$SNP, pvalues=colocdat$pval.outcome)
  maf <- colocdat$eaf.exposure
  maf[maf > 0.5] <- 1 - maf[maf > 0.5]
  sink("/dev/null")
  cr <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, MAF=maf)))
  sink()
  x <- tibble(rsid=RSID, cpg=CPG, chr=CHR, pos=POS, outcome=tocoloc$outcome[i], h4=cr$summary['PP.H4.abf'])
  return(x)
}) %>% bind_rows()
```
`colocres` contains your colocalization results. We are now going to check the distribution of P(H4) in a plot.

```{r}
ggplot(colocres, aes(x=h4)) + geom_histogram() +
  facet_grid(. ~ outcome) +
  labs(x="Coloc P(H4)")
ggsave("fig_coloc.pdf")
```

Q10. How many of the 5 regions colocalize at p(h4) > 0.8? Some regions might be missing due to the low number of SNPs.

```{r}
table(colocres$h4 > 0.8, colocres$outcome)
```



