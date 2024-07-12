# TwoStepCisMR: A novel method and R package for attenuating bias in cis-MR in the absence of uncorrelated variants

## Background 

Many biases in polygenic MR can be removed using multi-variable MR. However, because Cis-MR typically only involves a few correlated variants, this method cannot be used to attenuate any bias. Here we use the product of coefficients methods, instead, as a way of attenuating bias in a cis-MR setting, and provide an R function for implementing our proposal. Please see https://doi.org/10.3390/genes13091541 for more details.

One thing to be careful of when implementing two-step cis-MR. The method requires that the second step does not suffer from the bias we are trying to correct for. This is unlikely when the bias is a cis region specific bias and the second step is being estimated with data not from the gene region (as we do in the paper). However, if you are trying to control for, e.g. gene expression from a gene in LD with the gene region of interest, then the second-step MR of the covariate gene expression -> outcome may be biased by the exposure -> outcome association (i.e. the inverse of the bias we are trying to adjust). Put differently, imagine that both genes cause the outcome and are in LD. The first gene-outcome association is biased by confounding by LD from gene 2 and the second gene's outcome association is biased by confounding by LD by gene 1. In such settings I would suggest using Steve Burgess's cis-MVMR. In short, it is probably a bad idea to try to adjust for gene or protein expression using two-step cis-MR. In addition, you should try and variants not from the cis region of interest when estimating the second step. 

I've also extended the package to facilitate the implementation of other methods (currently: correlated variant IVW & MR Egger, leave-one-out, and LD Check, F statistics,  [soon to come i2, r2, Steiger filtering, code for visualisations]) which I use in cis-MR settings. If you use these, please check out this blog on harmonising the LD matrix (https://www.mendelianrandomization.com/index.php/blog/69-mendelian-randomization-with-highly-correlated-genetic-variants-cis-mr). Because correlated variant MR can produce unreliable results if the matrix is incorrectly harmonised or if SNPs are too correlated (e.g. r2>0.3) I would suggest always doing the analysis with independent variants first. Adding correlated variants can be helpful if they improve the exposure r2 or if their addition allows you to run a sensitivity analysis. The LD matrix additionally needs to be a signed correlation matrix NOT and r2 matrix. Please note that the basic MR Egger function also does not orientate the SNP effects so may produce unreproducible results depending on how the effect allele was chosen. 

## Citation 
Woolf, B.; Zagkos, L.; Gill, D. TwoStepCisMR: A Novel Method and R Package for Attenuating Bias in cis‐Mendelian Randomization Analyses. Genes 2022, 13, 1541. https://doi.org/10.3390/genes13091541


## Installation  

install.packages("devtools")

devtools::install_github("bar-woolf/TwoStepCisMR")

? TwoStepCisMR::TSCMR

## Usage

TSCMR(Bgo, SEgo, Bgc,  SEgc, Bco, SEco, straps = 1e6)

## Output

Bgo: The adjusted SNP-outcome association.

BSSE: The bootstrapped standard error for the adjusted SNP-outcome association.

EPSE: The standard error for the adjusted SNP-outcome association derived using the propagation of error method. 

### Arguments

Bgc: SNP-confounder associations.

Bgo: SNP-outcome associations.

Bco: confounder-outcome association.

SEgc: Standard error of the SNP-confounder associations.

SEgo: Standard error of the SNP-outcome associations.

SEco: Standard error of the confounder-outcome association.

straps: Number of iterations for the bootstrap standard error


## Example

library(TwoStepCisMR)

library(TwoSampleMR)

#IL-6R coordinates (chr37) :chr1:154,377,669-154,441,926. Then we take 300Kb from this gene.

lower_limit = 154377669 - 300000

upper_limit = 154441926 + 300000

chr<-1

exp <- extract_instruments( outcomes='ukb-d-30710_raw', p1 = 5e-08, clump = F, access_token = ieugwasr::check_access_token(), force_server = FALSE)

#filtering to snps in the IL6R gene and then clump

exp<-subset(exp,exp$chr.exposure==chr & exp$pos.exposure>=lower_limit& exp$pos.exposure<=upper_limit)

#filtering out snps that are not in the other data sets

il6R_diab<-extract_outcome_data(exp$SNP, 'finn-b-T2D', proxies = F, rsq = 0.8, align_alleles = 1, palindromes = 1, maf_threshold = 0.3, access_token = 
ieugwasr::check_access_token(), splitsize = 10000, proxy_splitsize = 500)

out<- extract_outcome_data(exp$SNP, ‘ebi-a-GCST005195’, proxies = F, rsq = 0.8, align_alleles = 1, palindromes = 1, maf_threshold = 0.3, access_token = ieugwasr::check_access_token(), splitsize = 10000, proxy_splitsize = 500)

exp<-exp[exp$SNP %in% il6R_diab$SNP ,]

exp<-exp[exp$SNP %in% out$SNP ,]

exp<-clump_data(exp,clump_r2 = 0.1,clump_kb =10000)

#get outcome data and harmonise

out<- extract_outcome_data(exp$SNP, ‘ebi-a-GCST005195’, proxies = F, rsq = 0.8, align_alleles = 1, palindromes = 1, maf_threshold = 0.3, access_token = ieugwasr::check_access_token(), splitsize = 10000, proxy_splitsize = 500)

crude<-harmonise_data(exp, out, action = 2)

#snp confounder association

il6R_diab<-extract_outcome_data(exp$SNP, 'finn-b-T2D', proxies = F, rsq = 0.8, align_alleles = 1, palindromes = 1, maf_threshold = 0.3, access_token = ieugwasr::check_access_token(), splitsize = 10000, proxy_splitsize = 500)

il6R_diab<-harmonise_data(exp, il6R_diab, action = 2)

#mediator outcome analysis

diab <- extract_instruments( outcomes='finn-b-T2D', p1 = 5e-08, clump = TRUE, p2 = 5e-08, r2 = 0.001, kb = 10000, access_token = ieugwasr::check_access_token(), force_server = FALSE)

diab_out<- extract_outcome_data(diab$SNP, ‘ebi-a-GCST005195’, proxies = T, rsq = 0.8, align_alleles = 1, palindromes = 1, maf_threshold = 0.3, access_token = ieugwasr::check_access_token(), splitsize = 10000, proxy_splitsize = 500)

diab_harm<- harmonise_data(diab, diab_out, action = 2)

diab_out <- mr(diab_harm, method_list=c("mr_ivw","mr_egger_regression","mr_weighted_median", "mr_weighted_mode"))

diab_out<-merge(diab_out,mr_heterogeneity(diab_harm), by=c("id.outcome", "method", "id.exposure", "outcome","exposure") , all=TRUE )

#because there is evidence of pleiotropy we used WM

#estimate back door path

adj<-crude

adj_bsse<-adj

for (i in crude$SNP){

a<-TSCMR(Bgo=crude$beta.outcome[crude$SNP==i], SEgo=crude$se.outcome[crude$SNP==i],Bgc=il6R_diab$beta.outcome[il6R_diab$SNP==i], 
SEgc=il6R_diab$se.outcome[il6R_diab$SNP==i],Bco=diab_out$b[diab_out$method=="Weighted median"], SEco=diab_out$se[diab_out$method=="Weighted median"])

adj$beta.outcome[adj$SNP==i]<-a$Bgo

adj_bsse$beta.outcome[adj$SNP==i]<-a$Bgo

adj$se.outcome[adj$SNP==i]<-a$EPSE

adj_bsse$se.outcome[adj$SNP==i]<-a$BSSE

}

crude_out<-mr(crude)

adj_out<-mr(adj)

adjbsse_out<-mr(adj_bsse)

#crude MR estimate

crude_out$b[crude_out$method=="Inverse variance weighted"]

#adjusted MR estimate

adj_out$b[adj_out$method=="Inverse variance weighted"]

#% change

100*(adj_out$b[adj_out$method=="Inverse variance weighted"]-crude_out$b[crude_out$method=="Inverse variance 
weighted"])/crude_out$b[crude_out$method=="Inverse variance weighted"] #Crude SE
crude_out$se[crude_out$method=="Inverse variance weighted"]

#Error prop SE

adj_out$se[adj_out$method=="Inverse variance weighted"]

#boostrap SE

adjbsse_out$se[adj_out$method=="Inverse variance weighted"]

#example taken from https://doi.org/10.3390/genes13091541



## Source code 


TSCMR<-function(Bgo, SEgo,Bgc, SEgc,Bco, SEco,straps=1e6){

#adjusted gene-outcome association

Bgo2<-Bgo-(Bgc*Bco)

#boostrap se

set.seed(496)

Bgo_boot = rnorm(straps, Bgo, SEgo)

Bgc_boot = rnorm(straps, Bgc, SEgc)

Bco_boot = rnorm(straps, Bco, SEco)

indirect = Bgo_boot- (Bgc_boot*Bco_boot)

#quantile(indirect, prob=c(0.025, 0.975)) #this gives you the 95% CI

BSSE<-sd(indirect) # this gives you the boot strapped SE

#error propgagated SE

EPSE<- (SEgo^2 + ((BgcBco)^2)( (SEgc/Bgc)^2 + (SEco/Bco)^2 ) )^0.5

out<-as.data.frame(1)

out$Bgo<-Bgo2

out$BSSE<-BSSE

out$EPSE<-EPSE

out<-out[,-1]

return(out)

}

## Other cis-MR Functions

I have included other functions that I find useful in cis MR settings here. If you use them, please cite both this package and any associated packages and/or papers (which I mention bellow). 


### IVW with correlated variants 

IVWcorrel(betaYG, sebetaYG, betaXG, sebetaXG, rho, method = "RE", FirstOrderSE = T)

This function implements IVW with correlated variants. Code based on code from DOI: 10.1002/gepi.22077 Please cite this paper if you use the function. 

betaXG: SNP-exposure associations.

betaYG: SNP-outcome associations.

sebetaXG: Standard error of the SNP-exposure associations.

sebetaYG: Standard error of the SNP-outcome associations

rho: SNP correlation matrix

method: fixed (FE) or random effects (RE, default)

FirstOrderSE: Use first or second order approximations of the standard error. Default is to use first order (i.e. SE = sebetaYG/betaXG)


### F statistic with correlated variants

F_cor(betaXG, sebetaXG, rho, N = NA)

This function estimates the F stat with correlated variants. If N is specified then it will also return the mean r^2

betaXG: SNP-exposure associations.

sebetaXG: Standard error of the SNP-exposure associations.

rho: SNP correlation matrix

N:  The sample size of the GWAS


### LD Check (with TwoSampleMR formatted data)

ldcheck_2SMR(dat, candidate_snp, snp_EA_OA, SNPrank = 30, ldr2 = 0.8)

This function performs LD Check, see https://www.nature.com/articles/s41588-020-0682-6#Sec30  Please cite this paper if you use the function. 

dat: a two-sample MR data frame

candidate_snp: candidate lead SNP rsid

snp_EA_OA: candidate SNP formatted as rsid_effectallele_otherallele

SNPrank:  The number of lead SNPs to include in the analysis. Put as NA to instead check for SNPs p < 1e-5

ldr2: minimum LD r2 needed to pass LD check.


### Leave one out with correlated variants 

cisLeave1out(SNP, beta.exposure, se.exposure, beta.outcome, se.outcome,  method = "RE", sm, gene = NA, matrix)

This function implements a leave one out analysis using IVW with correlated variants. Requires installation of the meta R package, please cite this package if you use the function. 

betaXG: SNP-exposure associations.

betaYG: SNP-outcome associations.

sebetaXG: Standard error of the SNP-exposure associations.

sebetaYG: Standard error of the SNP-outcome associations

matrix: SNP correlation matrix

sm: Estimator type (see meta R package documentation)

method: fixed (FE) or random effects (RE, default) IVW

gene: colname specifying which gene SNPs come from if stratifying by locus will be useful. 

FirstOrderSE: Use first or second order approximations of the standard error. Default is to use first order (i.e. SE = sebetaYG/betaXG)


### cis MR Egger

EGGERcorrel(betaYG, sebetaYG, betaXG, sebetaXG, rho, method = "GWLR", FirstOrderSE = T)

This function implements MR Egger with correlated variants. Code  based on code from https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5506233/ Please cite this paper if you use the function. 

betaXG: SNP-exposure associations.

betaYG: SNP-outcome associations.

sebetaXG: Standard error of the SNP-exposure associations.

sebetaYG: Standard error of the SNP-outcome associations

rho: SNP correlation matrix

method: method for accounting for SNP correlations. Can be set to "GWLR" (generalized weighted linear regression, the default) or "LRwCd"  (linear regression command after weighting the data by a Cholesky decomposition)

FirstOrderSE: Use first or second order approximations of the standard error. Default is to use first order (i.e. SE = sebetaYG/betaXG)



## Contact 

If you want more information, you can email me at [benjamin.woolf@bristol.ac.uk](mailto:benjamin.woolf@bristol.ac.uk)