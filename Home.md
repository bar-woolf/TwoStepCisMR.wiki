# TwoStepCisMR: A novel method and R package for attenuating bias in cis-MR in the absence of uncorrelated variants

## Background 

Many biases in polygenic MR can be removed using multi-variable MR. However, because Cis-MR typically only involves a few correlated variants, this method cannot be used to attenuate any bias. Here we use the product of coefficients methods, instead, as a way of attenuating bias in a cis-MR setting, and provide an R function for implementing our proposal. Please see https://doi.org/10.1101/2022.06.13.22276262 for more details.

## Citation 
TwoStepCisMR: A novel method and R package for attenuating bias in cis-MR
Benjamin Woolf, Dipender Gill
medRxiv 2022.06.13.22276262; doi: https://doi.org/10.1101/2022.06.13.22276262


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

Library(TwoStepCisMR)

library(TwoSampleMR)

#IL-6R coordinates (chr37) :chr1:154,377,669-154,441,926. Then we take 300Kb from this gene. 

lower_limit = 154377669 - 300000

upper_limit = 154441926 + 300000

chr<-1

exp <- extract_instruments(  outcomes='ukb-d-30710_raw',  p1 = 5e-08,  clump = F,  p2 = 5e-08,  r2 = 0.001,  kb = 10000,  access_token = ieugwasr::check_access_token(),  force_server = FALSE)

#filtering to snps in the LIL6R gene and then clump

exp<-subset(exp,exp$chr.exposure==chr & exp$pos.exposure>=lower_limit& exp$pos.exposure<=upper_limit)

#filtering out snps that are not in the other data sets

il6R_diab<-extract_outcome_data(exp$SNP, 'finn-b-T2D',   proxies = F,  rsq = 0.8,  align_alleles = 1,  palindromes = 1,  maf_threshold = 0.3,  access_token = ieugwasr::check_access_token(),  splitsize = 10000,  proxy_splitsize = 500)

out<- extract_outcome_data(exp$SNP, cadgwas,   proxies = F,  rsq = 0.8,  align_alleles = 1,  palindromes = 1,  maf_threshold = 0.3,  access_token = ieugwasr::check_access_token(),  splitsize = 10000,  proxy_splitsize = 500)

exp<-exp[exp$SNP %in% il6R_diab$SNP ,]

exp<-exp[exp$SNP %in% out$SNP ,]

exp<-clump_data(exp,clump_r2 = 0.1,clump_kb =10000)

#get outcome data and harmonise 

out<- extract_outcome_data(exp$SNP, cadgwas,   proxies = F,  rsq = 0.8,  align_alleles = 1,  palindromes = 1,  maf_threshold = 0.3,  access_token = ieugwasr::check_access_token(),  splitsize = 10000,  proxy_splitsize = 500)

crude<-harmonise_data(exp, out, action = 2)

#snp confounder association  

il6R_diab<-extract_outcome_data(exp$SNP, 'finn-b-T2D',   proxies = F,  rsq = 0.8,  align_alleles = 1,  palindromes = 1,  maf_threshold = 0.3,  access_token = ieugwasr::check_access_token(),  splitsize = 10000,  proxy_splitsize = 500)

il6R_diab<-harmonise_data(exp, il6R_diab, action = 2)

#mediator outcome analysis 

diab <- extract_instruments(  outcomes='finn-b-T2D',  p1 = 5e-08,  clump = TRUE,  p2 = 5e-08,  r2 = 0.001,  kb = 10000,   access_token = ieugwasr::check_access_token(),  force_server = FALSE)

diab_out<- extract_outcome_data(diab$SNP, cadgwas,   proxies = T,  rsq = 0.8,  align_alleles = 1,  palindromes = 1,  maf_threshold = 0.3,  access_token = ieugwasr::check_access_token(),  splitsize = 10000,  proxy_splitsize = 500)

diab_harm<- harmonise_data(diab, diab_out, action = 2)

diab_out <- mr(diab_harm, method_list=c("mr_ivw","mr_egger_regression","mr_weighted_median", "mr_weighted_mode"))

diab_out<-merge(diab_out,mr_heterogeneity(diab_harm), by=c("id.outcome", "method", "id.exposure", "outcome","exposure") , all=TRUE )

#becuase there is evidence of pleiotropy we used WM


#estimate back door path

adj<-crude

adj_bsse<-adj

for (i in crude$SNP){

a<-TSCMR(Bgo=crude$beta.outcome[crude$SNP==i], SEgo=crude$se.outcome[crude$SNP==i],Bgc=il6R_diab$beta.outcome[il6R_diab$SNP==i], SEgc=il6R_diab$se.outcome[il6R_diab$SNP==i],Bco=diab_out$b[diab_out$method=="Weighted median"], SEco=diab_out$se[diab_out$method=="Weighted median"])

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

100*adj_out$b[adj_out$method=="Inverse variance weighted"]/crude_out$b[crude_out$method=="Inverse variance weighted"]
  
#Crude SE

crude_out$se[crude_out$method=="Inverse variance weighted"]

#Error prop SE

adj_out$se[adj_out$method=="Inverse variance weighted"]

#boostrap SE

adjbsse_out$se[adj_out$method=="Inverse variance weighted"]

#example taken from https://doi.org/10.1101/2022.06.13.22276262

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

  EPSE<- (SEgo^2 + ((Bgc*Bco)^2)*(  (SEgc/Bgc)^2 + (SEco/Bco)^2    )   )^0.5
  
  out<-as.data.frame(1)

  out$Bgo<-Bgo2

  out$BSSE<-BSSE

  out$EPSE<-EPSE

  out<-out[,-1]

  return(out)

}

## Contact 

If you want more information, you can email me at [benjamin.woolf@bristol.ac.uk](mailto:benjamin.woolf@bristol.ac.uk)