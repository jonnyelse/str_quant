# str_quant

`str_quant` is a DNAnexus applet for the UK Biobank Research Analysis Platform (RAP) designed to perform genome-wide association studies (GWAS) between Short Tandem Repeats (STRs) and quantitative phenotypes. The applet extracts STR genotypes from an indexed VCF, performs allele recoding where required, models multi-allelic STRs using linear regression, and produces chromosome-level association statistics.

This repository contains the implementation used for the quantitative STR association analyses described in my PhD thesis. 

---

## Overview

The applet performs chromosome-level association testing between STR loci and quantitative traits.

For each analysed chromosome it:

1. extracts STR genotypes from an indexed VCF;
2. trims unused alternate alleles;
3. optionally changes the reference allele for selected loci;
4. converts genotypes into per-allele dosage counts;
5. removes monomorphic loci;
6. groups rare alleles according to a user-defined minimum allele count;
7. fits covariate-adjusted linear regression models;
8. combines results into a single output file.

The workflow was developed for large-scale STR GWAS within the UK Biobank Research Analysis Platform.

---

## Statistical model

Each STR locus is analysed independently using linear regression with the quantitative phenotype as the response variable.

For biallelic STRs, genotype is represented as the dosage of the alternate allele.

For multi-allelic STRs, each alternate allele is represented by a separate dosage variable, allowing multiple alleles to be modelled simultaneously within a single regression model (jiang et al, 2020). Covariates supplied in the phenotype file.

Alleles with counts below the specified minimum allele count threshold are automatically merged prior to regression to improve statistical stability while retaining information from rare alleles.


---

## Inputs

| Name             | Type    | Required | Description                                                                                                |
| ---------------- | ------- | -------- | ---------------------------------------------------------------------------------------------------------- |
| `vcf_file`       | file    | Yes      | Input bgzipped STR VCF.                                                                                    |
| `vcf_file_index` | file    | Yes      | Index for the VCF (for example `.csi`).                                                                    |
| `chr`            | string  | Yes      | Chromosome to analyse (for example `chr1`).                                                                |
| `min_ac`         | integer | Yes      | Minimum allele count threshold used when grouping rare alleles.                                            |
| `covar_pheno`    | file    | Yes      | Tab-delimited phenotype and covariate file containing sample identifiers, phenotype values and covariates. |
| `recode_ref`     | file    | Yes      | Reference allele recoding table specifying loci where an alternative reference allele should be used.      |
| `output_folder`  | string  | No       | DNAnexus output folder.                                                                                    |
| `project`        | string  | No       | Optional DNAnexus project override.                                                                        |

The phenotype file should contain one row per sample, with sample identifiers matching those in the input VCF.

---

## Choice of reference allele

The supplied `recode_ref` file allows the regression reference allele to be changed for selected STR loci.

Where specified, the reference allele is replaced (typically with the most common observed allele), and all sample genotypes are recoded accordingly before association testing.



---

## Outputs

| Name             | Type | Description                                              |
| ---------------- | ---- | -------------------------------------------------------- |
| `merged_results` | file | Combined regression results for the analysed chromosome. |

The output file contains:

* STR locus identifier
* analysed alleles
* regression coefficients (betas)
* standard errors
* t statistics
* p values
* smallest allele p value
* number of analysed samples

---

## Dependencies

The applet requires:

* bcftools
* tabix
* R
* R packages:

  * dplyr
  * stringr
  * ellipsis
  * data.table
  * reshape2
  * brglm2



---

## Example DNAnexus usage

```bash
dx run str_quant \
    -i vcf_file=str_genotypes.vcf.gz \
    -i vcf_file_index=str_genotypes.vcf.gz.csi \
    -i chr=chr1 \
    -i min_ac=5 \
    -i covar_pheno=phenotypes.tsv \
    -i recode_ref=most_common_alleles.tsv \
    -i output_folder=/project/results/
```

---

## Reproducibility

This repository contains the exact implementation used to generate the quantitative STR association results presented in my PhD thesis. The implementation has been preserved to document the computational workflow used during the study.

---

## Author

Jonny Else


