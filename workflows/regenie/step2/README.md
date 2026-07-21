# regenie_step2

apply [regenie](https://rgcgithub.github.io/regenie/) to a vcf file.


## Parameters

`--fasta` : **required** (path)
    
Reference genome fasta file

`--prefix` :  (string)
    
output file prefix

`--outdir` :  (path)
    
output directory

`--covariates` : **required** (path)
    
MDS file produced by plink

`--step1_loco` : **required** (path)
    
loco file produced by regenie step1

`--with_functional_annotations` :  (boolean)
    
when this is false functional annotation (missense, anonymous, etc, won't be used 

`--custom_annotation2mask` :  (path)
    
custom tab delimited file mapping functional annot . Mapping annotation to mask(s) : `ANNOTATION(tab)SCORE[0-1](tab)MASK_NAME1(,MASK_NAME2,...)*` . for functional annotation . See the main.nf for an example

`--sliding_windows` :  (string)
    
sliding window size: ([window_size,window_shift])+ 

`--with_circos` :  (boolean)
    
Make CIRCOS circular plot

`--vcf` :  (path)
    
Input VCF processed by the `wgselect` workflow.

`--with_vcf_stats` :  (boolean)
    



## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-21T17:45:29+02:00.
