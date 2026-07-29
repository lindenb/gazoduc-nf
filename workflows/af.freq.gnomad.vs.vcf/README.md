# af.freq.gnomad.vcf.vcf

compare alleles frequencies of a vcf vs gnomad


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--genes` |  |  |  |
| `--bed` |  |  |  |
| `--sample2pop` |  |  |  |
| `--max_af` |  |  |  |
| `--left_align` |  |  |  |
| `--with_multiqc` |  |  |  |
| `--feature_type` |  |  |  |


`--genes` :  (path)
    
file containing the gene name (eg. "SCN5A") you want to display

`--bed` :  (path)
    
a specific file containing the interval you wanna display. if the filename ends with '.list' , it is interpreted as a list of path to the bed files

`--sample2pop` :  (path)
    
tab delimited sample-name/population-name. no header. Otherwise, use all the samples in the user VCF.

`--max_af` :  (double)
    
Max AF to display

`--left_align` :  (boolean)
    
Left align variant. Fasta must be the same for all VCFs

`--with_multiqc` :  (boolean)
    
Run multiqc

`--feature_type` :  (string)
    
when building the region of a gene, what feature should I extract from a GTF ? (exon|gene|transcript)





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-29T17:37:04+02:00.
