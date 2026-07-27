# vcfmerge

merge a list of vcf files


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--fasta` |  |  |  |
| `--outdir` |  |  |  |
| `--prefix` |  |  |  |
| `--vcf` |  |  |  |
| `--cluster_size` |  |  |  |
| `--bed` |  |  |  |
| `--gtf` |  |  |  |
| `--concat_by_contigs` |  |  |  |
| `--cpus_per_merge` |  |  |  |
| `--sites_only` |  |  |  |
| `--merge_options` |  |  |  |
| `--with_stats` |  |  |  |
| `--with_multiqc` |  |  |  |


`--fasta` : 
    
Reference fasta genome

`--outdir` : 
    
output directory

`--prefix` : 
    
output file prefix

`--vcf` : 
    
file with the '.list' suffix containing the vcf to index.

`--cluster_size` : 
    
split the input bed file by window of size 'x'

`--bed` :  (path)
    
merge the VCF in that area. If the name is just 'exome', the exome will be extracted from a GTF file.

`--gtf` :  (path)
    
GTF file when genes positions need to be extracted

`--concat_by_contigs` :  (boolean)
    
`--cpus_per_merge` :  (int)
    
number of cpus per bcftools merge

`--sites_only` :  (boolean)
    
produces site-only vcf

`--merge_options` :  (string)
    
options for bcftools merge eg. `--missing-to-ref`

`--with_stats` :  (boolean)
    
run basic statistics on the vcf

`--with_multiqc` :  (boolean)
    
run  multiqc at the end 





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-27T17:18:53+02:00.
