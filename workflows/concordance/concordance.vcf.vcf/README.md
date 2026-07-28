# concordance.vcf.vcf

concordance of VCF vs VCF


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--truth_vcf` |  |  |  |
| `--call_vcf` |  |  |  |
| `--bed_cluster_size` |  |  |  |
| `--bed` |  |  |  |
| `--max_af` |  |  |  |


`--truth_vcf` :  (path)
    
list of VCFs used as the truth vcf. One vcf per line.

`--call_vcf` :  (path)
    
list of VCFs used as the call vcf. One vcf per line.

`--bed_cluster_size` :  (string)
    
--size value for jvarkit/bedcluster when parallelizing by bed

`--bed` :  (path)
    
restrict analysis to this bed file

`--max_af` :  (double)
    
 max AF in gnomad





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-28T12:27:02+02:00.
