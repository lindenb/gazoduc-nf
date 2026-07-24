# wgselect

Filter VCF file for common, low quality variants





## Parameters



### input/output

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--fasta` | true |  |  |
| `--prefix` |  |  |  |
| `--outdir` |  |  |  |
| `--vcf` |  |  |  |


`--fasta` : **required** (path)
    
fasta reference genome

`--prefix` :  (string)
    
output file prefix

`--outdir` :  (path)
    
output directory

`--vcf` :  (path)
    
path to the rawk vcf file. Must be tabix indexed. If the path ends with '.list' it is considered as a list of paths (one vcf path per chromosome)




### Filtering

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--with_alphamissense` |  | boolean |  |
| `--alphamissense_treshold` |  | double |  |
| `--n_variants` |  | int |  |
| `--group_by_contig` |  | boolean |  |
| `--soacn` |  | string |  |
| `--with_stats` |  | boolean |  |
| `--filter1` |  | string |  |
| `--with_encode_blacklist` |  | boolean |  |
| `--with_lcr` |  | boolean |  |
| `--with_panmask` |  |  |  |
| `--filterjdk_code` |  | boolean |  |
| `--with_contrast` |  |  |  |
| `--with_multiqc` |  |  |  |


`--with_alphamissense` :  (boolean)
    
Add alphamissense annotation

`--alphamissense_treshold` :  (double)
    
Discard variant where alphamissense score is lower than 'x'.

`--n_variants` :  (int)
    
number of variants to process for each call of WGSELECT.

`--group_by_contig` :  (boolean)
    
Group output per contig

`--soacn` :  (string)
    
if not blank, use jvarkit/filterso to filter the variant with those sequence ontology terms. Use `--soacn="" ` to disable consequence filtering.

`--with_stats` :  (boolean)
    
if true, compute statistics about the VCF

`--filter1` :  (string)
    
extra arguments in bcftools when getting the variants in the region

`--with_encode_blacklist` :  (boolean)
    
filter out variants in ENCODE blacklist BED 

`--with_lcr` :  (boolean)
    
filter out variants in LOW Complexity regions 

`--with_panmask` :  (boolean)
    
filter out variants in Panmask. Panmask provides a list of hard regions for short-read variant calling against the human genome GRCh38

`--filterjdk_code` :  (boolean)
    
option custom script for `jvarkit/vcffilterjdk`.

`--with_contrast` :  (boolean)
    
flatten the vcf, run bcftools contrast and qqplot+manhattan

`--with_multiqc` :  (boolean)
    
fat the end, run multiqc





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-24T15:19:32+02:00.
