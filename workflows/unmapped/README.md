# unmapped

find stuff in unmapped reads


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--fasta` | true |  |  |
| `--prefix` |  |  |  |
| `--outdir` |  |  |  |
| `--samplesheet` | true |  |  |
| `--acn_file` |  |  |  |
| `--with_spades` |  |  |  |
| `--with_multiqc` |  |  |  |


`--fasta` : **required** (path)
    
reference genome 

`--prefix` :  (string)
    
output file prefix

`--outdir` :  (path)
    
output directory

`--samplesheet` : **required** (path)
    
CSV file with `sample,bam`

`--acn_file` :  (path)
    
optional custom list of NCBI accession number used as known contanminantes

`--with_spades` :  (boolean)
    
apply spades (de novo assembly) to unmapped reads

`--with_multiqc` :  (boolean)
    
apply multiqc





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-23T16:39:37+02:00.
