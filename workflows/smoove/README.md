# smoove

find SV with smoove


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--fasta` | true |  |  |
| `--prefix` |  |  |  |
| `--outdir` |  |  |  |
| `--samplesheet` | true |  |  |
| `--with_annotation` |  |  |  |
| `--gff3` |  |  |  |


`--fasta` : **required** (path)
    
reference genome 

`--prefix` :  (string)
    
output file prefix

`--outdir` :  (path)
    
output directory

`--samplesheet` : **required** (path)
    
CSV file with `sample,bam`

`--with_annotation` :  (boolean)
    
run smoove annotate 

`--gff3` :  (path)
    
GFF3 file for annotation





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-23T16:19:41+02:00.
