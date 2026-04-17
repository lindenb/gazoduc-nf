# fastannot


## Workflow

```mermaid

    graph TD
    accTitle: todo
    accDescr: todo

  VCF-->workflow;
  gnomad-->workflow;
  cadd-->workflow;
  workflow-->annot_vcf;
  annot_vcf-->vcf2table_html;
  annot_vcf-->vcf2table_txt;
  annot_vcf-->vcfstats;
  vcfstats-->multiqc;

```

This workflow annots of a VCF file.


## Parameters



### input/output

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--fasta` | true |  |  |
| `--prefix` |  | string |  |
| `--help` |  | boolean |  |
| `--outdir` |  |  |  |
| `--vcf` |  |  |  |


`--fasta` : **required**
    
fasta sequence

`--prefix` :  (string)
    
File prefix

`--help` :  (boolean)
    
help

`--outdir` : 
    
The output directory where the results will be saved.

`--vcf` : 
    
Input indexed VCF file




### Annotations

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--with_alphamissense` |  | boolean |  |
| `--with_cadd` |  | boolean |  |
| `--with_clinvar` |  | boolean |  |
| `--with_vep` |  | boolean |  |
| `--with_snpeff` |  | boolean |  |
| `--with_bcftools_csq` |  | boolean |  |
| `--with_filterso` |  | boolean |  |
| `--vcffilterso_args` |  | string |  |
| `--vcfgnomad_bcftools_args` |  | string |  |


`--with_alphamissense` :  (boolean)
    
Download alpha-missense ([https://github.com/google-deepmind/alphamissense](https://github.com/google-deepmind/alphamissense)) and insert the class and the value of the prediction.

`--with_cadd` :  (boolean)
    
Add CADD annotations

`--with_clinvar` :  (boolean)
    
Add CLINVAR annotations

`--with_vep` :  (boolean)
    
Add VEP annotations

`--with_snpeff` :  (boolean)
    
Add SNPEFF annotations

`--with_bcftools_csq` :  (boolean)
    
Add `bcftools csq` annotations

`--with_filterso` :  (boolean)
    
Apply `jvarkit vcffilterso`

`--vcffilterso_args` :  (string)
    
extra parameters for `jvarkit vcffilterso`. Default value `--filterout BAD_SO` keep the variants in the VCF but adds a FILTER.

`--vcfgnomad_bcftools_args` :  (string)
    
extra parameters for `bcftools` after invoking `jvarkit vcfgnomad`





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-04-17T16:04:45+02:00.
