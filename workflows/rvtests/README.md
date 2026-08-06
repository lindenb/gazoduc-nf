# rvtests

Burden test using rvtest


## Parameters



### Input/Output

| Name | Required |Type | Help |
|======|==========|=====|======|



`--with_stats` :  (boolean)
    
generate stats

`--with_qqman` :  (boolean)
    
generate QQ plots + manhattan

`--with_multiqc` :  (boolean)
    
generate multiqc

`--sliding_windows` :  (string)
    
Sliding windows. A pair of integers window_size,window_shift

`--select_bed` :  (path)
    
custom user bed chrom/start/end/id

`--rvtests_args` :  (string)
    
parameters for rvtests

`--min_variant_per_rvtest` :  (int)
    
min. number of variants per entity (gene...) to run a rvtest 

`--max_variant_per_rvtest` :  (int)
    
max. number of variants per entity (gene...) to run a rvtest 




## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-08-05T11:54:57+02:00.
