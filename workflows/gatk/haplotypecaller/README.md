# 


## Parameters



### 

| Name | Required |Type | Help |
|======|==========|=====|======|
| `--method` |  |  |  |
| `--with_split_bed` |  |  |  |
| `--hapcaller_bed_cluster_args` |  |  |  |
| `--combine_gvcf_bed_cluster_args` |  |  |  |
| `--bed` |  |  |  |
| `--makewindows_args` |  |  |  |
| `--make_batch_size` |  |  |  |
| `--with_genomicdb` |  |  |  |
| `--with_qc` |  |  |  |
| `--with_multiqc` |  |  |  |


`--method` :  (string)
    

                
 **make** 
use parallel make. Call the GVCFs using a parallel make


                

`--with_split_bed` :  (boolean)
    
Split the input bed file using bedtools makewindows, otherwise, use the bed as-is

`--hapcaller_bed_cluster_args` :  (string)
    
after the initial bed file has been split into small fragment using makewindows, group the fragments using jvarkit bedcluster. Think about a BED for exome, you don't want to call all small intervals but rather batch of (say) 1Mb. Not that the bed itself will be later re-clutserised with `--combine_gvcf_bed_cluster_args` to combine gvcfs by bed. So the first BED should contain many small records.

`--combine_gvcf_bed_cluster_args` : 
    
if this parameters is blank then the value of `--hapcaller_bed_cluster_args` is used

`--bed` :  (string)
    
call region for this bed. If unspecified, use the whole genome. The special string **exome**  will use a GTF file to build a BED with the exonic data only

`--makewindows_args` :  (string)
    
split input the bed (or the genome ) using bedtools makewindows `args`

`--make_batch_size` :  (int)
    
when using 'make' strategy, it's the number of bam files called with gatk via `make -j $(make_batch_size)`

`--with_genomicdb` :  (boolean)
    
Using genomicdb import instead of gatk combinegvcs

`--with_qc` : 
    
make QC for output VCF

`--with_multiqc` : 
    
run multiqc at the end





## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-09-04T09:23:38+02:00.
