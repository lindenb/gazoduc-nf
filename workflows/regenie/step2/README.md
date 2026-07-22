# regenie_step2

apply [regenie](https://rgcgithub.github.io/regenie/) from a vcf file.

It takes as input a VCF, annotated with gnomad, cadd, snpeff.


The following tools produce a file for regenie cwith the following header:
 
"CONTIG","POS","ID","GENE","ANNOTATION","SCORE","CADD","FREQ","SINGLETON"

The tool `jvarkit/regeniefunctionalannot` extract the annotations out of SNPEFF annotations an assign one or more mask to each variant. 
The tool `jvarkit/regeniebedannotannot` extract the annotations overlaping with the bed of the option `--select_bed` an assign one or more mask to each variant. 
The tool `jvarkit/regenieslidingannot` extract the annotatations using sliding windows using the option `--sliding_windows`. 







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
    
custom tab delimited file mapping functional annot . Mapping annotation to mask(s) : `ANNOTATION(tab)SCORE[0-1](tab)MASK_NAME1(,MASK_NAME2,...)*` . for functional annotation . For example:3_prime_UTR_truncation   0.5    UTR,UTR3
3_prime_UTR_variant  0.1    UTR,UTR3
5_prime_UTR_premature_start_codon_gain_variant   0.2    UTR,UTR5
5_prime_UTR_truncation   0.5    UTR,UTR5
5_prime_UTR_variant  0.2    UTR,UTR5
bidirectional_gene_fusion    1.0    .
conservative_inframe_deletion    0.1    protein_altering
conservative_inframe_insertion   0.3    protein_altering
disruptive_inframe_deletion  0.2    protein_altering
disruptive_inframe_insertion     0.2    protein_altering
downstream_gene_variant  0.1    downstream,updownstream
exon_loss_variant    1.0    protein_altering
exon_loss_variant    1.0    protein_altering
frameshift_variant   0.4    .
gene_fusion  0.9    protein_altering
initiator_codon_variant 0.5 protein_altering
intergenic_region    0.001  .
intragenic_variant   0.01   .
intron_variant   0.05   intronic
missense_variant     0.9    protein_altering
non_coding_transcript_exon_variant   0.1    non_coding
non_coding_transcript_variant    0.1    non_coding
splice_acceptor_variant  0.5    protein_altering,splice
splice_donor_variant     0.5    protein_altering,splice
splice_region_variant    0.5    protein_altering,splice
start_lost   0.6    protein_altering
start_retained_variant  0.1 synonymous
stop_gained  0.9    protein_altering
stop_lost    0.6    protein_altering
stop_retained_variant    0.2    synonymous
synonymous_variant   0.1    synonymous
upstream_gene_variant    0.1    upstream,updownstream
```


`--sliding_windows` :  (string)
    
sliding window size: ([window_size,window_shift])+ 

`--with_circos` :  (boolean)
    
Make CIRCOS circular plot

`--vcf` :  (path)
    
Input VCF processed by the `wgselect` workflow. Multiple VCF (one file per contig) can be provided using the paths in a file with the suffix '.list'. VCF should be annotated with `SNPEFF`, CADD, gnomad

`--gtf` :  (path)
    
GTF tabix indexed. The GTF is used by `regeniefunctionalannot` to tell wether a variant fall in the first intron of a transcript

`--select_bed` :  (path)
    
 custom user bed chrom/start/end/annotation/gene_name[/score] used by jvarkit/regeniebedannot. BED records with different column annotation should not overlap . Score is an optional column with a number between 0 and 1

`--with_vcf_stats` :  (boolean)
    



## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request

This documentation was generated on : 2026-07-22T09:48:31+02:00.
