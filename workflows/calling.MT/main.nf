/*

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
The MIT License (MIT)
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/

/**

this pipeline is mostly inspired from GATK MT worklfow https://github.com/broadinstitute/gatk/blob/master/scripts/mitochondria_m2_wdl/MitochondriaPipeline.wdl 

*/


include { samplesheetToList                        } from 'plugin/nf-schema'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { fasta2dict                               } from '../../modules/utils/functions.nf'
include { flatMapByIndex                           } from '../../modules/utils/functions.nf'
include { PRINT_READS as PRINT_MT_READS            } from '../../modules/gatk/printreads'
include { REVERT_SAM as REVERT_SAM_MT              } from '../../modules/gatk/revertsam'
include { SAM_TO_FASTQ                             } from '../../modules/gatk/sam2fastq'
include { WGET as WGET_GITHUB                      } from '../../modules/utils/wget'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_FA1     } from '../../modules/samtools/faidx'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_FA2     } from '../../modules/samtools/faidx'
include { SAMTOOLS_DICT  as SAMTOOLS_DICT_FA       } from '../../modules/samtools/dict'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_SHIFT   } from '../../modules/samtools/faidx'
include { SAMTOOLS_DICT  as SAMTOOLS_DICT_SHIFT    } from '../../modules/samtools/dict'
include { BCFTOOLS_STATS                           } from '../../modules/bcftools/stats'
include { BCFTOOLS_NORM                            } from '../../modules/bcftools/norm'
include { BCFTOOLS_CONTRAST                        } from '../../modules/bcftools/contrast'
include { BCFTOOLS_ANNOTATE                        } from '../../modules/bcftools/annotate'
include { BWA_INDEX                                } from '../../modules/gazoduc-nf/bwa/index'
include { BWA_MEM                                  } from '../../modules/bwa/mem'
include { MARK_DUPLICATES                          } from '../../modules/gatk/markduplicates'
include { SAMTOOLS_INDEX                           } from '../../modules/samtools/index'
include { MUTECT2                                  } from '../../modules/gatk/mutect2'
include { COLLECT_WGS_METRICS                      } from '../../modules/gatk/collectwgsmetrics'
include { LIFTOVER_VCF                             } from '../../modules/gatk/liftovervcf'
include { MERGE_VCFS as MERGE_VCFS1                } from '../../modules/gatk/mergevcfs'
include { BCFTOOLS_MERGE                           } from '../../modules/bcftools/merge3'
include { FILTER_MUTECT_CALLS                      } from '../../modules/gatk/filtermutectcalls'
include { MERGE_MUTECT_STATS                       } from '../../modules/gatk/mergemutectstats'
include { VARIANT_FILTRATION                       } from '../../modules/gatk/variantfiltration'
include { TABIX_BED  as TABIX_MASK_BED             } from '../../modules/tabix/bed'
include { LEFT_AND_TRIM_VARIANTS                   } from '../../modules/gatk/leftalignandtrimvariants'
include { HAPLOCHECK                               } from '../../modules/haplocheck'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'


include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'

workflow {


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}

	

  	def metadata = [
      id: "mitochrondrial",
      ]
	
	versions = channel.empty()
	multiqc = channel.empty()



  /**
   * read samplesheet
   */
  READ_SAMPLESHEET(
        metadata.plus([arg_name:"samplesheet"]),
        params.samplesheet
        )
  samplesheet_ch = READ_SAMPLESHEET.out.samplesheet
  /* check samplesheet */
 /* check samplesheet */
  samplesheet_ch
    .filter{row-> isBlank(row.sample)}
    .subscribe{row->exit(-1,"sample missing in ${row}")}
  samplesheet_ch
    .filter{row-> isBlank(row.bam)}
    .subscribe{row->exit(-1,"bam missing in ${row}")}

  samplesheet_ch = samplesheet_ch.map{row->
        if(!isBlank(row.id)) return row;
        return row.plus(id: "${row.sample}");
        }
     .map{row->
        if(!isBlank(row.bai)) return row;
        return row.plus(bai: "${row.bam}${row.bam.endsWith(".cram")?".crai":".bai"}");
        }
    .map{row->
        if(!isBlank(row.fasta)) return row;
        if(isBlank(params.fasta)) exit(-1,"no fasta defined for ${row} and no default fasta defined")
        return row.plus(fasta: "${params.fasta}");
        }
    .map{row->
        if(!isBlank(row.fai)) return row;
        return row.plus(fai: "${row.fasta}.fai");
        }
    .map{row->
        if(!isBlank(row.dict)) return row;
        return row.plus(dict: fasta2dict("${row.fasta}"));
        }
    .map{row->row.plus(fasta_id:row.fasta.md5())}

    samplesheet_ch
        .map{meta->[meta.id,meta.bam]}
        .groupTuple()
        .filter{_m,a->a.size()!=1}
        .subscribe{m,a->exit(-1,"multiple bam for id ${m}: ${a}")}

    samplesheet_ch
        .map{meta->[meta.bam,meta.id]}
        .groupTuple()
        .filter{_m,a->a.size()!=1}

    /** get mitochondrial name for each genome */
    fai_ch = samplesheet_ch
        .map{row->[[fasta_id:row.fasta_id],file("${row.fai}")]}
        .groupTuple()
        .map{meta,fais->[meta,fais[0]]}
        .splitCsv(header:false,sep:'\t')
        .filter{_meta,row->row[0].matches("(chr)?M(T)?")}
        .map{meta,row->[meta,row[0],(row[1] as int)]}
        
    samplesheet_ch = samplesheet_ch 
        .combine(fai_ch)
        .filter{row,meta2,_mt_name,_mt_len->row.fasta_id==meta2.fasta_id}
        .map{row,_meta2,mt_name,mt_len->row.plus(mito_name:mt_name,mito_len:mt_len)}



    bams_ch  = samplesheet_ch
        .map{row->[
        row.findAll{k,_v->!k.matches("(fasta|fai|dict|bam|bai)")},
        file("${row.bam}",checkIfExists:true),
        file("${row.bai}",checkIfExists:true),
        file("${row.fasta}"),
        file("${row.fai}"),
        file("${row.dict}")
        ]}

    dispatch1_ch = bams_ch.multiMap{meta,bam,bai,fasta,fai,dict->
        fasta: [[id:meta.fasta_id],fasta]
        fai  : [[id:meta.fasta_id],fai]
        dict : [[id:meta.fasta_id],dict]
        bam : [meta,bam,bai]
        }


    PRINT_MT_READS(
        dispatch1_ch.fasta,
        dispatch1_ch.fai,
        dispatch1_ch.dict,
        [[id:"no_bed"],[]],
        dispatch1_ch.bam
        )
    versions= versions.mix(PRINT_MT_READS.out.versions)

   REVERT_SAM_MT(PRINT_MT_READS.out.bam)
   versions= versions.mix(REVERT_SAM_MT.out.versions)


    SAM_TO_FASTQ(
        [[id:"nofasta"],[]],
        [[id:"nofai"],[]],
        [[id:"nodict"],[]],
        REVERT_SAM_MT.out.bams
            .flatMap{row->flatMapByIndex(row,1)}
            .map{meta,bam->[meta,bam,[]]}
        )
    versions= versions.mix(SAM_TO_FASTQ.out.versions)


    def base = "https://github.com/broadinstitute/gatk/raw/refs/heads/master/src/test/resources/large/mitochondria_references"
    WGET_GITHUB(
        channel.of(
                [filename:"blacklist_sites.hg38.chrM.bed",id:"blacklist"],
                //[filename:"blacklist_sites.hg38.chrM.shifted_by_8000_bases.bed"],
                [filename:"control_region_shifted.chrM.interval_list"],
                [filename:"non_control_region.chrM.interval_list"],
                [filename:"Homo_sapiens_assembly38.chrM.fasta",id:"hg38",shifted:false],
                [filename:"Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta",id:"hg38_shifted",shifted:true],
                [filename:"ShiftBack.chain",id:"liftover_chain"],
                )
            .map{meta->
                if(!isBlank(meta.id)) return meta;
                return meta.plus(id:"${meta.filename}");
                }
            .map{meta->meta.plus([url:"${base}/${meta.filename}",ucsc_name:"hg38"])}
        )
    versions= versions.mix(WGET_GITHUB.out.versions)


    fasta_ch = WGET_GITHUB.out.output
        .filter{meta,_f->meta.id=="hg38"}
        .toSortedList()
        .map{array->array[0]}



    /** index a first time to get chrMT name and length */
    SAMTOOLS_FAIDX_FA1(fasta_ch)
    versions= versions.mix(SAMTOOLS_FAIDX_FA1.out.versions)

    //update faidx with name and length
    fasta_ch = SAMTOOLS_FAIDX_FA1.out.fai
        .splitCsv(header:false,sep:'\t',limit:1)
        .map{meta,row->[meta,row[0],(row[1] as int)]}
        .combine(fasta_ch)
        .map{_meta1,name,len,meta2,fasta ->[ meta2.plus(mito_name:name,mito_len:len),fasta]}
        .toSortedList()
        .map{array->array[0]}
    



    //update faidx a second time now we have  name and length
    SAMTOOLS_FAIDX_FA2(fasta_ch)
    versions= versions.mix(SAMTOOLS_FAIDX_FA2.out.versions)
    faidx_ch = SAMTOOLS_FAIDX_FA2.out.fai
    SAMTOOLS_DICT_FA(fasta_ch)
    versions= versions.mix(SAMTOOLS_DICT_FA.out.versions)
    


    shifted_fasta = WGET_GITHUB.out.output
        .filter{meta,_f->meta.id=="hg38_shifted"}
        .toSortedList()
        .map{array->array[0]}
    
    SAMTOOLS_FAIDX_SHIFT(shifted_fasta)
    versions= versions.mix(SAMTOOLS_FAIDX_SHIFT.out.versions)
    SAMTOOLS_DICT_SHIFT(shifted_fasta)
    versions= versions.mix(SAMTOOLS_DICT_SHIFT.out.versions)
   
    /** INDEX ALL REFERENCES */
    BWA_INDEX( fasta_ch.mix(shifted_fasta))
    versions= versions.mix(BWA_INDEX.out.versions)

    /**
     *
     * MAP WITH BWA
     *
     */
    all_fasta_ch = fasta_ch.mix(shifted_fasta)
    all_fai_ch =  SAMTOOLS_FAIDX_FA2.out.fai.mix(SAMTOOLS_FAIDX_SHIFT.out.fai)
    all_dict_ch = SAMTOOLS_DICT_FA.out.dict.mix(SAMTOOLS_DICT_SHIFT.out.dict)

    dispatch_ch = all_fasta_ch
        .join( all_fai_ch )
        .join(all_dict_ch)
        .join(BWA_INDEX.out.bwa_index)
        .combine(SAM_TO_FASTQ.out.R1.join(SAM_TO_FASTQ.out.R2))
        .multiMap{meta1,fasta,fai,dict,bwa_index,meta2,R1,R2->
            fasta: [meta1,fasta]
            fai:   [meta1,fai]
            dict:   [meta1,dict]
            bwa_index : [meta1,bwa_index]
            fastqs: [meta2.plus([fasta_id:meta1.id,shifted: meta1.shifted]),R1,R2]
            }



    BWA_MEM(
        dispatch_ch.fasta,
        dispatch_ch.fai,
	    dispatch_ch.bwa_index,
        [[id:"nobed"],[]],
        dispatch_ch.fastqs
        )
    versions= versions.mix(BWA_MEM.out.versions)


    /**
     *
     * MARK DUPLICATES
     *
     */
    dispatch_ch = all_fasta_ch
            .join( all_fai_ch )
            .join(all_dict_ch)
            .combine(BWA_MEM.out.bam)
            .filter{meta1,_fasta,_fai,_dict,meta2,bam->meta1.id == meta2.fasta_id}
            .multiMap{meta1,fasta,fai,dict,meta2,bam->
                fasta: [meta1,fasta]
                fai:   [meta1,fai]
                dict:   [meta1,dict]
                bam: [meta2,[bam]]/* markdup wants array */
                }


    MARK_DUPLICATES(
        dispatch_ch.fasta,
        dispatch_ch.fai,
        dispatch_ch.dict,
        dispatch_ch.bam
        )
    versions= versions.mix(MARK_DUPLICATES.out.versions)
    multiqc = multiqc.mix(MARK_DUPLICATES.out.metrics)

    SAMTOOLS_INDEX(MARK_DUPLICATES.out.bam)
    versions= versions.mix(SAMTOOLS_INDEX.out.versions)



    // call in chrM:576-16024
    bams1_ch = SAMTOOLS_INDEX.out.bam
        .filter{meta,_bam,_bai->meta.shifted==false}
        .combine(WGET_GITHUB.out.output.filter{_meta,fn->fn.name.equals("non_control_region.chrM.interval_list")}.map{_meta,f->f})

    // call in chrM	8025	9144	+	.
    bams2_ch = SAMTOOLS_INDEX.out.bam
        .filter{meta,_bam,_bai->meta.shifted==true}
        .combine(WGET_GITHUB.out.output.filter{_meta,fn->fn.name.equals("control_region_shifted.chrM.interval_list")}.map{_meta,f->f})


    dispatch_ch = all_fasta_ch
            .join( all_fai_ch )
            .join(all_dict_ch)
            .combine(bams1_ch.mix(bams2_ch))
            .filter{meta1,_fasta,_fai,_dict,meta2,_bam,_bai,_interval_list->meta1.id == meta2.fasta_id}
            .multiMap{meta1,fasta,fai,dict,meta2,bam,bai,interval_list->
                fasta: [meta1,fasta]
                fai:   [meta1,fai]
                dict:   [meta1,dict]
                interval_list:   [meta1,interval_list]
                bam: [meta2,bam,bai]/* markdup wants array */
                }

/*
    READ_LENGTH(MARK_DUPLICATES.out.bam)
        SAMTOOLS_INDEX.out.bam
            .join(READ_LENGTH.out.splitText().map{meta,txt->[meta,(txt.trim()) as int]})
            .map{meta,bam,bai,len->[meta.plus(),bam,bai]}
*/


    /**
    why ? see https://gnomad.broadinstitute.org/news/2020-11-gnomad-v3-1-mitochondrial-dna-variants/

    > Samples with an estimated mtDNA copy number less than 50 were removed (N=6,505 samples) since 
    > they are prone to contamination and NUMT-derived false positive calls.
    > Mitochondrial copy number was calculated as 2*mean mitochondrial coverage/median genomic autosomal coverage (https://academic.oup.com/nargab/article/4/2/lqac034/6586827?login=true). 
    > Samples with a mitochondrial copy number greater than 500 were also removed (N=5,633 samples) 
    > because we observed that these samples are more likely to originate from cell lines, 
    > which contain higher numbers of cell culture related heteroplasmies likely due to somatic mutations 
    > and selection. DNA source information (i.e. blood, saliva, cell line) is not routinely available for samples in gnomAD.
    */
    COLLECT_WGS_METRICS(
        dispatch_ch.fasta,
        dispatch_ch.fai,
        dispatch_ch.dict,
        dispatch_ch.interval_list,
        dispatch_ch.bam     
        )
      versions= versions.mix(COLLECT_WGS_METRICS.out.versions)
      multiqc= multiqc.mix(COLLECT_WGS_METRICS.out.metrics)

    /*
    need whole genome coverage ..
    COLLECT_WGS_METRICS.out.metrics_table
        .filter{meta,_table->meta.shifted==false}
       .view()*/


    MUTECT2(
        dispatch_ch.fasta,
        dispatch_ch.fai,
        dispatch_ch.dict,
        dispatch_ch.interval_list,
        dispatch_ch.bam
        )
     versions= versions.mix(MUTECT2.out.versions)

    //MUTECT2.out.vcf.view()

    LIFTOVER_VCF(
        fasta_ch,
        SAMTOOLS_FAIDX_FA2.out.fai,
        SAMTOOLS_DICT_FA.out.dict,
        WGET_GITHUB.out.output.filter{meta,_f->meta.id=="liftover_chain"}.toSortedList().map{array->array[0]},
        MUTECT2.out.vcf.filter{meta,_v,_t->meta.shifted==true}
        )
    versions= versions.mix(LIFTOVER_VCF.out.versions)


    MERGE_MUTECT_STATS(
            MUTECT2.out.stats.map{meta,stats->[meta.findAll{k,_v->!k.matches("(fasta_id|shifted)")},stats]}
                .groupTuple()
                .map{meta,array->[meta,array.sort()]}
        )
    versions= versions.mix(MERGE_MUTECT_STATS.out.versions)

	MERGE_VCFS1(
		LIFTOVER_VCF.out.vcf.map{meta,vcf,tbi->[meta.findAll{k,_v->!k.matches("(fasta_id|shifted)")},vcf,tbi]}
			.join( MUTECT2.out.vcf
				.filter{meta,_v,_t->meta.shifted==false}
				.map{meta,vcf,tbi->[meta.findAll{k,_v->!k.matches("(fasta_id|shifted)")},vcf,tbi] }
			)
		.map{meta,vcf1,tbi1,vcf2,tbi2->[meta,[vcf1,tbi1,vcf2,tbi2]]}
		)
	versions= versions.mix(MERGE_VCFS1.out.versions)	

    distpatch_ch = MERGE_VCFS1.out.vcf
        .join(MERGE_MUTECT_STATS.out.stats)
        .multiMap{meta,vcf,tbi,stats->
            stats: [meta,stats]
            vcf: [meta,vcf,tbi]
        }



    FILTER_MUTECT_CALLS(
        fasta_ch,
        SAMTOOLS_FAIDX_FA2.out.fai,
        SAMTOOLS_DICT_FA.out.dict,
        distpatch_ch.stats,
        distpatch_ch.vcf
        )
    versions= versions.mix(FILTER_MUTECT_CALLS.out.versions)	

    TABIX_MASK_BED(WGET_GITHUB.out.output.filter{meta,_f->meta.id=="blacklist"}.toSortedList().map{array->array[0]})
    versions= versions.mix(TABIX_MASK_BED.out.versions)

    LEFT_AND_TRIM_VARIANTS(
        fasta_ch,
        SAMTOOLS_FAIDX_FA2.out.fai,
        SAMTOOLS_DICT_FA.out.dict,
        [[id:"nointerval"],[]],
	FILTER_MUTECT_CALLS.out.vcf
	)
    versions = versions.mix(LEFT_AND_TRIM_VARIANTS.out.versions)

    VARIANT_FILTRATION(
        fasta_ch,
        SAMTOOLS_FAIDX_FA2.out.fai,
        SAMTOOLS_DICT_FA.out.dict,
        [[id:"nointerval"],[]],
        TABIX_MASK_BED.out.bed,
        LEFT_AND_TRIM_VARIANTS.out.vcf
        )
    versions= versions.mix(VARIANT_FILTRATION.out.versions)

    /**
     * Run HAPLOCHECK
     */ 
    HAPLOCHECK(VARIANT_FILTRATION.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
    versions= versions.mix(HAPLOCHECK.out.versions)
    
    MERGE_HAPLOCHECK(
        HAPLOCHECK.out.txt
            .map{m,f->f}
            .collect()
	    	.map{a->[[id:"haplocheck"],a.sort()]}
            )
    versions = versions.mix(MERGE_HAPLOCHECK.out.versions)


    /**
     * Merge ALL VCFs
     */ 
	BCFTOOLS_MERGE(
		VARIANT_FILTRATION.out.vcf
            .flatMap{meta,vcf,tbi->[vcf,tbi]}
            .collect()
	    	.map{a->[[id:"mitochondria"],a.sort()]}
    	)
	versions= versions.mix(BCFTOOLS_MERGE.out.versions)	
    


    
    /**
     * Build a case/control file
     */ 
    cases_ch = VARIANT_FILTRATION.out.vcf
        .filter{meta,_vcf,_tbi->meta.status=="case"}
        .map{meta,_vcf,_tbi->meta.sample}
        .collectFile(name: 'cases.list', newLine: true, sort:true)
        .map{f->[[id:"cases"],f]}

    controls_ch = VARIANT_FILTRATION.out.vcf
        .filter{meta,_vcf,_tbi->meta.status=="control"}
        .map{meta,_vcf,_tbi->meta.sample}
        .collectFile(name: 'control.list', newLine: true, sort:true)
        .map{f->[[id:"controls"],f]}

    /**
     * Constrast will NOT work because many genotypes are not diallelic
     */
    if(parseBoolean(params.with_contrast)) {
        BCFTOOLS_ANNOTATE(
            BCFTOOLS_MERGE.out.vcf.map{meta,vcf,_tbi->[meta,vcf]}
            )
        versions = versions.mix(BCFTOOLS_ANNOTATE.out.versions)

        BCFTOOLS_NORM(
            fasta_ch,
            SAMTOOLS_FAIDX_FA2.out.fai,
            BCFTOOLS_ANNOTATE.out.vcf.mix(BCFTOOLS_ANNOTATE.out.bcf)
            )
        versions = versions.mix(BCFTOOLS_NORM.out.versions)

        BCFTOOLS_CONTRAST(
            cases_ch,
            controls_ch,
            BCFTOOLS_NORM.out.vcf
            )
        versions = versions.mix(BCFTOOLS_CONTRAST.out.versions)
        }

    /**
     * Run QC on VCF
     */
	if(parseBoolean(params.with_bcftools_stats)) {
		BCFTOOLS_STATS(
            fasta_ch,
            SAMTOOLS_FAIDX_FA2.out.fai,
            [[id:"nobed"],[]],
            [[id:"nogtf"],[]],
            [[id:"nosamples"],[]],
            VARIANT_FILTRATION.out.vcf.map{meta,vcf,tbi->[meta,[vcf,tbi]]}
            )
		versions = versions.mix(BCFTOOLS_STATS.out.versions)
		multiqc = multiqc.mix(BCFTOOLS_STATS.out.stats)
		}

    /**
     * MULTIQC
     */
    if(parseBoolean(params.with_multiqc)) {
        COMPILE_VERSIONS(versions.collect().map{t->t.sort()})
        MULTIQC(
            [[id:"noconfig"],[]],
            multiqc
                .map{_meta,f->f}
                .mix(COMPILE_VERSIONS.out.multiqc)
                .collect()
                .map{files->[metadata,files.sort()]}
            )
        }
	runOnComplete(workflow);
    }



process MERGE_HAPLOCHECK {
tag "${meta.id}"
label "process_single"
input:
        tuple val(meta),val(L)
output:
        tuple val(meta),path("*.tsv"),emit:output
        path("versions.yml"),emit:versions
script:
    def prefix=task.ext.prefix?:"${meta.id}"
"""
hostname 1>&2

cat << EOF > jeter.list
${L.join("\n")}
EOF

xargs -a jeter.list cat | tr -d '"' |\\
    sed 's/^Sample/#Sample/' |\\
    LC_ALL=C sort -t '\t' -k1,1 -T . |\\
    uniq > ${prefix?:""}.tsv

rm jeter.list
touch versions.yml
"""
}
