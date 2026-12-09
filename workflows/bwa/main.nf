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
nextflow.enable.dsl=2



include { samplesheetToList                        } from 'plugin/nf-schema'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { MD5SUM                                   } from '../../modules/utils/md5sum'
include { FASTQC as FASTQC_RAW                     } from '../../modules/fastqc'
include { FASTQC as FASTQC_FILTERED                } from '../../modules/fastqc'
include { FASTP_PAIRED                             } from '../../modules/fastp/fastp_paired'
include { FASTP_SINGLE                             } from '../../modules/fastp/fastp_single'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { BWA_INDEX                                } from '../../modules/gazoduc-nf/bwa/index'
include { BWA_MEM                                  } from '../../modules/bwa/mem'
include { SAMTOOLS_MERGE                           } from '../../modules/samtools/merge'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX1        } from '../../modules/samtools/index'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { VCF_INPUT as KNOWN_INDELS_VCF_INPUT      } from '../../subworkflows/nf/vcf_input'
include { MARK_DUPLICATES                          } from '../../modules/gatk/markduplicates'
include { BQSR                                     } from '../../subworkflows/gatk/bqsr'
include { SAMBAMBA_MARKDUP                         } from '../../modules/sambamba/markdup'
include { SAMTOOLS_MARKDUPLICATES                  } from '../../subworkflows/samtools/markdup'
include { BAM_TO_CRAM                              } from '../../modules/samtools/bam2cram'
include { BAM_QC                                   } from '../../subworkflows/bamqc'
include { SEQKIT_SPLIT                             } from '../../subworkflows/seqkit/split'

workflow {


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}

	

  	def metadata = [
      id: "bwa",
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
  samplesheet_ch
    .filter{row-> isBlank(row.sample)}
    .subscribe{row->exit(-1,"sample missing in ${row}")}
  

  samplesheet_ch = samplesheet_ch.map{row->
    if(!isBlank(row.id)) return row;
    return row.plus(id: "${row.sample}."+"${row.fastq_1?:""}.${row.fastq_2?:""}".md5());
    }
  
  samplesheet_ch
    .map{row->["${row.id}",1]}
    .groupTuple()
    .filter{_sn,a->a.size()>1}
    .subscribe{sn,_a->exit(-1,"duplicate id ${sn}")}
	 
  samplesheet_dispatch_ch = samplesheet_ch.branch{row->
	single_end : !isBlank(row.fastq_1) && isBlank(row.fastq_2)
	paired_end:  !isBlank(row.fastq_1) && !isBlank(row.fastq_2)
	other: true
  	}

  samplesheet_dispatch_ch.other
		.subscribe{row->exit(-1,"bad input check fastq_1 and fastq_2 in : ${row}")}

  samplesheet_dispatch_ch.paired_end
    .filter{row-> isBlank(row.fastq_1) || !file("${row.fastq_1}").exists()}
    .subscribe{row->exit(-1,"fastq_1 missing in ${row}")}
  samplesheet_dispatch_ch.paired_end
    .filter{row-> isBlank(row.fastq_2) || !file("${row.fastq_2}").exists()}
    .subscribe{row->exit(-1,"fastq_2 missing in ${row}")}
  samplesheet_dispatch_ch.paired_end
    .filter{row-> "${row.fastq_1}"=="${row.fastq_2}"}
    .subscribe{row->exit(-1,"fastq_1==fastq_2 in ${row}")}


  samplesheet_dispatch_ch.single_end
   	 	.filter{row-> isBlank(row.fastq_1) || !file("${row.fastq_1}").exists()}
		.subscribe{row->exit(-1,"fastq_1 missing in ${row}")}



  samplesheet_dispatch_ch.paired_end
    .flatMap{row-> [file("${row.fastq_1}"),file("${row.fastq_2}")]}
	.mix( samplesheet_dispatch_ch.single_end.map{row->file("${row.fastq_1}")})
    .map{f->["${f.toRealPath()}",1]}
    .groupTuple()
    .filter{_f,a->a.size()>1}
    .subscribe{f,_a->exit(-1,"duplicate fastq ${f}")}

  

  paired_end_ch = samplesheet_dispatch_ch.paired_end
    .map{row->[
      row.findAll{k,_v->!k.matches("(fastq_1|fastq_2)")},
      file("${row.fastq_1}"),
      file("${row.fastq_2}")
      ]}
  
   single_end_ch = samplesheet_dispatch_ch.single_end
    .map{row->[
      row.findAll{k,_v->!k.matches("(fastq_1|fastq_2)")},
      file("${row.fastq_1}")
      ]}

  paired_end_ch
  	.mix(single_end_ch)
	.count()
    .filter{c->c<1L}
    .subscribe{_f,_a->exit(-1,"stylesheet is empty")}
  
  /** 
   * GENERATE RAW FASTQC
   */
  if(parseBoolean(params.with_fastqc)) {
    FASTQC_RAW(
        paired_end_ch.flatMap{meta,R1,R2->[
          [meta.plus(id:"${meta.id}.R1"),R1],
          [meta.plus(id:"${meta.id}.R2"),R2]
          ]}
		.mix(single_end_ch.map{meta,R0->[meta.plus(id:"${meta.id}.R0"),R0]})
      )
    versions = versions.mix(FASTQC_RAW.out.versions)
    multiqc = multiqc.mix(FASTQC_RAW.out.zip)
    }
  /** 
   * apply fastp
   */
  if(parseBoolean(params.with_fastp)) {
    FASTP_PAIRED(paired_end_ch)
    versions = versions.mix(FASTP_PAIRED.out.versions)
    multiqc = multiqc.mix(FASTP_PAIRED.out.json)
    paired_end_ch = FASTP_PAIRED.out.fastq

	FASTP_SINGLE(single_end_ch)
    versions = versions.mix(FASTP_SINGLE.out.versions)
    multiqc = multiqc.mix(FASTP_SINGLE.out.json)
    single_end_ch = FASTP_SINGLE.out.fastq


    if(parseBoolean(params.with_fastqc)) {
		FASTQC_FILTERED(
			paired_end_ch.flatMap{meta,R1,R2->[
			[meta.plus(id:"${meta.id}.R1"),R1],
			[meta.plus(id:"${meta.id}.R2"),R2]
			]}
			.mix(single_end_ch.map{meta,R0->[meta.plus(id:"${meta.id}.R0"),R0]})
		)
		versions = versions.mix(FASTQC_FILTERED.out.versions)
		multiqc = multiqc.mix(FASTQC_FILTERED.out.zip)
		}
  }

  /***************************************************
   *
   *  SPLIT_FASTQ using seqkkit ?
   *
   */
  if(!isBlank(params.seqkit_split_args)) {
	SEQKIT_SPLIT(
		metadata,
		paired_end_ch,
		single_end_ch
		)
	versions = versions.mix(SEQKIT_SPLIT.out.versions)
	multiqc = multiqc.mix(SEQKIT_SPLIT.out.multiqc)
	paired_end_ch = SEQKIT_SPLIT.out.paired_end
	single_end_ch = SEQKIT_SPLIT.out.single_end
	
	paired_end_ch.mix(single_end_ch)
		.count()
		.filter{c->c<1}
		.subscribe{_c->exit(-1,"no read to map after seqkit/split.")}
  	}

  
  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
        PREPARE_ONE_REFERENCE(
                metadata.plus([
				with_bed: false,
				with_scatter : true,
				with_complement: false
				]),        
			channel.fromPath("${params.fasta}")
					.map{f->[[id:"${f.baseName}"],f]}
        	)
        versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
	
  /***************************************************
   *
   *  Index FASTA For BWA
   *
   */
  if(!isBlank(params.bwa_index_directory)) {
    bwa_dir_ch = [[id:"bwaindex"],file("${params.bwa_index_directory}")];
    }
  else
    {
    BWA_INDEX(PREPARE_ONE_REFERENCE.out.fasta)
    versions = versions.mix(BWA_INDEX.out.versions)
    bwa_dir_ch = BWA_INDEX.out.bwa_index
    }

  /***************************************************
   *
   *  BED OF INTEREST
   *
   */
	if(isBlank(params.roi_bed)) {
		roi_bed = channel.of([[id:"nobed"],[]])
		bed_for_qc= PREPARE_ONE_REFERENCE.out.scatter_bed
	} else {
		roi_bed =  channel.of([[id:"roi_bed"],file("${params.roi_bed}",checkIfExists:true)])
		bed_for_qc = roi_bed
	}

  /***************************************************
   *
   *  MAP PAIRS AND SINGLE
   *
   */
	dispatch_ch = paired_end_ch
		.mix(single_end_ch.map{meta,R1->[meta,R1,[]]})
		.combine(roi_bed)
		.multiMap{meta1,R1,R2,meta2,bed->
			bed:[meta2,bed]
			fastq : [meta1,R1,R2]
		}
	

/*	dispatch_ch.fastq.count()
		.filter{c->c<1L}
		.subscribe{c->exit(-1,"no fastq to map ?! N=${c}")}
*/

	BWA_MEM(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		bwa_dir_ch,
		dispatch_ch.bed,
 	    	dispatch_ch.fastq
		)
	versions = versions.mix(BWA_MEM.out.versions)


   bams_ch = BWA_MEM.out.bam
		.map{meta,bam->["${meta.sample}",[meta,bam] ]}
		.groupTuple()
		.map{sample,array->[sample,array.sort()]}
		.map{sample,array->[array[0][0].plus(id:"${sample}"),array.collect{A->A[1]}.sort()]}            




  /***************************************************
   *
   * MARK DUPLICATES
   *
   */
	if(params.markdup_method.matches("(gatk|picard)")) {
		MARK_DUPLICATES(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			bams_ch
			)
		versions = versions.mix(MARK_DUPLICATES.out.versions)
		bams_ch = MARK_DUPLICATES.out.bam
		}
	else if(params.markdup_method.matches("(none|sambamba|samtools)")) {
		dispatch_ch= bams_ch.branch{_meta,bam_array->
				needmerge: bam_array.size() > 1
				one: true
				}
		
		SAMTOOLS_MERGE(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			dispatch_ch.needmerge
			)
		versions = versions.mix(SAMTOOLS_MERGE.out.versions)
            

		bams_ch =  SAMTOOLS_MERGE.out.bam
				.mix(dispatch_ch.one)
		versions = versions.mix(SAMTOOLS_MERGE.out.versions)

		if(params.markdup_method=="sambamba") {
			SAMBAMBA_MARKDUP(bams_ch)
			versions = versions.mix(SAMBAMBA_MARKDUP.out.versions)
			bams_ch = SAMBAMBA_MARKDUP.out.bam
			}
		else if(params.markdup_method=="samtools") {
			SAMTOOLS_MARKDUPLICATES(
				metadata,
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				bams_ch
				)
			versions = versions.mix(SAMTOOLS_MARKDUPLICATES.out.versions)
			multiqc = multiqc.mix(SAMTOOLS_MARKDUPLICATES.out.multiqc)
			bams_ch = SAMTOOLS_MARKDUPLICATES.out.bams
			}
		else if(params.markdup_method=="none") {
			//nothing
			}
		else
			{
			exit(-1,"unexpected mardup method")
			}
		}
	else
		{
		exit(-1,"bad mardup method")
		}


  /***************************************************
   *
   *  BQSR
   *
   */	
	if(parseBoolean(params.with_bqsr)) {
		if(isBlank(params.known_sites)) {
			exit(-1,"defined --with_bqsr but --known_sites==null");
			}
		KNOWN_INDELS_VCF_INPUT([
			path: params.known_sites,
			args_name: "known_sites",
			require_index : true,
			required: true,
			unique : true
			])
		versions = versions.mix(KNOWN_INDELS_VCF_INPUT.out.versions)

		BQSR(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			KNOWN_INDELS_VCF_INPUT.out.vcf,
			bams_ch
			)
		versions = versions.mix(BQSR.out.versions)
		multiqc = multiqc.mix(BQSR.out.multiqc)
		}
  /***************************************************
   *
   * QC
   *
   */
	bam_bai_ch = channel.empty()
	def any_qc = (
			parseBoolean(params.with_mosdepth) || 
			parseBoolean(params.with_samtools_stats) || 
			parseBoolean(params.with_samtools_idxstats) ||
			parseBoolean(params.with_samtools_flagstats) ||
			parseBoolean(params.with_collect_metrics) ||
			parseBoolean(params.with_depth_outliers) ||
			parseBoolean(params.with_wgs_coverage_plotter)
			);
	if(any_qc) {
		SAMTOOLS_INDEX1(bams_ch)
		versions = versions.mix(SAMTOOLS_INDEX1.out.versions)
		bam_bai_ch= SAMTOOLS_INDEX1.out.bam
		}

	if(any_qc) {
		BAM_QC(
			metadata.plus(
				with_mosdepth: parseBoolean(params.with_mosdepth),
				with_samtools_stats: parseBoolean(params.with_samtools_stats),
				with_samtools_idxstats: parseBoolean(params.with_samtools_idxstats),
				with_samtools_flagstats: parseBoolean(params.with_samtools_flagstats),
				with_collect_metrics: parseBoolean(params.with_collect_metrics),
				with_depth_outliers: parseBoolean(params.with_depth_outliers),
				with_wgs_coverage_plotter : parseBoolean(params.with_wgs_coverage_plotter)
				),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			bed_for_qc,
			bam_bai_ch
			)
		versions = versions.mix(BAM_QC.out.versions)
		multiqc = multiqc.mix(BAM_QC.out.multiqc)
		}


	BAM_TO_CRAM(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		bams_ch
		)
	versions = versions.mix(BAM_TO_CRAM.out.versions)
	bam_bai_ch = BAM_TO_CRAM.out.cram

	
	  MAKE_SAMPLESHEET(
		bam_bai_ch
			.map{meta,bam,bai->"${meta.id},${meta.sample},${params.outdir}/${meta.sample}/${params.prefix}${bam.name},${params.outdir}/${meta.sample}/${params.prefix}${bai.name},${meta.sex?:""},${meta.father_id?:""},${meta.mother_id?:""}"}
			.collect()
			.sort()
		)



	COMPILE_VERSIONS(versions.collect().map{t->t.sort()})
	
	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc
			.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[metadata,files.sort()]}
		)
	
	runOnComplete(workflow);

    }







process MAKE_SAMPLESHEET {
tag "N=${L.size()}"
input:
	val(L)
output:
	path("samplesheet.csv"),emit:samplesheet
	path("versions.yml"),emit:versions
script:
"""

echo 'id,sample,bam,bai,sex,father_id,mother_id' > jeter.csv
cat << EOF >> jeter.csv
${L.join("\n")}
EOF

mv jeter.csv samplesheet.csv

touch versions.yml
"""
}
