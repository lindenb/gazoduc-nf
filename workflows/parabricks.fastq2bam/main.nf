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
LIABILITY, WH
ETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.



*/

include { samplesheetToList                        } from 'plugin/nf-schema'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { MD5SUM                                   } from '../../modules/utils/md5sum'
include { FASTQC as FASTQC_RAW                     } from '../../modules/fastqc'
include { FASTQC as FASTQC_FILTERED                } from '../../modules/fastqc'
include { FASTP_PAIRED                             } from '../../modules/fastp/fastp_paired'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { BWA_INDEX                                } from '../../modules/gazoduc-nf/bwa/index'
include { PB_FQ2BAM                                } from '../../modules/parabricks/fq2bam'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { VCF_INPUT as KNOWN_INDELS_VCF_INPUT      } from '../../subworkflows/nf/vcf_input'

workflow {


versions = channel.empty()
multiqc = channel.empty()

  if(params.fasta==null) {
      exit(-1,"undefined --fasta");
      }
	

  if(params.samplesheet==null) {
      exit(-1,"undefined --samplesheet");
      }

  def metadata= [
      id: "pb_bam2fq"
      ]
  
  /**
   * read samplesheet
   */
  READ_SAMPLESHEET(
        metadata.plus([arg_name:"samplesheet"]),
        params.samplesheet
        )
  samplesheet_ch = READ_SAMPLESHEET.out.samplesheet
  /* check samplessheet */
  samplesheet_ch
    .filter{row-> isBlank(row.sample)}
    .subscribe{row->exit(-1,"sample missing in ${row}")}
   samplesheet_ch
    .map{row-> ["${row.sample}",1]}
    .groupTuple()
    .filter{_sn,a->a.size()>1}
    .subscribe{sn,_a->exit(-1,"duplicate sample ${sn}")}

  samplesheet_ch
    .filter{row-> isBlank(row.fastq_1) || !file("${row.fastq_1}").exists()}
    .subscribe{row->exit(-1,"fastq_1 missing in ${row}")}
  samplesheet_ch
    .filter{row-> isBlank(row.fastq_2) || !file("${row.fastq_2}").exists()}
    .subscribe{row->exit(-1,"fastq_2 missing in ${row}")}
  samplesheet_ch
    .filter{row-> "${row.fastq_1}"=="${row.fastq_2}"}
    .subscribe{row->exit(-1,"fastq_1==fastq_2 in ${row}")}
   samplesheet_ch
    .flatMap{row-> [file("${row.fastq_1}"),file("${row.fastq_2}")]}
    .map{f->["${f.toRealPath()}",1]}
    .groupTuple()
    .filter{_f,a->a.size()>1}
    .subscribe{f,_a->exit(-1,"duplicate fastq ${f}")}

  samplesheet_ch = samplesheet_ch.map{row->
    if(!isBlank(row.id)) return row;
    return row.plus(id:"${row.sample}");
    }
  
  samplesheet_ch
    .map{row-> ["${row.id}",1]}
    .groupTuple()
    .filter{_sn,a->a.size()>1}
    .subscribe{sn,_a->exit(-1,"duplicate id ${sn}")}

  paired_end_ch = samplesheet_ch
    .map{row->[
      row.findAll{k,_v->!k.matches("(fastq_1|fastq_2)")},
      file("${row.fastq_1}"),
      file("${row.fastq_2}")
      ]}
  
  paired_end_ch.count()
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

    if(parseBoolean(params.with_fastqc)) {
    FASTQC_FILTERED(
        paired_end_ch.flatMap{meta,R1,R2->[
          [meta.plus(id:"${meta.id}.R1"),R1],
          [meta.plus(id:"${meta.id}.R2"),R2]
          ]}
      )
    versions = versions.mix(FASTQC_FILTERED.out.versions)
    multiqc = multiqc.mix(FASTQC_FILTERED.out.zip)
    }
  }

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
		metadata.plus([
        with_bed: false,
        with_scatter : false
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
   *  KNWON INDELS
   *
   */
  if(!isBlank(params.known_indels_vcf)) {
      KNOWN_INDELS_VCF_INPUT(
        metadata.plus([
          arg_name : "known_indels_vcf",
          path: "${params.known_indels_vcf}",
          require_index : true,
          required : true,
          unique : true
          ])
        )
      versions = versions.mix(KNOWN_INDELS_VCF_INPUT.out.versions)
      known_indels_ch = KNOWN_INDELS_VCF_INPUT.out.vcf
        .toSortedList()
        .map{a->a[0]}
      }
    else
      {
      if(parseBoolean(params.with_bqsr)) {
        log.warn("--with_bqsr==true but --known_indels_vcf is not declared.");
        }

      known_indels_ch =  [[id:"known_indels"],[],[]]
      }

  /***************************************************
  *
  *  MAP FASTQS TO BAM USING PARABRICKS
  *
  */
  PB_FQ2BAM(
    PREPARE_ONE_REFERENCE.out.fasta,
    PREPARE_ONE_REFERENCE.out.fai,
    bwa_dir_ch,
    known_indels_ch,
    paired_end_ch
    )  
  versions = versions.mix(PB_FQ2BAM.out.versions)
  multiqc = multiqc.mix(PB_FQ2BAM.out.duplicate_metrics)
  bams_ch =  PB_FQ2BAM.out.bam

  MD5SUM(bams_ch.map{meta,bam,_bai->[meta,bam]})
  versions = versions.mix(MD5SUM.out.versions)

  MAKE_SAMPLESHEET(
      bams_ch
        .map{meta,bam,bai->"${meta.id}\t${meta.sample}\t${params.outdir}/${meta.sample}/${params.prefix}${bam.name}\t${params.outdir}/${meta.sample}/${params.prefix}${bai.name}"}
        .collect()
        .sort()
    )



	COMPILE_VERSIONS(versions.collect().map{t->t.sort()})

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[metadata,files.sort()]}
		)
}

process MAKE_SAMPLESHEET {
label "process_single"
tag "N=${L.size()}"
input:
    val(L)
output:
    path("*.tsv"),emit:samplesheet
script:
"""
echo -e "id\tsample\tbam\tbai" > samplesheet.tsv
cat << EOF |sort >> samplesheet.tsv
${L.join("\n")}
EOF
"""
}
