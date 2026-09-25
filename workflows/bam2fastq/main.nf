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

/**

Takes a mapped set of BAM or CRAM files and remap them on a new reference

*/


include { runOnComplete                          } from '../../modules/utils/functions.nf'
include { isBlank                                } from '../../modules/utils/functions.nf'
include { parseBoolean                           } from '../../modules/utils/functions.nf'
include { removeCommonSuffixes                   } from '../../modules/utils/functions.nf'
include { READ_SAMPLESHEET                       } from '../../subworkflows/nf/read_samplesheet'
include { SAMTOOLS_SAMPLES                       } from '../../modules/samtools/samples'
include { BAM_TO_FASTQ as BAM2FASTQ              } from '../../modules/samtools/bam2fastq'
include { SAM_TO_FASTQ                           } from '../../modules/gatk/sam2fastq'
include { PB_BAM2FQ                              } from '../../modules/parabricks/bam2fq'
include { MD5SUM                                 } from '../../modules/utils/md5sum'
include { FASTQC                                 } from '../../modules/fastqc'
include { COMPILE_VERSIONS                       } from '../../modules/versions/main.nf'
include { MULTIQC                                } from '../../modules/multiqc'

workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    to_md5sum = channel.empty()
    samplesheet_out_ch = channel.empty()
    to_fastqc = channel.empty()
    metadata= [id:"remap"]
    


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
    

    fasta_ch= channel.empty()
    if(!isBlank(params.fasta)) {
	fasta_ch = channel.fromPath("${params.fasta}")
		.map{f->file("${f}")}
		.map{f->[[id:"${f.baseName}"],f]}
	}

    READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			"${params.samplesheet}"
			)
	versions = versions.mix(READ_SAMPLESHEET.out.versions)



    bams_ch = READ_SAMPLESHEET.out.samplesheet

	
    bams_ch.filter{row->isBlank(row.bam)}
		.subscribe{row-> exit(-1,"undefined bam in ${row}")}

     /* add index for bam */
     bams_ch = bams_ch.map{row->
	if(!isBlank(row.bai)) return row;
	if(row.bam.endsWith(".cram")) return row.plus("bai":"${row.bam}.crai");
	return row.plus("bai":"${row.bam}.bai");
	}


      /**  append default FASTA sequence */
      dispatch1_ch = bams_ch.branch{row->
        no_fasta: isBlank(row.fasta)
        with_fasta: true
        }

     bams_ch = dispatch1_ch.no_fasta
		.combine(fasta_ch.ifEmpty([[id:"no_fasta"],""]))
		.map{row,_meta1,fasta->row.plus(fasta:"${fasta}")}
		.mix(dispatch1_ch.with_fasta)
	
     /* fasta is required for CRAM */
     bams_ch.filter{row->!row.bam.endsWith(".bam")  && isBlank("${row.fasta}")}
		.subscribe{row-> exit(-1,"undefined fasta in ${row}")}


      /**  append default FAI sequence */
      bams_ch = bams_ch.map{meta->
		if(!isBlank(meta.fai)) return meta;
		if(isBlank(meta.fasta)) return meta;
		return meta.plus(fai:"${meta.fasta}.fai");
		}
      /**  append default DICT file */
      bams_ch = bams_ch.map{meta->
		if(!isBlank(meta.dict)) return meta;
		if(isBlank(meta.fasta)) return meta;
		def f=file("${meta.fasta}");
		return meta.plus(dict:"${f.toRealPath().getParent()}/${f.getSimpleName()}.dict");
		}

    bed_ch= channel.of(file("NO_BED"))
    if(!isBlank(params.bed)) {
	bed_ch = channel.fromPath("${params.bed}")
	}

     bams_ch = bams_ch.combine(bed_ch)
		.map{row,bed->
		if(!isBlank(row.bed) || bed.name=="NO_BED") return row;
		return row.plus(bed:"${bed}");
		}




  
    
    dispatch1_ch = bams_ch.branch{row->
        no_sample: isBlank(row.sample)
        with_sample: true
        }

    
	
    SAMTOOLS_SAMPLES(
        [[id:"no_fasta"],[]],
        dispatch1_ch.no_sample
            .map{meta->file("${meta.bam}")}
            .collect()
            .map{f->[[id:"bams"],f.sort()]}
        )
    versions = versions.mix(SAMTOOLS_SAMPLES.out.versions)

    bams_ch = SAMTOOLS_SAMPLES.out.samplesheet
	.map{_meta,f->f}
        .splitCsv(sep:'\t',header:false)
        .map{row->[row[1],row[0]]}
        .join( dispatch1_ch.no_sample.map{meta->["${file(meta.bam).toRealPath()}",meta]})
        .map{_full_path,name,meta->meta.plus([id:name,sample:name])}
        .mix(dispatch1_ch.with_sample)
	.map{row->
		if(!isBlank(row.id)) return row;
		return row.plus(id:"${row.sample}")
		}


    bams_ch
        .map{meta->[meta.id,meta.bam]}
        .groupTuple()
        .filter{_m,a->a.size()!=1}
        .subscribe{m,a->exit(-1,"multiple bam for id ${m}: ${a}")}

    bams_ch
        .map{meta->[meta.bam,meta.id]}
        .groupTuple()
        .filter{_m,a->a.size()!=1}
        .subscribe{m,a->exit(-1,"multiple id for same bam ${m}: ${a}")}


    if(params.method!="samtools") {
        bams_ch.filter{meta->!isBlank(meta.bed)}
            .subscribe{row->exit(-1,"${row} contains a bed: ${row.bed} . Method must be 'samtools'")}
        }


 /* ============================================================================================
     *
     * SAMTOOLS
     *
     */
    if(params.method=="samtools") {
        dispatch1_ch = bams_ch.multiMap{row->
            fasta: [[id:"ref"],(isBlank(row.fasta)?([]):file("${row.fasta}"))]
            fai: [[id:"ref"],(isBlank(row.fai)?([]):file("${row.fai}"))]
            bed: [[id:"bed"],(isBlank(row.bed)?([]):file("${row.dict}"))]
            bam:  [row.findAll{k,_v->!k.matches("(bam|bai|fasta|fai|dict|bed)")},file("${row.bam}"),file("${row.bai}")]
            }


        BAM2FASTQ(
            dispatch1_ch.fasta,
            dispatch1_ch.fai,
            dispatch1_ch.bed,
            dispatch1_ch.bam
            )
        versions = versions.mix(BAM2FASTQ.out.versions)

        to_md5sum = to_md5sum
            .mix(BAM2FASTQ.out.R1)
            .mix(BAM2FASTQ.out.R2)
            .mix(BAM2FASTQ.out.singleton)
            .mix(BAM2FASTQ.out.other)

        to_fastqc = to_fastqc
            .mix(BAM2FASTQ.out.R1)
            .mix(BAM2FASTQ.out.R2)
            .mix(BAM2FASTQ.out.singleton)
            .mix(BAM2FASTQ.out.other)


        samplesheet_out_ch = samplesheet_out_ch.mix(
            BAM2FASTQ.out.R1
                .join(BAM2FASTQ.out.R2)
                .map{meta,R1,R2->"${meta.id}\t${meta.sample}\t${params.outdir}/${meta.sample}/${params.prefix}${R1.name}\t${params.outdir}/${meta.sample}/${params.prefix}${R2.name}"}
            )

        }
    /* ============================================================================================
     *
     * GATK/PICARD
     *
     */
    else if(params.method=="gatk" ||params.method=="picard") {
        dispatch1_ch = bams_ch.multiMap{row->
            fasta: [[id:"ref"], file("${row.fasta}",checkIfExists:true)]
            fai: [[id:"ref"] , file("${row.fai}",checkIfExists:true)]
            dict: [[id:"ref"], file("${row.dict}",checkIfExists:true)]
            bam:  [row.findAll{k,_v->!k.matches("(bam|bai|fasta|fai|dict|bed)")},file("${row.bam}"),file("${row.bai}")]
            }

        
        SAM_TO_FASTQ(
            dispatch1_ch.fasta,
            dispatch1_ch.fai,
            dispatch1_ch.dict,
            dispatch1_ch.bam
            )
        versions = versions.mix(SAM_TO_FASTQ.out.versions)

         to_md5sum = to_md5sum
            .mix(SAM_TO_FASTQ.out.R1)
            .mix(SAM_TO_FASTQ.out.R2)
            .mix(SAM_TO_FASTQ.out.unpaired)
            .mix(SAM_TO_FASTQ.out.single)

        to_fastqc = to_fastqc
            .mix(SAM_TO_FASTQ.out.R1)
            .mix(SAM_TO_FASTQ.out.R2)
            .mix(SAM_TO_FASTQ.out.unpaired)
            .mix(SAM_TO_FASTQ.out.single)

        samplesheet_out_ch = samplesheet_out_ch.mix(
            SAM_TO_FASTQ.out.R1
                .join(SAM_TO_FASTQ.out.R2)
                .map{meta,R1,R2->"${meta.id}\t${meta.sample}\t${params.outdir}/${meta.sample}/${params.prefix}${R1.name}\t${params.outdir}/${meta.sample}/${params.prefix}${R2.name}"}
            )
        }
    /* ============================================================================================
     *
     * PARABRICKS
     *
     */
    else if(params.method=="parabricks" ||params.method=="pb") {

        dispatch1_ch = bams_ch.multiMap{row->
            fasta: [[id:"ref"], file("${row.fasta}",checkIfExists:true)]
            fai: [[id:"ref"] , file("${row.fai}",checkIfExists:true)]
            bam:  [
                    row.findAll{k,_v->!k.matches("(bam|bai|fasta|fai|dict|bed)")},
                    file("${row.bam}",checkIfExists:true)
                    ]
            }
        
        PB_BAM2FQ( 
            dispatch1_ch.fasta,
            dispatch1_ch.fai,
            dispatch1_ch.bam
            )
        versions = versions.mix(PB_BAM2FQ.out.versions)
        to_md5sum = to_md5sum
            .mix(PB_BAM2FQ.out.R1)
            .mix(PB_BAM2FQ.out.R2)
            .mix(PB_BAM2FQ.out.orphanR1)
            .mix(PB_BAM2FQ.out.orphanR2)
        
        to_fastqc = to_fastqc
            .mix(PB_BAM2FQ.out.R1)
            .mix(PB_BAM2FQ.out.R2)
            .mix(PB_BAM2FQ.out.orphanR1)
            .mix(PB_BAM2FQ.out.orphanR2)

        samplesheet_out_ch = samplesheet_out_ch.mix(
            PB_BAM2FQ.out.R1
                .join(PB_BAM2FQ.out.R2)
                .map{meta,R1,R2->"${meta.id}\t${meta.sample}\t${params.outdir}/${meta.sample}/${params.prefix}${R1.name}\t${params.outdir}/${meta.sample}/${params.prefix}${R2.name}"}
            )

        }
    else
        {
        exit(-1,"undefined --method  ${params.method}")
        }

    if(parseBoolean(params.with_md5)) {
        MD5SUM(to_md5sum)
        versions = versions.mix(MD5SUM.out.versions)
        }
    
    if(parseBoolean(params.with_fastqc)) {
        FASTQC(to_fastqc.map{meta,f->[meta.plus([id:"${removeCommonSuffixes(f.name)}",main_id:"${meta.id}"]),f]})
        versions = versions.mix(FASTQC.out.versions)
        multiqc = multiqc.mix(FASTQC.out.zip.flatMap{_meta,f->f}.map{f->[[id:"${f.name}"],f]})
        }

    MAKE_SAMPLESHEET(samplesheet_out_ch.collect().sort())


    if(parseBoolean(params.with_multiqc)) {
		COMPILE_VERSIONS(versions.collect())
		
		MULTIQC(
			[[id:"noconfig"],[]] ,
			multiqc
				.map{_meta,f->f}
				.mix(COMPILE_VERSIONS.out.multiqc)
				.collect()
				.map{files->[metadata,files.sort()]}
			)
		}

/*
    
    dispatch2_ch = rows_ch.branch{row->
        no_bed: isBlank(row.bed) && !isBlank("${params.bed}")
        with_bed: true
        }
    
    dispatch3_ch = dispatch2_ch.no_bed
        .map{row->  [id:"${row.dict.md5()}",file("${row.dict}")]
            bed: [id:"${row.dict.md5()}",file("${params.bed}")]
            }


    dispatch3_ch = dispatch2_ch.no_bed
            .map{row->[id:"${row.dict.md5()}",file("${row.dict}")]}
            .unique()
            .combine(channel.of(file("${params.bed}")))
            .multiMap{meta1,dict,bed
                dict: [meta1,dict]
                bed: [meta1,bed]
            }

    JVARKIT_BED_RENAME_CONTIGS(
        dispatch3_ch.dict,
        dispatch3_ch.bed
        )
    versions = versions.mix(JVARKIT_BED_RENAME_CONTIGS.out.versions)

    JVARKIT_BED_RENAME_CONTIGS.out.bed
        .combine(rows_ch)
        .filter{meta,_bed,row->meta.id == "${row.dict.md5()}"}
        .map{_meta,bed,row->row.plus(bed:"${bed}")}
        .mix(dispatch2_ch.with_bed)


    rows_ch = rows_ch.map{row->
        [id:"${row.id}",sample:"${row.sample}"],
        file("${row.bam}"),
        file("${row.bai}"),
        file("${row.fasta}"),
        file("${row.fai}"),
        file("${row.dict}"),
        (isBlank(row.bed) && isBlank("${params.bed}")?([]):file("${row.bed}") )
        }
    if(!isBlank(params.bed)) {
        BAM2FASTQ(ch1.map{meta,bam,bai,fasta,fai,_dict,bed->[meta,bam,bai,fasta,fai,bed]})
            versions = versions.mix(BAM2FASTQ.out.versions)
            paired = paired.mix(BAM2FASTQ.out.fastq.map{meta,R1,R2,_R0,_rS->[meta,R1,R2]})
            single = single
                .mix(BAM2FASTQ.out.fastq.map{meta,_R1,_R2,R0,_RS->[meta,R0]})
                .mix(BAM2FASTQ.out.fastq.map{meta,_R1,_R2,_R0,RS->[meta,RS]})
        versions = versions.mix(BAM2FASTQ.out.versions)
        }
*/
    runOnComplete(workflow);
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
echo -e "id\tsample\tfastq_1\tfastq_2" > samplesheet.tsv
cat << EOF |sort >> samplesheet.tsv
${L.join("\n")}
EOF
"""
}
