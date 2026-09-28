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
include { fasta2dict                             } from '../../modules/utils/functions.nf'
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
    to_repair = channel.empty()
    metadata= [id:"remap"]
   


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
    

    /** 
    * READ SAMPLESHEET
    */
    READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			"${params.samplesheet}"
			)
	versions = versions.mix(READ_SAMPLESHEET.out.versions)



    bams_ch = READ_SAMPLESHEET.out.samplesheet

	/* check BAM defined */
    bams_ch.filter{row->isBlank(row.bam)}
		.subscribe{row-> exit(-1,"undefined bam in ${row}")}

     /* add index for bam */
     bams_ch = bams_ch.map{row->
        if(!isBlank(row.bai)) return row;
        if(row.bam.endsWith(".cram")) return row.plus("bai":"${row.bam}.crai");
        return row.plus("bai":"${row.bam}.bai");
        }



      /**  append default FASTA sequence */
    if(isBlank(params.fasta)) {
        bams_ch
            .filter{row->isBlank(row.fasta)}
            .subscribe{row->exit(-1,"no default fasta defined and bam has no fasta: ${row}")}
        }
    else
        {
        bams_ch = bams_ch.map{row->
            if(!isBlank(row.fasta)) return row;
            return row.plus("fasta":"${params.fasta}");
            }
        }
     bams_ch = bams_ch.map{row->
            if(!isBlank(row.fai)) return row;
            return row.plus("fai":"${row.fasta}.fai");
            }
    bams_ch = bams_ch.map{row->
            if(!isBlank(row.dict)) return row;
            return row.plus("dict":fasta2dict("${row.fasta}"));
            }

      bams_ch
            .filter{row->isBlank(row.fasta) && row.bam.endsWith(".cram")}
            .subscribe{row->exit(-1,"fasta required for CRAM file in ${row}")}


    /**  append default BED sequence */
    if(!isBlank(params.bed)) {
	    bams_ch = bams_ch.map{row->
            if(!isBlank(row.bed)) return row;
            return row.plus("bed":"${params.bed}");
            }
        }  
    
    dispatch1_ch = bams_ch.branch{row->
        no_sample: isBlank(row.sample)
        with_sample: true
        }

    /**  append SAMPLE NAME if missing */
	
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
            fasta: [[id:"fasta"],(isBlank(row.fasta)?([]):file("${row.fasta}",checkIfExists:true))]
            fai: [[id:"fai"],(isBlank(row.fasta)?([]):file("${row.fai}",checkIfExists:true))]
            bed: [[id:"bed"],(isBlank(row.bed)?([]):file("${row.bed}",checkIfExists:true))]
            bam:  [row.findAll{k,_v->!k.matches("(bam|bai|fasta|fai|dict|bed)")},file("${row.bam}",checkIfExists:true),file("${row.bai}",checkIfExists:true)]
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

        to_repair = to_repair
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
            fasta: [[id:"ref"] , (isBlank(row.fasta)?([]) : file("${row.fasta}",checkIfExists:true))]
            fai:   [[id:"fai"] , (isBlank(row.fasta)?([]) : file("${row.fai}",checkIfExists:true))]
            dict:  [[id:"dict"], (isBlank(row.fasta)?([]) : file("${row.dict}",checkIfExists:true))]
            bam:  [row.findAll{k,_v->!k.matches("(bam|bai|fasta|fai|dict|bed)")},file("${row.bam}",checkIfExists:true), file("${row.bai}", checkIfExists:true) ]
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
        
        to_repair = to_repair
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

    /** CONVERT SINGLETONS TO PAIRED  */
    if(parseBoolean(params.with_repair_singletons)) {
        REPAIR_SINGLE_END(
            to_repair
                .groupTuple()
                .map{meta,files->[meta,files.sort()]}
            )
        versions = versions.mix(REPAIR_SINGLE_END.out.versions)

        samplesheet_out_ch = samplesheet_out_ch.mix(
            REPAIR_SINGLE_END.out.fastq
                .map{meta,R1,R2->"${meta.id}_rescue\t${meta.sample}\t${params.outdir}/${meta.sample}/${params.prefix}${R1.name}\t${params.outdir}/${meta.sample}/${params.prefix}${R2.name}"}
            )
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

process REPAIR_SINGLE_END {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
input:
    tuple val(meta),path(single_fastqs)
output:
    tuple val(meta),path("*.rescue.R1.fastq.gz"),path("*.rescue.R2.fastq.gz"),optional:true,emit:fastq
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
mkdir -p TMP
cat ${single_fastqs.join(" ")} > TMP/jeter.rescue.R1.fastq.gz

if test \$(gunzip -c < TMP/jeter.rescue.R1.fastq.gz | wc -l) -gt 0
then

    gunzip -c TMP/jeter.rescue.R1.fastq.gz |\\
        awk '(NR%4==1 || NR%4==3) {print;next;} (NR%4==2) {print "NNNNN";next;} (NR%4==0) {print ("#####");next;}' |\\
        gzip --best > TMP/jeter.rescue.R2.fastq.gz

    mv -v  TMP/jeter.rescue.R1.fastq.gz "${prefix}.rescue.R1.fastq.gz"
    mv -v  TMP/jeter.rescue.R2.fastq.gz "${prefix}.rescue.R2.fastq.gz"

fi

cat << VERSION_EOF >versions.yml
${task.process}:
    gzip : \$( gzip --version |awk '(NR==1)' )
VERSION_EOF
"""
stub:
"""
    touch versions.yml
"""
}
