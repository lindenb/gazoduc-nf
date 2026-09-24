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
include { READ_SAMPLESHEET                       } from '../../subworkflows/nf/read_samplesheet'


workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    
    metadata= [id:"remap"]


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
    

    READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			"${params.samplesheet}"
			)
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

    bams_ch = READ_SAMPLESHEET.out.samplesheet
        .map{row->
            if(isBlank(row.bam)) exit(-1,"undefined bam in ${row}");
            if(isBlank(row.fasta)) {
                row = row.plus(fasta:"${params.fasta}")
                if(isBlank(row.fai)) {
                row = row.plus(fasta:"${row.fasta}.fai")
                }
                }
            row
            }
  
    
    dispatch1_ch = bams_ch.branch{row->
        no_sample: isBlank(row.sample)
        with_sample: true
        }

    SAMTOOLS_SAMPLES(
        [[id:"no_fasta"],[]],
        dispatch1_ch.no_sample
            .map{meta->file(meta.bam)}
            .collect()
            .map{f->[[id:"bams"],f.sort()]}
        )
    versions = versions.mix(SAMTOOLS_SAMPLES.out.versions)

    rows_ch = SAMTOOLS_SAMPLES.out.samplesheet
        .splitCsv(sep:'\t',header:false)
        .map{row->[row[1],row[2]]}
        .join( dispatch1_ch.no_sample.map{meta->["${file(meta.bam).toRealPath()}",meta]})
        .map{full_path,name,meta->meta.plus([id:name,sample:name])}
        .mix(dispatch1_ch.with_sample)

    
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

    runOnComplete(workflow);
    }



