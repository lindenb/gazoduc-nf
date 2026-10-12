
/*

THIS FILE WAS GENERATED DO NOT EDIT !!!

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



include { runOnComplete;dumpParams                 } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { ENCODE_BLACKLIST                         } from '../../modules/encode/blacklist' 
include { BEDTOOLS_SUBTRACT                        } from '../../modules/bedtools/subtract' 
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect' 
include { HAPLOTYPECALLER                          } from '../../subworkflows/gatk/haplotypecaller'
include { JVARKIT_VCFFILTERJDK                     } from '../../modules/jvarkit/vcffilterjdk'
include { BCFTOOLS_INDEX                           } from '../../modules/bcftools/index'
include { MERGE_VCFS                               } from '../../modules/gatk/mergevcfs'
include { VCF_INPUT as GNOMAD_INPUT                } from '../../subworkflows/nf/vcf_input'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'



workflow {


	def metadata = [id:"ultrares"]
	versions = channel.empty()
	multiqc  = channel.empty()
    bams_ch = channel.empty()
    references_ch = channel.empty()

	if(params.fasta==null) {
			exit(-1,"undefined --fasta");
			}
	
    if(params.jvarkit_filter==null) {
			exit(-1,"undefined --jvarkit_filter");
			}


  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus([
				with_bed:true,
				with_scatter:true,
				with_complement:true
				]),
			channel.of(params.fasta).map{f->file(f)}.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)


	/***************************************************
	*
	*  MAKE BED
	*
	*/
	if(params.bed==null) {
		bed_ch = PREPARE_ONE_REFERENCE.out.scatter_bed
		}
	else
		{
		BEDTOOLS_INTERSECT(
			PREPARE_ONE_REFERENCE.out.fai,
			channel.of(params.bed)
				.map{bed->file(bed)}
				.map{bed->[[id:bed.baseName],bed]}
				.combine(PREPARE_ONE_REFERENCE.out.scatter_bed)
				.map{meta1,bed1,meta2,bed2->[meta1,bed1,bed2]}
			)
		versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)
		bed_ch = BEDTOOLS_INTERSECT.out.bed
		}


		/***************************************************
		*
		* Download encode black list
		*
		*/
		ENCODE_BLACKLIST(PREPARE_ONE_REFERENCE.out.dict)
		versions = versions.mix(ENCODE_BLACKLIST.out.versions)
		BEDTOOLS_SUBTRACT(bed_ch.combine(ENCODE_BLACKLIST.out.bed).map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]})
		versions = versions.mix(BEDTOOLS_SUBTRACT.out.versions)
		bed_ch = BEDTOOLS_SUBTRACT.out.bed.first()


		
        /***************************************************
        *
        *  LOCATE GNOMAD
        *
        */
        GNOMAD_INPUT(
        metadata.plus([
            arg_name : "gnomad",
            path: params.gnomad,
            require_index : true,
            required : true,
            unique : true
            ])
            )
        versions = versions.mix(GNOMAD_INPUT.out.versions)
 

	/** READ BAMS */
	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        )
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		READ_SAMPLESHEET.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)

	all_references = META_TO_BAMS.out.bams
		.flatMap{_meta,_bam,_bai,fasta,fai,dict->[fasta,fai,dict]}
		.map{f->[f.name,f]}
		.groupTuple()
		.map{_name,files->files.sort()[0]}
		.collect()
		.map{htsfiles->[[id:"all_references"],htsfiles.sort()]}


    jvarkit_filter = [[id:"jvarkit_filter"],file(params.jvarkit_filter)]


  	def parser = new groovy.json.JsonSlurper()
    updates = channel.topic('model_updates')
    limit = updates.until { path -> 
		log.info(path.text);
		def js = parser.parseText(path.text)
		log.info(""+js);
		return js.bam_idx >= js.n_bams;
		}

	MAKE_JSON(
		bed_ch,
		META_TO_BAMS.out.bams
		.map{meta,bam,_bai,fasta,_fai,_dict->[meta,"${meta.id}\t${meta.status}\t${bam.toRealPath().toString()}\t${fasta.toRealPath().toString()}"]}
		.toSortedList { a, b -> 
			def i = (a[0].status=="case"?0:1)  - (b[0].status=="case"?0:1)
			if(i!=0) return i;
			a[0].id <=> b[0].id
			}
		.map{C->[metadata,C.collect{t->t[1]}]}
		
		)
	GATK_HAPCALLER(updates, limit)

    GATK_HAPCALLER.out.last().view()
    }

process MAKE_JSON {
executor "local"
input:
	tuple val(meta1),path(bed)
	tuple val(meta ),val(rows)
output:
	path("*.json"), topic: 'model_updates'
script:
	def prefix="${meta.id}"
"""
cat << 'EOF' > ${prefix}.tsv
${rows.join("\n")}
EOF

cat << EOF > ${prefix}.json
{
"id":"${meta.id}",
"bed":"${bed.toRealPath()}",
"samplesheet": "\${PWD}/${prefix}.tsv",
"n_bams": ${rows.size()},
"bam_idx":0 
}
EOF
"""
}

process GATK_HAPCALLER {
executor "local"
tag "${json_input}"
input:
	path(json_input)
	val(limiter)
output:
	path("*.json"), topic: 'model_updates'
script:
	def t = "${json_input.name}"
"""

cat "${json_input}"

cat << EOF > x.json
{
"n_bams": 0,
"bam_idx": 0
}
EOF
"""
}


process GATK_HAPCALLERxxx {
tag "${json_input.name}"
    input:
        path(json_input)
        val(limiter)
    output:
        path("*.json"), topic: 'model_updates'
    script:
		def json=  { new groovy.json.JsonSlurper().parse(json_input)}
		//def id = {"iter_${json.bam_idx}"}
		//prefix  = {"iter${json.bam_idx}"}
"""
if ${(json.call().bam_idx as int)== 0}

touch "${json.call().bam_idx}.g.vcf"
echo "\${PWD}/${json.call().bam_idx}.g.vcf" >> ${json.call().bam_idx}.gvcf.list

else

cat "${json.gvcfs?:""}" >> ${json.call.bam_idx}.gvcf.list

fi

cat << EOF > ${json.call.bam_idx}.json
{
"id":"${json.call.bam_idx}",
"bed":"${json.call.bam_idx}.bed",
"samplesheet": "\${json.samplesheet}",
"n_bams": ${json.call.n_bams},
"bam_idx":${(json.call.bam_idx as int)+1} 
}
EOF

"""
}