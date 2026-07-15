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
include { BCFTOOLS_CONCAT                    } from '../../modules/bcftools/concat3'
include { verify                             } from '../../modules/utils/functions.nf'
include { isBlank                            } from '../../modules/utils/functions.nf'
include { flatMapByIndex                     } from '../../modules/utils/functions.nf'
include { makeKey                            } from '../../modules/utils/functions.nf'
include { VARIANT_RECALIBRATOR               } from '../../modules/gatk/variantrecalibrator'
include { APPLY_VQSR  as APPLY_VQSR_SNPS     } from '../../modules/gatk/applyvqsr'
include { APPLY_VQSR  as APPLY_VQSR_INDELS   } from '../../modules/gatk/applyvqsr'
include { BCFTOOLS_INDEX                     } from '../../modules/bcftools/index'
include { JVARKIT_VCF_TO_INTERVALS           } from '../../modules/jvarkit/vcf2intervals'
include { LINUX_SPLIT as LINUX_SPLIT_FOR_BED } from '../../modules/utils/linuxsplit'
include { BCFTOOLS_VIEW as  BCF_TO_VCF       } from '../../modules/bcftools/view'
include { BCFTOOLS_CONCAT_NAIVE              } from '../../modules/bcftools/concat.naive'
workflow VQSR {
    take:
        metadata
        fasta
        fai
        dict
        _dbsnp
        vcfs
    main:
        versions = channel.empty()
		multiqc = channel.empty()

		/** extract concatenated variant of VCF input without genotypes */
        BCF_TO_VCF(
			[[id:"no_bed"],[]],
			[[id:"no_samples"],[]],
			vcfs
			)
		versions = versions.mix(BCF_TO_VCF.out.versions)

		/** if multiple vcf in input, concat all */
		BCFTOOLS_CONCAT_NAIVE(
       			 BCF_TO_VCF.out.vcf
				 	.mix(BCF_TO_VCF.out.tbi)
					.map{_meta,f->f}
					.collect()
					.map{files->[metadata,files.sort()]}
            	)
        versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)

        GUESS_PARAMETERS(
			BCFTOOLS_CONCAT_NAIVE.out.vcf.combine(channel.of("snps","indels"))
				.map{meta,vcf,idx,t->[meta.plus(type:t),vcf,idx]}
			)
		versions = versions.mix(GUESS_PARAMETERS.out.versions)

		/** transfert meta2.type to meta */
		ch1 = BCFTOOLS_CONCAT_NAIVE.out.vcf
			.combine(GUESS_PARAMETERS.out.arguments)
			.filter{meta,_vcf,_tbi,meta2,_args->meta.id==meta2.id} //paranoid
			.multiMap{meta,vcf,tbi,meta2,args->
				arguments : [meta2,args]
				vcf :  [meta.plus(type:meta2.type),vcf,tbi]
			}

        VARIANT_RECALIBRATOR(
			fasta,
			fai,
			dict,
			ch1.arguments,
			ch1.vcf 
			)
		versions = versions.mix(VARIANT_RECALIBRATOR.out.versions)

        /* take each vcf for each contig.bed and extract intervals as bed */
        JVARKIT_VCF_TO_INTERVALS(
                [[id:"nobed"],[]],
                vcfs
                )
        versions = versions.mix(JVARKIT_VCF_TO_INTERVALS.out.versions)

        /** one line per BED */
        LINUX_SPLIT_FOR_BED(JVARKIT_VCF_TO_INTERVALS.out.bed)
        versions = versions.mix(LINUX_SPLIT_FOR_BED.out.versions)

		/** save contig for each bed so we can later group by contig */
		beds_ch = LINUX_SPLIT_FOR_BED.out.output
				.flatMap{row->flatMapByIndex(row,1)}
                .map{meta,bed->[meta,bed,bed]} //duplicated bed to save chromosome in splitCsv
                .splitCsv(header:false,sep:'\t',limit:1) // limit to one row per bed 
                .map{meta,bed_line,bed->[meta.plus([contig:bed_line[0]]),bed]}

		
		/** join vcf and it's original vcf */
		ch1 =beds_ch
			.combine(vcfs)
			.filter{meta1,_bed,meta2,_vcf,_tbi->meta1.id==meta2.id}
			.combine(VARIANT_RECALIBRATOR.out.vcf.filter{meta,_vcf,_tbi,_tranches->meta.type=="snps"})
			.multiMap{meta1,bed,meta2,vcf,tbi,meta3,recal,recalidx,tranches->
				bed:    [meta1.plus([id:makeKey(bed)]),bed]
				recal : [meta3,recal,recalidx,tranches]
				vcf :   [meta2.plus([contig:"${meta1.contig}",id:"${meta2.id}.${makeKey(bed)}",vcf_src_id:meta2.id]),vcf,tbi]
				}
		APPLY_VQSR_SNPS(
			fasta,
			fai,
			dict,
			ch1.recal,
			ch1.bed,
			ch1.vcf
			)
		versions = versions.mix(APPLY_VQSR_SNPS.out.versions)

		
		ch1 = APPLY_VQSR_SNPS.out.vcf
			.combine(VARIANT_RECALIBRATOR.out.vcf.filter{meta,_vcf,_tbi,_tranches->meta.type=="indels"})
			.multiMap{meta1,vcf,tbi,meta2,recal,recalidx,tranches->
				recal : [meta2,recal,recalidx,tranches]
				vcf :  [meta1,vcf,tbi]
			}


		APPLY_VQSR_INDELS(
			fasta,
			fai,
			dict,
			ch1.recal,
			[[id:"nobed"],[]],
			ch1.vcf
			)
		versions = versions.mix(APPLY_VQSR_INDELS.out.versions)

		
		/* for index by bcftools to get index metadata */
		BCFTOOLS_INDEX(APPLY_VQSR_INDELS.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
		versions = versions.mix(BCFTOOLS_INDEX.out.versions)

    emit:
        versions
		multiqc
        vcf = BCFTOOLS_INDEX.out.vcf
}







process GUESS_PARAMETERS {
tag "${meta.type}"
label "process_medium"
afterScript 'rm -rf  TMP'
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta),path(vcf),path(vcfidx)
output:
	tuple val(meta),path("*.list"),emit:arguments
	path("versions.yml"),emit:versions
script:
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
	def type = meta.type
	verify(!isBlank(type),"type is blank")
	def attributes = task.ext.attributes?:""
	verify(!isBlank(attributes),"atts is blank. Should be like 'ExcessHet,FS,InbreedingCoeff,QD,ReadPosRankSum,SOR,MQ,MQRankSum' ")
	def prefix = task.ext.prefix?:"${meta.id}.${type}"

	def other_recal_args = task.ext.recal_args?:""
	verify(!isBlank(other_recal_args),"For ${type} missing ext.recal_args in ${task.process}")

"""
mkdir -p TMP
cp -v "${moduleDir}/Minikit.java" TMP/Minikit.java
javac -d TMP -sourcepath TMP TMP/Minikit.java


bcftools view --type ${type} -G "${vcf}" |\\
	java  ${jvm} -cp TMP Minikit --an '${attributes}' > TMP/args.list

test -s TMP/args.list

cat << EOF >> TMP/args.list
${other_recal_args}
EOF

mv TMP/args.list "${prefix}.list"

touch versions.yml
"""
stub:
	def type = meta.type
	verify(!isBlank(type),"type is blank")
	def prefix = task.ext.prefix?:"${meta.id}.${type}"
"""
touch versions.yml "${prefix}.list"
"""
}


