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
include { XHUNTER_APPLY                } from '../../../modules/expansion.hunter/apply'
include { isBlank                      } from '../../../modules/utils/functions.nf'
include { parseBoolean                 } from '../../../modules/utils/functions.nf'
include { JVARKIT_VCF_SET_DICTIONARY   } from '../../../modules/jvarkit/vcfsetdict' 
include { NF_FIRST as NF_FIRST1        } from '../../../subworkflows/nf/first' 
include { NF_FIRST as NF_FIRST2        } from '../../../subworkflows/nf/first' 
include { BCFTOOLS_QUERY               } from '../../../modules/bcftools/query'
include { QQMAN                        } from '../../../modules/qqman'

workflow EXPANSION_HUNTER {
	take:
		metadata
	_fasta
        _fai
        dict
        catalog
        bams
	main:
        versions = channel.empty()
        multiqc = channel.empty()

        dispatch = bams.multiMap{meta,bam,bai,fa,faidx,_dict->
            fasta: [[id:"fasta"],fa]
            fai :  [[id:"fai"],faidx]
            bam :  [meta,bam,bai]
            }

        XHUNTER_APPLY(
            dispatch.fasta,
            dispatch.fai,
            catalog,
            dispatch.bam
            )
		versions = versions.mix(XHUNTER_APPLY.out.versions)

       JVARKIT_VCF_SET_DICTIONARY(
            dict,
            XHUNTER_APPLY.out.vcf
            )
        versions = versions.mix(JVARKIT_VCF_SET_DICTIONARY.out.versions)


        cases_ch = NF_FIRST1(bams.map{meta,_bam,_bai,_fa,_idx,_dict->meta}
            .filter{meta->!isBlank(meta.status) && meta.status=="case"}
            .map{meta->"${meta.id}"}
            .collectFile(name: 'cases.tsv', newLine: true)
            .map{fn->[[id:"xhunter.cases"],fn]}
	    )

        ctrls_ch =  NF_FIRST2( bams.map{meta,_bam,_bai,_fa,_idx,_dict->meta}
            .filter{meta->!isBlank(meta.status) && meta.status=="control"}
            .map{meta->"${meta.id}"}
            .collectFile(name: 'ctrls.tsv', newLine: true)
            .map{fn->[[id:"xhunter.ctrls"],fn]}
	    )


        EXPANSION_HUNTER_MERGE(
            cases_ch,
            ctrls_ch,
	    JVARKIT_VCF_SET_DICTIONARY.out.vcf
                .map{_meta,vcf,_tbi->vcf}
                .collect()
                .map{files->[
                    [id:metadata.id],
                    files.sort()
                    ]}
                .combine(channel.of(metadata.factors.split("[, ]")))
                .map{meta,files,factorx->[meta.plus([factor:factorx,id:"${meta.id}.x${factorx}"]),files]}
		
            )
        versions = versions.mix(EXPANSION_HUNTER_MERGE.out.versions)

        BCFTOOLS_QUERY(EXPANSION_HUNTER_MERGE.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
        versions = versions.mix(BCFTOOLS_QUERY.out.versions)

        QQMAN(BCFTOOLS_QUERY.out.output)
        versions = versions.mix(QQMAN.out.versions)

        multiqc = multiqc.mix(QQMAN.out.manhattan)
        multiqc = multiqc.mix(QQMAN.out.qqplot)

	emit:
        multiqc
		versions
        vcf = EXPANSION_HUNTER_MERGE.out.vcf
	}

process EXPANSION_HUNTER_MERGE {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
afterScript "rm -rf TMP"
input:
    tuple val(meta1) ,path(cases)
    tuple val(meta2) ,path(controls)
    tuple val(meta ),path("VCFS/*")
output:
    tuple val(meta),path("*.vcf.gz"),path("*.tbi"),emit:vcf
    tuple val(meta),path("*.md5"),emit:md5
    path("versions.yml"),emit:versions
script:
    def factor = task.ext.factor?:"2"
    def prefix=task.ext.prefix?:"${meta.id}.merge"
    def jvm = task.ext.jvm?:"-Djava.io.tmpdir=TMP -Xmx${task.memory.giga}G"
    def args1 = task.ext.args1?:"--skip-filtered --types SPANNING -p median"
    def args2 = task.ext.args2?:""
"""
mkdir -p TMP

find VCFS -name "*.vcf.gz" | sort -T TMP -V > TMP/vcf.list

# fixme jvarkit path
java ${jvm} -jar \${HOME}/jeter.jar expansionhuntermerge \\
    --factor ${factor} \\
    ${args1} \\
    ${cases && controls?"--cases \"${cases}\" --controls \"${controls}\"":""} \\
    TMP/vcf.list |\\
        bcftools view ${args2} -O z -o TMP/jeter.vcf.gz

bcftools index -f -t TMP/jeter.vcf.gz

mv TMP/jeter.vcf.gz "${prefix}.vcf.gz"
mv TMP/jeter.vcf.gz.tbi "${prefix}.vcf.gz.tbi"

md5sum  "${prefix}.vcf.gz" >  "${prefix}.vcf.gz.md5"

touch versions.yml
"""
stub:
    def prefix=task.ext.prefix?:"${meta.id}.merge"
"""
touch  versions.yml "${prefix}.vcf.gz" "${prefix}.vcf.gz.tbi"
"""
}

