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
include { MULTIQC                           } from '../../modules/multiqc'
include { COMPILE_VERSIONS                  } from '../../modules/versions/main.nf'
include { runOnComplete                     } from '../../modules/utils/functions.nf'
include { isBlank                           } from '../../modules/utils/functions.nf'
include { makeKey                           } from '../../modules/utils/functions.nf'
include { parseBoolean                      } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE             } from '../../subworkflows/samtools/prepare.one.ref'
include { BCFTOOLS_MERGE                    } from '../../modules/bcftools/merge'
include { BCFTOOLS_CONCAT                   } from '../../modules/bcftools/concat3'
include { GTF_INPUT                         } from '../../subworkflows/nf/gtf_input'
include { GTF_TO_EXOME                      } from '../../modules/gtf/gtf2exome1'
include { VCF_INPUT                         } from '../../subworkflows/nf/vcf_input'
include { BEDTOOLS_MAKEWINDOWS              } from '../../modules/bedtools/makewindows'
include { BED_CLUSTER                       } from '../../modules/jvarkit/bedcluster'

workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    metadata = [id: "vcfmerge"]

    if(isBlank(params.samplesheet)) {
        log.warn("undefined --samplesheet");
        exit -1
        }
    if(isBlank(params.fasta)) {
        log.warn("undefined --fasta");
        exit -1
        }
   if(isBlank(params.gtf)) {
        log.warn("undefined --gtf");
        exit -1
        }

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
		metadata,
		channel.fromPath(params.fasta).map{t->[[id:t.baseName],t]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	GTF_INPUT(
            metadata.plus([
                arg_name: "gtf",
                require_index: true,
                download: true,
                path: params.gtf
                ]),
            PREPARE_ONE_REFERENCE.out.dict
            )
    versions = versions.mix(GTF_INPUT.out.versions)
    gtf = GTF_INPUT.out.gtf;
    
    if(params.bed!=null && params.genes!=null) {
         log.warn("bot defined --bed and --genes");
        exit -1
        }
     else if (params.bed=="exome") {
        GTF_TO_EXOME(
			PREPARE_ONE_REFERENCE.out.fai,
			GTF_INPUT.out.gtf.map{meta,gtf,tbi->[meta,gtf]}
			)
		versions = versions.mix(GTF_TO_EXOME.out.versions)
		bed_ch  = GTF_TO_EXOME.out.bed
        }
    else if(params.genes!=null) {
        PREPARE_BED(
            PREPARE_ONE_REFERENCE.out.dict,
            GTF_INPUT.out.gtf.map{meta,gtf,_tbi->[meta,gtf]},
            [[id:"genes"],file(params.genes)]
            )
        versions = versions.mix(PREPARE_BED.out.versions)
        bed_ch = PREPARE_BED.out.bed
        }
    else
        {
        bed_ch = PREPARE_ONE_REFERENCE.out.scatter_bed
        }
    BEDTOOLS_MAKEWINDOWS(bed_ch)
    versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

    /* if it's an exome , group the small genome together in BED */
    BED_CLUSTER(
            PREPARE_ONE_REFERENCE.out.dict,
            BEDTOOLS_MAKEWINDOWS.out.bed
            )
    versions = versions.mix(BED_CLUSTER.out.versions)
    
    bed_ch = BED_CLUSTER.out.bed
            .map{_meta,bed->bed}
            .map{t->(t instanceof List)?t:[t]}
            .flatMap()
            .map{bed->[[id:bed.baseName],bed]}

    VCF_INPUT(metadata.plus([
		path: params.samplesheet,
		arg_name: "samplesheet",
		require_index : true,
		required: true,
		unique : false
		]))
	versions = versions.mix(VCF_INPUT.out.versions)

   vcf_ch = VCF_INPUT.out.vcf


    vcf_ch = vcf_ch
        .flatMap{_meta,vcf,tbi->[vcf,tbi]}
        .collect()
        .map{files->[[id:metadata.id],files.sort()]}

    dispatch2_ch = bed_ch.combine(vcf_ch)
        .multiMap{meta1,bed,_meta2,vcf_files->
                bed: [meta1,bed]
                vcfs: [[id:meta1.id, bed_id:meta1.id],vcf_files]
            }

    BCFTOOLS_MERGE(
        dispatch2_ch.bed,
        dispatch2_ch.vcfs
        )
    versions = versions.mix(BCFTOOLS_MERGE.out.versions)
    vcf_ch = BCFTOOLS_MERGE.out.vcf

   BCFTOOLS_CONCAT(
        vcf_ch.flatMap{_meta,vcf,tbi->[vcf,tbi]}
            .collect()
            .map{files->[[id:metadata.id],files.sort()]}
         )
    versions = versions.mix(BCFTOOLS_CONCAT.out.versions)
    vcf_ch = BCFTOOLS_CONCAT.out.vcf
}


process PREPARE_BED {
label "process_single"
label "array100"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda   "${moduleDir}/../../conda/bioinfo.01.yml"
input:
    tuple val(meta1),path(dict)
    tuple val(meta2),path(gtf)
    tuple val(meta ),path(gene_names)
output:
    tuple val(meta),path("*.bed"),emit:bed
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:gtf.name
    def extend = task.ext.extend?:1000
    def type = task.ext.type?:"exon"
"""
mkdir -p TMP
set -x

grep -v '^#' ${gene_names} | sort | uniq > TMP/genes.txt

jvarkit -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP gtf2bed  \\
    --columns "gtf.feature,gene_name" -R "${dict}"  "${gtf}" |\\
  awk -F '\t' '\$4=="${type}" && \$5!="." && \$5!=""' |\\
  grep -f TMP/genes.txt -F |\\
  cut -f1,2,3,5 |\\
  sort --buffer-size=${task.memory.mega}M -t '\t' -k4,4 -T TMP  |\\
  uniq > TMP/exons.bed


join -t '\t' -1 4 -2 1 -o '1.1,1.2,1.3,1.4' TMP/exons.bed TMP/genes.txt |\\
  sort -T TMP -t '\t' -k1,1 -k2,2n |\\
  uniq > ${prefix}.${type}x${extend}.bed

touch versions.yml
"""
}



