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
include { jvarkitJar                        } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE             } from '../../subworkflows/samtools/prepare.one.ref2'
include { BCFTOOLS_MERGE                    } from '../../subworkflows/bcftools/merge'
include { BCFTOOLS_MERGE_SITES              } from '../../modules/bcftools/merge.sites'
include { BCFTOOLS_CONCAT                   } from '../../modules/bcftools/concat3'
include { GTF_INPUT                         } from '../../subworkflows/nf/gtf_input'
include { GTF_TO_EXOME                      } from '../../modules/gtf/gtf2exome1'
include { VCF_INPUT                         } from '../../subworkflows/nf/vcf_input'
include { BEDTOOLS_MAKEWINDOWS              } from '../../modules/bedtools/makewindows'
include { BED_CLUSTER                       } from '../../modules/jvarkit/bedcluster'
include { BCFTOOLS_CONCAT_NAIVE             } from '../../modules/bcftools/concat.naive'
include { BCFTOOLS_QUERY as BCFTOOLS_VCF_TO_BED    } from '../../modules/bcftools/query'
include { DOWNLOAD_CHROM_INFO               } from '../../modules/ucsc/download.chrominfo'
include { BED_TO_BIGBED                     } from '../../modules/ucsc/bed2bigbed'
include { ECHO  as ECHO_AS                  } from '../../modules/utils/echo'
include { BCFTOOLS_ANNOTATE                 } from '../../modules/bcftools/annotate'
include { BCTOOLS_SETGT                     } from '../../modules/bcftools/setgt'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX1 } from '../../modules/bcftools/index'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX2 } from '../../modules/bcftools/index'

workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    metadata = [id: "vcfmerge"]

    if(isBlank(params.samplesheet)) {
        exit(-1,"undefined --samplesheet");
        }
    if(isBlank(params.fasta)) {
        exit(-1,"undefined --fasta");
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
    
    if(params.bed!=null && params.genes!=null) {
        exit(-1,"bot defined --bed and --genes");
        }
     else if (params.bed=="exome") {
         if(isBlank(params.gtf)) {
            exit(-1,"undefined --gtf");
            }
        GTF_TO_EXOME(
			PREPARE_ONE_REFERENCE.out.fai,
			GTF_INPUT.out.gtf.map{meta,gtff,_tbi->[meta,gtff]}
			)
		versions = versions.mix(GTF_TO_EXOME.out.versions)
		bed_ch  = GTF_TO_EXOME.out.bed
        }
    else if(params.genes!=null) {
        if(isBlank(params.gtf)) {
            exit(-1,"undefined --gtf");
            }
        PREPARE_BED(
            PREPARE_ONE_REFERENCE.out.dict,
            GTF_INPUT.out.gtf.map{meta,gtff,_tbi->[meta,gtff]},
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
            .map{bed->[[id:makeKey([bed])],bed]}

    VCF_INPUT(metadata.plus([
		path: params.samplesheet,
		arg_name: "samplesheet",
		require_index : true,
		required: true,
		unique : false
		]))
	versions = versions.mix(VCF_INPUT.out.versions)

    if(parseBoolean(params.sites_only)) {

        dispatch = VCF_INPUT.out.vcf
            .map{_meta,vcf,_tbi->"${vcf}"}
            .collectFile(name: 'vcfs.list', newLine: true)
	    .combine(bed_ch)
	    .multiMap{vcfs,meta,bed->
		bed:  [meta,bed]
		vcfs: [meta,vcfs]
		}
        

        BCFTOOLS_MERGE_SITES(
            PREPARE_ONE_REFERENCE.out.fasta,
            PREPARE_ONE_REFERENCE.out.fai,
            dispatch.bed,
            dispatch.vcfs
            )
         versions = versions.mix(BCFTOOLS_MERGE_SITES.out.versions)
          vcf_ch = BCFTOOLS_MERGE_SITES.out.bcf
    } else {
        BCFTOOLS_MERGE(
            metadata.plus([limit:30]),
            bed_ch,
            VCF_INPUT.out.vcf
            )
        versions = versions.mix(BCFTOOLS_MERGE.out.versions)
        vcf_ch = BCFTOOLS_MERGE.out.vcf

        multiqc = multiqc.mix(BCFTOOLS_MERGE.out.multiqc)
        }

    /********************************************
     *
     * invoke bcftools  annotate
     *
     */
    if(!isBlank(params.bcftools_annotate_args)) {
        BCFTOOLS_ANNOTATE(vcf_ch.map{meta,vcf,_tbi->[meta,vcf]})
        versions = versions.mix(BCFTOOLS_ANNOTATE.out.versions)
        vcf_ch = BCFTOOLS_ANNOTATE.out.vcf.mix(BCFTOOLS_ANNOTATE.out.bcf)

        BCFTOOLS_INDEX1(vcf_ch)
        versions = versions.mix(BCFTOOLS_INDEX1.out.versions)
        vcf_ch = BCFTOOLS_INDEX1.out.vcf
    }

    /********************************************
     *
     * invoke bcftools +setGT
     *
     */
    if(parseBoolean(params.sites_only) && !isBlank(params.bcftools_setgt_args)) {
        exit(-1,"--sites_only and --bcftools_setgt_args both defined")
        }
    else if(!isBlank(params.bcftools_setgt_args)) {
        BCTOOLS_SETGT(vcf_ch.map{meta,vcf,_tbi->[meta,vcf]})
        versions = versions.mix(BCTOOLS_SETGT.out.versions)
        vcf_ch = BCTOOLS_SETGT.out.vcf.mix(BCTOOLS_SETGT.out.bcf)

        BCFTOOLS_INDEX2(vcf_ch)
        versions = versions.mix(BCFTOOLS_INDEX2.out.versions)
        vcf_ch = BCFTOOLS_INDEX2.out.vcf
    }



	if(parseBoolean(params.concat_by_contigs)) {
        bed_ctg_ch = bed_ch
                .map{meta,bed->[meta,bed,bed]} //duplicated bed to save chromosome in splitCsv
                .splitCsv(header:false,sep:'\t',limit:1) // limit to one row per bed 
                .map{meta,bed_line,bed->[meta.plus([contig:bed_line[0]]),bed]}



        to_merge = vcf_ch
            .combine(bed_ctg_ch)
            .filter{meta1,_vcf,_tbi,meta2,_bed->meta1.bed_id == meta2.id}
            .flatMap{_meta1,vcf,tbi,meta2,_bed->[
					[[id:meta2.contig],vcf],
					[[id:meta2.contig],tbi]
					]}
				.groupTuple()
				.map{meta,files->[meta,files.sort()]}
        }
    else
        {
        to_merge = vcf_ch
                .map{_meta,vcf,tbi->[vcf,tbi]}
				.flatMap()
				.collect()
				.map{files->[metadata,files.sort()]}
        }

    if(parseBoolean(params.with_merge_naive)) {
        BCFTOOLS_CONCAT_NAIVE(to_merge )
        versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)
        vcf_ch = BCFTOOLS_CONCAT_NAIVE.out.vcf
        }
    else
        {
         BCFTOOLS_CONCAT(to_merge )
        versions = versions.mix(BCFTOOLS_CONCAT.out.versions)
        vcf_ch = BCFTOOLS_CONCAT.out.vcf
        }

    if(parseBoolean(params.with_bigbed) && !parseBoolean(params.concat_by_contigs)) {
		DOWNLOAD_CHROM_INFO(PREPARE_ONE_REFERENCE.out.dict)
		versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)

		BCFTOOLS_VCF_TO_BED(vcf_ch.map{meta,vcf,_tbi->[meta,vcf]})
		versions = versions.mix(BCFTOOLS_VCF_TO_BED.out.versions)
        
		ECHO_AS([
                id:"as",
                here_document: true,
                message:"""
					table allsnv
					"allsnv"
						(
							string   chrom;              "Reference sequence chromosome or scaffold"
							uint     chromStart;         "Start position in chrom"
							uint     chromEnd;           "End position in chrom"
							string   name;               "ID"
							uint     score;              "Score from 0-1000, derived from p-value"
                            uint     AC;                  "AC Allele Number"
                            uint     AN;                  "AN Allele Count"
							double   AF;                  "AF Allele Frequency"
						)
                    """
                ])

	 
	    BED_TO_BIGBED(
                BCFTOOLS_VCF_TO_BED.out.output,
                ECHO_AS.out.output,
                DOWNLOAD_CHROM_INFO.out.chromInfo
                )
        versions = versions.mix(BED_TO_BIGBED.out.versions)
		}


    runOnComplete(workflow)

}


process PREPARE_BED {
label "process_single"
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

java -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} gtf2bed  \\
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



process SITES_ONLY {
	label "process_single"
	conda "${moduleDir}/../../conda/bioinfo.01.yml"
	afterScript "rm -rf TMP"
	tag "${meta.id?:vcf.name}"
	input:
        tuple val(meta0),path(code)
		tuple val(meta ),path(vcf)
	output:
		tuple val(meta ),path("*.vcf.gz"),path("*.tbi"),emit:vcf
		path("versions.yml"),emit:versions
	script:
		def prefix  = task.ext.prefix?:"${meta.id}.sites"
        def args1 = task.args1?:""
        def args2 = task.args2?:""
	"""
	hostname 1>&2
	set -o pipefail

	mkdir -p TMP

bcftools view --header-only ${vcf} > TMP/jeter1.hdr
grep -v '^#CHROM' TMP/jeter1.hdr > TMP/jeter2.hdr

cat << 'EOF' >> TMP/jeter2.hdr
##INFO=<ID=N_HET,Number=1,Type=Integer,Description="Number of Heterozygous genotypes">
##INFO=<ID=N_HOM_VAR,Number=1,Type=Integer,Description="Number of Homozygous ALT genotypes">
##INFO=<ID=N_HOM_REF,Number=1,Type=Integer,Description="Number of Homozygous REF genotypes">
##INFO=<ID=N_MISSING,Number=1,Type=Integer,Description="Number of NO_CALL genotypes">
##INFO=<ID=N_FILT,Number=1,Type=Integer,Description="Number of called but FILTERed genotypes">
##INFO=<ID=N_SAMPLES,Number=1,Type=Integer,Description="Number of genotypes">
##INFO=<ID=N_ALT,Number=1,Type=Integer,Description="Number of genotypes with at least one ALT">
##INFO=<ID=AVG_DP,Number=1,Type=Float,Description="Average Depth of called genotypes">
##INFO=<ID=MEDIAN_DP,Number=1,Type=Float,Description="Median Depth of called genotypes">
##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description="Min Depth of called genotypes">
##INFO=<ID=MAX_DP,Number=1,Type=Integer,Description="Max Depth of called genotypes">
##INFO=<ID=AVG_GQ,Number=1,Type=Float,Description="Average Genotype Quality of called genotypes">
##INFO=<ID=MEDIAN_GQ,Number=1,Type=Float,Description="Median Genotype Quality of called genotypes">
##INFO=<ID=VAF_HET,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HET">
##INFO=<ID=VAF_HOM_REF,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HOM_REF">
##INFO=<ID=VAF_HOM_VAR,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HOM_VAR">
EOF

grep '^#CHROM' TMP/jeter1.hdr >> TMP/jeter2.hdr

 bcftools annotate -O u -x 'ID,FILTER,QUAL,INFO' -o TMP/jeter.bcf -O b "${vcf}" 

bcftools reheader ${args1} --header TMP/jeter2.hdr TMP/jeter.bcf |\\
    bcftools  +fill-tags -- -t "AN,AC,AF,AC_Hom,AC_Het,AC_Hemi,NS" |\\
	java -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} vcffilterjdk \\
            -f ${code} |\\
	bcftools view ${args2} -G -O z -o TMP/${prefix}.vcf.gz

    bcftools index -f -t  TMP/${prefix}.vcf.gz

	mv TMP/${prefix}.vcf.gz ./
    mv TMP/${prefix}.vcf.gz.tbi ./
    

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(java -jar ${jvarkitJar()} --version)"
END_VERSIONS
	"""
stub:
def prefix  = task.ext.prefix?:"${meta.id}.lowqual"
"""
touch versions.yml ${prefix}.vcf.gz
"""
}

