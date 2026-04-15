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
include { DRAGEN_SCAN_DIRECTORY             } from '../../modules/dragen/scan.directory'
include { PREPARE_ONE_REFERENCE             } from '../../subworkflows/samtools/prepare.one.ref'
include { DOWNLOAD_GNOMAD_SV                } from '../../modules/gnomad_sv/download.vcf/main.nf'
include { TRUVARI                           } from '../../subworkflows/truvari'
include { BCFTOOLS_QUERY                    } from '../../modules/bcftools/query'
include { BEDTOOLS_SLOP                     } from '../../modules/bedtools/slop'
include { SAMTOOLS_COVERAGE                 } from '../../modules/samtools/coverage'
include { BCFTOOLS_MERGE                    } from '../../modules/bcftools/merge3'
include { BCFTOOLS_CONCAT                   } from '../../modules/bcftools/concat3'
include { BCFTOOLS_VIEW                     } from '../../modules/bcftools/view'
include { BCFTOOLS_VIEW  as BCFTOOLS_VIEW2  } from '../../modules/bcftools/view'
include { BCFTOOLS_NORM                     } from '../../modules/bcftools/norm'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX1 } from '../../modules/bcftools/index'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX2 } from '../../modules/bcftools/index'
include { FUNCTIONAL_ANNOT_SNV              } from '../../subworkflows/annotsnv/functional'
include { JVARKIT_VCFGNOMAD                 } from '../../modules/jvarkit/vcfgnomad'
include { JVARKIT_VCFGNOMADSV               } from '../../modules/jvarkit/vcfgnomadsv'
include { SPLIT_BED_PER_CHROMOSOME          } from '../../modules/bed/splitchr'
include { JVARKIT_VCF_FLATTEN               } from '../../modules/jvarkit/vcfflatten'
include { GROUP_BY_GENE                     } from '../../modules/jvarkit/groupbygene'

workflow {
    versions = Channel.empty()
    multiqc = Channel.empty()
    metadata = [id: "dragen"]

    if(isBlank(params.base)) {
        log.warn("undefined --base");
        exit -1
        }
    if(isBlank(params.fasta)) {
        log.warn("undefined --fasta");
        exit -1
        }
    DRAGEN_SCAN_DIRECTORY([metadata,file(params.base)])
    versions = versions.mix(DRAGEN_SCAN_DIRECTORY.out.versions)

    dispatch = DRAGEN_SCAN_DIRECTORY.out.json
        .map{_meta,json->json}
        .splitJson()
        .branch{v->
            ploidy: v.type=="ploidy"
            snv: v.type=="vcf"
            sv : v.type=="sv"
            bam: v.type=="bam" && v.bam.endsWith(".cram")
            other:true
            }

    PLOIDY(dispatch.ploidy.map{[[id:it.id],file(it.vcf)]}) 
    versions = versions.mix(PLOIDY.out.versions)
    
    MERGE_PLOIDY(PLOIDY.out.tsv.map{_meta,tsv->tsv}.collect().map{files->[[id:"ploidy"],files.sort()]})
    versions = versions.mix(MERGE_PLOIDY.out.versions)


  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
		metadata,
		Channel.fromPath(params.fasta).map{[[id:it.baseName],it]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    PREPARE_BED(
        PREPARE_ONE_REFERENCE.out.fasta,
        PREPARE_ONE_REFERENCE.out.fai,
        PREPARE_ONE_REFERENCE.out.dict,
        [[id:"gtf"],file(params.gtf)],
        [[id:"genes"],file(params.genes)]
        )
    versions = versions.mix(PREPARE_BED.out.versions)


    SPLIT_BED_PER_CHROMOSOME(PREPARE_BED.out.bed)
    versions = versions.mix(SPLIT_BED_PER_CHROMOSOME.out.versions)

    dispatch2_ch = SPLIT_BED_PER_CHROMOSOME.out.beds
        .flatMap{meta,beds->beds}
        .map{bed->[[id:makeKey(bed)],bed]}
        .combine(
            dispatch.snv
                .map{[[id:makeKey(it.vcf)],file(it.vcf),file(it.tbi)]}
                .filter{_m,f,_t->f.parent!=null  && f.parent.name!="VCF"}
            ).multiMap{ meta1,bed,_meta2,vcf,tbi ->
                bed: [meta1,bed]
                vcf: [[id:makeKey([bed,vcf]), bed_id:meta1.id],vcf,tbi]
            }

    BCFTOOLS_VIEW(
         dispatch2_ch.bed,
         [[id:"nosample"],[]],
         dispatch2_ch.vcf
        )
    versions = versions.mix(BCFTOOLS_VIEW.out.versions)
    vcf_ch = BCFTOOLS_VIEW.out.vcf
       

    if(parseBoolean(params.with_norm)) {
        BCFTOOLS_NORM(
            PREPARE_ONE_REFERENCE.out.fasta,
            PREPARE_ONE_REFERENCE.out.fai,
            BCFTOOLS_VIEW.out.vcf
            )
        versions = versions.mix(BCFTOOLS_NORM.out.versions)
        vcf_ch = BCFTOOLS_NORM.out.vcf
        }

    BCFTOOLS_INDEX1(vcf_ch)
    versions = versions.mix(BCFTOOLS_INDEX1.out.versions)
    vcf_ch  = BCFTOOLS_INDEX1.out.vcf

    BCFTOOLS_MERGE(
        vcf_ch
            .flatMap{meta,vcf,tbi->[ [[id:meta.bed_id],vcf] ,[[id:meta.bed_id],tbi] ] }
            .groupTuple()
            .map{meta,files->[meta,files.sort()]}
            )
    versions = versions.mix(BCFTOOLS_MERGE.out.versions)
    vcf_ch = BCFTOOLS_MERGE.out.vcf

    FUNCTIONAL_ANNOT_SNV(
        metadata.plus(
				with_vep: (params.vep_directory!=null ),
				with_snpeff : (params.snpeff_database_directory!=null),
				with_bcftools_csq : (params.gff3!=null),
				with_filterso : true
				),
        PREPARE_ONE_REFERENCE.out.fasta,
        PREPARE_ONE_REFERENCE.out.fai,
        PREPARE_ONE_REFERENCE.out.dict,
        [[id:"vepdir"],(params.vep_directory==null?([]):file( params.vep_directory))],
        Channel.of([[id:"snpeff"],(params.snpeff_database_directory==null?([]):file(params.snpeff_database_directory))]),
        [[id:"gff3"],(params.gff3!=null?file(params.gff3):([])), (params.gff3!=null?file(params.gff3+".tbi"):([])) ],
        vcf_ch.map{meta,vcf,_tbi->[meta,vcf]}
        )
    versions = versions.mix(FUNCTIONAL_ANNOT_SNV.out.versions)
    vcf_ch = FUNCTIONAL_ANNOT_SNV.out.vcf

    if(params.gnomad!=null && (metadata.with_gnomad==null || parseBoolean(metadata.with_gnomad))) {
        gnomad_vcf = [[id:"gnomad"], file(params.gnomad), file(params.gnomad+".tbi")]
        JVARKIT_VCFGNOMAD(
            gnomad_vcf,
            vcf_ch
            )
        versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)
        vcf_ch = JVARKIT_VCFGNOMAD.out.vcf
        }
     
    BCFTOOLS_INDEX2(vcf_ch)
    versions = versions.mix(BCFTOOLS_INDEX2.out.versions)
    vcf_ch = BCFTOOLS_INDEX2.out.vcf

    BCFTOOLS_CONCAT(
        vcf_ch.flatMap{_meta,vcf,tbi->[vcf,tbi]}
            .collect()
            .map{files->[[id:"snv"],files.sort()]}
         )
    versions = versions.mix(BCFTOOLS_CONCAT.out.versions)
    vcf_ch = BCFTOOLS_CONCAT.out.vcf

    JVARKIT_VCF_FLATTEN(vcf_ch.map{meta,vcf,_tbi->[meta,vcf]} )
    versions = versions.mix(JVARKIT_VCF_FLATTEN.out.versions)

    GROUP_BY_GENE(
            [[id:"nocase"],[]],
            [[id:"nocontrol"],[]],
            vcf_ch.map{meta,vcf,_tbi->[meta,vcf]}
            )
    versions = versions.mix(GROUP_BY_GENE.out.versions)

    if(parseBoolean(params.with_sv)) {
    DOWNLOAD_GNOMAD_SV(
        PREPARE_ONE_REFERENCE.out.dict
        )
     versions = versions.mix(DOWNLOAD_GNOMAD_SV.out.versions)

    vcf_ch = dispatch.sv.map{[[id:it.id],file(it.vcf),file(it.tbi)]}
    /*
    ANNOT_SV(
        PREPARE_ONE_REFERENCE.out.fasta,
        PREPARE_ONE_REFERENCE.out.fai,
        PREPARE_ONE_REFERENCE.out.dict,
        PREPARE_BED.out.tabix,
        DOWNLOAD_GNOMAD_SV.out.vcf,
        dispatch.sv.map{[[id:it.id],file(it.vcf),file(it.tbi)]}
        )
    versions = versions.mix(ANNOT_SV.out.versions)
    */

    TRUVARI(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		vcf_ch
		)
    vcf_ch = TRUVARI.out.vcf
    versions = versions.mix(TRUVARI.out.versions)

    BCFTOOLS_VIEW2(
        PREPARE_BED.out.bed ,
        [[id:"nosample"],[]],
        vcf_ch
        )
    versions = versions.mix(BCFTOOLS_VIEW2.out.versions)
    vcf_ch = BCFTOOLS_VIEW2.out.vcf

    JVARKIT_VCFGNOMADSV(
        DOWNLOAD_GNOMAD_SV.out.vcf,
        vcf_ch
        )
    versions = versions.mix(JVARKIT_VCFGNOMADSV.out.versions)
    vcf_ch = JVARKIT_VCFGNOMADSV.out.vcf

    BCFTOOLS_QUERY( vcf_ch.map{m,vcf,_tbi->[m,vcf]})
    versions = versions.mix(BCFTOOLS_QUERY.out.versions)
    
    BEDTOOLS_SLOP(
        PREPARE_ONE_REFERENCE.out.fai,
        BCFTOOLS_QUERY.out.output
        )
    versions = versions.mix(BEDTOOLS_SLOP.out.versions)

    regions_ch = BEDTOOLS_SLOP.out.bed
        .map{_meta,bed->bed}
        .splitCsv(sep:'\t',header:false)
        .filter{ctg,_start,_end->ctg.matches("(chr)?[XY0-9]+")}
        .map{ctg,start,end->[interval:"${ctg}:${start}-${end}",id:"${ctg}_${start}_${end}"]}

    
    SAMTOOLS_COVERAGE(
        PREPARE_ONE_REFERENCE.out.fasta,
        PREPARE_ONE_REFERENCE.out.fai,
        dispatch.bam
                .map{[file(it.bam),file(it.bai)]}
                .flatMap()
                .collect()
                .map{f->[f.sort()]}
                .combine(regions_ch)
                .map{bams,meta->[meta,bams]}
        )
    versions = versions.mix(SAMTOOLS_COVERAGE.out.versions)
    }
    /*
    MERGE_VARIANTS(
        ANNOT_SNV.out.vcf.map{meta,vcf,tbi->vcf}.collect().map{[[id:"snv"],it.sort()]}.mix(
                ANNOT_SV.out.vcf.map{meta,vcf,tbi->vcf}.collect().map{[[id:"sv"],it.sort()]}
                )
    )*/
    /*
    BCFTOOLS_QUERY(MERGE_VARIANTS.out.vcf
        .filter{meta,_f,_t->meta.id=="sv"}
        .map{meta,f,_t->[meta,f]}
    )
    versions = versions.mix(BCFTOOLS_QUERY.out.versions)
    */
}
process PLOIDY {
label "process_single"
label "array100"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda   "${moduleDir}/../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(vcf)
output:
    tuple val(meta),path("*.tsv"),optional:true,emit:tsv
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:vcf.name
"""
mkdir -p TMP

bcftools view --header-only "${vcf}" |\\
    awk -F '=' '
        BEGIN {P="";} 
        /^##estimatedSexKaryotype=/ {P=\$2;}
        END {if(P!="XX" && P="XY") {printf("${meta.id}\t%s\\n",P);}}
        ' > TMP/jeter.txt

if test -s TMP/jeter.txt
then
    mv TMP/jeter.txt "${prefix}.ploidy.tsv"
fi

touch versions.yml
"""
}

process MERGE_PLOIDY {
label "process_single"
input:
    tuple val(meta),path(ploidy)
output:
    tuple val(meta),path("*.tsv"),optional:true,emit:tsv
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
cat ${ploidy} |\\
    sort -T . -t '\t' -k1,1 > ${prefix}.tsv
touch versions.yml
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml ${prefix}.tsv
"""
}

process PREPARE_BED {
label "process_single"
label "array100"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda   "${moduleDir}/../../conda/bioinfo.01.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(gtf)
    tuple val(meta ),path(gene_names)
output:
    tuple val(meta),path("*.simple.bed"),emit:bed
    tuple val(meta),path("*.exon.bed.gz"),path("*.exon.bed.gz.tbi"),path("*.exon.hdr"),emit:tabix
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:gtf.name
    def extend = 1000
"""
mkdir -p TMP
set -x

grep -v '^#' ${gene_names} | sort | uniq > TMP/genes.txt

jvarkit -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP gtf2bed  \\
    --columns "gtf.feature,gene_name" -R "${fasta}"  "${gtf}" |\\
  awk -F '\t' '\$4=="exon" && \$5!="." && \$5!=""' |\\
  grep -f TMP/genes.txt -F |\\
  cut -f1,2,3,5 |\\
  sort --buffer-size=${task.memory.mega}M -t '\t' -k4,4 -T TMP  |\\
  uniq > TMP/exons.bed


join -t '\t' -1 4 -2 1 -o '1.1,1.2,1.3,1.4' TMP/exons.bed TMP/genes.txt |\\
  sort -T TMP -t '\t' -k1,1 -k2,2n |\\
  uniq > ${prefix}.simple.bed


cat ${prefix}.simple.bed  | bgzip > ${prefix}.exon.bed.gz
tabix -p bed -f ${prefix}.exon.bed.gz

echo '##INFO=<ID=EXON,Number=.,Type=String,Description="EXON">' > ${prefix}.exon.hdr

bedtools slop -b ${extend} -g ${fai} -i ${prefix}.simple.bed |\\
  LC_ALL=C sort -t '\t' -k1,1 -k2,2n -T TMP > ${prefix}.extended.bed

touch versions.yml
"""
}




process ANNOT_SV {
tag "${vcf.name}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
label "process_single"
label "array100"
afterScript "rm -rf TMP"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(tabix),path(tabixidx),path(hdr)
    tuple val(meta5),path(gnomad_vcf),path(gnomad_vcf_tbi)
    tuple val(meta ), path(vcf),path(vcfidx)
output:
    tuple val(meta ), path("*.vcf.gz"),path("*.vcf.gz.tbi"),optional:true,emit:vcf
    path("versions.yml"),emit:versions
script:
  def prefix = task.ext.prefix?:vcf.baseName+".annot"
  def gnomadAF = 0.001
  def gnomadPop = "GRPMAX_AF" //"POPMAX_AF"
  def jvm = "-Xmx${task.memory.giga}G  -Djava.io.tmpdir=TMP"
"""
hostname 1>&2
mkdir -p TMP


bcftools view --apply-filters '.,PASS' -e 'SVTYPE=="BND" || SVTYPE=="INS" ' --regions-file "${tabix}" "${vcf}" |\\
    java -jar ${jvm} \${HOME}/jvarkit.jar vcfgnomadsv \\
            --gnomad "${gnomad_vcf}" \\
            --population "${gnomadPop}" \\
            --max-af "${gnomadAF}"  |\\
    bcftools annotate -a "${tabix}" -c 'CHROM,POS,END,EXON' -O u -h ${hdr} |\\
    bcftools view --apply-filters '.,PASS' > TMP/jeter.vcf


bcftools query -f '.' TMP/jeter.vcf > TMP/count.txt
rm TMP/count.txt

if test -f TMP/count.txt
then
    bcftools query -l TMP/jeter.vcf > TMP/jeter.a
    bcftools query -l TMP/jeter.vcf | md5sum | cut -d ' ' -f 1 > TMP/jeter.b
    paste  TMP/jeter.a  TMP/jeter.b >  TMP/jeter.c

    bcftools reheader --samples TMP/jeter.c -T TMP/x  TMP/jeter.vcf  |\\
       bcftools view -O z -o "${prefix}.vcf.gz" 
    bcftools index -f -t "${prefix}.vcf.gz"
fi

touch versions.yml
"""
}

/*

process MERGE_VARIANTS {
tag "${meta.id}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
label "process_single"
afterScript "rm -rf TMP"
input:
    tuple val(meta ), path("VCF/*")
output:
    tuple val(meta ), path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
script:
  def jvm = "-Xmx${task.memory.giga}G  -Djava.io.tmpdir=TMP"
  def prefix  = "${meta.id}.digest"
"""
mkdir -p TMP
find VCF/ -name "*.vcf.gz" | sort | uniq > TMP/jeter.list
jvarkit ${jvm} vcfconcat --merge  TMP/jeter.list > TMP/jeter.vcf
jvarkit ${jvm} vcfmulti2one TMP/jeter.vcf --discard_hom_ref  --discard_no_call  TMP/jeter.vcf > TMP/jeter2.vcf 
mv TMP/jeter2.vcf  TMP/jeter.vcf

bcftools sort --max-mem ${task.memory.giga}G -T TMP/sort  -O u TMP/jeter.vcf |\\
    bcftools view -O z -o "${prefix}.vcf.gz"
bcftools index -f -t "${prefix}.vcf.gz"
"""
}*/
