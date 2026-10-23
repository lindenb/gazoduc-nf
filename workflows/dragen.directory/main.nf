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

String toSex(String s) {
    if(s=="XY") return "male";
    if(s=="XX") return "female";
    if(s=="X0") return "female";
    throw new IllegalArgumentException("BAD SEX : ${s}.");
    }

workflow {
    versions = channel.empty()
    _multiqc = channel.empty()
    metadata = [id: "dragen"]

    if(isBlank(params.base)) {
        exit(-1,"undefined --base");
        }
    if(isBlank(params.fasta)) {
        exit(-1,"undefined --fasta");
        }
    bases_ch = channel.of(params.base.split(":"))
        .map{s->[[id:s.md5()],file(s)]}
        

    DRAGEN_SCAN_DIRECTORY(bases_ch)
    versions = versions.mix(DRAGEN_SCAN_DIRECTORY.out.versions)

    dispatch = DRAGEN_SCAN_DIRECTORY.out.json
        .map{_meta,json->json}
        .splitJson()
        .branch{v->
            ploidy: v.type=="ploidy"
            snv: v.type=="vcf"
            sv : v.type=="sv"
            bam: v.type=="bam" && v.bam.endsWith(".cram")
            ploidy_estimation_metrics : v.type == "ploidy_estimation_metrics"
            other:true
            }
    //dispatch.bam.view()
    
    ploidy_estimation_ch = dispatch.ploidy_estimation_metrics
        .map{json->[[id:json.id],file(json.metrics)]}
        .splitCsv(header:false,sep:',')
    
    ch1 = ploidy_estimation_ch
        .filter{_json,row->row[2]=="Ploidy estimation"}
	.map{json,row->
		if(row[3]=="X0") {
			log.warn("SEX is X0 for ${json}");
			}
		return [json,row];
		}
        .map{json,row->[json,[sex:toSex(row[3])]]}
        .mix(
            ploidy_estimation_ch
                .filter{_json,row->row[2]=="Autosomal median coverage"}
                .map{json,row->[json,[coverage:row[3]]]}
            )
            .groupTuple()
            .map{meta,array->
                def m2 = [:]
               m2 = m2.plus(meta);
                (0..< array.size()).each{i->
                    m2 = m2.plus(array[i]);
                    }
                return m2;
                }.map{meta->[[id:meta.id],meta]}

    bams_ch = dispatch.bam.map{meta->[[id:meta.id],meta]}
    snv_ch  = dispatch.snv.map{meta->[[id:meta.id],meta]}
    sv_ch   = dispatch.sv.map{meta->[[id:meta.id],meta]}

    samplesheets = channel.empty()
   
    MAKE_N3(
            ch1.map{meta->"samples:${meta.id} rdf:type foaf:Person ;  foaf:gender \"${meta.sex}\" ; foaf:name \"${meta.id}\" ."}
            .toSortedList()
            .map{lines->[[id:"statements"],lines]}
        )


    samplesheets = samplesheets.mix(
            bams_ch.join(ch1)
                .map{meta0,m1,m2->"${meta0.id},${file(m1.bam)},${file(m1.bai)},${m2.sex},${m2.coverage?:""}"}
                .toSortedList()
                .map{lines->[[id:"bam_files",header:"sample,bam,bai,sex,coverage"],lines]}
            )
       
    samplesheets = samplesheets.mix(
            snv_ch.join(ch1)
                .map{meta0,m1,m2->"${meta0.id},${file(m1.vcf)},${file(m1.tbi)},${m2.sex}"}
                .toSortedList()
                .map{lines->[[id:"snv_files",header:"sample,vcf,tbi,sex"],lines]}
            )  
          
    samplesheets = samplesheets.mix(
            sv_ch.join(ch1)
                .map{meta0,m1,m2->"${meta0.id},${file(m1.vcf)},${file(m1.tbi)},${m2.sex}"}
                .toSortedList()
                .map{lines->[[id:"sv_files",header:"sample,vcf,tbi,sex"],lines]}
            )
    MAKE_SAMPLESHEET(samplesheets)
                
    if("A"=="B") {
    //PLOIDY(dispatch.ploidy.map{t->[[id:t.id],file(t.vcf)]}) 
    //versions = versions.mix(PLOIDY.out.versions)
    
    //MERGE_PLOIDY(PLOIDY.out.tsv.map{_meta,tsv->tsv}.collect().map{files->[[id:"ploidy"],files.sort()]})
    //versions = versions.mix(MERGE_PLOIDY.out.versions)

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

    }
}


process MAKE_SAMPLESHEET {
tag "${meta.id}"
label "process_single"
input:
    tuple val(meta),val(L)
output:
    tuple val(meta),path("*.csv"),optional:true,emit:csv
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
cat << EOF > ${prefix}.csv
${meta.header}
${L.join("\n")}
EOF

touch versions.yml
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml ${prefix}.csv
"""
}

process MAKE_N3 {
label "process_single"
tag "${meta.id}"
input:
    tuple val(meta),val(L)
output:
    tuple val(meta),path("*.n3"),optional:true,emit:n3
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
cat << EOF > ${prefix}.csv
${L.join("\n")}
EOF

touch versions.yml
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml ${prefix}.csv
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




