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


include { parseBoolean                                            } from '../../modules/utils/functions.nf'
include { isBlank                                                 } from '../../modules/utils/functions.nf'
include { flatMapByIndex                                          } from '../../modules/utils/functions.nf'
include { makeKey                                                 } from '../../modules/utils/functions.nf'
include { runOnComplete                                           } from '../../modules/utils/functions.nf'
include { jvarkitJar                                              } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                                   } from '../../subworkflows/samtools/prepare.one.ref2'
include { VCF_INPUT                                               } from '../../subworkflows/nf/vcf_input'
include { BCFTOOLS_QUERY as EXTRACT_TO_QQMAN                      } from '../../modules/bcftools/query'
include { QQMAN                                                   } from '../../modules/qqman'
include { BED_CLUSTER_NAME                                        } from '../../modules/jvarkit/bedclustername'
include { BEDTOOLS_MAKEWINDOWS                                    } from '../../modules/bedtools/makewindows'
include { BCFTOOLS_CONCAT                                         } from '../../modules/bcftools/concat3'

workflow {
	

		
	versions = channel.empty()
	multiqc  = channel.empty()
	metadata = [id:"burden_flatten"]
	
	if(params.vcf==null) {
		exit(-1,"undefined --vcf")
		}
	if(params.fasta==null) {
		exit(-1,"undefined --fasta")
		}
	
    if(params.cases==null) {
		exit(-1,"undefined --cases")
		}
    if(params.controls==null) {
		exit(-1,"undefined --controls")
		}
    
    
    cases_ch = [[id:"cases"],file("${params.cases}",checkIfExists:true)]
    controls_ch = [[id:"controls"],file("${params.controls}",checkIfExists:true)]


  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus(
                with_bed : true,
                with_scatter:false,
                with_complement: false
                ),
			channel.of("${params.fasta}")
				.map{f->file(f,checkIfExists:true)}
				.map{f->[[id:"${f.baseName}"],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)


    /*****************************************
	*
	* VCF input
	*
	*/
	VCF_INPUT(metadata.plus([
		path: "${params.vcf}",
		arg_name: "vcf",
		require_index : true,
		required: true,
		unique : false
		]))
	versions = versions.mix(VCF_INPUT.out.versions)


	vcfs_ch = VCF_INPUT.out.vcf
		.map{_meta,vcf,tbi->[[id:"vcfs"],vcf,tbi]}
        .groupTuple()

    bed_ch = channel.empty()
    if(params.custom_bed!=null) {
        bed_ch = bed_ch.mix(channel.of([[id:"custom_bed"],file("${params.custom_bed}",checkIfExists:true)]))
        }
    if(params.gtf!=null) {
        GTF_TO_BED(
            PREPARE_ONE_REFERENCE.out.dict,
            [[id:"gtf"],file("${params.gtf}",checkIfExists:true)]
            )
        versions = versions.mix(GTF_TO_BED.out.versions)
        bed_ch = bed_ch.mix(GTF_TO_BED.out.bed)
        }
    if(!isBlank(params.sliding_windows)) {
        windows_ch = channel.of("${params.sliding_windows}")
            .flatMap{T->
                    def L=[];
                    def a = T.split("[,]");
                    if(a.size()%2!=0) exit(-1,"not a serie of pairs of integer: ${params.sliding}");
                    a.collate(2).each{pair->
                            L.add([ (pair[0] as int) , (pair[1] as int) ]);
                            }
                    return L;
                    }


        BEDTOOLS_MAKEWINDOWS(
            PREPARE_ONE_REFERENCE.out.fai2bed
                .combine(windows_ch)
                .map{meta,bed,w_size,w_shift->[meta.plus([
                    win_size:w_size,
                    win_shift:w_shift,
                    id:"${meta.id}_${w_size}_${w_shift}"
                    ]),bed]}
            )
        versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)
        bed_ch = bed_ch.mix(BEDTOOLS_MAKEWINDOWS.out.bed)
        }
    
    CONCAT_BEDS(bed_ch
        .map{_meta,f->f}
        .collect()
        .map{f->[[id:"beds"],f.sort()]}
        )

    versions = versions.mix(CONCAT_BEDS.out.versions)


    BED_CLUSTER_NAME(
        PREPARE_ONE_REFERENCE.out.dict,
        CONCAT_BEDS.out.bed
        )
	versions = versions.mix(BED_CLUSTER_NAME.out.versions)
    

    dispatch_ch = BED_CLUSTER_NAME.out.bed
        .flatMap{_meta,beds->beds}
        .map{bed->[[id:makeKey([bed])],bed]}
        .combine(vcfs_ch)
        .multiMap{meta1,bed,meta2,vcfs,tbis->
            vcfs: [meta2,vcfs,tbis]
            bed: [meta1,bed]
            }

    FLATTEN_BURDEN(
        dispatch_ch.vcfs,
        [[id:"ag1"], file("${params.local_alphagenome_impact}"),file("${params.local_alphagenome_impact}.tbi")],
        [[id:"ag2"], file("${params.local_alphagenome_splicing}"),file("${params.local_alphagenome_splicing}.tbi")],
        cases_ch,
        controls_ch,
        dispatch_ch.bed
        )
    versions = versions.mix(FLATTEN_BURDEN.out.versions)

    BCFTOOLS_CONCAT(FLATTEN_BURDEN.out.vcf
        .flatMap{_meta,f,t->[f,t]}
        .collect()
        .map{f->[[id:"contrast"],f.sort()]}
        )
    versions = versions.mix(BCFTOOLS_CONCAT.out.versions)

    /** extract CHROM/POS/P_VALUE for each method */
	EXTRACT_TO_QQMAN(
			BCFTOOLS_CONCAT.out.vcf.map{m,v,_t->[m,v]}
			)
    versions = versions.mix(EXTRACT_TO_QQMAN.out.versions)

    QQMAN(EXTRACT_TO_QQMAN.out.output)
    versions = versions.mix(QQMAN.out.versions)
    multiqc = multiqc.mix(QQMAN.out.manhattan)
    multiqc = multiqc.mix(QQMAN.out.qqplot)

	

	runOnComplete(workflow)
	}

process GTF_TO_BED {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
        tuple val(meta1),path(dict)
        tuple val(meta ),path(gtf)
output:
        tuple val(meta),path("*.bed"),emit:bed
        path("versions.yml"),emit:versions
script:
        def prefix = task.ext.prefix?:"${meta.id}.gtf2bed"
		def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
		def jvarkit  = "java ${jvm} -jar ${jvarkitJar()}" //todo , use conda version

"""
mkdir -p TMP

${gtf.name.endsWith(".gz")?"gunzip -c":"cat"} "${gtf}" |\\
    ${jvarkit} gtf2bed -R ${dict} --remove-version-id -c 'gtf.feature,gene_id,transcript_id,gene_name' |\\
    awk -F '\t' '(\$1 ~ /^(chr)?[0-9XY]+\$/) {
        S="";
        if(\$7!=".") S=sprintf(".%s",\$7);
        if(\$5!=".") printf("%s\t%s\t%s\t%s.%s%s\\n",\$1,\$2,\$3,\$5,\$4,S);
        if(\$6!=".") printf("%s\t%s\t%s\t%s.%s%s\\n",\$1,\$2,\$3,\$6,\$4,S);
        }' |\\
        sort -S ${task.memory.kilo}  -T TMP -k1,1V -k2,2n |\\
        uniq > "${prefix}.bed"
    
touch versions.yml
"""
}

process CONCAT_BEDS {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
        tuple val(meta),path(beds)
output:
        tuple val(meta),path("*.bed"),emit:bed
        path("versions.yml"),emit:versions
script:
        def prefix = task.ext.prefix?:"${meta.id}.beds"
"""
mkdir -p TMP

cat ${beds.join(" ")} |\\
    awk -F '\t' '(\$1 ~ /^(chr)?[0-9XY]+\$/) {
        S=\$4;
        if(S=="." || S=="") S=sprintf("%s_%s_%s",\$1,\$2,\$3);
        printf("%s\t%s\t%s\t%s\\n",\$1,\$2,\$3,S);
        }' |\\
        sort -S ${task.memory.kilo}  -T TMP -k1,1V -k2,2n |\\
        uniq > "${prefix}.bed"
    
touch versions.yml
"""
}


process FLATTEN_BURDEN {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
        tuple val(meta1),path(vcfs),path(tbis)
        tuple val(meta2),path(ag_impact),path(ag_impact_tbi)
        tuple val(meta3),path(ag_splice),path(ag_splice_tbi)
        tuple val(meta4),path(cases)
        tuple val(meta5),path(controls)
        tuple val(meta ),path(bed)
output:
        tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
        path("versions.yml"),emit:versions
script:
        def prefix = task.ext.prefix?:"${meta.id}"
		def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
		def jvarkit  = "java ${jvm} -jar ${jvarkitJar()}" //todo , use conda version
        def ag_phred = task.ext.ag_phred?:20
"""
mkdir -p TMP

cut -f1,2,3 ${bed} |\\
sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
bedtools merge > TMP/jeter.bed


bcftools concat -a --regions-file TMP/jeter.bed -O v ${vcfs.join(" ")} |\\
    ${jvarkit} vcfalphagenome \\
           --impact ${ag_impact} \\
           --splicing ${ag_splice} |\\
        bcftools view -i 'INFO/AG_PHRED >= ${ag_phred} ' |\\
        ${jvarkit} vcfflatten --bed "${bed}" |\\
        bcftools +contrast -i 'INFO/KEY!="FLATTEN_VARIANT"' -0 ${controls} -1 ${cases} -O u |\\
	bcftools sort -T TMP/sort -o TMP/jeter.vcf.gz


bcftools index -f -t TMP/jeter.vcf.gz

mv TMP/jeter.vcf.gz ${prefix}.vcf.gz
mv TMP/jeter.vcf.gz.tbi ${prefix}.vcf.gz.tbi

touch versions.yml
"""
}
