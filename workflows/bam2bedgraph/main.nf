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
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { findBamIndex                             } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { BEDTOOLS_MAKEWINDOWS                     } from '../../modules/bedtools/makewindows'
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect'
include { BAMS_TO_BEDGRAPH                         } from '../../modules/jvarkit/bams2bedgraph'
include { SAMTOOLS_SAMPLES                         } from '../../modules/samtools/samples'
include { BED_CLUSTER                              } from '../../modules/jvarkit/bedcluster'
include { DOWNLOAD_CHROM_INFO                      } from '../../modules/ucsc/download.chrominfo'
include { BEDGRAPH_TO_BIGWIG                       } from '../../modules/ucsc/bedgraph2bigwig'
include { MOSDEPTH                                 } from '../../modules/mosdepth'

workflow {

	def metadata = [id:"bam2bedgraph"]
	versions = channel.empty()
	_multiqc  = channel.empty()


	if(params.fasta==null) {
			exit(-1,"undefined --fasta");
			}
	if(params.bams==null) {
			exit(-1,"undefined --bams");
			}

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed : true,
				with_scatter : true,
				with_complement : false
				),
			channel.of(params.fasta)
				.map{t->file(t,checkIfExists:true)}
				.map{t->[[id:t.baseName],t]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	if(params.bed==null) {
		bed_ch = PREPARE_ONE_REFERENCE.out.fai2bed // yes, better using fai2bed than scatter: less call to the bam index
		}
	else
		{
		bed_ch = channel.of([[id:"user_bed"],file("${params.bed}",checkIfExists:true)])

		BEDTOOLS_INTERSECT(
			PREPARE_ONE_REFERENCE.out.fai,
			bed_ch.out.bed.combine( PREPARE_ONE_REFERENCE.out.scatter_bed)
				.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
			)
		versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)
		bed_ch = BEDTOOLS_INTERSECT.out.bed
		}

	
	

    
	bams_ch = channel.of([[id:"bams"],file("${params.bams}",checkIfExists:true)])
	SAMTOOLS_SAMPLES(
		PREPARE_ONE_REFERENCE.out.fasta,
		bams_ch
		)
    versions = versions.mix(SAMTOOLS_SAMPLES.out.versions)

	bams_ch = SAMTOOLS_SAMPLES.out.samplesheet
		.map{_meta,f->f}
		.splitCsv(sep:'\t',header:false)
		.map{row->[[id:row[0]],"${row[1]}"]}
		.map{meta,bam->[meta,file("${bam}"),findBamIndex("${bam}")]}


	if( ("${params.fraction_of_depth}" as int) <= 0 ) {
		/** extract autosome bed for mosdepth */
		AUTOSOMES_BED(bed_ch)

		dispatch_ch = bams_ch
			.combine(AUTOSOMES_BED.out.bed)
			.multiMap{meta1,bam,bai,meta2,bed->
				bed: [meta2,bed]
				bam: [meta1,bam,bai]
				}

		
		/** extract coverage with mosdepth */
		MOSDEPTH(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			dispatch_ch.bed,
			dispatch_ch.bam
			)
		versions = versions.mix(MOSDEPTH.out.versions)
		
		mk_samplesheet = 		MOSDEPTH.out.summary_txt
				.splitCsv(header:true,sep:'\t')
				.filter{_meta,row->row.chrom=="total_region" && (row.mean as double) > 0}
				.join(bams_ch)
				.map{meta,row,bam,_bai->[meta.plus("avg_depth":(row.mean as double)),bam]}
				.map{meta,bam->"${bam},${meta.avg_depth}"}
				.collect()
				.map{f->[[id:"coverage"],f.sort()]}

		}
	else
		{
		mk_samplesheet = bams_ch.map{_meta,bam,_bai->"${bam},1.0"}
			.collect()
			.map{f->[[id:"coverage"],f.sort()]}
		}

	MAKE_SAMPLESHEET(mk_samplesheet)
		


	BEDTOOLS_MAKEWINDOWS(bed_ch)
	versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

	/* if it's an exome , group the small genome together in BED */
    BED_CLUSTER(
            PREPARE_ONE_REFERENCE.out.dict,
            BEDTOOLS_MAKEWINDOWS.out.bed
            )
    versions = versions.mix(BED_CLUSTER.out.versions)


    dispatch_ch = BED_CLUSTER.out.bed
            .map{_meta,bed->bed}
            .map{t->(t instanceof List)?t:[t]}
            .flatMap()
            .map{bed->[[id:makeKey([bed])],bed]}
			.combine(MAKE_SAMPLESHEET.out.samplesheet)
			.multiMap{meta1,bed,_meta2,samplesheet->
				bed:[meta1,bed]
				bams:[meta1,samplesheet]
			}

	BAMS_TO_BEDGRAPH(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		dispatch_ch.bed,
		dispatch_ch.bams
		)
    versions = versions.mix(BAMS_TO_BEDGRAPH.out.versions)

	CAT_BEDS(
		BAMS_TO_BEDGRAPH.out.bed
			.map{_meta,f->f}
			.collect()
			.map{t->[[id:metadata.id],t.sort()]}
		)


	DOWNLOAD_CHROM_INFO(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)


	BEDGRAPH_TO_BIGWIG(
			DOWNLOAD_CHROM_INFO.out.chromInfo,
			CAT_BEDS.out.bed
			)
	versions = versions.mix(BEDGRAPH_TO_BIGWIG.out.versions)


	runOnComplete(workflow)
	}

/** autosomes for mosdepth */ 
process AUTOSOMES_BED {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),path(bed)
output:
	tuple val(meta),path("*.bed"),emit:bed
script:
	def prefix=task.ext.prefix?:"${meta.id}"
	def regex = task.ext.regex?:"^(chr)?[0-9]+\$"
"""
awk -F '\t' '\$1 ~ /${regex}/' '${bed}' > ${prefix}.autosomes.bed
test -s ${prefix}.autosomes.bed
"""
}

process MAKE_SAMPLESHEET {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),val(L)
output:
	tuple val(meta),path("*.csv"),emit:samplesheet
script:
	def prefix=task.ext.prefix?:"${meta.id}.samplesheet"
"""
echo 'bam,depth' > ${prefix}.csv
cat << EOF >>  ${prefix}.csv
${L.join("\n")}
EOF
"""
}



/** autosomes for mosdepth */ 
process CAT_BEDS {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta),path(beds)
output:
	tuple val(meta),path("*.bed.gz"),emit:bed
script:
	def prefix=task.ext.prefix?:"${meta.id}.concat"
"""
mkdir -p TMP
set +o pipefail

cat << EOF | sort > TMP/jeter.list
${beds.join(" ")}
EOF

# use first bed record to order files
cat TMP/jeter.list | while read F 
do
	gunzip -c "\${F}" | head -n 1 | cut -f1,2,3 | tr "\\n" "\t" >> TMP/tmp.bed
	echo "\${F}" >> TMP/tmp.bed
done

head  TMP/tmp.bed 1>&2

sort -T TMP -t '\t' -k1,1V -k2,2n  TMP/tmp.bed | cut -f4 > TMP/jeter.list

xargs -a TMP/jeter.list gunzip -c |bgzip  >  TMP/jeter.bed.gz

mv -v TMP/jeter.bed.gz ${prefix}.bed.gz
"""
}

