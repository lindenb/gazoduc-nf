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
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams1'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { jvarkitJar                               } from '../../modules/utils/functions.nf'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { BEDTOOLS_MAKEWINDOWS                     } from '../../modules/bedtools/makewindows'
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect'
include { SPLIT_BED_PER_CHROMOSOME                 } from '../../modules/bed/splitchr'
include { JSON_TO_XML as JSON_TO_XML1              } from '../../modules/jvarkit/json2xml'
include { XSLTPROC as XSLTPROC1                    } from '../../modules/gazoduc-nf/xsltproc'

workflow {
		versions =channel.empty()
		multiqc = channel.empty()

	
		if( params.help ) {
			exit 0
			} 
	

		if(params.fasta==null) {
			exit(-1,"undefined --fasta")
			}
		//def main_fasta_id = file(params.fasta).toRealPath().toString().md5()

		if(params.samplesheet==null) {
			exit(-1,"undefined --samplesheet")
			}


		def metadata = [id:"scansv"]

		PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed:true,
				with_scatter:true,
				with_complement:false
				),
			channel.fromPath(params.fasta).map{t->[[id:t.baseName],t]}
			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    	/* Read samplesheet */
		READ_SAMPLESHEET(
			metadata.plus([arg_name:"samplesheet"]),
			params.samplesheet
			)
		versions = versions.mix(READ_SAMPLESHEET.out.versions)



		META_TO_BAMS(
			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			READ_SAMPLESHEET.out.samplesheet
			)

		// bams =  META_TO_BAMS.out.bams
		//	.map{meta,bam,bai->[meta.plus("status":(isBlank(meta.status)?"case":meta.status)),bam,bai]}

		versions  = versions.mix(META_TO_BAMS.out.versions)



		controls_ch = META_TO_BAMS.out.bams
			.filter{meta,_bam,_bai->meta.status!=null && meta.status=="control"}
			.map{_meta,bam,_bai->"${bam.toRealPath()}"}
	    	.collectFile(name: 'control.list', newLine: true, sort:true)
			.map{f->[[id:"controls"],f]}


		if(isBlank(params.bed)) {
			bed_ch = PREPARE_ONE_REFERENCE.out.fai2bed
			}
		else
			{
			bed_ch= channel.of(file(params.bed))
				.map{f->[[id:"user_bed"],f]}
			}
		

		if(parseBoolean(params.with_inversions)) {
			dispatch1_ch = META_TO_BAMS.out.bams
					.filter{meta,_bam,_bai->meta.status!=null && meta.status!="control"}
					.combine(controls_ch)
					.multiMap{meta1,bam,bai,meta2,controls->
						bams: [meta1, bam, bai]
						controls: [meta2,controls]
					}



			SCAN_INVERSIONS(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				dispatch1_ch.bams,
				dispatch1_ch.controls
				)
			versions = versions.mix(SCAN_INVERSIONS.out.versions)
			SCAN_INVERSIONS.out.vcf.view()
			}

		if(parseBoolean(params.with_translocations)) {

			BEDTOOLS_MAKEWINDOWS(bed_ch)
			versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)


			SPLIT_BED_PER_CHROMOSOME(BEDTOOLS_MAKEWINDOWS.out.bed)
			versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

			bed_ch=SPLIT_BED_PER_CHROMOSOME.out.beds
				.flatMap{_meta,bed->bed}
				.map{bed->[[id:makeKey(bed)],bed]}
			

			blacklist_ch = PREPARE_ONE_REFERENCE.out.dict
				.filter{meta,_dict->meta.ucsc_name=="hg38"}
				.map{_meta,_dict->[[id:"blacklist"],file("${moduleDir}/blacklist.transloc.hg38.bed", checkIfExists: true)]}
				.ifEmpty([[id:"noblacklist"],[]])

			DOWNLOAD_CHAIN_SELF(
				PREPARE_ONE_REFERENCE.out.dict,
				blacklist_ch
				)
			versions = versions.mix(DOWNLOAD_CHAIN_SELF.out.versions)


			dispatch_ch = META_TO_BAMS.out.bams
					.filter{meta,_bam,_bai->meta.status!=null && meta.status=="case"}
					.combine(bed_ch)
					.combine(controls_ch)
					.combine(DOWNLOAD_CHAIN_SELF.out.bed)
					.multiMap{meta1,bam,bai,meta2,bed,meta3,ctrl,meta4,xbed->
						bam: [meta1,bam,bai]
						bed: [meta2,bed]
						controls: [meta3,ctrl]
						exclude_bed: [meta4,xbed]
						}

			
			SCAN_TRANSLOC(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				dispatch_ch.bam,
				dispatch_ch.bed,
				dispatch_ch.controls,
				dispatch_ch.exclude_bed
				)
			versions = versions.mix(SCAN_TRANSLOC.out.versions)


			SCAN_TRANSLOC.out.json.view()

			JSON_TO_XML1(SCAN_TRANSLOC.out.json)
			versions = versions.mix(JSON_TO_XML1.out.versions)
		
			XSLTPROC1(
				[[id:"xsl"],file("${moduleDir}/json2tsv.xsl", checkIfExists: true)],
				JSON_TO_XML1.out.xml
				)
			versions = versions.mix(XSLTPROC1.out.versions)
			}





		if(parseBoolean(params.with_multiqc)) {
			/**
			* At the end, make QC, make versions, zip results
			*/
			COMPILE_VERSIONS(versions.collect().map{t->t.sort()})

			MULTIQC(
					[[id:"noconfig"],[]],
					multiqc.map{_meta,f->f}
						.mix(COMPILE_VERSIONS.out.multiqc)
						.collect()
						.map{files->[[id:"scansv"],files.sort()]}
					)
			}
		runOnComplete(workflow)
        }


process SCAN_INVERSIONS {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
        tuple val(meta),path(bam),path(bai)
	tuple val(meta5),path(controls)

output:
    tuple val(meta), path("*.json"),optional:true,emit:json
    tuple val(meta), path("*.vcf"),optional:true,emit:vcf
	path("versions.yml"),emit:versions
script:
    def prefix = "${meta.id}.inversions"
    def mapq = task.ext.mapq?:1
    def distance = task.ext.distance?:50
    def n_controls = task.ext.n_controls?:50
    def jvm = task.ext.jvm?:" -XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
"""
hostname 1>&2
mkdir -p TMP
shuf --random-source=${bam} "${controls}" | awk '(NR<= ${n_controls} )' > TMP/controls.list
test -s TMP/controls.list


java  ${jvm} \\
	-jar ${jvarkitJar()} \\
	saminversions \\
	--mapq ${mapq} \\
	--distance ${distance} \\
	-R ${fasta} \\
	--write-vcf TMP/jeter.vcf \\
	--controls  TMP/controls.list \\
	"${bam}" > TMP/jeter.json

if grep -q sample TMP/jeter.json
then
	mv  -v TMP/jeter.json "${prefix}.json"
	mv  -v TMP/jeter.vcf "${prefix}.vcf"

	# bcftools sort -T TMP/sort -O z -o "${prefix}.vcf.gz" TMP/jeter.vcf
	# bcftools index -ft "${prefix}.vcf.gz"
fi

cat << EOF > versions.yml
${task.process}:
    jvarkit: "\$(java -jar ${jvarkitJar()} --version)"
EOF
"""
}

process SCAN_TRANSLOC {
tag "${meta.id} bed:${bed.name}"
label "process_single"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
    tuple val(meta),path(bam),path(bai)
	tuple val(meta4),path(bed)
	tuple val(meta5),path(controls)
	tuple val(meta6),path(exclude_bed)
output:
    tuple val(meta), path("*.json"),optional:true,emit:json
	path("versions.yml"),emit:versions
script:
    def prefix = "${meta.id}.${meta4.id}"
    def mapq = task.ext.mapq?:50
    def distance = task.ext.distance?:500
    def n_controls = task.ext.n_controls?:50
	def jvm = task.ext.jvm?:" -XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
"""
hostname 1>&2
mkdir -p TMP


shuf --random-source=${bam} "${controls}" | awk '(NR<= ${n_controls} )' > TMP/controls.list
test -s TMP/controls.list

java  ${jvm} \\
	-jar ${jvarkitJar()} \\
	samtransloc \\
	--mapq ${mapq} \\
	--controls  TMP/controls.list \\
	 --bed "${bed}" \\
	 --exclude "${exclude_bed}" \\
	 --distance ${distance} \\
	 -R ${fasta} \\
	 "${bam}" > TMP/jeter.json

if grep -q sample TMP/jeter.json
then
	mv  -v TMP/jeter.json "${prefix}.json"
fi

cat << EOF > versions.yml
${task.process}:
    jvarkit: "\$(java -jar ${jvarkitJar()} --version)"
EOF
"""
}


process DOWNLOAD_CHAIN_SELF {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta ),path(dict)
	tuple val(meta2),path(blacklist)
output:
	tuple val(meta),path("*.bed"),emit:bed
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.self.chain"
	def url = task.ext.url?:"https://hgdownload.cse.ucsc.edu/goldenPath/${meta.ucsc_name}/database/chainSelf.txt.gz"
	def curl = "wget  --no-check-certificate -O "
"""
mkdir -p TMP

set -x

${curl} TMP/jeter.txt.gz "${url}" 

# test archive
gunzip -t TMP/jeter.txt.gz



# extract first data
gunzip -c TMP/jeter.txt.gz |\\
	cut -f3,5,6 |\\
	uniq |\\
	LC_ALL=C sort -T TMP -t \$'\\t' -k1,1 -k2,2n -S ${task.memory.giga}G |\\
	bedtools merge > TMP/jeter.a

tail TMP/jeter.a  1>&2


# extract second data
gunzip -c TMP/jeter.txt.gz |\\
	cut -f 7,10,11 |\\
	LC_ALL=C sort -T TMP -t \$'\\t' -k1,1 -k2,2n -S ${task.memory.giga}G |\\
	bedtools merge > TMP/jeter.b
	
tail TMP/jeter.b  1>&2

if ${blacklist?true:false}
then
	LC_ALL=C sort -T TMP -t \$'\\t' -k1,1 -k2,2n -S ${task.memory.giga}G "${blacklist}" > TMP/jeter.c
	tail TMP/jeter.c  1>&2
fi

LC_ALL=C sort -T TMP -t '\t' -k1,1 -k2,2n   -S ${task.memory.giga}G --merge \\
	TMP/jeter.a \\
	TMP/jeter.b \\
	${blacklist?"TMP/jeter.c":""} > TMP/jeter.d

awk -F '\t' '(NF!=3)' TMP/jeter.d 1>&2

bedtools merge -i TMP/jeter.d > TMP/jeter.bed
	
mv -v TMP/jeter.bed "${prefix}.bed"


cat << EOF > versions.yml
${task.process}:
	url : "${url}"
    bedtools: "\$(bedtools --version | awk '{print \$NF}')"
EOF

"""
}
