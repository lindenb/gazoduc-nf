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
include { jvarkitJar  } from '../../../modules/utils/functions.nf'

process DOWNSAMPLE_BAM_TO_COVERAGE {
	label "process_single"
	tag "${meta.id?:""} "
	afterScript "rm -rf TMP"
	conda "${moduleDir}/../../../conda/bioinfo.01.yml"
	input:
		tuple val(meta1 ),path(fasta)
		tuple val(meta2 ),path(fai)
		tuple val(meta3 ),path(dict)
        tuple val(meta  ),path(bam),path(bai)
	output:
		tuple val(meta), path("*.bam"),path("*.bai"),optional:true,emit:bam
		tuple val(meta), path("*.cram"),path("*.crai"),optional:true,emit:cram
		tuple val(meta), path("*.R1.fastq.gz"),optional:true,emit:R1
		tuple val(meta), path("*.R2.fastq.gz"),optional:true,emit:R2
		tuple val(meta), path("*.R0.fastq.gz"),optional:true,emit:R0
		tuple val(meta), path("*.bed"),optional:true,emit:bed
		path("versions.yml"),emit:versions
	script:
		def args1 = task.ext.args1?:""
        def prefix = task.ext.prefix?:"${meta.id}.downsample"
        def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
		def write_cram = task.ext.write_cram!=null &&  task.ext.write_cram==true
		def write_bam = task.ext.write_bam!=null &&  task.ext.write_bam==true
		def write_R1 = task.ext.write_R1!=null &&  task.ext.write_R1==true
		def write_R2 = task.ext.write_R2!=null &&  task.ext.write_R2==true
		def write_R0 = task.ext.write_R0!=null &&  task.ext.write_R0==true
		def level = 9
		if(write_cram && write_bam) exit(-1,"cannot write bam and cram")
		if(!write_cram && !write_bam && !write_R1 && !write_R0)  exit(-1,"nothing to write ?")
 """
	hostname 1>&2
    mkdir -p TMP

	# collate
	samtools collate \\
			--reference "${fasta}" \\
			-f \\
			-u \\
			--threads ${(task.cpus as int)-1} \\
			-O \\
			--no-PG \\
			${bam} TMP/tmp.collate |\\
   		${jvarkit} downsamplebam2cov  \\
				-R ${fasta} \\
				${write_bam ||write_cram ?"--out TMP/jeter.bam":""} \\
				${write_R1?"-R1 TMP/${prefix}.R1.fastq.gz":""} \\
				${write_R2?"-R2 TMP/${prefix}.R2.fastq.gz":""} \\
				${write_R0?"-R0 TMP/${prefix}.R0.fastq.gz":""} \\
				--write-depths  TMP/${prefix}.bed \\
				${args1}


if ${write_bam ||write_cram}
then

samtools sort \\
        -m '${java.lang.Math.max((1 as int), ((task.memory.giga as int) / (task.cpus as int) as int))}G' \\
        --threads ${task.cpus} \\
        -o TMP/jeter2.bam \\
	${write_bam?"-l ${level}":""} \\
        -O BAM \\
        -T TMP/tmp \\
        TMP/jeter.bam

mv TMP/jeter2.bam TMP/jeter.bam

fi


if ${write_cram}
then
		samtools view  \\
		--threads ${task.cpus} \\
		--reference "${fasta}" \\
		-O "CRAM,level=${level}" \\
		-o TMP/jeter.cram \\
		TMP/jeter.bam

	samtools index \\
		--threads ${task.cpus} \\
		TMP/jeter.cram

	mv -v TMP/jeter.cram "./${prefix}.cram"
	mv -v TMP/jeter.cram.crai "./${prefix}.cram.crai"
fi

if ${write_bam}
then


	samtools index \\
		--threads ${task.cpus} \\
		TMP/jeter.bam

	mv -v TMP/jeter.bam "./${prefix}.bam" 
	mv -v TMP/jeter.bam.bai "./${prefix}.bam.bai" 

fi

${write_R1?"mv TMP/${prefix}.R1.fastq.gz ./":""}
${write_R2?"mv TMP/${prefix}.R2.fastq.gz ./":""}
${write_R0?"mv TMP/${prefix}.R0.fastq.gz ./":""}

mv TMP/${prefix}.bed .

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(${jvarkit} --version)"
EOF
	"""
	
stub: 
    def prefix = task.ext.prefix?:"${meta.id}.downsample"
"""
touch versions.yml   ${prefix}.bed
"""
}
