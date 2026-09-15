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

process JVARKIT_VCFALPHAGENOME {
	label "process_single"
	conda "${moduleDir}/../../../conda/bioinfo.01.yml"
	afterScript "rm -rf TMP"
	tag "${meta.id}"
	input:
		tuple val(meta1 ),path(annot1_vcf),path(annot1_vcf_idx) //impact score
		tuple val(meta2 ),path(annot2_vcf),path(annot2_vcf_idx) //splice
		tuple val(meta ),path(vcf)
	output:
		tuple val(meta ),path("*.vcf.gz"),emit:vcf
		path("versions.yml"),emit:versions
	script:
		def args1 = task.ext.args1?:""
		def args2 = task.ext.args2?:""
		def args3 = task.ext.args3?:""
		def prefix  = task.ext.prefix?:"${meta.id}.alphagenome"
		def jvm = task.ext.jvm?:" -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
		def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
	"""
	hostname 1>&2
	set -o pipefail

	mkdir -p TMP

	bcftools view  ${args1} "${vcf}" |\\
		${jvarkit} vcfalphagenome \\
				${annot1_vcf?"--impact '${annot1_vcf}'":""} \\
				${annot2_vcf?"--splicing '${annot2_vcf}'":""} \\
				${args2}  |\\
		bcftools view ${args3}  -O z -o TMP/${prefix}.vcf.gz

	mv TMP/${prefix}.vcf.gz ./

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(jvarkit --version)"
EOF
	"""
	
stub:
		def prefix  = task.ext.prefix?:"${meta.id}.alphagenome"
"""
touch versions.yml ${prefix}.vcf.gz
"""		
}
