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

process GTF_RETROCOPY {
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
tag "${meta.id}"
input:
	tuple val(meta1),path(gtf)
	tuple val(meta2),path(known)
	tuple val(meta ),path(vcf),path(tbi)
output:
	tuple val(meta ),path("*.vcf.gz"),path("*.vcf.gz.tbi"),optional:true,emit:vcf
	path("versions.yml"),emit:versions
script:
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -Djava.io.tmpdir=TMP"
	def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
	def prefix  = task.ext.prefix?:"${meta.id}.retrocopy"
	def args1 = task.ext.args1?:""
"""
hostname 1>&2
mkdir -p TMP

${jvarkit} gtfretrocopy \\
		${args1} \\
		--gtf "${gtf}" \\
		${known?"--known \"${known}\"":""} \\
		"${vcf}" > TMP/jeter.vcf

bcftools sort \\
	--max-mem "${task.memory.giga}G" \\
	-T TMP/tmp \\
	-o "TMP/jeter.vcf.gz" \\
	-O z \\
	TMP/jeter.vcf


if test \$(bcftools query -f "\\n" TMP/jeter.vcf.gz |wc -l) -gt 0
then
	bcftools index -f -t "TMP/jeter.vcf.gz"

	mv -v "TMP/jeter.vcf.gz" ${prefix}.vcf.gz
	mv -v "TMP/jeter.vcf.gz.tbi" ${prefix}.vcf.gz.tbi
fi

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(${jvarkit} --version)"
EOF
"""

stub:
 def prefix  = task.ext.prefix?:"${meta.id}.retrocopy"
"""
touch versions.yml  ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""

}
