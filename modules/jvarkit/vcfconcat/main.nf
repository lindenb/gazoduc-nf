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

process JVARKIT_VCFCONCAT {
	label "process_single"
	conda "${moduleDir}/../../../conda/bioinfo.01.yml"
	afterScript "rm -rf TMP"
	tag "${meta.id}"
	input:
		tuple val(meta  ),path(vcfs)
	output:
		tuple val(meta ),path("*.vcf.gz"),optional:true,emit:vcf
		path("versions.yml"),emit:versions
	script:
        def jvm = " -XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
        def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
        def args1 = task.ext.args1?:""
        def args2 = task.ext.args2?:""
        def prefix =  task.ext.prefix?:"${meta.id}.vcfconcat"
	"""
	mkdir -p TMP

cat << EOF | grep -v ' ^\$' | sort -T TMP -V > TMP/jeter.list
${(vcfs instanceof List)?vcfs.join("\n"):"${vcfs}"}
EOF

	${jvarkit} vcfconcat \\
        ${args1} \\
        TMP/jeter.list | \\
		bcftools view ${args2} -O z -o TMP/jeter.vcf.gz

    if test \$(bcftools query -f '\\n'  TMP/jeter.vcf.gz |wc -l) -gt 0
	then
		mv TMP/jeter.vcf.gz ${prefix}.vcf.gz
	fi

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(jvarkit --version)"
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
	"""


stub:
	def prefix = "${meta.id}.concat"
"""
touch versions.yml ${prefix}.vcf.gz 
"""
}
