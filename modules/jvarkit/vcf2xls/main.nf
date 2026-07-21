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
/* the horror... the horror.. i was asked to write this */
include { jvarkitJar  } from '../../../modules/utils/functions.nf'

process JVARKIT_VCF_TO_XLS {
	label "process_single"
	conda "${moduleDir}/../../../conda/bioinfo.01.yml"
	afterScript "rm -rf TMP"
	tag "${meta.id}"
	input:
		tuple val(meta ),path(vcf)
	output:
		tuple val(meta),path("*.tsv"),emit:tsv
		path("versions.yml"),emit:versions
	script:
		def args1 = task.ext.args1?:""
		def jvm = task.ext.jvm?:"-Djava.io.tmpdir=TMP -Xmx${task.memory.giga}G"
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
        def prefix = task.ext.prefix?:"${meta.id}.tabular"
"""
mkdir -p TMP

${jvarkit} vcf2xls ${args1} "${vcf}"  > TMP/jeter.tsv
    
mv -v TMP/jeter.tsv ${prefix}.tsv

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(jvarkit --version)"
EOF
	"""

stub:
    def prefix = task.ext.prefix?:"${meta.id}.tabular"
"""
touch versions.yml ${prefix}.tsv
"""
}
