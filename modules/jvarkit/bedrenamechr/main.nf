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

process JVARKIT_BED_RENAME_CONTIGS{
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
tag "${meta.id}"
input:
	tuple val(meta1),path(dict)
	tuple val(meta ),path(bed)
output:
	tuple val(meta ),path("*.bed"),emit:bed
	path("versions.yml"),emit:versions
script:
	def prefix  = task.ext.prefix?:"${meta.id}.${meta1.id}"
    def cmd1 = task.ext.cmd1?:"cat"
    def cmd2 = task.ext.cmd2?:"cat"
    def args1 = task.ext.args1?:""
    def convert = task.ext.convert?:"SKIP"
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
	def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
    def columns = task.ext.columns?:"1"
"""

mkdir -p TMP

${bed.name.endsWith(".gz")?"gunzip -c":"cat"} "${bed}" |\\
    ${cmd1} |\\
	${jvarkit} bedrenamechr \\
            --column ${columns} \\
			${args1} \\
            --convert ${convert} \\
			-R '${dict}' |\\
            ${cmd2} > TMP/jeter.bed


	mv TMP/jeter.bed ${prefix}.bed

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(jvarkit --version)"
END_VERSIONS
"""

stub:
	def prefix  = task.ext.prefix?:"${meta.id}.${meta1.id}"
"""
touch versions.yml  ${prefix}.bed
"""
}
