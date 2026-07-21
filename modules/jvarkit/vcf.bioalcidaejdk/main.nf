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
include { isBlank          } from '../../../modules/utils/functions.nf'
include { verify           } from '../../../modules/utils/functions.nf'
include { jvarkitJar       } from '../../../modules/utils/functions.nf'

process VCF_BIOALCIDAEJDK{
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
tag "${meta.id}"
input:
	tuple val(meta1 ),path(script_file) //optional or define expression
	tuple val(meta2 ),path(opt_ped)
	tuple val(meta ),path(vcf)
output:
	tuple val(meta ),path("*.txt"),emit:output
	path("versions.yml"),emit:versions
script:
    def has_script_file = (script_file?true:false)
    def expression = task.ext.expression?:""
    verify(
        (isBlank(expression) && has_script_file) ||
        (!has_script_file && !isBlank(expression)),
        "${task.process}: script file=${has_script_file} XOR expression=${expression} must be defined")
	def prefix  = task.ext.prefix?:"${meta.id}.${meta1.id}"
    def args1 = task.ext.args1?:""
    def args2 = task.ext.args2?:""
    def cmd = task.ext.cmd?:"cat"
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
    def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
"""

mkdir -p TMP

bcftools view ${args1} "${vcf}" |\\
${jvarkit} bioalcidaejdk \\
        ${opt_ped?"--pedigree \"${opt_ped}\"":""} \\
        ${has_script_file?"-f \"${script_file}\"":"-e '${expression}' "} \\
        ${args2} \\
       -F VCF |\\
       ${cmd} > TMP/jeter.txt


mv TMP/jeter.txt ${prefix}.txt

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(jvarkit --version)"
END_VERSIONS
"""

stub:
	def prefix  = task.ext.prefix?:"${meta.id}.${meta1.id}"
"""
touch versions.yml  ${prefix}.txt
"""
}
