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
include {parseBoolean    } from '../../../modules/utils/functions.nf'

process REVERT_SAM {
tag "${meta.id}"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
label "process_single"
afterScript 'rm -rf TMP'
input:
    tuple val(meta ),path(bam)
output:
	tuple val(meta),path("*.bam", arity: '1..*'),emit:bams // multiple if output_map==true
	tuple val(meta),path("*.tsv"),optional:true,emit:output_map//only if output_map==true
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.reverted"
	def args1 =  task.ext.args1?:""
    if(task.ext.output_map==null) exit(-1,"REVERT_SAM: undefined task.ext.output_map ${task.ext}")
    def output_map = parseBoolean(task.ext.output_map)
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
"""
hostname 1>&2
mkdir -p TMP/OUT


gatk --java-options "${jvm}" RevertSam \\
    ${args1} \\
    -I "${bam}" \\
    --VALIDATION_STRINGENCY LENIENT \\
   ${output_map?"--OUTPUT_MAP TMP/jeter.tsv -O TMP/OUT":"-O TMP/OUT/jeter.bam"}

if ${output_map}
then
    mv -v TMP/OUT/*.bam ./
    mv  TMP/jeter.tsv "${prefix}.output_map.tsv"
else
    mv -v TMP/OUT/jeter.bam "${prefix}.bam"
fi

cat << EOF > versions.yml
${task.process}:
    gatk: "\$((gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""

stub:
	def prefix = task.ext.prefix?:"${meta.id}.reverted"
"""
touch versions.yml ${prefix}.bam
"""
}
