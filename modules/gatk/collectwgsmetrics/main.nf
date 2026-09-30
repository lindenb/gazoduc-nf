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
process COLLECT_WGS_METRICS {
tag "${meta.id?:""}"
label "process_single" 
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(opt_interval)
    tuple val(meta),path(bam),path(bai)
output:
	tuple val(meta),path("*.metrics.txt"),emit:metrics
    tuple val(meta),path("*.metrics.table.tsv"),emit:metrics_table
    tuple val(meta),path("*.theoretical_sensitivity.txt"),emit:theoretical_sensitivity
    path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.wgsmetrics"
    def args1 = task.ext.args1?:""
    def read_length = task.ext.read_length?:150
    def jvm=task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
"""
mkdir -p TMP

gatk --java-options "${jvm}" CollectWgsMetrics \\
    ${args1} \\
    ${opt_interval?"--INTERVALS \"${opt_interval}\"":""} \\
    --REFERENCE_SEQUENCE "${fasta}" \\
    --READ_LENGTH ${read_length} \\
    --INPUT "${bam}" \\
    --THEORETICAL_SENSITIVITY_OUTPUT "${prefix}.theoretical_sensitivity.txt" \\
    --OUTPUT "${prefix}.metrics.txt" 1>&2

# extract metric as table
awk -F '\t' '(\$1=="GENOME_TERRITORY") {print;exit(0);}' "${prefix}.metrics.txt" |\\
    tr "\t" "\\n" > TMP/jeter.a
awk -F '\t' '(\$1=="GENOME_TERRITORY") {OK=1;next;} (OK==1) {print;exit(0);}' "${prefix}.metrics.txt" |\\
    tr "\t" "\\n" > TMP/jeter.b

paste TMP/jeter.a TMP/jeter.b > "${prefix}.metrics.table.tsv"

cat << END_VERSIONS > versions.yml
"${task.process}":
	gatk: "\$((gatk --version 2> /dev/null  | paste -s -d ' ' ) || true)"
END_VERSIONS
"""


stub:
	def prefix = task.ext.prefix?:"${meta.id}.wgsmetrics"

"""
touch ${prefix}.metrics.txt
"""
}
