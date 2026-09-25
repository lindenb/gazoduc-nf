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

process FASTP_PAIRED {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/fastp.yml"
input:
    tuple val(meta),path(fastq_1),path(fastq_2)
output:
    tuple val(meta), path("*.R1.fastp.fq.gz"),path("*.R2.fastp.fq.gz"), emit: fastq
    tuple val(meta), path('*.json') ,emit: json
    tuple val(meta), path('*.html') ,emit: html
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
    def title = task.ext.title?:"${meta.id}"
    def args1 = task.ext.args1?:""
"""
mkdir -p TMP

fastp \\
    ${args1} \\
    --thread ${task.cpus} \\
    --json TMP/jeter.json \\
    --html TMP/jeter.html \\
    --report_title "${title}" \\
    -i "${fastq_1}" \\
    -I "${fastq_2}" \\
    -o "TMP/${prefix}.R1.fastp.fq.gz" \\
    -O "TMP/${prefix}.R2.fastp.fq.gz"
  

mv -v "TMP/${prefix}.R1.fastp.fq.gz" ./
mv -v "TMP/${prefix}.R2.fastp.fq.gz" ./
mv TMP/jeter.json "${prefix}.json"
mv TMP/jeter.html "${prefix}.html"

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    fastp: \$(fastp --version 2>&1 | sed -e "s/fastp //g")
END_VERSIONS
"""


stub:
    def prefix = task.ext.prefix?:"${meta.id}.fastp"
"""
touch versions.yml
touch "${prefix}.json"
touch "${prefix}.html" "${prefix}.R1.fastp.fq.gz" "${prefix}.R2.fastp.fq.gz"
"""
}
