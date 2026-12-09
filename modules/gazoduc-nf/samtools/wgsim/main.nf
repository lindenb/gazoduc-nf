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
process WGSIM {
tag "${meta.id?:""}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../../conda/samtools.yml"
input:
    tuple val(meta1),path(fasta)
    val(meta)

output:
    tuple val(meta),path("*.R1.fq.gz"),path("*.R2.fq.gz"),emit:fastq
    tuple val(meta),path("*.tsv"),emit:variants
    path("versions.yml"),emit:versions

script:
    def prefix = task.ext.prefix?:"${meta.id}"
    def args1 = task.ext.args1?:""
    def args2 = task.ext.args2?:""
"""
mkdir -p TMP

wgsim ${args1} ${fasta} TMP/${meta.id}.R1.fq TMP/${prefix}.R2.fq > TMP/${prefix}.variants.tsv

gzip ${args2} TMP/${prefix}.R1.fq
gzip ${args2} TMP/${prefix}.R2.fq

mv -v TMP/*.gz ./
mv -v TMP/*.tsv ./

cat << END_VERSIONS > versions.yml
"${task.process}":
	wgsim: "todo"
END_VERSIONS
"""


stub:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
touch ${prefix}.R1.fq.gz
touch ${prefix}.R2.fq.gz
touch ${prefix}.variants.tsv
touch versions.yml
"""
}
