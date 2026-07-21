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

process SAMPLOT {
tag "${meta.id?:""} ${contig}:${start}-${end} (${type})"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/samplot.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
    tuple val(meta3),path(gatk_pedigree)
    tuple val(meta4),path(gff3),path(gff3_idx)
    tuple val(meta5),path(tabix),path(tabix_tbi)//annotation optional
	tuple val(meta6),path("BAMS/*")
    tuple val(meta ),path(vcf),path(vcfidx)
output:
	tuple val(meta),path("*.pdf"),emit:pdf
	path("versions.yml"),emit:versions
script:
	def args1 = task.ext.args1?:""
	def prefix = task.ext.prefix?:"${vcf.name}.samplot"
"""
hostname 1>&2
mkdir -p TMP/IMAGES

find BAMS/ \\( -name "*.bam" -o -name "*.cram" \\) |\\
    samtools samples |\\
    sort -T TMP -t '\t' -k1,1 -k2,2 > TMP/jeter.csv

samplot plot \\
    ${args1} \\
    -n \$(cut -f 1 TMP/jeter.csv | pastet -s -d ' ') \\
    -b \$(cut -f 2 TMP/jeter.csv | pastet -s -d ' ') \\
    -O pdf \\
    -d TMP/IMAGES \\
    ${gatk_pedigree?"--ped \"${gatk_pedigree}\"":""} \\
    -t '${type}' \\
    ${gff3?"-T \"${gff3}\"":""} \\
    ${tabix?"-A \"${tabix}\"":""} \\
    -r "${fasta}"

mv -v TMP/IMAGES/*.pdf ./

cat << EOF > versions.yml
"${task.process}":
    samplot: todo
EOF
"""

stub:
    def prefix = task.ext.prefix?:"${vcf.name}.samplot"
"""
touch ${prefix}.pdf
"""
}

