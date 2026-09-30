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
process VARIANT_FILTRATION {
tag "${meta.id?:""}"
label "process_single" 
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(opt_interval)
    tuple val(meta5),path(mask_file),path(mask_file_tbi) // Any variant which overlaps entries from the provided mask file will be filtered.
    tuple val(meta ),path(vcf),path(tbi)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
    path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.variantflt"
    def args1 = task.ext.args1?:""
    def mask_name = task.ext.mask_name?:(mask_file?"${mask_file.baseName}":"")
    def jvm=task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
"""
mkdir -p TMP

gatk --java-options "${jvm}" VariantFiltration \\
    ${args1} \\
    ${opt_interval?"-L \"${opt_interval}\"":""} \\
    ${mask_file?"--mask \"${mask_file}\" --mask-name ${mask_name}":""} \\
    --variant \"${vcf}\" \\
    -O TMP/jeter.vcf.gz

mv TMP/jeter.vcf.gz "${prefix}.vcf.gz"
mv TMP/jeter.vcf.gz.tbi "${prefix}.vcf.gz.tbi"

cat << END_VERSIONS > versions.yml
"${task.process}":
	gatk: "\$((gatk --version 2> /dev/null  | paste -s -d ' ' ) || true)"
END_VERSIONS
"""

stub:
	def prefix = task.ext.prefix?:"${meta.id}.variantflt"

"""
touch ${prefix}.vcf ${prefix}.vcf.gz
"""
}
