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

process MUTECT2 {
tag "${meta.id?:""}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(optional_bed)
    tuple val(meta ),path(bam),path(bai)
output:
    tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
    tuple val(meta),path("*.vcf.gz.stats"),emit:stats
    path("versions.yml"),emit:versions
script:
   def prefix = task.ext.prefix?:(meta.id?:"${bam.name}${optional_bed?".${meta4.id}":""}")
   def args1  = task.ext.args1?:""
   def jvm =  task.ext.jvm?:"-XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -DGATK_STACKTRACE_ON_USER_EXCEPTION=true"
"""
hostname 1>&2
mkdir -p TMP


gatk --java-options "${jvm}" Mutect2 \\
    ${optional_bed?"-L \"${optional_bed.name}\"":""} \\
    -R "${fasta}" \\
    -I "${bam}" \\
    --native-pair-hmm-threads ${task.cpus} \\
    ${args1} \\
    -O "TMP/jeter.vcf.gz"

find TMP 1>&2

bcftools index --threads ${task.cpus} --force --tbi "TMP/jeter.vcf.gz"

mv "TMP/jeter.vcf.gz" ${prefix}.vcf.gz
mv "TMP/jeter.vcf.gz.tbi" ${prefix}.vcf.gz.tbi
mv "TMP/jeter.vcf.gz.stats" ${prefix}.vcf.gz.stats

cat << EOF > versions.yml
${task.process}:
    samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
    gatk: "\$((gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""


stub:
   def prefix = task.ext.prefix?:(meta.id?:"${bam.name}${optional_bed?".${meta4.id}":""}")
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""
}
