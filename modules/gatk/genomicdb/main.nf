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
process GENOMICDB_IMPORT_AND_GENOTYPE {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
        tuple val(meta1),path(fasta)
        tuple val(meta2),path(fai)
        tuple val(meta3),path(dict)
		tuple val(meta4),path(dbsnp),path(dbsnp_tbi)
        tuple val(meta5),path(bed)
        tuple val(meta ),path("VCFS/*")
output:
	    tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),path(bed),emit:vcf
        path("versions.yml"),emit:versions
script:
	def batchSize = task.ext.batchSize?:-1
	def max_alternate_alleles= task.ext.max_alternate_alleles?:6
	def prefix = task.ext.prefix?:"${meta.id}"
    def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP  --enable-native-access=ALL-UNNAMED"
    def args1 = task.ext.args1?:"--bypass-feature-reader"
    def args2 = task.ext.args2?:"-G StandardAnnotation -G StandardHCAnnotation"
"""
hostname 1>&2
mkdir -p TMP
set -x

find ./VCFS -name "*.vcf.gz" | sort -T TMP > TMP/jeter.list
test -s TMP/jeter.list

SQRT=`awk 'END{X=NR;if(X<10){print(X);} else {z=sqrt(X); print (z==int(z)?z:int(z)+1);}}' TMP/jeter.list`

gatk --java-options "${jvm}" GenomicsDBImport \\
        -R ${fasta} \\
        ${args1} \\
        --batch-size ${(batchSize as int) <= 0 ? "\${SQRT}" : "${batchSize}"} \\
        ${(task.cpus as int) > 1 ? "  --reader-threads ${task.cpus}" : "" } \\
        -L "${bed}" \\
        --variant TMP/jeter.list \\
        --genomicsdb-workspace-path "TMP/database"


gatk --java-options "${jvm}" GenotypeGVCFs \\
        -R "${fasta}"  \\
        -V "gendb://TMP/database" \\
        -L "${bed}" \\
        ${dbsnp?"--dbsnp ${dbsnp}":""} \\
       --max-alternate-alleles ${max_alternate_alleles} \\
       ${args2} \\
       -O "TMP/jeter.vcf.gz"

mv -v TMP/jeter.vcf.gz "${prefix}.vcf.gz"
mv -v TMP/jeter.vcf.gz.tbi "${prefix}.vcf.gz.tbi"
rm -rf TMP

cat << EOF > versions.yml
${task.process}:
    gatk: "\$((gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""

stub:
def prefix=task.ext.prefix?:"${meta.id}"
"""
touch "${prefix}.vcf.gz" "${prefix}.vcf.gz.tbi" versions.yml
"""
}
