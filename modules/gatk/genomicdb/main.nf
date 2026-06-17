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
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
        tuple val(meta1),path("__reference.fa")
        tuple val(meta2),path("__reference.fa.fai")
        tuple val(meta3),path("__reference.dict")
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
    def memory_giga_per_genotypegvcf = java.lang.Math.max(((task.memory.giga/task.cpus) as int),(1 as int))
"""
hostname 1>&2
mkdir -p TMP/BEDS
set -x

cat ${moduleDir}/makefile.template > Makefile

find ./VCFS -name "*.vcf.gz" | sort -T TMP > TMP/jeter.list
test -s TMP/jeter.list

SQRT=`awk 'END{X=NR;if(X<10){print(X);} else {z=sqrt(X); print (z==int(z)?z:int(z)+1);}}' TMP/jeter.list`

gatk --java-options "${jvm}" GenomicsDBImport \\
        -R __reference.fa \\
        ${args1} \\
        --batch-size ${(batchSize as int) <= 0 ? "\${SQRT}" : "${batchSize}"} \\
        ${(task.cpus as int) > 1 ? "  --reader-threads ${task.cpus}" : "" } \\
        -L "${bed}" \\
        --variant TMP/jeter.list \\
        --genomicsdb-workspace-path "TMP/database"

WINDOW_SIZE=\$(awk -F '\t' 'BEGIN{T=0;} {T+=(int(\$3)-int(\$2));} END {N=T/${task.cpus};if(N<100) N=100; printf("%d\\n",N)}' "${bed}")

bedtools makewindows -w \${WINDOW_SIZE} -b "${bed}" |\\
    sort -T TMP -t '\t' -k1,1 -k2,2n |\\
    bedtools split -i - -n 10 -a simple --prefix TMP/BEDS/split

find  TMP/BEDS/ -type f -name "split*.bed" |sort |\\
    awk -F '\t' '{printf("\$(eval \$(call run,split.%d,%s))\\n",NR,\$0);}'  >> Makefile

find  TMP/BEDS/ -type f -name "split*.bed" |sort |\\
    awk -F '\t' 'BEGIN {printf("TMP/jeter.vcf.gz: ");} { printf(" TMP/split.%d.vcf.gz",NR);} END{printf("\\n");}' >> Makefile

cat << 'EOF' >> Makefile
\tbcftools concat --no-version --threads ${task.cpus} --allow-overlaps --rm-dups exact -O z -o TMP/jeter.vcf.gz \$^

TMP/jeter.vcf.gz.tbi : TMP/jeter.vcf.gz
\tbcftools index -f -t  --threads ${task.cpus}  \$<

EOF

cat -n Makefile 1>&2

# just check it works
make -n

make -j ${task.cpus} \
    MEMORY_PER_TASK=${memory_giga_per_genotypegvcf}G \
    DBSNP=${dbsnp?"${dbsnp}":""} \
    ARGS2="--max-alternate-alleles ${max_alternate_alleles} ${args2}"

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
