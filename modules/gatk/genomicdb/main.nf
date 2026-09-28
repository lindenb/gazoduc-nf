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
include {jvarkitJar} from '../../../modules/utils/functions.nf'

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
    def fasta = "__reference.fa"
	def batchSize =(task.ext.batchSize?:-1) as int
	def max_alternate_alleles= task.ext.max_alternate_alleles?:6
	def prefix = task.ext.prefix?:"${meta.id}"
    def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP  --enable-native-access=ALL-UNNAMED"
    // def args1 = task.ext.args1?:"--bypass-feature-reader"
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



awk -F '\t' 'BEGIN {printf("\\nTMP/gvcfs.list: ");} { printf(" %s",\$1);} END{printf("\\n\trm -f \$@\\n");}' TMP/jeter.list >> Makefile
awk -F '\t' '{printf("\techo %s >> \$@\\n",\$1);}'  TMP/jeter.list >> Makefile


WINDOW_SIZE=\$(awk -F '\t' 'BEGIN{T=0;} {T+=(int(\$3)-int(\$2));} END {N=T/${task.cpus};if(N<100) N=100; printf("%d\\n",N)}' "${bed}")


bedtools makewindows -w \${WINDOW_SIZE} -b "${bed}" |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	java ${jvm} -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} bedcluster --reference "${fasta}" --consecutive --chromosome --size \${WINDOW_SIZE} -o TMP/BEDS --prefix split


find  TMP/BEDS/ -type f -name "split*.bed" |sort > TMP/split.list



awk -F '\t' '{printf("\$(eval \$(call run,split.%d,%s))\\n",NR,\$0);}' TMP/split.list >> Makefile

awk -F '\t' 'BEGIN {printf("\\nTMP/vcfs.list : ");} { printf(" TMP/split.%d.vcf.gz",NR);}END{printf("\\n\trm -f \$@\\n");}'   TMP/split.list >> Makefile
awk -F '\t' '{printf("\techo TMP/split.%d.vcf.gz >> \$@\\n",NR);}' TMP/split.list >> Makefile


cat -n Makefile 1>&2

# just check it works
make -n 1>&2

# run , if it fails  switch to 20 jobs, swith to ONE job in parallel
make -j ${task.cpus} --keep-going \\
    MEMORY_PER_TASK=${memory_giga_per_genotypegvcf}G \\
    DBSNP=${dbsnp?"${dbsnp}":""} \\
    BATCH_SIZE=${batchSize<0?100:batchSize} \\
    ARGS2="--max-alternate-alleles ${max_alternate_alleles} ${args2}" 1>&2 ||\\
	make -j 1 \\
		MEMORY_PER_TASK=${task.memory.giga}G \\
		DBSNP=${dbsnp?"${dbsnp}":""} \\
		BATCH_SIZE=${batchSize<0?100:batchSize} \\
		ARGS2="--max-alternate-alleles ${max_alternate_alleles} ${args2}"  1>&2 ||\\
		make -j 1 --stop \\
		    	MEMORY_PER_TASK=${task.memory.giga}G \\
		    	DBSNP=${dbsnp?"${dbsnp}":""} \\
        		BATCH_SIZE=1 \\
		        ARGS2="--max-alternate-alleles ${max_alternate_alleles} ${args2}"  1>&2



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
