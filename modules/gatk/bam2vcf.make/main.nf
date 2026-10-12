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
include {jvarkitJar } from '../../../modules/utils/functions.nf'

process GATK_BAM2VCF_MAKE {
tag "${bed.name}"
label "process_single"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path("_reference.fa")
	tuple val(meta2),path("_reference.fa.fai")
	tuple val(meta3),path("_reference.dict")
	tuple val(meta4),path(dbsnp),path(dbsnp_tbi)
	tuple val(meta5),path(pedigree)
	tuple val(meta6),path("REFS/*")	
	tuple val(meta),path(bam_and_bai_files),path(bed)
output:
	tuple  val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),path(bed),optional:true,emit:vcf
	path("versions.yml"),emit:versions
script:
	def fasta = "_reference.fa";
	def prefix = task.ext.prefix?:"${bed.name}"
	def jvm = "-Xmx${task.memory.giga}g -XX:-UsePerfData  -DGATK_STACKTRACE_ON_USER_EXCEPTION=true"
    def n_parallel_jobs = task.cpus
    def memory_giga_per_hc =  java.lang.Math.max((1 as int),((task.memory.giga/n_parallel_jobs) as int))
	// def batch_size = task.ext.batch_size?:100
	def args2 = task.ext.args2?:""
"""
hostname 1>&2
mkdir -p TMP/BEDS REFS 
set -x

cat "${moduleDir}/makefile.template" > Makefile

touch TMP/samples.txt
find \${PWD}/REFS/ \\( -name "*.fa" -o  -name "*.fna" -o -name "*.fasta" \\) | sort -T TMP -V >> TMP/references.list

if ${bam_and_bai_files instanceof Path && bam_and_bai_files.name.endsWith(".list")}
then

cat "${bam_and_bai_files.name}" | grep 'am\$' | samtools samples -f "${fasta}" -F TMP/references.list | sort -t '\t' -k1,1 > TMP/bams.tsv

else

cat << 'EOF' | grep am | samtools samples -f "${fasta}" -F TMP/references.list | sort -t '\t' -k1,1 > TMP/bams.tsv
${bam_and_bai_files instanceof Path && bam_and_bai_files.name.endsWith(".list")?"":bam_and_bai_files.findAll{F->F.name.endsWith(".cram") || F.name.endsWith(".bam")}.join("\n")}
EOF

fi

test -s TMP/bams.tsv

awk -F '\t' '{printf("\$(eval \$(call run1,%s,%s,%s))\\n",\$1,\$2,\$3);}'  TMP/bams.tsv >> Makefile
awk -F '\t' 'BEGIN {printf("\\nTMP/gvcfs.list: ");} { printf(" TMP/%s.g.vcf.gz",\$1);} END{printf("\\n\trm -f \$@\\n");}'  TMP/bams.tsv >> Makefile
awk -F '\t' '{printf("\techo TMP/%s.g.vcf.gz >> \$@\\n",\$1);}'  TMP/bams.tsv >> Makefile


WINDOW_SIZE=\$(awk -F '\t' 'BEGIN{T=0;} {T+=(int(\$3)-int(\$2));} END {N=T/${task.cpus};if(N<100) N=100; printf("%d\\n",N)}' "${bed}")


bedtools makewindows -w \${WINDOW_SIZE} -b "${bed}" |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	java ${jvm} -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} bedcluster --reference "${fasta}" --consecutive --chromosome --size \${WINDOW_SIZE} -o TMP/BEDS --prefix split


find  TMP/BEDS/ -type f -name "split*.bed" |sort > TMP/split.list

awk -F '\t' '{printf("\$(eval \$(call run2,split.%d,%s))\\n",NR,\$0);}' TMP/split.list  >> Makefile

awk -F '\t' 'BEGIN {printf("\\nTMP/vcfs.list: ");} { printf(" TMP/split.%d.vcf.gz",NR);}END{printf("\\n\trm -f \$@\\n");}'   TMP/split.list >> Makefile
awk -F '\t' '{printf("\techo TMP/split.%d.vcf.gz >> \$@\\n",NR);}' TMP/split.list >> Makefile


cat -n Makefile 1>&2


# just check Make is ok
make -n  BED=${bed}  1>&2

# run make
make -j ${n_parallel_jobs} --keep-going  \\
    MEMORY_PER_TASK=${memory_giga_per_hc}G \\
    BED=${bed} \\
	CPUS=1 \\
	DBSNP=${dbsnp?dbsnp:""} \\
	ARGS2="${args2}" 1>&2 || \\
	make -j 1 --no-keep-going  \\
		MEMORY_PER_TASK=${task.memory.giga}G \\
		BED=${bed} \\
		CPUS=${task.cpus} \\
		DBSNP=${dbsnp?dbsnp:""} \\
		ARGS2="${args2}" 1>&2



if test \$(bcftools query -f "\\n" TMP/jeter.vcf.gz |wc -l) -gt 0
then
	mv -v TMP/jeter.vcf.gz "${prefix}.vcf.gz"
	mv -v TMP/jeter.vcf.gz.tbi "${prefix}.vcf.gz.tbi"
fi


cat << EOF > versions.yml
${task.process}:
    gatk: "\$((gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""

stub:
def prefix = task.ext.prefix?:"${bed.name}"
"""
touch versions.yml "${prefix}.vcf.gz" "${prefix}.vcf.gz.tbi"
"""
}
