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
include { makeKey } from '../../../modules/utils/functions.nf'



process COMBINEGVCFS_MAKE {
tag "${meta.id?:""} ${optional_bed?optional_bed.name:""} N=${gvcf_and_tbis.size()/2}"
label "process_single"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path("__reference.fa")
    tuple val(meta2),path("__reference.fa.fai")
    tuple val(meta3),path("__reference.dict")
    tuple val(meta),path(gvcf_and_tbis),path(optional_bed)
output:
    tuple val(meta),path("*.g.vcf.gz", arity: '1..*'),emit:gvcf
    tuple val(meta),path("*.g.vcf.gz.tbi", arity: '1..*'),emit:tbi
    path("versions.yml"),emit:versions
script:
   def prefix= task.ext.prefix?:"${makeKey([gvcf_and_tbis.sort(),optional_bed])}"
   // def args1 = task.ext.args1?:"-G StandardAnnotation -G AS_StandardAnnotation"
   // def args2 = task.ext.args2?:""
   def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -XX:-UsePerfData"
   def n_gvcfs = gvcf_and_tbis.findAll{F->F.name.endsWith(".g.vcf.gz")}.size()
   def n_gvcf_per_group = java.lang.Math.max((1 as int), ((n_gvcfs/task.cpus) as int))
   def n_groups = java.lang.Math.max((1 as int), ((n_gvcfs/n_gvcf_per_group) as int));
   def n_parallel_jobs = java.lang.Math.min(n_groups,task.cpus)
   def memory_giga_per_combinegvcfs= task.ext.memory_giga_per_combinegvcfs?:"${java.lang.Math.max((1 as int),((task.memory.giga/n_parallel_jobs) as int))}"
"""
hostname 1>&2
mkdir -p TMP
set -x

cat << EOF | grep 'vcf\\.gz\$' | sort -T TMP > TMP/gvcfs.list
${gvcf_and_tbis.join("\n")}
EOF

test -s TMP/gvcfs.list

split -a 9 --additional-suffix=.list --lines=${n_gvcf_per_group} TMP/gvcfs.list TMP/split.

find TMP/ -type f -name "split.*.list" | sort -T TMP > TMP/list2.txt


cp -v "${moduleDir}/makefile.template" Makefile

awk -F ',' '{printf("\$(eval \$(call run,${prefix}.%d,%s))\\n",NR,\$0);}' TMP/list2.txt >> Makefile

awk -F '\t' 'BEGIN {printf("\\nall2: ");} { printf(" TMP/${prefix}.%d.g.vcf.gz",NR);} END{printf("\\n\techo \$^\\n");}' TMP/list2.txt >> Makefile


cat -n Makefile 1>&2


# just check Make is ok
make -n 1>&2

# run make, if it fails, try to run all memory on one node
make -j ${n_parallel_jobs} --keep-going \\
    MEMORY_PER_TASK=${memory_giga_per_combinegvcfs}G \\
    BED=${optional_bed?optional_bed:""} || \
	make -j 1 --stop \\
	    MEMORY_PER_TASK=${task.memory.giga}G \\
	    BED=${optional_bed?optional_bed:""}

mv -v TMP/*.g.vcf.gz ./
mv -v TMP/*.g.vcf.gz.tbi ./

cat << EOF > versions.yml
${task.process}:
    samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
    bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
    gatk: "\$((gatk  --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF

cat << EOF > versions.yml
${task.process}:
    gatk: "\$((gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""

stub:
	def prefix= task.ext.prefix?:"${makeKey([gvcf_and_tbis.sort(),optional_bed])}"
"""
touch "${prefix}.g.vcf.gz" "${prefix}.g.vcf.gz.tbi" versions.yml
"""
}
