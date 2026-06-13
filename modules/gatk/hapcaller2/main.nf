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
/**

inspired by Thimothée Chaumier's snakemake

*/
process HAPLOTYPECALLER {
tag "${meta.id?:""} ${optional_bed?optional_bed.name:""} N=${bam_and_bai_files.size()/2}"
label "process_single"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path("__reference.fa")
    tuple val(meta2),path("__reference.fa.fai")
    tuple val(meta3),path("__reference.dict")
    tuple val(meta4),path("REFS/*") //bag fasta/fai will be used change the dict if ref(bam) is not the fasta
    tuple val(meta5),path(optional_bed)
    tuple val(meta ),path(bam_and_bai_files)
output:
    tuple val(meta),path("*.g.vcf.gz"    , arity: '1..*'),emit:gvcf
    tuple val(meta),path("*.g.vcf.gz.tbi", arity: '1..*'),emit:tbi
    path("versions.yml"),emit:versions
script:
    def n_bams= bam_and_bai_files.size()/2
    def n_parallel_jobs = ((task.ext.n_parallel_jobs?:n_bams) as int)
    def memory_giga_per_hc= task.ext.memory_giga_per_hc?:"${java.lang.Math.max((1 as int),((task.memory.giga/n_parallel_jobs) as int))}"
    def cpus_per_haplotypecaller = task.ext.cpus_per_haplotypecaller?:java.lang.Math.max((1 as int),((task.cpus/n_parallel_jobs) as int))
"""
hostname 1>&2
mkdir -p TMP
set -x

cat "${moduleDir}/makefile.template" > Makefile

cat << EOF |grep -E '\\.(bam|cram)\$' | sort -T TMP > TMP/bams.list
${bam_and_bai_files.join("\n")}
EOF

test -s TMP/bams.list

# if not build because no other ref
mkdir -p REFS
find \${PWD}/REFS/ \\( -name "*.fasta" -o -name "*.fa" -o -name "*.fna" \\) >> TMP/references.txt

samtools samples -f __reference.fa -F TMP/references.txt  < TMP/bams.list |\\
    awk -F '\t' '{printf("\$(eval \$(call run,%s,%s,%s))\\n",\$1,\$2,\$3);}' >> Makefile

samtools samples < TMP/bams.list |\\
    awk -F '\t' 'BEGIN {printf("\\nall2: ");} { printf(" TMP/%s.g.vcf.gz",\$1);} END{printf("\\n\techo \$^\\n");}' >> Makefile


cat -n Makefile 1>&2


# just check Make is ok
make -n 1>&2

make -j ${n_parallel_jobs} \\
    CPUS=${cpus_per_haplotypecaller} \\
    MEMORY_PER_TASK=${memory_giga_per_hc}G \\
    BED=${optional_bed?optional_bed:""}

mv -v TMP/*.g.vcf.gz ./
mv -v TMP/*.g.vcf.gz.tbi ./

cat << EOF > versions.yml
${task.process}:
    samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
    bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
    gatk: "\$((gatk  --version 2> /dev/null  | paste -s -d ' ' ) || true)"
EOF
"""

stub:


"""
touch S1.g.vcf.gz S2.g.vcf.gz S3.g.vcf.gz
touch S1.g.vcf.gz.tbi S2.g.vcf.gz.tbi S3.g.vcf.gz.tbi 
touch versions.yml
"""
}
