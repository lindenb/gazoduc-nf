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
include { verify       } from '../../../modules/utils/functions.nf'
include { parseBoolean } from '../../../modules/utils/functions.nf'

process SAMTOOLS_SAMPLES {
tag "${meta.id?:""}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta1),path(reference_files)
    tuple val(meta ),path(bams)
output:
    tuple val(meta),path("*.tsv"),emit:samplesheet
    path("versions.yml"),emit:versions
script:
    verify(((bams instanceof Path) && bams.name.endsWith(".list")) || (bams instanceof List),"bam input should be an array of a path with '.list' suffix")
    verify(((reference_files instanceof Path) && (reference_files.name.endsWith(".list") || reference_files.name.endsWith("a")) || (reference_files instanceof List)),"reference input should be an array of a path with '.list' suffix or a path to an indexed fasta. got '${reference_files}'" )
    //if(bams instanceof List) verify(bams.size()>0,"bams list is empty ?")

    def args1 = task.ext.args1?:""
    // check sample is defined
    def check_sample = task.ext.check_sample==null || parseBoolean("${task.ext.check_sample}")
    // check no dup sample
    def check_dup = task.ext.check_dup==null || parseBoolean("${task.ext.check_dup}")
    // check fasta is known
    def check_ref = task.ext.check_ref==null || parseBoolean("${task.ext.check_ref}")
    def prefix = task.ext.prefix?:"${meta.id}."
"""
mkdir -p TMP


## extract BAM list

if ${(bams instanceof Path) && bams.name.endsWith(".list")}
then

    grep -E '\\.(bam|cram)\$'  '${bams}' > TMP/input.tsv || true

else


cat << EOF | { grep -E '\\.(bam|cram)\$' || true ; } > TMP/input.tsv
${(bams instanceof Path)?"":bams.collect{f->f.toRealPath()}.join("\n")}
EOF

fi


## extract REF list

if ${(reference_files instanceof Path) && reference_files.name.endsWith(".list")}
then

     grep -E '\\.(fa|fasta|fna)\$'  '${reference_files}' > TMP/references.tsv || true

elif ${(reference_files instanceof Path)}
then

    # input is path to fasta file, give full path to get fai
    echo '${reference_files instanceof Path?reference_files.toRealPath():""}' > TMP/references.tsv

else 


cat << EOF | { grep -E '\\.(fa|fasta|fna)\$' || true ; } > TMP/references.tsv
${(reference_files instanceof Path)?"":reference_files.collect{f->f.toRealPath()}.join("\n")}
EOF

fi

samtools samples \\
    -F TMP/references.tsv \\
    ${args1} < TMP/input.tsv > TMP/samplesheet.tsv

# check no missing sample in column 1
if ${check_sample}
then
	awk -F '\t' '(\$1==".")' TMP/samplesheet.tsv > TMP/sn.txt
	sed 's/^/MISSING RG:SM /' TMP/sn.txt 1>&2
	test ! -s TMP/sn.txt
fi

# check no missing ref in column 3
if ${check_ref}
then
	awk -F '\t' '(\$3==".")' TMP/samplesheet.tsv > TMP/fa.txt
	sed 's/^/MISSING REF /' TMP/fa.txt 1>&2
	test ! -s TMP/fa.txt
fi

# check duplicate sample or bam
if ${check_dup}
then

	cut -f1 TMP/samplesheet.tsv | sort | uniq -d > TMP/dups.txt
	sed 's/^/DUPLICATE SAMPLE: /' TMP/dups.txt 1>&2
	test ! -s TMP/dups.txt

	cut -f2 TMP/samplesheet.tsv | sort | uniq -d > TMP/dups.txt
	sed 's/^/DUPLICATE BAM: /' TMP/dups.txt 1>&2
	test ! -s TMP/dups.txt

fi



mv TMP/samplesheet.tsv ./${prefix}samplesheet.tsv



cat << END_VERSIONS > versions.yml
"${task.process}":
	samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""

stub:
"""
find \${PWD}/BAMS/ -name "*am" | sort -V | awk '{printf("S%d\t%s\t%s\\n",NR,\$0,"${params.fasta?:"."}");}'  > samplesheet.tsv
touch versions.yml
"""
}
