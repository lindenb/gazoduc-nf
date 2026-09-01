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

process INDEXCOV_REBUILD_BAI {
    tag "${meta.id}"
    label "process_single"
    conda "${moduleDir}/../../../conda/bioinfo.01.yml"
    input:
        tuple val(meta1),path(fasta)
        tuple val(meta2),path(fai)
        tuple val(meta),path(bam)
    output:
	    tuple val(meta),path("*.bam"),path("*.bai"),emit: bam
        path "versions.yml",emit: versions
    script:
	    def mapq = task.ext.mapq?:1
        def prefix = task.ext.prefix?:"${meta.id}.rebuild"
"""
hostname 1>&2
mkdir -p TMP

# write header only
samtools view \\
    --header-only \\
    -O BAM  \\
    --threads ${task.cpus} \\
    -o "TMP/${prefix}.bam" \\
    --reference "${fasta}" \\
    "${bam}"

# hack about creating bam index. see main samtools manual
samtools view -F 3844 -q "${mapq}" --uncompressed \\
    --threads ${task.cpus} \\
    -o "/dev/null##idx##TMP/${prefix}.bam.bai" \\
    --write-index  -O BAM  \\
    --reference "${fasta}" \\
    "${bam}"


mv -v TMP/${prefix}.bam ./
mv -v TMP/${prefix}.bam.bai ./

cat <<- EOF > versions.yml
"${task.process}":
	samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
EOF
"""

stub:
        def prefix = task.ext.prefix?:"${meta.id}.rebuild"
"""
touch "${prefix}.bam" "${prefix}.bam.bai" versions.yml
"""
}
