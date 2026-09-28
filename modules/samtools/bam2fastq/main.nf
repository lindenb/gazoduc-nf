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
/*
Usage: samtools collate [options...] <in.bam> [<prefix>]

Options:
      -O       Output to stdout
      -o       Output file name (use prefix if not set)
      -u       Uncompressed BAM output
      -f       Fast (only primary alignments)
      -r       Working reads stored (with -f) [10000]
      -l INT   Compression level [1]
      -n INT   Number of temporary files [64]
      -T PREFIX
               Write temporary files to PREFIX.nnnn.bam
      --no-PG  do not add a PG line
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

*/

process BAM_TO_FASTQ {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/samtools.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(opt_bed)
	tuple val(meta ),path(bam),path(bai)
output:
	tuple val(meta),path("*.paired.R1.fq.gz"),emit:R1
	tuple val(meta),path("*.paired.R2.fq.gz"),emit:R2
	tuple val(meta),path("*.singleton.fq.gz"),emit:singleton
	tuple val(meta),path("*.other.fq.gz"),emit:other
	path("versions.yml"),emit:versions
script:
	def has_bed = opt_bed?true:false
	def reference_arg = (fasta?"--reference \"${fasta}\"":"")
	def args1 = task.ext.args1?:"" // e.g: --fetch-pairs
	def args2 = task.ext.args2?:"" 
	def prefix = task.ext.prefix?:"${meta.id}"
"""
hostname 1>&2
set -o pipefail

mkdir -p TMP


# extract reads
if ${has_bed}
then
	samtools view  \\
		--fast \\
		--threads ${task.cpus} \\
		${args1} \\
		${reference_arg} \\
		-M \\
		-O BAM \\
		-o TMP/jeter.bam \\
		--regions-file "${opt_bed}" \\
		"${bam}"
fi


# collate
samtools collate \\
	${args2} \\
	-f \\
	--threads ${task.cpus} \\
	-O \\
	-u \\
	--no-PG \\
	${reference_arg} \\
	"${has_bed ? "TMP/jeter.bam":"${bam}"}" TMP/tmp.collate |\\
	samtools fastq \\
		-n \\
		--threads 1 \\
		-1 TMP/${prefix}.paired.R1.fq.gz \\
		-2 TMP/${prefix}.paired.R2.fq.gz \\
		-s TMP/${prefix}.singleton.fq.gz \\
		-0 TMP/${prefix}.other.fq.gz



mv -v TMP/${prefix}*.fq.gz ./

cat << END_VERSIONS > versions.yml
"${task.process}":
	samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""
stub:
"""
touch ${meta.id}.paired.R1.fq.gz
touch ${meta.id}.paired.R2.fq.gz
touch ${meta.id}.singleton.fq.gz
touch ${meta.id}.other.fq.gz
touch versions.yml
"""
}
