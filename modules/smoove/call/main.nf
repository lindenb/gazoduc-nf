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

Apptainer> smoove  call -h
[smoove] 2026/07/23 15:18:58 starting with version 0.2.8
this runs lumpy ands sends output to {outdir}/{name}-smoove.vcf.gz if --genotype is requested, the output goes to {outdir}/{name}-smoove.genotyped.vcf.gz
Usage: smoove --name NAME --fasta FASTA [--exclude EXCLUDE] [--excludechroms EXCLUDECHROMS] [--processes PROCESSES] [--outdir OUTDIR] [--noextrafilters] [--support SUPPORT] [--genotype] [--duphold] [--removepr] BAMS [BAMS ...]

Positional arguments:
  BAMS                   path to bam(s) to call.

Options:
  --name NAME, -n NAME   project name used in output files.
  --fasta FASTA, -f FASTA
                         fasta file.
  --exclude EXCLUDE, -e EXCLUDE
                         BED of exclude regions.
  --excludechroms EXCLUDECHROMS, -C EXCLUDECHROMS
                         ignore SVs with either end in this comma-delimited list of chroms. If this starts with ~ it is treated as a regular expression to exclude. [default: hs37d5,~:,~^GL,~decoy]
  --processes PROCESSES, -p PROCESSES
                         number of processors to parallelize. [default: 3]
  --outdir OUTDIR, -o OUTDIR
                         output directory.
  --noextrafilters, -F   use lumpy_filter only without extra smoove filters.
  --support SUPPORT, -S SUPPORT
                         mininum support required to report a variant. [default: 4]
  --genotype             stream output to svtyper for genotyping
  --duphold, -d          run duphold on output. only works with --genotype
  --removepr, -x         remove PRPOS and PREND tags from INFO (only used with --gentoype).
  --help, -h             display this help and exit
*/



/**
 *
 * environ 20-30 minutes pour un WGS cram
 *
 */
process SMOOVE_CALL {
tag "${meta.id}"
label "process_short"
label "smoove"
afterScript  "rm -rf TMP TMP2"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta4),path(exclude_bed)
	tuple val(meta ),path(bam),path(bai)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def sample = task.ext.id?:meta.id
	def prefix = task.ext.prefix?:"${meta.id}-smoove.genotyped"
	def args1 = task.ext.args1?:""
"""
	hostname 1>&2
	mkdir -p TMP
	# smoove will write to the system TMPDIR. For large cohorts, make sure to set this to something with a lot of space
	mkdir -p TMP2
	export TMPDIR=\${PWD}/TMP2


    smoove call \\
		${args1} \\
		--outdir TMP2 \\
		${exclude_bed?"--exclude \"${exclude_bed}\"":""} \\
		--name ${sample} \\
		--fasta ${fasta} \\
		-p ${task.cpus} \\
		--genotype \\
		${bam}


	find TMP2 1>&2

	bcftools index \\
		--threads ${task.cpus} \\
		-f -t \\
		TMP2/${sample}-smoove.genotyped.vcf.gz


    mv -v TMP2/${sample}-smoove.genotyped.vcf.gz ./${prefix}.vcf.gz
    mv -v TMP2/${sample}-smoove.genotyped.vcf.gz.tbi ./${prefix}.vcf.gz.tbi
    

cat <<- EOF > versions.yml
"${task.process}":
    smoove: \$(smoove 2>&1 | awk '(NR==1) {print \$3;}')
EOF
"""

stub:
	def prefix = task.ext.prefix?:"${meta.id}-smoove.genotyped.vcf.gz"
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""
}
