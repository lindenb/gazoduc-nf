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

[smoove] 2026/07/23 15:23:11 starting with version 0.2.8
Usage: smoove --name NAME [--outdir OUTDIR] --fasta FASTA [--removepr] [--duphold] [--processes PROCESSES] --vcf VCF BAMS [BAMS ...]

Positional arguments:
  BAMS                   path to bam to call.

Options:
  --name NAME, -n NAME   project name used in output files.
  --outdir OUTDIR, -o OUTDIR
                         output directory.
  --fasta FASTA, -f FASTA
                         fasta file.
  --removepr, -x         remove PRPOS and PREND tags from INFO.
  --duphold, -d          run duphold on output.
  --processes PROCESSES, -p PROCESSES
                         number of processors to use. [default: 3]
  --vcf VCF, -v VCF      vcf to genotype (use - for stdin). [default: -]
  --help, -h             display this help and exit

*/


process SMOOVE_GENOTYPE {
label "process_short"
label "smoove"
tag "${meta.id}"
afterScript  "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(sitesvcf),path(sitesvcfidx)
	tuple val(meta ),path(bam),path(bai)

output:
	tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def sample=meta.id
	def args1 = task.ext.args1?:""
	def prefix = task.ext.prefix?:"${meta.id}.genotyped"
"""
	hostname 1>&2
	# smoove will write to the system TMPDIR. For large cohorts, make sure to set this to something with a lot of space
	mkdir -p TMP/TMP2
	export TMPDIR=\${PWD}/TMP/TMP2

	smoove genotype -d -x \\
		--vcf "${sitesvcf}" \\
		--outdir TMP \\
		--name ${sample} \\
		--fasta ${fasta} \\
		-p ${task.cpus} \\
		${args1} \\
		${bam}

	find TMP 1>&2

	bcftools sort  \\
		--max-mem ${task.memory.giga}G \\
		-T TMP/sort \\
		-O b -o TMP/jeter.bcf \\
		TMP/*-smoove.genotyped.vcf.gz

	bcftools index --threads ${task.cpus}  -f TMP/jeter.bcf


	#
	# run bcftools norm because there was a bug with duplicates when I ran it
	# no fasta because I got some surprises....
	#
	bcftools norm \\
		--threads ${task.cpus} \\
		-d none \\
		-o TMP/${prefix}.vcf.gz \\
		-O z \\
		TMP/jeter.bcf

	bcftools index --threads ${task.cpus} -t -f TMP/${prefix}.vcf.gz
	
	
	mv -v TMP/${prefix}.vcf.gz ./
	mv -v TMP/${prefix}.vcf.gz.tbi ./
	


cat <<- EOF > versions.yml
"${task.process}":
    smoove: \$(smoove 2>&1 | awk '(NR==1) {print \$3;}')
    bcftools: todo
EOF
"""


stub:
def sample = task.ext.id?:meta.id
"""
touch versions.yml ${sample}-smoove.genotyped.vcf.gz ${sample}-smoove.genotyped.vcf.gz.tbi
"""
}
