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


Apptainer> smoove  merge -h
[smoove] 2026/07/23 15:17:44 starting with version 0.2.8
Usage: smoove --name NAME [--outdir OUTDIR] --fasta FASTA VCFS [VCFS ...]

Positional arguments:
  VCFS                   path to vcfs.

Options:
  --name NAME, -n NAME   project name used in output files.
  --outdir OUTDIR, -o OUTDIR
                         output directory. [default: ./]
  --fasta FASTA, -f FASTA
                         fasta file.
  --help, -h             display this help and exit
*/


process SMOOVE_MERGE {
label "process_short"
label "smoove"
tag "${meta.id}"
afterScript  "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta ),path("VCFS/*")
output:
	tuple val(meta),path("*.sites.vcf.gz"),path("*.sites.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:meta.id+".sites"
"""
	hostname 1>&2

	mkdir -p TMP/TMP2
	# smoove will write to the system TMPDIR. For large cohorts, make sure to set this to something with a lot of space
	export TMPDIR=\${PWD}/TMP/TMP2


	smoove merge \\
		--outdir TMP \\
		--name merged \\
		--fasta ${fasta} \\
		`find VCFS -name "*.vcf.gz" |sort -T TMP`


	bcftools sort  \\
		--max-mem ${task.memory.giga}G  \\
		-T TMP/sort \\
		-o ${prefix}.vcf.gz \\
		-O z \\
		TMP/merged.sites.vcf.gz
	
	bcftools index \\
		--threads ${task.cpus} \\
		-t -f ${prefix}.vcf.gz


cat <<- EOF > versions.yml
"${task.process}":
    smoove: \$(smoove 2>&1 | awk '(NR==1) {print \$3;}')
EOF
"""

stub:
	def prefix = task.ext.prefix?:meta.id+".sites"
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""
}
