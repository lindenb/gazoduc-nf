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
Apptainer> smoove  annot -h
[smoove] 2026/07/23 15:18:04 starting with version 0.2.8
GFF3 annotation files can be downloaded from Ensembl:
ftp://ftp.ensembl.org/pub/current_gff3/homo_sapiens/
ftp://ftp.ensembl.org/pub/grch37/release-84/gff3/homo_sapiens/ 
Usage: smoove [--gff GFF] VCF

Positional arguments:
  VCF                    path to VCF(s) to annotate.

Options:
  --gff GFF, -g GFF      path to GFF for gene annotation
  --help, -h             display this help and exit

*/

process SMOOVE_ANNOTATE {
tag "${meta.id}"
label "process_single"
label "smoove"
afterScript  "rm -rf TMP TMP2"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta4),path(gff3),path(gff3tbi)
	tuple val(meta ),path(vcf),path(vcfidx)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:meta.id+".annot"
"""
	hostname 1>&2
	# smoove will write to the system TMPDIR. For large cohorts, make sure to set this to something with a lot of space
	mkdir -p TMP/TMP2
	export TMPDIR=\${PWD}/TMP/TMP2

    smoove annotate --gff ${gff3} "${vcf}" |\\
		bcftools sort \\
			--max-mem ${task.memory.giga}G  \\
			-T TMP/tmp \\
			-o "${prefix}.vcf.gz" \\
			-O z
	
	bcftools index --threads ${task.cpus} -f -t "${prefix}.vcf.gz"

cat <<- EOF > versions.yml
"${task.process}":
    smoove: \$(smoove 2>&1 | awk '(NR==1) {print \$3;}')
EOF
"""

stub:
"""
touch versions.yml ${meta.id}.annot.vcf.gz  ${meta.id}.annot.vcf.gz.tbi
"""
}
