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
process GRAPHTYPER_GENOTYPE_SV {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP sv_results"
conda "${moduleDir}/../../../../conda/graphtyper.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
	tuple val(meta4),path("BAMS/*")
	tuple val(meta ),path(vcf),path(vcfidx)
output:
	tuple val(meta ), path("*.vcf.gz"), path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.gtyper"
	def args1 = task.ext.args1?:""
	def args2 = task.ext.args2?:""
"""
hostname 1>&2
mkdir -p TMP

export TMPDIR=\${PWD}/TMP

find BAMS/ \\( -name "*.cram" -o -name "*.bam" \\) | sort -T TMP -V > TMP/bams.list

bcftools query -f '%CHROM\t%POS0\t%END\\n' '${vcf}' |\\
    sort -T TMP -t '\t' -k1,1 -k2,2n |\\
    bedtools merge |\\
	awk -F '\t' '{printf("%s:%d-%s\\n",\$1,int(\$2)+1,\$3);}' > TMP/jeter.intervals

# prevent empty intervals
if test ! -s TMP/jeter.intervals
then
	awk '(NR==1){printf("%s:1-2\\n",\$1);}' "${fai}" > TMP/jeter.intervals
fi


graphtyper genotype_sv \\
	"${fasta}" \\
	"${vcf}" \\
	${args1} \\
	--force_no_copy_reference \\
	--force_use_input_ref_for_cram_reading \\
	--region_file TMP/jeter.intervals \\
	--sams=TMP/bams.list \\
	--threads=${task.cpus}

find \${PWD}/sv_results/ -type f -name "*.vcf.gz" | grep -v '/input_sites/' | while read F
do
	# one header
	bcftools view --header-only "\${F}" > TMP/jeter.header
	# all bodies
	bcftools view --no-header "\${F}" >> TMP/jeter.body
done

cat  TMP/jeter.header TMP/jeter.body |\\
	bcftools annotate -O u ${args2} |\\
	bcftools sort -T TMP/sort -O z -o TMP/jeter.vcf.gz

bcftools index -f -t --threads ${task.cpus} TMP/jeter.vcf.gz

mv  TMP/jeter.vcf.gz  ./${prefix}.vcf.gz
mv  TMP/jeter.vcf.gz.tbi ./${prefix}.vcf.gz.tbi

cat << EOF > versions.yml
"${task.process}"
    graphtyper: todo
EOF
"""
stub:
   def prefix = task.ext.prefix?:"${meta.id}.gtyper"
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""
}
