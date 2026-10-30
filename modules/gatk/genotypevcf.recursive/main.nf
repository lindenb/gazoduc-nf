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
include { jvarkitJar } from '../../../modules/utils/functions.nf'

process GATK_GENOTYPE_VCF_RECURSIVE {
label "process_short"
tag "bams:${meta.id} vcf:${metaV.id}"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1 ),path(fasta)
	tuple val(meta2 ),path(fai)
	tuple val(meta3 ),path(dict)
	tuple val(metaR ),path("REFS/*")
	tuple val(meta5 ),path(jvarkit_filter) //optional
    tuple val(metaV ),path(vcf),path(vcf_id)
	tuple val(meta  ),path(bam_and_bai_files)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.tbi"),optional:true,emit:vcf
   	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.meta?:"${meta.id}.${metaV.id}"
    def args1 = task.ext.args1?:"--do-not-run-physical-phasing --disable-tool-default-annotations  -A DepthPerSampleHC -A DepthPerAlleleBySample "
	def args2 = task.ext.args1?:""
    def jvm = task.ext.jvm?:"-XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
"""
mkdir -p TMP
set -x

find \${PWD}/REFS/ \\( -name "*.fa" -o  -name "*.fna" -o -name "*.fasta" \\) | sort -T TMP -V >> TMP/references.list
test -s TMP/references.list

if ${bam_and_bai_files instanceof Path && bam_and_bai_files.name.endsWith(".list")}
then

cat "${bam_and_bai_files.name}" |\\
	grep 'am\$' |\\
	samtools samples -f "${fasta}" -F TMP/references.list |\\
	sort -T TMP -t '\t' -k1,1 > TMP/bams.tsv

else

cat << 'EOF' | grep 'am' | samtools samples -f "${fasta}" -F TMP/references.list | sort -t '\t' -k1,1 > TMP/bams.tsv
${bam_and_bai_files instanceof Path && bam_and_bai_files.name.endsWith(".list")?"":bam_and_bai_files.findAll{F->F.name.endsWith(".cram") || F.name.endsWith(".bam")}.join("\n")}
EOF

fi




bcftools view --threads ${task.cpus} -O z -o TMP/jeter1.vcf.gz ${vcf}
bcftools index --threads ${task.cpus}  -ft TMP/jeter1.vcf.gz

#
# loop over each BAM
#
cat TMP/bams.tsv | cut -f1,2,3 | while read SN BAM REFERENCE
do

	# print number of variants
	echo -n "\${SN} N=" 1>&2
	bcftools query -f '\\n'  TMP/jeter1.vcf.gz |wc -l 1>&2

	if test \$(bcftools query -f '\\n'  TMP/jeter1.vcf.gz |wc -l) -gt 0
	then



		# rename VCF contigs if needed
		if cmp "\${REFERENCE}.fai" "${fai}"
		then
			bcftools view -G -O z -o TMP/jeter3.vcf.gz TMP/jeter1.vcf.gz
		else
			# no the same reference ? change the VCF according to chr notation
			bcftools view -G TMP/jeter1.vcf.gz |\\
				java ${jvm} -jar ${jvarkitJar()} vcfsetdict -R "\${REFERENCE}" -n SKIP |\\
				bcftools view -O z -o TMP/jeter3.vcf.gz
		fi
		bcftools index --threads ${task.cpus} -f -t TMP/jeter3.vcf.gz



		gatk --java-options "${jvm}" HaplotypeCaller \\
			${args1} \\
			-I "\${BAM}" \\
			-L TMP/jeter3.vcf.gz \\
			-R "\${REFERENCE}" \\
			--alleles TMP/jeter3.vcf.gz \\
			--output-mode EMIT_ALL_CONFIDENT_SITES \\
			-O "TMP/jeter2.vcf.gz" 2>> TMP/gatk.log


		# rename VCF contigs back if needed
		if cmp "\${REFERENCE}.fai" "${fai}"
		then
			mv TMP/jeter2.vcf.gz TMP/jeter3.vcf.gz
		else
			# no the same reference ? change the VCF according to chr notation
			bcftools view -G TMP/jeter2.vcf.gz |\\
				java ${jvm} -jar ${jvarkitJar()} vcfsetdict -R "${fasta}" -n SKIP |\\
				bcftools view -O z -o TMP/jeter3.vcf.gz
		fi

		mv TMP/jeter3.vcf.gz TMP/jeter2.vcf.gz
		bcftools index --threads ${task.cpus} -f -t TMP/jeter2.vcf.gz



		bcftools index --threads ${task.cpus}  -ft TMP/jeter2.vcf.gz

		bcftools merge --threads ${task.cpus} -O u TMP/jeter2.vcf.gz TMP/jeter1.vcf.gz |\\
			bcftools norm  --fasta-ref "${fasta}" --multiallelics -both --old-rec-tag MULTIALLELIC -O u |\\
			bcftools view -i 'ALT!="*"'  -O z -o TMP/jeter3.vcf.gz
		bcftools index --threads ${task.cpus}  -ft TMP/jeter3.vcf.gz

		jvarkit ${jvm} vcffilterjdk \\
			${args2} \\
			${jvarkit_filter?"--script \"${jvarkit_filter}\"":""} \\
			TMP/jeter3.vcf.gz | \\
		bcftools annotate -x '^INFO/MULTIALLELIC,ID,FILTER,QUAL' -O z -o TMP/jeter4.vcf.gz

		bcftools index --threads ${task.cpus}  -ft TMP/jeter4.vcf.gz


		mv TMP/jeter4.vcf.gz TMP/jeter1.vcf.gz
		mv TMP/jeter4.vcf.gz.tbi TMP/jeter1.vcf.gz.tbi
	fi

done


if test \$(bcftools query -f '\\n'  TMP/jeter1.vcf.gz |wc -l) -gt 0
then
	mv TMP/jeter1.vcf.gz ./${prefix}.vcf.gz
	mv TMP/jeter1.vcf.gz.tbi  ./${prefix}.vcf.gz.tbi
fi

cat << EOF > versions.yml
${task.process}:
    gatk: "\$( (gatk --java-options "${jvm}" --version 2> /dev/null  | paste -s -d ' ' ) || true ) "
EOF
"""
stub:
	def prefix = task.ext.meta?:"${meta.id}.${metaV.id}"
"""
touch versions.yml "${prefix}.vcf.gz" "${prefix}.vcf.gz.tbi"
"""
}
