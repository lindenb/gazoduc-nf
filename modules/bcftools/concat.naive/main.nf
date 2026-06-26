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
include {parseBoolean } from '../../utils/functions.nf'
include {verify } from '../../utils/functions.nf'

/**
 *
 *  simple bcftools concat --naive
 *
 */
process BCFTOOLS_CONCAT_NAIVE {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
	tuple val(meta ),path(vcf_files)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.tbi"),optional:true,emit:vcf
	tuple val(meta),path("*.bcf"),path("*.csi"),optional:true,emit:bcf
	tuple val(meta),path("*.md5"),optional:true,emit:md5
	path("versions.yml"),emit:versions
script:
	def args1 = task.ext.args1?:""
	def prefix = task.ext.prefix?:"${meta.id}.concat"	
	def with_md5 =  parseBoolean(task.ext.with_md5?:true)

	def is_bcf = vcf_files.any{f->f.name.endsWith(".bcf")}
	def is_vcf = vcf_files.any{f->f.name.endsWith(".vcf.gz")}
	verify(!(is_bcf && is_vcf),"input must all be vcf.gz or bcf")
	verify((is_bcf || is_vcf),"input must all be either vcf.gz or bcf")
	def suffix  = (is_bcf?"bcf":"vcf.gz")
	def suffix2 = (is_bcf?"bcf.csi":"vcf.gz.tbi")

"""	
	hostname 1>&2
	mkdir -p TMP
	
cat << EOF | grep -F "${suffix}" | sort -T TMP > TMP/jeter1.list
${vcf_files.findAll{f->f.name.endsWith(".vcf.gz") || f.name.endsWith(".bcf")}.join("\n")}
EOF

test -s TMP/jeter1.list

# get position of first variants
cat TMP/jeter1.list | while read V
do
	set +o pipefail

	bcftools query -f '%CHROM\t%POS\t%END' "\$V" |\\
		awk -F '\t' '(NR==1) {printf("%s\t%s\t%s\t",\$1,\$2,\$3);exit 0 ;} END {if(NR==0) {printf("_NO_VARIANT_\t0\t1\t");}}' >> TMP/jeter2.list
	echo "\${V}" >> TMP/jeter2.list
	set -o pipefail
done

# remove VCF without any variant
grep -vwF  _NO_VARIANT_  TMP/jeter2.list > TMP/jeter3.list || true
mv -v TMP/jeter3.list TMP/jeter2.list

# all the vcfs are empty ?
if test -s TMP/jeter2.list
then

	# get VCF ordered by first variant
	sort -t '\t' -T TMP -k1,1V -k2,2n -k3,3n -k4,4 TMP/jeter2.list | cut -f4 > TMP/jeter1.list

	bcftools concat \\
		--threads ${task.cpus} \\
		--naive \\
		${args1} \\
		--file-list TMP/jeter1.list \\
		-O ${is_bcf?"b9":"z9"} \\
		-o TMP/jeter.${suffix}
	
	bcftools index -f ${is_vcf?"-t":""} --threads ${task.cpus}  TMP/jeter.${suffix}

	mv -v TMP/jeter.${suffix} ${prefix}.${suffix}
	mv -v TMP/jeter.${suffix2} ${prefix}.${suffix2}


	# Generate MD5 if needed
	if ${with_md5}
	then 
		md5sum ${prefix}.${suffix} > ${prefix}.${suffix}.md5
	fi
fi

cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""

stub:

"""
touch versions.yml ${meta.id}.vcf.gz  ${meta.id}.vcf.gz.tbi   ${meta.id}.vcf.gz.md5
"""
}
