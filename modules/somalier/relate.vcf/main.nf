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

//include {assertFileExists;isBlank        } from '../../../modules/utils/functions.nf'

process SOMALIER_VCF {
tag "${meta.id}"
label "process_medium"
afterScript "rm -rf extracted TMP"
conda  "${moduleDir}/../../../conda/somalier.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(vcf_sites),path(vcf_sites_tbi)
	tuple val(meta4),path(pedigree)
	tuple val(meta5),path(samples)
	tuple val(meta ),path(vcfs),path(vcf_idxs)
output:
	path("somalier.vcf.zip"),emit:zip
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def args1 = task.ext.args1?:""
	def args2 = task.ext.args2?:""
"""
hostname 1>&2

mkdir -p TMP

if ${(vcfs instanceof List)}
then

cat << EOF > TMP/jeter.list
${vcfs.join("\n")}
EOF

else

echo "${vcfs}" > TMP/jeter.list

fi

cat TMP/jeter.list | while read F
do

somalier extract \\
	-d TMP/extracted \\
	${args1} \\
	--sites "${vcf_sites}" \\
	-f "${fasta}" \\
	\${F}

done

mkdir "${prefix}somalier.vcf"

find ./TMP/extracted -type f -name "*.somalier" > TMP/jeter.list

somalier relate \\
	${args2} \\
	--output-prefix=${prefix}somalier.vcf/${prefix}vcf \\
	${pedigree?"-p ${pedigree}":""}

# may not exist
touch "${prefix}somalier.vcf/${prefix}vcf.groups.tsv"
zip -9 -r "${prefix}somalier.vcf.zip" "${prefix}somalier.vcf"

cat << EOF > versions.yml
${task.process}:
    somalier: todo
EOF
"""
stub:
"""
mkdir somalier.bams
touch somalier.bams/ignore.pairs.tsv

touch versions.yml  somalier.bams.zip somalier_mqc.html
"""
}