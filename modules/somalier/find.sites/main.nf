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


process SOMALIER_FIND_SITES {
label "process_single"
tag "${meta.id}"
conda "${moduleDir}/../../../conda/somalier.yml"
input:
	tuple val(meta),path(vcf),path(idx)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def args1 = task.ext.args1?:""
	def prefix = task.ext.prefix?:(meta.id?:"sites")
"""
somalier find-sites ${args1} ${vcf}

bcftools index -f -t sites.vcf.gz

if ${!prefix.equals("sites")}}
then
	mv -v sites.vcf.gz "${prefix}.vcf.gz"
	mv -v sites.vcf.gz.tbi "${prefix}.vcf.gz.tbi"
fi

cat << EOF > versions.yml
${task.process}
    somalier: \$(somalier 2>&1 | awk -F ':' '(NR==1){print \$2;}')
EOF
"""
}
