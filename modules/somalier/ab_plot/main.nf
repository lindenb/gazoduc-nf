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
process AB_PLOT {
tag "${meta.id}"
label "process_medium"
afterScript "rm -rf extracted TMP"
conda  "${moduleDir}/../../../conda/somalier.yml"
input:
	tuple val(meta1),path(vcf),path(tbi)
	tuple val(meta),path(extracts)
output:
	tuple val(meta),path("*.html"),emit:html
	path("versions.yml"),emit:versions
script:
	def min_depth = task.ext.min_depth?:10
	def prefix=task.ext.prefix?:"${meta.id}"
	def args1 = task.ext.args1?:""
"""
hostname 1>&2
mkdir -p TMP

somalier AB_plot \\
	${args1} \\
	--sites=${vcf} \\
	--min-depth=${min_depth} \\
	--output=${prefix}.html \\
	${extracts.join(" ")}

cat << EOF > versions.yml
${task.process}:
    somalier: \$(somalier 2>&1 | awk -F ':' '(NR==1){print \$2;}')
    min-depth: ${min_depth}
EOF
"""
stub:
	def prefix=task.ext.prefix?:"${meta.id}"
"""
touch versions.yml ${prefix}.html
"""
}
