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
process RELATE {
tag "${meta.id}"
label "process_medium"
afterScript "rm -rf extracted TMP"
conda  "${moduleDir}/../../../conda/somalier.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta),path(extracts)
	tuple val(meta4),path(pedigree)
output:
	tuple val(meta),path("somalier.bams/*"),emit:output
	tuple val(meta),path("somalier.bams.zip"),emit:zip
	tuple val(meta),path("somalier_mqc.html"),emit:multiqc
	tuple val(meta),path("average.tsv"),emit:average
	path("versions.yml"),emit:versions
script:
	def max_rows_html = task.ext.max_rows?:50
	def prefix=task.ext.prefix?:""
	/* Note that for large cohorts, by default, somalier relate will subset to interesting sample-pairs so as not to balloon the size of the output. By default, pairs that are expected to be unrelated and have a relatedness <= 0.05. If you wish to force all samples to be reported, then set the environment variable SOMALIER_REPORT_ALL_PAIRS to any non-empty value, e.g. export SOMALIER_REPORT_ALL_PAIRS=1 */
	if(task.ext==null || task.ext.report_all_pairs==null) exit(-1,"${task.process} undefined ext.report_all_pairs.")
	def report_all_pairs = task.ext.report_all_pairs
	def args1 = task.ext.args1?:""
"""
hostname 1>&2
set -x

mkdir -p TMP
mkdir -p "${prefix}somalier.bams"

${(report_all_pairs as boolean)?"export SOMALIER_REPORT_ALL_PAIRS=1":""}

cat << EOF | grep -v '^\$'  | sort -T TMP -V > TMP/extract.list
${extracts.join("\n")}
EOF

somalier relate \\
	${args1} \\
	--output-prefix=${prefix}somalier.bams/${prefix}bams \\
	${pedigree?"-p '${pedigree}'":""} \\
	TMP/extract.list

# may not exist
touch "${prefix}somalier.bams/${prefix}bams.groups.tsv"
zip -9 -r "${prefix}somalier.bams.zip" "${prefix}somalier.bams"


cat << EOF > TMP/jeter.html
<!--
id: '${prefix}'
section_name: 'Somalier'
description: 'Somalier: relatedness among samples from extracted, genotype-like information'
-->
<div>
<table class="table">
<caption>${max_rows_html} higher relatedness</caption>
<thead>
	<th>sample1</th>
	<th>sample2</th>
	<th>relatedness</th>
</thead>
<tbody>
EOF

set +o pipefail

cut -f1,2,3  "${prefix}somalier.bams"/*.pairs.tsv |\
	tail -n+2 |\
	LC_ALL=C sort -T TMP -t '\t' -k3,3gr |\
	head -n '${max_rows_html}' |\
	awk -F '\t' '{printf("<tr><td>%s</td><td>%s</td><td>%s</td></tr>\\n",\$1,\$2,\$3);}' >> TMP/jeter.html
cat << EOF >> TMP/jeter.html
</tbody>
</table>
<br/>

<table class="table">
<caption>mean relatedness by sample</caption>
<thead>
        <th>sample</th>
        <th>AVG(relatedness)</th>
</thead>
<tbody>
EOF

awk '(NR>1 && \$3!="-nan" && \$3!="nan") {P[\$1]+=1.0*(\$3);P[\$2]+=1.0*(\$3);C[\$1]++;C[\$2]++;} END{for(S in P) printf("%s\t%f\\n",S,P[S]/C[S]);}' "${prefix}somalier.bams"/*.pairs.tsv  |\
	LC_ALL=C sort -T TMP -t \$'\\t' -k2,2gr > average.tsv

awk -F '\t' '{printf("<tr><td>%s</td><td>%s</td></tr>\\n",\$1,\$2);}'  average.tsv >> TMP/jeter.html

cat << EOF >> TMP/jeter.html
</tbody>
</table>
</div>
EOF

mv -v  TMP/jeter.html "${prefix}somalier_mqc.html"

cat << EOF > versions.yml
${task.process}:
    somalier: \$(somalier 2>&1 | awk -F ':' '(NR==1){print \$2;}')
EOF
"""
stub:
"""
mkdir somalier.bams
touch somalier.bams/ignore.pairs.tsv

touch versions.yml  somalier.bams.zip somalier_mqc.html
"""
}
