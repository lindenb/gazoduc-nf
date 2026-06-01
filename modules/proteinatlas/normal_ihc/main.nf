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


Expression profiles for proteins in 45 human tissues based on immunohistochemisty using tissue micro arrays.

>>> 11451
$1              Gene : ENSG00000186326
$2         Gene_name : RGS9BP
$3            Tissue : Heart_muscle
$4   IHC_tissue_name : Heart_muscle
$5         Cell_type : cardiomyocytes
$6             Level : Not_detected
$7       Reliability : Enhanced
<<< 11451

*/

process NORMAL_IHC {
tag "${meta.id}"
afterScript "rm -rf TMP"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(gtf)
output:
	tuple val(meta),path("*.bed.gz"), path("*.bed.gz.tbi"), emit:tabix 
	path("versions.yml"),emit:versions
script:
    def url = task.ext.url?:"https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip"
    def prefix = task.ext.prefix?:"${meta.id}.normal_ihc"
	def awk_expr = task.ext.awk_expr?:"1==1"
    def sort_col = task.ext.sort_col?:"2"
    def join_cols = task.ext.join_cols?:"1.4,2.1,2.3,2.4,2.5,2.6,2.7"
"""
hostname 1>&2
mkdir -p TMP

jvarkit -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP gtf2bed  --columns "gtf.feature,gene_name"  "${gtf}" |\\
	awk -F '\t' '\$4=="gene" && \$5!="." && \$5!=""' |\\
	cut -f1,2,3,5 |\\
    LC_ALL=C sort --buffer-size=${task.memory.mega}M -t '\t' -k4,4 -T TMP  |\\
	uniq > TMP/genes.bed

curl -o TMP/jeter.zip "${url}"
unzip -p TMP/jeter.zip normal_ihc_data.tsv |\\
    sed -r 's/[^0-9A-Za-z_\\-\\.\\t]+/_/g' |\\
    awk -F '\t' '${awk_expr}' |\\
    LC_ALL=C sort --buffer-size=${task.memory.mega}M -t '\t' -k${sort_col},${sort_col} -T TMP  |\\
    uniq > TMP/ihc.tsv

LC_ALL=C  join -t '\t' -1 4 -2 ${sort_col} -o '1.1,1.2,1.3,${join_cols}' TMP/genes.bed TMP/ihc.tsv |\\
	LC_ALL=C sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	uniq |\\
	bgzip > TMP/${prefix}.bed.gz

tabix --force -p bed TMP/${prefix}.bed.gz


mv TMP/*.bed.gz ./
mv TMP/*.bed.gz.tbi ./


cat << END_VERSIONS > versions.yml
"${task.process}":
	url: "${url}"
END_VERSIONS
"""

stub:
    def prefix = task.ext.prefix?:"${meta.id}.normal_ihc"
"""
touch versions.yml
touch ${prefix}.header ${prefix}.bed.gz ${prefix}.bed.gz.tbi
"""
}
