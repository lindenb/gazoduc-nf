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


Median gene-level TPM by tissue. Median expression

>>> 11451
$1                       Name : ENSG00000232812.3
$2                Description : LINC01717
$3       Adipose_Subcutaneous : 0
$4   Adipose_Visceral_Omentum : 0
$5              Adrenal_Gland : 0
$6               Artery_Aorta : 0
$7            Artery_Coronary : 0
$8              Artery_Tibial : 0
$9                    Bladder : 0
$10            Brain_Amygdala : 0

<<< 11451

*/

process GTEX_GENE_MEDIAN {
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
    def url = task.ext.url?:"https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz"
    def prefix = task.ext.prefix?:"${meta.id}.gtex_gene_median"
	def awk_expr = task.ext.awk_expr?:"\$3 ~ /Heart/"
    def sort_col = task.ext.sort_col?:"1"
    def join_cols = task.ext.join_cols?:"2.2"
"""
hostname 1>&2
mkdir -p TMP

jvarkit -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP gtf2bed  --columns "gtf.feature,gene_id"  "${gtf}" |\\
	awk -F '\t' '\$4=="gene" && \$5!="." && \$5!=""' |\\
	cut -f1,2,3,5 |\\
    sed 's/\\.[0-9]*\$//' |\
    LC_ALL=C sort --buffer-size=${task.memory.mega}M -t '\t' -k4,4 -T TMP  |\\
	uniq > TMP/genes.bed

curl -L "${url}" |\\
    gunzip -c |\\
    awk -F '\t' '(NR<3) {next;} (NR==3) {print;N=split(\$0,header); next; } {gsub(/\\.[0-9]+\$/,"",\$1); for(i=3;i<=N;i++) {printf("%s\t%s\t%s\t%s\\n",\$1,\$2,header[i],\$i);}}' |\\
    awk -F '\t' '(${awk_expr}) {printf("%s\t%s|%s|%s|%s\\n",\$1,\$1,\$2,\$3,\$4);}' |\\
    LC_ALL=C sort --buffer-size=${task.memory.mega}M -t '\t' -k${sort_col},${sort_col} -T TMP  |\\
    uniq > TMP/gtex.tsv

LC_ALL=C  join -t '\t' -1 4 -2 ${sort_col} -o '1.1,1.2,1.3,${join_cols}' TMP/genes.bed TMP/gtex.tsv |\\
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
    def prefix = task.ext.prefix?:"${meta.id}.gtex_gene_median"
"""
touch versions.yml
touch ${prefix}.header ${prefix}.bed.gz ${prefix}.bed.gz.tbi
"""
}
