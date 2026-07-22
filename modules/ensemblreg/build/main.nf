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

include { isBlank       } from '../../../modules/utils/functions.nf'
include { verify        } from '../../../modules/utils/functions.nf'
include { jvarkitJar    } from '../../../modules/utils/functions.nf'

process ENSEMBL_REG_BUILD_TABIX {
tag "${meta.id}"
afterScript "rm -rf TMP"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(dict)
output:
	tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),emit:bed
    tuple val(meta),path("*.columns.txt"),emit:columns
    tuple val(meta),path("*.headers.txt"),emit:headers
	path("versions.yml"),emit:versions
script:
   	def TAG = task.ext.tag?:"ENSEMBL_REG"
    verify(!isBlank(TAG),"undefined TAG")
    // def whatis="Ensembl regulatory Features"
    def ensembl_version = task.ext.ensembl_version?:"116"
    def base =  task.ext.base?:"https://ftp.ensembl.org/pub"
    def ensembl_name = task.ext.ensembl_name?:""
    if(isBlank(ensembl_name) && !isBlank(meta.ucsc_name)) {
        if(meta.ucsc_name == "hg38") {
            ensembl_name = "GRCh38";
            }
        else if(meta.ucsc_name == "hg19") {
            ensembl_name = "GRCh37";
            }
        }
    def url1= task.ext.url1?:"";
    if(isBlank(url1)) {
            verify(!isBlank(ensembl_name),"undefined ensembl_name")
            url1 = "${base}/release-${ensembl_version}/regulation/homo_sapiens/${ensembl_name}/annotation/Homo_sapiens.${ensembl_name}.regulatory_features.v${ensembl_version}.gff3.gz"
            }
    def url2= task.ext.url2?:"";
    if(isBlank(url2)) {
            verify(!isBlank(ensembl_name),"undefined ensembl_name")
            url2 = "${base}/release-${ensembl_version}/regulation/homo_sapiens/${ensembl_name}/annotation/Homo_sapiens.${ensembl_name}.regulatory_activity.v${ensembl_version}.tsv.gz"
            }
    def cmd1 = task.ext.cmd1?:"cat"
    def cmd2 = task.ext.cmd2?:"cat"
    def prefix = task.ext.prefix?:"${meta.id}.${TAG}"
    def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
    def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
"""
hostname 1>&2
mkdir -p TMP

if ${!isBlank(url1) && !isBlank(url2)}
then

    curl -L "${url1}" |\\
        gunzip -c |\\
        ${jvarkit} gtf2bed -R "${dict}" -c 'ID' |\\
        ${cmd1} |\\
        sort -S ${task.memory.kilo} -T TMP -k4,4 -t '\t' > TMP/features.id.bed

     curl -L "${url2}" |\\
        gunzip -c |\\
	    sed -r '1s/[^0-9a-zA-Z\\t]+/_/g;1s/_\t/\t/g;1s/_\$//' |\\
	    awk -F '\t' '(NR==1) {split(\$0,header);next;} {for(i=3;i<=NF;i++) {if(\$i=="INACTIVE") continue; printf("%s\t%s\t%s\\n",\$1,\$2,header[i]);}}' |\\
        ${cmd2} |\\
	    sort -S ${task.memory.kilo} -T TMP -k1,1 -t '\t' > TMP/activity.tsv


    join -t '\t' -1 4 -2 1 -o '1.1,1.2,1.3,1.4,2.2,2.3' TMP/features.id.bed TMP/activity.tsv |\\
        sort -S ${task.memory.kilo} -T TMP -k1,1 -k2,2n -T TMP |\\
        uniq |\\
        bgzip >TMP/${prefix}.bed.gz


else


    touch TMP/${prefix}.bed
    bgzip TMP/${prefix}.bed

fi

tabix -p bed -f TMP/${prefix}.bed.gz

mv TMP/${prefix}.bed.gz ./
mv TMP/${prefix}.bed.gz.tbi ./

cat << EOF > ${prefix}.columns.txt
CHROM
POS
END
${TAG}_ID unique
${TAG}_CLASS unique
${TAG}_TISSUE unique
EOF

cat << EOF > ${prefix}.headers.txt
##INFO=<ID=${TAG}_ID,Number=.,Type=String,Description="Ensembl Regulatory Feature ID  ${url1}">
##INFO=<ID=${TAG}_CLASS,Number=.,Type=String,Description="Ensembl Regulatory Feature Class  ${url1}">
##INFO=<ID=${TAG}_TISSUE,Number=.,Type=String,Description="Ensembl Regulatory Feature Tissue  ${url2}">
EOF

cat << EOF > versions.yml
${task.process}:
	url1: "${url1}"
    url2: "${url2}"
EOF
"""


stub:
    def prefix = "${meta.id}.ENSREG"
"""
touch ${prefix}.bed.gz ${prefix}.bed.gz.tbi ${prefix}.columns.txt ${prefix}.headers.txt versions.yml
"""
}
