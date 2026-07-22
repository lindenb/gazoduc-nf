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
include {isBlank   } from '../../utils/functions.nf'
include {jvarkitJar} from '../../utils/functions.nf'

process LCR_DOWNLOAD {
tag "${meta.id}"
afterScript "rm -rf TMP"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(dict)
output:
	tuple val(meta),path("*.bed.gz"), path("*.bed.gz.tbi"), emit:tabix
	tuple val(meta),path("*.headers.txt"),emit:headers
	tuple val(meta),path("*.columns.txt"),emit:columns
	path("versions.yml"),emit:versions
script:
    def url =task.ext.url?:""
    if(isBlank(url)) {
		if(meta.ucsc_name=="hg19") {
			url = "https://github.com/lh3/varcmp/blob/master/scripts/LCR-hs37d5.bed.gz?raw=true"
			}
		else if(meta.ucsc_name=="hg38") {
			url = "https://github.com/lh3/varcmp/blob/master/scripts/LCR-hs38.bed.gz?raw=true"
			}
		}
    def TAG = task.ext.tag?:"LCR"
    def prefix = task.ext.prefix?:"${meta.id}.${TAG}"
    def jvm = task.ext.jvm?:"-XX:-UsePerfData  -Djava.io.tmpdir=TMP"
    def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
"""
hostname 1>&2
mkdir -p TMP

if ${isBlank(url)}
then
	
	touch TMP/jeter.bed

else

set -o pipefail
curl -L  "${url}" |\\
	gunzip -c |\\
	${jvarkit} bedrenamechr  -f "${dict}" --column 1 --convert SKIP  |\\
		sort  -S ${task.memory.kilo} -T TMP -t '\t' -k1,1 -k2,2n |\\
		bedtools merge |\\
		sed 's/\$/\t1/' > TMP/jeter.bed

fi

bgzip  TMP/jeter.bed
tabix -f -p bed TMP/jeter.bed.gz

mv -v TMP/jeter.bed.gz ${prefix}.bed.gz
mv -v TMP/jeter.bed.gz.tbi ${prefix}.bed.gz.tbi
	

echo '##INFO=<ID=${TAG},Number=0,Type=Flag,Description="Low Complexity Region from ${url}">' > ${prefix}.headers.txt

cat << EOF > "${prefix}.columns.txt"
CHROM
POS
END
${TAG}
EOF


cat << END_VERSIONS > versions.yml
"${task.process}":
	url: "${url}"
END_VERSIONS
"""

stub:
 def prefix="lcr"
"""
touch versions.yml  "${prefix}.bed.gz" "${prefix}.bed.gz.tbi" ${prefix}.headers.txt ${prefix}.columns.txt
"""
}

