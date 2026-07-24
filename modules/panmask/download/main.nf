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
include {jvarkitJar} from '../../../modules/utils/functions.nf'


process PANMASK_DOWNLOAD{
tag "${meta.id}"
afterScript "rm -rf TMP"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(fai)
output:
	tuple val(meta),path("*.bed.gz"), path("*.bed.gz.tbi"), emit:tabix
	tuple val(meta),path("*.headers.txt"),emit:headers
	path("versions.yml"),emit:versions
script:
    def url = meta.ucsc_name=="hg38"?"https://zenodo.org/records/15683328/files/hg38.pm151a-v2.easy.bed.gz?download=1":""
	def TAG = task.ext.tag?:"PANMASK"
	def prefix = task.ext.prefix?:"${meta.id}.panmask"

"""
hostname 1>&2
mkdir -p TMP

export LC_ALL=C
set -x

if ${!url.isEmpty()}
then

	cut -f1,2 ${fai} | sort  -T TMP -t '\t' -k1,1 -k2,2n > TMP/genome.size

	${task.attempt>1?"wget --no-check-certificate -O -":"curl -s -L"} "${url}" |\\
		gunzip -c |\\
		cut -f1,2,3 |\\
		java -XX:-UsePerfData  -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} bedrenamechr -f "${fai}" --column 1 --convert SKIP  |\\
		sort  -T TMP -t '\t' -k1,1 -k2,2n |\\
		bedtools merge |\\
		sort -T TMP -t '\t' -k1,1 -k2,2n |\\
		bedtools complement -i - -g TMP/genome.size |\\
		awk -F '\t' '(\$1 ~ /^(chr)?[0-9XY]+\$/)' |\\
		sort -T TMP -t '\t' -k1,1 -k2,2n |\\
		sed 's/\$/\t1/' |\\
		bgzip  > TMP/${prefix}.bed.gz

	echo '##INFO=<ID=${TAG},Number=0,Type=Flag,Description="Panmask provides a list of hard regions for short-read variant calling against the human genome GRCh38 . See https://zenodo.org/records/15683328">' > ${prefix}.headers.txt


else
	touch TMP/${prefix}.bed
	bgzip TMP/${prefix}.bed

	echo '##INFO=<ID=${TAG},Number=0,Type=Flag,Description="Panmask was NOT available for this build">' > ${prefix}.headers.txt

fi

tabix -p bed -f TMP/${prefix}.bed.gz

mv TMP/${prefix}.bed.gz ./
mv TMP/${prefix}.bed.gz.tbi ./



cat << END_VERSIONS > versions.yml
"${task.process}":
	url: "${url}"
END_VERSIONS
"""
stub:
def prefix = task.ext.prefix?:"panmask"
"""
touch  ${prefix}.bed.gz ${prefix}.bed.gz.tbi  ${prefix}.headers.txt
"""
}

