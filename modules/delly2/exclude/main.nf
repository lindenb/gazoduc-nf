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
process DOWNLOAD_EXCLUDE {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
        tuple val(meta),path(dict)
output:
        tuple val(meta ),path("*.bed"),optional:true,emit:bed
        path("versions.yml"),emit:versions
script:
        def url_hg19="https://raw.githubusercontent.com/hall-lab/speedseq/master/annotations/ceph18.b37.lumpy.exclude.2014-01-15.bed"
        def url_hg38="http://cf.10xgenomics.com/supp/genome/GRCh38/sv_blacklist.bed"
        def url0 =(
                meta.ucsc_name=="hg19"
                ?url_hg19
                :meta.ucsc_name=="hg38"
                        ?url_hg38
                        :""
                )
        def url= task.ext.url?:url0
        def prefix = task.ext.prefix?:"${meta.id}.blackist.sv"
        def jvm = task.ext.jvm?:""
"""
mkdir -p TMP




if ${!url.isEmpty()}
then

        curl -L "${url}" |\\
                cut -f 1,2,3|\\
                jvarkit ${jvm} bedrenamechr -R "${dict}" --column 1 --convert SKIP |\\
                sort -T TMP -t '\t' -k1,1 -k2,2n  |\\
                bedtools merge > TMP/exclude.bed

else
        touch TMP/exclude.bed 

fi

mv TMP/exclude.bed  "${prefix}.bed"

touch versions.yml
"""
stub:
        def prefix = task.ext.prefix?:"${meta.id}.blackist.sv"
"""
touch versions.yml ${prefix}.bed
"""
}
