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
include {isBlank } from '../../../modules/utils/functions.nf'
include {verify  } from '../../../modules/utils/functions.nf'

process SAMTOOLS_FAIDX_QUERY {
tag "${meta.id?:""}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
    tuple val(meta   ),path(fasta)
    tuple val(meta2 ),path(fai)
    tuple val(meta3 ),path(opt_query)
output:
    tuple val(meta),path("*.fa"),emit:fasta
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?:""
    def intervals = task.ext.intervals?:""
    if(isBlank(intervals) && (opt_query?false:true)) {
        error("SAMTOOLS_FAIDX_QUERY undefined query")
        }
    if(!isBlank(intervals) &&  (opt_query?true:false)) {
        error("SAMTOOLS_FAIDX_QUERY both query and intervals")
        }
    def is_bed = (opt_query?true:false) && (opt_query.name.endsWith(".bed.gz") || opt_query.name.endsWith(".bed"))
    def prefix = task.ext.prefix?:"${meta.id}${opt_query?".${meta3.id}":""}.faidx"
    def cmd = task.ext.cmd?:"cat"
"""
mkdir -p TMP

if ${is_bed}
then
    ${(opt_query?true:false) && opt_query.name.endsWith(".gz")?"gunzip -c":"cat"} ${opt_query} |\\
        awk -F '\t' '/^(#|browser|track)/ {next;} {printf("%s:%d-%d\\n",\$1,int(\$2)+1,\$3);}' > TMP/jeter.intervals
fi


samtools faidx \\
    ${args1} \\
    ${opt_query && !is_bed?"--region-file \"${opt_query}\"":""} \\
    ${opt_query &&  is_bed?"--region-file TMP/jeter.intervals":""} \\
    ${fasta} \\
    ${intervals?"\"${intervals}\"":""} |\\
    ${cmd} > TMP/jeter.fa
    
mv -v TMP/jeter.fa "${prefix}.fa"


cat << END_VERSIONS > versions.yml
"${task.process}":
	samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""

stub:
    def prefix = task.ext.prefix?:"${meta.id}${opt_query?".${meta3.id}":""}.faidx"
"""
touch versions.yml ${prefix}.fa
"""
}
