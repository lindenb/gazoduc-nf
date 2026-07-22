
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
include { verify       } from '../../../modules/utils/functions.nf'
include { isBlank      } from '../../../modules/utils/functions.nf'
include { jvarkitJar   } from '../../../modules/utils/functions.nf'


process REGENIE_SLIDING_ANNOT {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"   
afterScript "rm -rf TMP"
input:
    tuple val(meta ),path(vcf),path(vcf_tbi)
output:
    tuple val(meta),path("*.tsv.gz"),emit:tsv
	path("versions.yml"),emit:versions
script:
    def  win_size = task.ext.win_size?:(meta.win_size?:null)
    def  win_shift = task.ext.win_shift?:(meta.win_shift?:null)
    verify(win_size!=null,"win_size undefined")
	verify(win_shift!=null,"win_shift undefined")
    def args1 = task.ext.args1?:""
    def args2 = task.ext.args2?:""
	def jvm = task.ext.jvm?:"-Djava.io.tmpdir=TMP "
	def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
	def freq = task.ext.freq?:""
    verify(!isBlank("${freq}"),"${task.process} freq is blank ?")
    def prefix = task.ext.prefix?:"${meta.id}.${win_size}_${win_shift}"

"""
set -o pipefail
mkdir -p TMP


bcftools view ${args1} -O v '${vcf}' |\\
	${jvarkit} regenieslidingannot \\
	${args2} \\
        --window-size ${win_size} \\
        --window-shift ${win_shift} \\
		-f "${freq}" |\\
        gzip --best > TMP/jeter.tsv.gz

mv TMP/jeter.tsv.gz ${prefix}.tsv.gz
    
cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(${jvarkit} --version)"
EOF
"""

stub:
    def  win_size = task.ext.win_size?:(meta.win_size?:null)
    def  win_shift = task.ext.win_shift?:(meta.win_shift?:null)
    verify(win_size!=null,"win_size undefined")
	verify(win_shift!=null,"win_shift undefined")
	def freq = task.ext.freq?:""
    verify(!isBlank("${freq}"),"${task.process} freq is blank ?")
    def prefix = task.ext.prefix?:"${meta.id}.${meta.win_size}_${meta.win_shift}"
"""

touch versions.yml ${prefix}.tsv.gz
"""
}
