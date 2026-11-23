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

include {jvarkitJar        } from "../../../modules/utils/functions.nf"
include {verify            } from "../../../modules/utils/functions.nf"


process BAMS_TO_BEDGRAPH {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta) 
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta4),path(optional_bed)
	tuple val(meta ),path(bams)
output:
	tuple val(meta),path("*.bed.gz"),emit:bed
	path("versions.yml"),emit:versions
script:
    verify(((bams instanceof Path) && bams.name.matches(".*\\.(list|csv|tsv)")) || (bams instanceof List),"bam input should be an array of a path with '.(list|csv|tsv)' suffix")
	def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
	//def with_dict = (task.ext.with_dict?:true).toBoolean()
    def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"// TODO update when conda released
	def prefix = "${meta.id}.bedgraph"
	def args1 = task.ext.args1?:""
"""
mkdir -p TMP

if ${(bams instanceof List)}
then

cat << __EOF__ | grep -v '^\$' | sort > TMP/jeter1.list 
${(bams instanceof List)? bams.findAll{f->f.name.matches(".*\\.(bam|cram)")}.join("\n"):""}
__EOF__

fi

${jvarkit} bams2bedgraph \\
	-R "${fasta}" \\
	${args1} \\
	${optional_bed?"--bed \"${optional_bed}\"":""} \\
	${((bams instanceof Path) && bams.name.matches(".*\\.(list|csv|tsv)"))?"${bams}":""} \\
	${(bams instanceof List) ? "TMP/jeter1.list" :""} 2> jeter.log |\\
	bgzip > TMP/jeter.bed.gz


mv TMP/jeter.bed.gz "${prefix}.bed.gz"
rm jeter.log

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(jvarkit --version)"
EOF
"""
stub:
	def prefix = "${meta.id}.bedgraph"
"""
touch "${prefix}.bed.gz" versions.yml
"""
}

