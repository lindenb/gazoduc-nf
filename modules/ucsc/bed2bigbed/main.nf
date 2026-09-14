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

process BED_TO_BIGBED {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta ),path(bed)
    tuple val(meta2),path(schema_as)
    tuple val(meta3),path(chrominfo)
output:
	tuple val(meta),path("*.bb"),emit:bigBed
	path("versions.yml"),emit:versions
script:	
	//def ucsc_name = (meta.ucsc_name?:"")
	def prefix = task.ext.prefix?:"${meta.id}"
    def with_sort = (task.ext.with_sort ==null || "${task.ext.with_sort}".toBoolean())
    def cmd1 = task.ext.cmd1?:"cat"
    def args1 = task.ext.args1?:""//e.g: -type=bed9+5
"""
hostname 1>&2
mkdir -p TMP


if ${with_sort}
then

${bed.name.endsWith(".gz")?"gunzip -c":"cat"} "${bed}" |\\
    ${cmd1} |\\
    LC_ALL=C sort -S "${task.memory.kilo}" -T TMP -k1,1 -k2,2n > TMP/jeter.bed

else

${bed.name.endsWith(".gz")?"gunzip -c":"cat"} "${bed}" |\\
    ${cmd1} > TMP/jeter.bed


fi


bedToBigBed \\
        ${schema_as?"-as=${schema_as}":""} \\
        ${args1} \\
        TMP/jeter.bed "${chrominfo}" TMP/jeter.bb

mv  TMP/jeter.bb ${prefix}.bb

cat << EOF > versions.yml
"${task.process}":
    bedToBigBed: todo
EOF
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.bb"
"""
}

